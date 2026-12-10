"""Additional mission-design objectives on the same bounded relative orbit."""
from dataclasses import asdict, dataclass
import json
from pathlib import Path
import numpy as np
from .design import Scenario, periodic_mean, solve_design
from .dynamics import cw_analytic, nonlinear_relative
from .earth_pole import GMAT_POLE_EPOCH_A1_MJD, select_j2_pole
from .power import OpticalModel, evaluate, access_windows


@dataclass(frozen=True)
class Communications:
    transmit_w: float = 1e-3
    sensitivity_w: float = 50e-6
    optical_efficiency: float = 0.5
    max_angle_deg: float = 15.
    required_margin_db: float = 1.

    def optical(self):
        # Reuse the Gaussian aperture model; efficiency here is optical loss,
        # not photovoltaic conversion. The receiver sensitivity is illustrative.
        return OpticalModel(optical_power_w=self.transmit_w,
                            conversion_efficiency=self.optical_efficiency,
                            max_angle_deg=self.max_angle_deg)


@dataclass(frozen=True)
class Proximity:
    target_range_m: float = 220.
    min_range_m: float = 100.
    max_range_m: float = 350.


def communication_link(rtn, cfg=Communications()):
    if cfg.transmit_w <= 0 or cfg.sensitivity_w <= 0 or not 0 < cfg.optical_efficiency <= 1:
        raise ValueError("Positive optical power, sensitivity and valid efficiency required")
    p = evaluate(rtn, cfg.optical())
    # Margin before geometry gating, so loss of access remains a separate event.
    margin = 10*np.log10(np.maximum(p["proxy_w"]/cfg.sensitivity_w, np.finfo(float).tiny))
    return {"distance_m": p["distance_m"], "angle_deg": p["angle_deg"],
            "detector_power_w": p["proxy_w"], "margin_db": margin,
            "active": p["active"] & (margin >= 0)}


def proximity_geometry(rtn, cfg=Proximity()):
    d = np.linalg.norm(rtn, axis=1)
    return {"distance_m": d, "error_m": d-cfg.target_range_m,
            "active": (d >= cfg.min_range_m) & (d <= cfg.max_range_m)}


def optimize_communications(s=Scenario(), cfg=Communications()):
    o = cfg.optical()
    def margins(p):
        d, a = p["distance_m"], p["angle_deg"]
        return np.r_[(d-o.min_range_m-s.range_margin_m)/100,
                     (o.max_range_m-s.range_margin_m-d)/100,
                     (o.max_angle_deg-s.angle_margin_deg-a)/20,
                     (p["margin_db"]-cfg.required_margin_db)/10]
    result, loss = solve_design(s, lambda r: communication_link(r, cfg),
                                lambda p: -periodic_mean(p["margin_db"])/10, margins)
    return {**result, "objective_mean_margin_db": -10*loss}


def optimize_proximity(s=Scenario(), cfg=Proximity()):
    if not 0 < cfg.min_range_m < cfg.target_range_m < cfg.max_range_m:
        raise ValueError("Target must lie inside a positive range envelope")
    def margins(p):
        d = p["distance_m"]
        return np.r_[(d-cfg.min_range_m-s.range_margin_m)/100,
                     (cfg.max_range_m-s.range_margin_m-d)/100]
    result, loss = solve_design(s, lambda r: proximity_geometry(r, cfg),
                                lambda p: periodic_mean((p["error_m"]/100)**2), margins)
    return {**result, "objective_rms_error_m": 100*np.sqrt(loss)}


def summarize(t, p):
    d = p["distance_m"]
    result = {"min_range_m": float(d.min()), "max_range_m": float(d.max()),
              "availability": periodic_mean(p["active"].astype(float)),
              "windows_s": access_windows(t, p["active"])}
    if "margin_db" in p:
        result.update(mean_margin_db=periodic_mean(p["margin_db"]),
                      min_margin_db=float(p["margin_db"].min()),
                      max_angle_deg=float(p["angle_deg"].max()))
    else:
        result["rms_range_error_m"] = float(np.sqrt(periodic_mean(p["error_m"]**2)))
    return result


def run_applications(output, include_j2=True, cases=("communications", "proximity"), *, j2_pole="fixed"):
    """Evaluate baseline and each optimized geometry on an independent dense grid."""
    import matplotlib.pyplot as plt
    pole = select_j2_pole(j2_pole, include_j2)
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    s = Scenario()
    t = s.times(step=2.)
    report = {}
    for name in cases:
        if name == "communications":
            cfg = Communications()
            solution = optimize_communications(s, cfg)
            model = lambda r: communication_link(r, cfg)
            quantity, label, reference = "margin_db", "Optical margin [dB]", 0.
        elif name == "proximity":
            cfg = Proximity()
            solution = optimize_proximity(s, cfg)
            model = lambda r: proximity_geometry(r, cfg)
            quantity, label, reference = "distance_m", "Separation [m]", cfg.target_range_m
        else:
            raise ValueError(f"Unknown application: {name}")
        designs = {"baseline": s.initial(s.baseline_offset_m, np.deg2rad(s.baseline_phase_deg)),
                   "optimized": s.initial(solution["offset_m"], np.deg2rad(solution["phase_deg"]))}
        entry = {"scenario": asdict(s), "parameters": asdict(cfg), "optimizer": solution, "cases": {}}
        if pole is not None:
            entry["j2_pole"] = {"mode": j2_pole, "epoch_a1_mjd": GMAT_POLE_EPOCH_A1_MJD}
        fig, ax = plt.subplots(figsize=(9,4), layout="constrained")
        for design, state in designs.items():
            nominal = cw_analytic(t, state, s.n)[:, :3]
            exact, _, _ = nonlinear_relative(t, s.altitude_m, s.inclination_deg, state)
            models = {"CW": nominal, "two_body": exact}
            if include_j2:
                models["J2"], _, _ = nonlinear_relative(t, s.altitude_m, s.inclination_deg, state, True, j2_pole=pole)
            entry["cases"][design] = {k: summarize(t, model(v)) for k,v in models.items()}
            ax.plot(t/3600, model(nominal)[quantity], label=design)
        ax.axhline(reference, linestyle="--", label="threshold" if name == "communications" else "target")
        ax.set(xlabel="Time [h]", ylabel=label, title=name.capitalize()+" — nominal CW")
        ax.legend(); ax.grid(alpha=.25)
        fig.savefig(output/f"{name}.png", dpi=180); plt.close(fig)
        report[name] = entry
    # Separate outputs avoid invalidating the other application on a single-case run.
    for name, entry in report.items():
        (output/f"{name}_summary.json").write_text(json.dumps(entry, indent=2, allow_nan=False)+"\n")
    return report
