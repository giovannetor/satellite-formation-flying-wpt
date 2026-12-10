"""Generate and compare NASA GMAT reports for the published v0.2.0 formations."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import platform
import re
import subprocess
import sys

import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from formation_wpt.dynamics import J2, MU, R_E, propagate_eci, relative_positions
from formation_wpt.earth_pole import GMAT_POLE_EPOCH_A1_MJD, GMAT_POLE_RESOURCE, load_gmat_pole

REFERENCE = "365568032cb4cad3f39dce4720fb22bf78a43909"
EPOCH_A1 = GMAT_POLE_EPOCH_A1_MJD
GMAT_RELEASE = "R2026a"
MODELS = {"two_body": 0, "j2": 2}
STEPS = (2, 1)
AXES = ("X", "Y", "Z", "VX", "VY", "VZ")
ACCEPTANCE = {"rtn_max_m": 0.001, "rtn_rms_m": 0.0003, "eci_max_m": 0.03}


def load_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def open_report(path, mode, **kwargs):
    opener = gzip.open if path.suffix == ".gz" else Path.open
    return opener(path, mode, **kwargs)


def digest(path):
    sha256 = hashlib.sha256()
    with open_report(path, "rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            sha256.update(block)
    return sha256.hexdigest()


def initial_conditions():
    inputs = load_json(Path(__file__).with_name("inputs.json"))
    constants = inputs["earth_mu_m3_s2"], inputs["earth_equatorial_radius_m"], inputs["j2"]
    if constants != (MU, R_E, J2) or inputs["source_commit"] != REFERENCE:
        raise ValueError("The benchmark uses the published v0.2.0 gravity constants and initial states.")
    states = {name: np.array(state) for name, state in inputs["initial_states_si"].items()}
    return inputs, states


def gmat_path(path):
    value = path.resolve().as_posix()
    if not value.isascii() or "'" in value:
        raise ValueError("Use a GMAT output directory with an ASCII path and no apostrophe.")
    return f"'{value}'"


def spacecraft_script(name, state):
    lines = [
        f"Create Spacecraft {name};",
        f"{name}.DateFormat = A1ModJulian;",
        f"{name}.Epoch = '{EPOCH_A1}';",
        f"{name}.CoordinateSystem = EarthMJ2000Eq;",
        f"{name}.DisplayStateType = Cartesian;",
    ]
    lines.extend(f"{name}.{axis} = {value / 1000:.17g};" for axis, value in zip(AXES, state))
    return "\n".join(lines)


def report_columns(states, degree):
    columns = ["Chief.ElapsedSecs", "Chief.A1ModJulian"]
    columns.extend(f"{name}.EarthMJ2000Eq.{axis}" for name in states for axis in AXES)
    if degree:
        columns.extend(f"{name}.EarthFixed.{axis}" for name in ("Chief", "Baseline") for axis in AXES[:3])
    return columns


def mission_script(states, duration, degree, step, field, report):
    spacecraft = "\n\n".join(spacecraft_script(name, state) for name, state in states.items())
    columns = report_columns(states, degree)
    return f"""% NASA GMAT R2026a: formation dynamics benchmark
% v0.2.0 source commit {REFERENCE}
{spacecraft}

Create ForceModel EarthGravity;
EarthGravity.CentralBody = Earth;
EarthGravity.PrimaryBodies = {{Earth}};
EarthGravity.PointMasses = {{}};
EarthGravity.SRP = Off;
EarthGravity.RelativisticCorrection = Off;
EarthGravity.ErrorControl = RSSStep;
EarthGravity.Drag.AtmosphereModel = None;
EarthGravity.GravityField.Earth.PotentialFile = {gmat_path(field)};
EarthGravity.GravityField.Earth.Degree = {degree};
EarthGravity.GravityField.Earth.Order = 0;
EarthGravity.GravityField.Earth.TideModel = 'None';

Create Propagator Forward;
Forward.FM = EarthGravity;
Forward.Type = RungeKutta89;
Forward.InitialStepSize = {step};
Forward.Accuracy = 1e-12;
Forward.MinStep = 0.001;
Forward.MaxStep = {step};
Forward.MaxStepAttempts = 50;
Forward.StopIfAccuracyIsViolated = true;

Create ReportFile Ephemeris;
Ephemeris.Filename = {gmat_path(report)};
Ephemeris.Precision = 17;
Ephemeris.ColumnWidth = 34;
Ephemeris.WriteHeaders = true;
Ephemeris.Add = {{{', '.join(columns)}}};

BeginMissionSequence;
Propagate Forward({', '.join(states)}) {{Chief.ElapsedSecs = {duration:.17g}, StopTolerance = 1e-6}};
"""


def prepare(output):
    output.mkdir(parents=True, exist_ok=True)
    inputs, states = initial_conditions()
    field = output / "earth_j2.cof"
    c20 = -J2 / np.sqrt(5)
    field.write_text(
        "CCCCC v0.2.0, SI constants, fully normalized zonal term only\n"
        f"POTFIELD{2:3d}{0:3d}{1:3d}{MU:21.14E}{R_E:21.14E}{1:21.14E}\n"
        f"RECOEF  {2:3d}{0:3d}   {c20:21.14E}\nEND\n", encoding="ascii",
    )
    write_json(output / "inputs.json", inputs)
    for model, degree in MODELS.items():
        for step in STEPS:
            run = f"{model}_{step}s"
            (output / f"{run}.script").write_text(
                mission_script(states, inputs["duration_s"], degree, step, field, output / f"{run}.txt"), encoding="ascii",
            )


def run_gmat(console, output):
    console = console.resolve(strict=True)
    readme = console.parent.parent / "README.txt"
    if not readme.is_file() or f"Version {GMAT_RELEASE}" not in readme.read_text(encoding="utf-8", errors="replace"):
        raise ValueError(f"Expected GMAT {GMAT_RELEASE} release README at {readme}")
    write_json(output / "gmat_build.json", {"release": GMAT_RELEASE, "console_sha256": digest(console),
                                           "release_readme_sha256": digest(readme), "platform": platform.platform(),
                                           "eop_sha256": digest(console.parent.parent / "data/planetary_coeff/eopc04_08.62-now")})
    for model in MODELS:
        for step in STEPS:
            run = f"{model}_{step}s"
            report = output / f"{run}.txt"
            report.unlink(missing_ok=True)
            log = output / f"{run}.log"
            with log.open("wb") as stream:
                result = subprocess.run(
                    [str(console), "--run", str(output / f"{run}.script"), "--exit"], cwd=console.parent,
                    stdin=subprocess.DEVNULL, stdout=stream, stderr=subprocess.STDOUT, timeout=300,
                )
            if result.returncode or not report.is_file():
                raise RuntimeError(f"GMAT exit {result.returncode} or missing report. See {log}")


def load_report(path, columns, duration, step):
    with open_report(path, "rt", encoding="ascii") as stream:
        if stream.readline().split() != columns:
            raise ValueError(f"Unexpected GMAT column names in {path}")
        data = np.loadtxt(stream, ndmin=2)
    if data.shape[1] != len(columns) or not np.isfinite(data).all():
        raise ValueError(f"Malformed ephemeris in {path}")
    time, epoch = data[:, :2].T
    if abs(time[0]) > 1e-8 or abs(time[-1] - duration) > 2e-6:
        raise ValueError(f"Unexpected initial/final elapsed time in {path}")
    dt = np.diff(time)
    if np.any(dt <= 0) or np.any(dt > step + 2e-6):
        raise ValueError(f"Nonmonotonic report or missing integration steps in {path}")
    np.testing.assert_allclose((epoch - EPOCH_A1) * 86400, time, atol=2e-6, rtol=0)
    time[0] = 0.0
    return time, data[:, 2:]


def norm(vectors):
    return np.linalg.norm(vectors, axis=-1, keepdims=True)


def directions(chief, baseline):
    radial = chief / norm(chief)
    normal = np.cross(radial, baseline - chief)
    normal /= norm(normal)
    return np.stack((radial, np.cross(normal, radial), normal), axis=1)


def earth_pole(chief, baseline, fixed_positions):
    fixed_chief, fixed_baseline = np.split(fixed_positions, 2, axis=1)
    eci = directions(chief, baseline)
    fixed = directions(fixed_chief, fixed_baseline)
    return np.einsum("nji,nj->ni", eci, fixed[:, :, 2])


def report_path(output, run):
    report = output / f"{run}.txt"
    return report if report.is_file() else report.with_suffix(".txt.gz")


def export_pole(output, destination):
    """Derive interpolation knots from the archived 2 s GMAT J2 report."""
    inputs, states = initial_conditions()
    duration = inputs["duration_s"]
    report = report_path(output, "j2_2s")
    time, data = load_report(report, report_columns(states, MODELS["j2"]), duration, 2)
    poles = earth_pole(data[:, :3], data[:, 6:9], data[:, len(states) * len(AXES):])
    knots = np.r_[np.arange(0, len(time) - 1, 30), len(time) - 1]
    # Label the last knot with the nominal end so the CLI can use its exact grid.
    time[-1] = duration
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("w", encoding="ascii", newline="\n") as stream:
        np.savetxt(stream, np.column_stack((time[knots], poles[knots])), delimiter=",", fmt="%.17g",
                   header=f"{GMAT_RELEASE} j2_2s.txt SHA-256 {digest(report)}\n"
                          f"EarthFixed +Z in EarthMJ2000Eq, A1ModJulian {EPOCH_A1}\n"
                          "elapsed_s,x,y,z")


def statistics(delta):
    return {"max_abs": np.max(np.abs(delta), axis=0).tolist(),
            "rms": np.sqrt(np.mean(delta**2, axis=0)).tolist()}


def discrepancy(observed, expected):
    delta = observed - expected
    return {"components_m": statistics(delta), "norm_m": statistics(np.linalg.norm(delta, axis=1))}


def plot_nominal(output, reports):
    import matplotlib.pyplot as plt

    reference = [reports["two_body_2s"]["comparisons"]["repository"]["rtn"],
                 reports["j2_2s"]["comparisons"]["repository"]["rtn"],
                 reports["j2_2s"]["comparisons"]["earth_fixed_pole"]["rtn"]]
    labels = ("Two-body", "J2 · fixed inertial pole", "J2 · matched EarthFixed pole")
    colors = ("#006b83", "#a84e27", "#422e79")
    names = ("Baseline", "Power", "Communications", "Proximity")
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 5), sharey=True, layout="constrained")
    for ax, metric, limit, title in zip(axes, ("max_abs", "rms"),
                                       (ACCEPTANCE["rtn_max_m"], ACCEPTANCE["rtn_rms_m"]),
                                       ("Maximum", "RMS")):
        for index, (values, label, color) in enumerate(zip(reference, labels, colors)):
            ax.scatter(np.arange(len(names)) + (index - 1) * 0.19,
                       [1000 * values[name]["norm_m"][metric] for name in names],
                       color=color, label=label, zorder=3)
        ax.axhline(1000 * limit, color="#555555", linestyle="--", linewidth=1, label="RTN limit")
        ax.set_xticks(np.arange(len(names)), names, rotation=22, ha="right")
        ax.set(title=title, yscale="log")
        ax.grid(axis="y", alpha=0.25)
    axes[0].set_ylabel("Norm of RTN position difference (mm)")
    axes[1].legend(loc="center right", fontsize=8)
    fig.suptitle("NASA GMAT R2026a vs Python · 3 orbits · 2 s maximum step")
    fig.savefig(output / "rtn_comparison.png", dpi=160)
    plt.close(fig)


def compare(output):
    inputs, states = initial_conditions()
    build = load_json(output / "gmat_build.json")
    if build["release"] != GMAT_RELEASE:
        raise ValueError(f"Unexpected GMAT release {build['release']}")
    pole = load_gmat_pole()
    pole_path = ROOT / "formation_wpt" / GMAT_POLE_RESOURCE
    reports = {}
    for model, degree in MODELS.items():
        for step in STEPS:
            run = f"{model}_{step}s"
            report = report_path(output, run)
            log = (output / f"{run}.log").read_text(encoding="utf-8", errors="replace")
            date = re.search(r"^Build Date: +(.+)$", log, re.MULTILINE)
            if date is None or "Mission run completed." not in log:
                raise ValueError(f"Missing build date or completed mission marker in {run}.log")
            time, data = load_report(report, report_columns(states, degree), inputs["duration_s"], step)
            size = len(states) * len(AXES)
            histories = dict(zip(states, np.split(data[:, :size] * 1000, len(states), axis=1)))
            for name, state in states.items():
                np.testing.assert_allclose(histories[name][0], state, atol=1e-8, rtol=0)
            python = {name: propagate_eci(time, state, bool(degree)) for name, state in states.items()}
            references = {"repository": python}
            entry = {"build_date": date[1], "report_sha256": digest(report), "samples": len(time), "duration_s": time[-1],
                     "max_sample_step_s": np.max(np.diff(time)), "comparisons": {}}
            if degree:
                poles = earth_pole(histories["Chief"][:, :3], histories["Baseline"][:, :3], data[:, size:] * 1000)
                pole_offset = np.degrees(np.arctan2(np.linalg.norm(poles[:, :2], axis=1), poles[:, 2])) * 3600
                entry["pole_offset_from_mj2000_z_arcsec"] = [float(pole_offset.min()), float(pole_offset.max())]
                packaged = pole(time)
                angles = np.arctan2(np.linalg.norm(np.cross(packaged, poles), axis=1),
                                    np.einsum("ij,ij->i", packaged, poles))
                entry["packaged_pole_max_difference_arcsec"] = float(np.degrees(angles.max()) * 3600)
                references["earth_fixed_pole"] = {
                    name: propagate_eci(time, state, use_j2=True, j2_pole=pole) for name, state in states.items()
                }
            for reference, trajectories in references.items():
                eci = {name: discrepancy(history[:, :3], trajectories[name][:, :3]) for name, history in histories.items()}
                rtn = {
                    name: discrepancy(relative_positions(histories["Chief"], histories[name]),
                                      relative_positions(trajectories["Chief"], trajectories[name]))
                    for name in states if name != "Chief"
                }
                passed = (
                    max(v["norm_m"]["max_abs"] for v in eci.values()) <= ACCEPTANCE["eci_max_m"]
                    and max(v["norm_m"]["max_abs"] for v in rtn.values()) <= ACCEPTANCE["rtn_max_m"]
                    and max(v["norm_m"]["rms"] for v in rtn.values()) <= ACCEPTANCE["rtn_rms_m"]
                )
                entry["comparisons"][reference] = {"eci": eci, "rtn": rtn, "passes": passed}
            reports[run] = entry
    matched_pass = all(reports[f"{model}_{step}s"]["comparisons"][reference]["passes"]
                       for model, reference in (("two_body", "repository"), ("j2", "earth_fixed_pole"))
                       for step in STEPS)
    summary = {"source_commit": REFERENCE, "published_summary_sha256": inputs["published_summary_sha256"], "gmat_build": build,
               "pole_table_sha256": hashlib.sha256(pole_path.read_text(encoding="ascii").encode("ascii")).hexdigest(),
               "pole_table_source_report": "j2_2s",
               "comparison_environment": {"python": platform.python_version(), "platform": platform.platform(),
                                          "numpy": np.__version__, "scipy": scipy.__version__},
               "acceptance": ACCEPTANCE, "matched_models_pass": matched_pass, "reports": reports}
    write_json(output / "comparison.json", summary)
    plot_nominal(output, reports)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("prepare", "run", "compare", "export-pole"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--console", type=Path, help="Path to the official GMAT R2026a GmatConsole executable")
    parser.add_argument("--pole-file", type=Path, help="Destination CSV for export-pole")
    args = parser.parse_args()
    output = args.output.resolve()
    if args.action == "run":
        if args.console is None:
            parser.error("--console is required for run")
        prepare(output)
        run_gmat(args.console, output)
    elif args.action == "prepare":
        prepare(output)
    elif args.action == "export-pole":
        if args.pole_file is None:
            parser.error("--pole-file is required for export-pole")
        export_pole(output, args.pole_file)
    if args.action in {"run", "compare"}:
        summary = compare(output)
        print(output / "comparison.json")
        if not summary["matched_models_pass"]:
            raise SystemExit(1)


if __name__ == "__main__":
    main()
