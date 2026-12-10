"""Constrained preliminary design of a bounded CW formation family."""
from dataclasses import dataclass
from functools import lru_cache
import numpy as np
from scipy.optimize import minimize
from .dynamics import mean_motion, bounded_state, cw_analytic
from .power import OpticalModel, evaluate


@dataclass(frozen=True)
class Scenario:
    altitude_m: float = 550_000.
    inclination_deg: float = 51.6
    radial_amplitude_m: float = 40.
    normal_amplitude_m: float = 30.
    baseline_offset_m: float = 250.
    baseline_phase_deg: float = 0.
    periods: int = 3
    sample_step_s: float = 10.
    range_margin_m: float = 5.
    angle_margin_deg: float = 1.

    @property
    def n(self):
        return mean_motion(self.altitude_m)

    @property
    def period_s(self):
        return 2*np.pi/self.n

    def times(self, step=None):
        duration = self.periods*self.period_s
        return np.linspace(0, duration, int(np.ceil(duration/(step or self.sample_step_s)))+1)

    def initial(self, offset, phase):
        return bounded_state(self.n, self.radial_amplitude_m, offset,
                             self.normal_amplitude_m, phase)


def periodic_mean(values):
    """Mean on an equally spaced grid including both interval endpoints."""
    return float(np.mean((values[:-1]+values[1:])/2))


def solve_design(s, model, loss, margins):
    """Minimize a dimensionless loss with nonnegative sampled margins.

    A small cache avoids repeating the same propagation for objective,
    constraint and finite-difference evaluations. Each application supplies
    its own model, loss and constraints; the bounded orbit family is shared.
    """
    t = np.linspace(0, s.period_s, 721)
    n = s.n

    @lru_cache(maxsize=32)
    def prediction(offset_scaled, phase):
        state = s.initial(100*offset_scaled, phase)
        return model(cw_analytic(t, state, n)[:, :3])

    def objective(q):
        return loss(prediction(*q))

    def constraints(q):
        return margins(prediction(*q))

    outcomes = []
    for phase in np.linspace(-np.pi, np.pi, 9):
        res = minimize(objective, [s.baseline_offset_m/100, phase], method="SLSQP",
                       bounds=[(0.9, 3.0), (-np.pi, np.pi)],
                       constraints=[{"type":"ineq", "fun":constraints}],
                       options={"ftol":1e-11, "maxiter":150})
        if res.success and np.min(constraints(res.x)) >= -1e-7:
            outcomes.append(res)
    if not outcomes:
        raise RuntimeError("No feasible converged design from the tested starts")
    best = min(outcomes, key=lambda a:a.fun)
    return {"offset_m": float(100*best.x[0]), "phase_deg": float(np.rad2deg(best.x[1])),
            "converged_feasible_starts": len(outcomes), "starts":9,
            "minimum_scaled_constraint_slack": float(np.min(constraints(best.x))),
            "solver_message": str(best.message)}, float(best.fun)


def optimize(s=Scenario(), optical=OpticalModel()):
    """Maximize mean electrical power within range and pointing margins."""
    def loss(p):
        return -periodic_mean(p["proxy_w"])/optical.optical_power_w

    def margins(p):
        d, a = p["distance_m"], p["angle_deg"]
        return np.r_[(d-optical.min_range_m-s.range_margin_m)/100,
                     (optical.max_range_m-s.range_margin_m-d)/100,
                     (optical.max_angle_deg-s.angle_margin_deg-a)/20]

    solution, value = solve_design(s, lambda r: evaluate(r, optical), loss, margins)
    solution["objective_mean_proxy_w"] = -value*optical.optical_power_w
    return solution
