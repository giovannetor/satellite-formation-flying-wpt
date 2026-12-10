"""EarthFixed pole history for the GMAT R2026a benchmark interval."""

from importlib.resources import files

import numpy as np
from scipy.interpolate import CubicSpline

GMAT_POLE_EPOCH_A1_MJD = 21545.0
GMAT_POLE_RESOURCE = "data/gmat_r2026a_pole.csv"
GMAT_TIME_ROUNDING_S = 2e-6


def load_gmat_pole():
    """Return the benchmark EarthFixed +Z direction in EarthMJ2000Eq.

    The callable takes seconds from A1ModJulian 21545.0. It is defined only
    over the packaged three-orbit interval and supports scalar or array input.
    """
    with files(__package__).joinpath(GMAT_POLE_RESOURCE).open(encoding="ascii") as stream:
        table = np.loadtxt(stream, delimiter=",")
    time, directions = table[:, 0], table[:, 1:]
    spline = CubicSpline(time, directions, extrapolate=False)

    def pole(elapsed_s):
        elapsed_s = np.asarray(elapsed_s, dtype=float)
        if not np.all((elapsed_s >= time[0] - GMAT_TIME_ROUNDING_S) &
                      (elapsed_s <= time[-1] + GMAT_TIME_ROUNDING_S)):
            raise ValueError(f"GMAT pole history covers 0 to {time[-1]:.9f} s from A1ModJulian "
                             f"{GMAT_POLE_EPOCH_A1_MJD}; supply a pole for the requested interval")
        direction = spline(np.clip(elapsed_s, time[0], time[-1]))
        return direction / np.linalg.norm(direction, axis=-1, keepdims=True)

    return pole


def select_j2_pole(mode, include_j2):
    """Resolve the pole choice for the mission studies."""
    if mode == "fixed":
        return None
    if mode != "gmat":
        raise ValueError(f"Unknown J2 pole mode: {mode}")
    if not include_j2:
        raise ValueError("The GMAT pole option requires J2 to be enabled")
    return load_gmat_pole()
