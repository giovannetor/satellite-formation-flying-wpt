import numpy as np
import pytest

from formation_wpt.design import Scenario
from formation_wpt.dynamics import acceleration, nonlinear_relative
from formation_wpt.earth_pole import load_gmat_pole


def test_j2_acceleration_rotates_with_its_axis():
    position = np.array([4.3e6, 2.6e6, -4.7e6])
    # A cyclic permutation takes inertial +Z to +X and preserves handedness.
    rotation = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    actual = acceleration(rotation @ position, use_j2=True, pole=[2, 0, 0])
    expected = rotation @ acceleration(position, use_j2=True)
    np.testing.assert_allclose(actual, expected, rtol=0, atol=3e-15)


def test_gmat_pole_is_bounded_and_time_dependent():
    pole = load_gmat_pole()
    end = Scenario().periods * Scenario().period_s
    endpoints = pole([0, end])
    np.testing.assert_allclose(np.linalg.norm(endpoints, axis=1), 1, atol=3e-16, rtol=0)
    assert np.linalg.norm(endpoints[0] - endpoints[1]) > 1e-8
    for outside in (-1.0, end + 1):
        with pytest.raises(ValueError, match="GMAT pole history covers"):
            pole(outside)


def test_relative_propagation_uses_selected_pole_for_both_spacecraft():
    scenario = Scenario()
    time = scenario.times(step=300)
    initial = scenario.initial(250.0, 0.0)
    inputs = time, scenario.altitude_m, scenario.inclination_deg, initial
    fixed_rtn, fixed_chief, fixed_deputy = nonlinear_relative(*inputs, use_j2=True)
    aligned_rtn, aligned_chief, aligned_deputy = nonlinear_relative(*inputs, use_j2=True, j2_pole=load_gmat_pole())
    for fixed, aligned in ((fixed_chief, aligned_chief), (fixed_deputy, aligned_deputy)):
        np.testing.assert_array_equal(fixed[0], aligned[0])
        assert np.max(np.linalg.norm(fixed[:, :3] - aligned[:, :3], axis=1)) > 1.0
    assert np.max(np.linalg.norm(fixed_rtn - aligned_rtn, axis=1)) > 0.0001
