import numpy as np
from formation_wpt.applications import (Communications, Proximity, communication_link,
    proximity_geometry, optimize_communications, optimize_proximity, summarize)
from formation_wpt.design import Scenario
from formation_wpt.dynamics import cw_analytic


def test_communications_margin_and_gates():
    c = Communications()
    p = communication_link([[0,150,0],[0,300,0],[0,-150,0],[0,90,0]], c)
    assert p["margin_db"][0] > p["margin_db"][1]
    np.testing.assert_allclose(p["margin_db"][:2], 10*np.log10(p["detector_power_w"][:2]/c.sensitivity_w))
    assert p["active"].tolist() == [True,True,False,False]


def test_proximity_geometry_is_not_pointing_limited():
    p = proximity_geometry([[220,0,0],[0,-220,0],[0,0,90]])
    np.testing.assert_allclose(p["error_m"], [0,0,-130])
    assert p["active"].tolist() == [True,True,False]


def test_communications_optimization():
    s, c = Scenario(), Communications()
    t = s.times(step=2.)
    sol = optimize_communications(s,c)
    def calc(b, phi):
        return summarize(t,communication_link(cw_analytic(t,s.initial(b,phi),s.n)[:,:3],c))
    a = calc(sol["offset_m"],np.deg2rad(sol["phase_deg"]))
    b = calc(s.baseline_offset_m,np.deg2rad(s.baseline_phase_deg))
    assert a["mean_margin_db"] > b["mean_margin_db"]
    assert a["availability"] == 1
    assert a["min_margin_db"] >= c.required_margin_db-.01
    assert a["max_angle_deg"] <= c.max_angle_deg-s.angle_margin_deg+.01
    assert a["min_range_m"] >= c.optical().min_range_m+s.range_margin_m-.01
    assert a["max_range_m"] <= c.optical().max_range_m-s.range_margin_m+.01


def test_proximity_optimization():
    s, c = Scenario(), Proximity()
    t = s.times(step=2.)
    sol = optimize_proximity(s,c)
    def calc(b, phi):
        return summarize(t,proximity_geometry(cw_analytic(t,s.initial(b,phi),s.n)[:,:3],c))
    a = calc(sol["offset_m"],np.deg2rad(sol["phase_deg"]))
    b = calc(s.baseline_offset_m,np.deg2rad(s.baseline_phase_deg))
    assert a["rms_range_error_m"] < b["rms_range_error_m"]
    assert a["availability"] == 1
    assert a["min_range_m"] >= c.min_range_m+s.range_margin_m-.01
    assert a["max_range_m"] <= c.max_range_m-s.range_margin_m+.01


def test_vectorized_rtn_matches_scalar_reference():
    from formation_wpt.dynamics import relative_positions, rtn_basis, chief_initial, deputy_initial, propagate_eci
    s = Scenario()
    t = np.linspace(0, s.period_s, 100)
    c0 = chief_initial(s.altitude_m, s.inclination_deg)
    d0 = deputy_initial(c0, s.initial(220., .7))
    c, d = propagate_eci(t, c0), propagate_eci(t, d0)
    reference = np.array([rtn_basis(a[:3], a[3:]).T@(b[:3]-a[:3]) for a,b in zip(c,d)])
    np.testing.assert_allclose(relative_positions(c,d), reference, atol=1e-10)
