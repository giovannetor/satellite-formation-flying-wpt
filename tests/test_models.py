import numpy as np
from formation_wpt.dynamics import (cw_analytic,cw_numeric,bounded_state,mean_motion,
    chief_initial,deputy_initial,rtn_basis,nonlinear_relative,acceleration,MU,R_E,J2)
from formation_wpt.design import Scenario,optimize
from formation_wpt.power import OpticalModel,evaluate,metrics,access_windows


def test_cw_matches_numerical_general_state():
    n=mean_motion(550000.)
    t=np.linspace(0,2*np.pi/n,101)
    state=np.array([20.,200.,30.,.015,-.07,.01])
    np.testing.assert_allclose(cw_analytic(t,state,n),cw_numeric(t,state,n),rtol=0,atol=2e-6)


def test_bounded_family_repeats():
    s=Scenario(); a=s.initial(200.,.7)
    np.testing.assert_allclose(cw_analytic([0,s.period_s],a,s.n)[0],cw_analytic([0,s.period_s],a,s.n)[1],atol=1e-10)


def test_rtn_basis_and_transport_velocity():
    s=Scenario(); c=chief_initial(s.altitude_m,s.inclination_deg); rel=s.initial(210.,.5)
    d=deputy_initial(c,rel); q=rtn_basis(c[:3],c[3:])
    np.testing.assert_allclose(q.T@q,np.eye(3),atol=1e-14)
    np.testing.assert_allclose(q.T@(d[:3]-c[:3]),rel[:3],atol=1e-8)
    np.testing.assert_allclose(q.T@(d[3:]-c[3:])-np.cross([0,0,s.n],rel[:3]),rel[3:],atol=1e-10)


def test_nonlinear_agrees_for_small_offsets():
    s=Scenario(); t=np.linspace(0,s.period_s,121); state=s.initial(200.,.3)*.1
    p,_,_=nonlinear_relative(t,s.altitude_m,s.inclination_deg,state)
    assert np.max(np.linalg.norm(p-cw_analytic(t,state,s.n)[:,:3],axis=1))<.02


def test_j2_equatorial_radial_acceleration():
    r=np.array([R_E+550000.,0.,0.]); a=acceleration(r,True)
    expected=-MU/r[0]**2*(1+1.5*J2*(R_E/r[0])**2)
    np.testing.assert_allclose(a,[expected,0,0],rtol=1e-13)


def test_optical_range_and_angle_gates():
    o=OpticalModel(); p=evaluate([[0,110,0],[0,200,0],[0,400,0],[150,150,0],[0,-150,0],[0,50,0]],o)
    assert p['active'].tolist()==[True,True,False,False,False,False]
    assert p['received_w'][0]>p['received_w'][1]>0
    assert np.all(p['received_w'][2:]==0)
    assert np.all((p['capture_fraction']>=0)&(p['capture_fraction']<=1))


def test_metric_integrates_constant_power():
    p=evaluate([[0,150,0],[0,150,0]])
    m=metrics([0,3600],p)
    assert m['duty_fraction']==1
    np.testing.assert_allclose(m['energy_wh'],p['received_w'][0])


def test_optimization_improves_feasible_baseline():
    s=Scenario(); o=OpticalModel(); t=s.times(step=2.)
    sol=optimize(s,o); a=s.initial(sol['offset_m'],np.deg2rad(sol['phase_deg']))
    base=s.initial(s.baseline_offset_m,np.deg2rad(s.baseline_phase_deg))
    p=evaluate(cw_analytic(t,a,s.n)[:,:3],o)
    b=evaluate(cw_analytic(t,base,s.n)[:,:3],o)
    assert np.all(p['active'])
    assert p['distance_m'].min()>=o.min_range_m+4.9
    assert p['angle_deg'].max()<=o.max_angle_deg-.9
    assert metrics(t,p)['mean_received_w']>metrics(t,b)['mean_received_w']


def test_access_windows_midpoint_transitions():
    assert access_windows([0,2,4,6,8],[True,False,True,True,False]) == [(0.,1.),(3.,7.)]
    assert access_windows([0,2],[False,False]) == []
    assert access_windows([0,2],[True,True]) == [(0.,2.)]
