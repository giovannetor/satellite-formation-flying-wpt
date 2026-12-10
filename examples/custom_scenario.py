"""Explore one different formation, without changing package source."""
from dataclasses import replace
import json
from formation_wpt.design import Scenario, optimize
from formation_wpt.dynamics import cw_analytic
from formation_wpt.power import OpticalModel, evaluate, metrics
import numpy as np

s = replace(Scenario(), altitude_m=650_000., periods=2)
o = replace(OpticalModel(), optical_power_w=150.)
solution = optimize(s, o)
t = s.times(step=2.)
state = s.initial(solution['offset_m'], np.deg2rad(solution['phase_deg']))
result = evaluate(cw_analytic(t, state, s.n)[:, :3], o)
print(json.dumps({'design': solution, 'metrics': metrics(t, result)}, indent=2))
