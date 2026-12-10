"""Run bounded relative-orbit design studies and numerical cross-checks."""
import argparse
import csv
import json
from dataclasses import asdict, replace
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from .dynamics import cw_analytic, cw_numeric, nonlinear_relative, MU
from .design import Scenario, optimize
from .earth_pole import GMAT_POLE_EPOCH_A1_MJD, select_j2_pole
from .power import OpticalModel, evaluate, metrics, access_windows


def energy_drift(state):
    e = np.sum(state[:,3:]**2, axis=1)/2 - MU/np.linalg.norm(state[:,:3], axis=1)
    return float(np.max(np.abs((e-e[0])/e[0])))


def run(output, include_j2=True, *, j2_pole="fixed"):
    pole = select_j2_pole(j2_pole, include_j2)
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    s, opt = Scenario(), OpticalModel()
    t = s.times(step=2.)  # independent, denser than optimization grid
    solution = optimize(s, opt)
    choices = {'baseline': s.initial(s.baseline_offset_m, np.deg2rad(s.baseline_phase_deg)),
               'optimized': s.initial(solution['offset_m'], np.deg2rad(solution['phase_deg']))}
    summary = {'scenario': asdict(s), 'optical_model': asdict(opt), 'period_s': s.period_s,
               'dense_step_s': float(t[1]-t[0]), 'optimizer': solution, 'cases': {}}
    if pole is not None:
        summary['j2_pole'] = {'mode': j2_pole, 'epoch_a1_mjd': GMAT_POLE_EPOCH_A1_MJD}
    histories = {}
    for name, state in choices.items():
        cw = cw_analytic(t, state, s.n)
        num = cw_numeric(t, state, s.n)
        exact, chief, deputy = nonlinear_relative(t, s.altitude_m, s.inclination_deg, state)
        models = {'CW': cw[:,:3], 'two_body': exact}
        if include_j2:
            j2, _, _ = nonlinear_relative(t, s.altitude_m, s.inclination_deg, state, use_j2=True, j2_pole=pole)
            models['J2'] = j2
        p = {k:evaluate(v, opt) for k,v in models.items()}
        validation = {'cw_analytic_vs_numeric_max_position_m': float(np.max(np.linalg.norm(cw[:,:3]-num[:,:3],axis=1))),
                      'cw_vs_two_body_max_position_m': float(np.max(np.linalg.norm(cw[:,:3]-exact,axis=1))),
                      'chief_two_body_max_relative_energy_drift':energy_drift(chief),
                      'deputy_two_body_max_relative_energy_drift':energy_drift(deputy)}
        if include_j2:
            validation['two_body_vs_j2_max_position_m'] = float(np.max(np.linalg.norm(exact-j2,axis=1)))
        summary['cases'][name] = {'initial_rtn_si': state.tolist(), 'initial_chief_eci_si':chief[0].tolist(),
                                  'initial_deputy_eci_si':deputy[0].tolist(),
                                  'metrics': {k:metrics(t,v) for k,v in p.items()}, 'validation': validation,
                                  'access_windows_s': {k:access_windows(t,v['active']) for k,v in p.items()}}
        histories[name] = (models, p)
        with (output/f'{name}_history.csv').open('w',newline='') as f:
            w = csv.writer(f)
            cols = ['time_s']
            arrays = [t]
            for k, xyz in models.items():
                cols.extend([f'{k}_{a}_m' for a in ('R','T','N')])
                arrays.extend(xyz.T)
                for key in ('distance_m','angle_deg','received_w','active'):
                    cols.append(f'{k}_{key}')
                    arrays.append(p[k][key].astype(float))
            w.writerow(cols)
            w.writerows(np.column_stack(arrays))
    b = summary['cases']['baseline']['metrics']['CW']['mean_received_w']
    o = summary['cases']['optimized']['metrics']['CW']['mean_received_w']
    summary['cw_mean_power_change_percent'] = 100*(o/b-1) if b else None
    # A stricter pointing envelope illustrates intermittent transfer; no re-optimization.
    tight = replace(opt, max_angle_deg=10.)
    summary['pointing_sensitivity_10_deg'] = {}
    for name,(models,_) in histories.items():
        p = evaluate(models['CW'],tight)
        summary['pointing_sensitivity_10_deg'][name] = {'metrics':metrics(t,p),'access_windows_s':access_windows(t,p['active'])}
    summary['limitations'] = ['Illustrative inputs, not operational mission data.', 'Sampled constraints, not continuous-time certification.',
                              'No real attitude, steering, thermal, occultation, drag or collision avoidance model.',
                              'This CLI runs the Python models. See validation/gmat for the separate v0.2.0 benchmark.']
    (output/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    # One figure per technical view, with labels/units and readable sizes.
    fig = plt.figure(figsize=(8,6),layout='constrained')
    ax = fig.add_subplot(projection='3d')
    for name,(models,p) in histories.items():
        r = models['CW']; ax.plot(r[:,0],r[:,1],r[:,2],label=name)
    ax.scatter([0],[0],[0],label='chief',marker='*',s=90)
    ax.set(xlabel='Radial [m]',ylabel='Along-track [m]',zlabel='Normal [m]',title='Bounded CW relative orbits (3 periods)')
    ax.set_box_aspect((100,350,100)); ax.legend(); fig.savefig(output/'relative_orbits.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(9,4),layout='constrained')
    for name,(models,p) in histories.items(): ax.plot(t/3600,p['CW']['distance_m'],label=name)
    ax.axhline(opt.min_range_m,ls='--',label='minimum range'); ax.axhline(opt.max_range_m,ls=':',label='maximum range')
    ax.set(xlabel='Time [h]',ylabel='Range [m]',title='Inter-spacecraft distance'); ax.legend(ncol=2); ax.grid(alpha=.25)
    fig.savefig(output/'range.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(9,4),layout='constrained')
    for name,(models,p) in histories.items(): ax.plot(t/3600,p['CW']['received_w'],label=name)
    ax.set(xlabel='Time [h]',ylabel='Electrical power proxy [W]',title='Illustrative optical transfer — nominal CW model'); ax.legend(); ax.grid(alpha=.25)
    fig.savefig(output/'power.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(9,4),layout='constrained')
    models=histories['optimized'][0]
    for k in models:
        if k!='CW': ax.plot(t/3600,np.linalg.norm(models[k]-models['CW'],axis=1),label=f'{k} minus CW')
    ax.set(xlabel='Time [h]',ylabel='RTN position difference [m]',title='Optimized design: model discrepancy'); ax.legend(); ax.grid(alpha=.25)
    fig.savefig(output/'model_comparison.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(9,4),layout='constrained')
    for name,(models,p) in histories.items(): ax.plot(t/3600,p['CW']['angle_deg'],label=name)
    ax.axhline(opt.max_angle_deg,ls='--',label='angle limit'); ax.set(xlabel='Time [h]',ylabel='Boresight angle [deg]',title='Nominal pointing geometry'); ax.legend(); ax.grid(alpha=.25)
    fig.savefig(output/'pointing.png',dpi=180); plt.close(fig)
    return summary


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',default='results',help='Directory for generated files')
    gravity = parser.add_mutually_exclusive_group()
    gravity.add_argument('--no-j2',action='store_true',help='Skip J2 sensitivity case')
    gravity.add_argument('--j2-pole', choices=('fixed', 'gmat'), default='fixed',
                         help='J2 axis: fixed inertial +Z (default) or the bundled GMAT benchmark history')
    parser.add_argument('--case', choices=['all','power','communications','proximity'], default='all')
    args=parser.parse_args()
    reports = {}
    if args.case in ('all','power'):
        summary=run(args.output,not args.no_j2, j2_pole=args.j2_pole)
        reports['power'] = {'baseline':summary['cases']['baseline']['metrics']['CW'],
                            'optimized':summary['cases']['optimized']['metrics']['CW'],
                            'optimizer':summary['optimizer'], 'validation':summary['cases']['optimized']['validation']}
        if 'j2_pole' in summary:
            reports['power']['j2_pole'] = summary['j2_pole']
    if args.case != 'power':
        from .applications import run_applications
        cases = ('communications','proximity') if args.case == 'all' else (args.case,)
        reports.update(run_applications(args.output, not args.no_j2, cases, j2_pole=args.j2_pole))
    print(json.dumps(reports, indent=2, allow_nan=False))


if __name__=='__main__': main()
