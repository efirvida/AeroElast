"""Rigid blade, uniform wind, mean over a turn: where does the difference in total thrust and torque between our BEM and AeroDyn arise along the span?"""
import sys, runpy, io, contextlib, numpy as np
sys.argv = ['x', 'n20']
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path('logs/dyn_shear/replay.py', run_name='x')
rd, r, aero, S, b, cone = g['rd'], g['r'], g['aero'], g['S'], g['b'], g['cone']
f = open(f'{S}/dyn_shear/of/rig_u_ua0/deck/run.out')
for l in f:
    if l.startswith('Time'): break
n = [x.strip() for x in l.split('\t')]; next(f); d = np.loadtxt(f); m = rd.window(d[:, 0], 2); ix = {k: i for i, k in enumerate(n)}; q = lambda k: d[m][:, [ix[f'AB1N{i:03d}{k}'] for i in range(1, 51)]].mean(0)
Fx, Fy, al = q('Fx'), q('Fy'), q('Alpha'); T = d[m][:, ix['B1AeroFx']].mean(); Q = d[m][:, ix['B1AeroMx']].mean() if 'B1AeroMx' in ix else np.nan; P = d[m][:, ix['B1AeroPwr']].mean() / rd.OMEGA
s = g['BEMSolver'](aero, rho=b['air_density'], mu=b['dynamic_viscosity'], precone=b['precone'], tilt=b['tilt'], yaw=0.0, hub_height=b['hub_height'], shear_exp=0.0, use_presweep=True)
R = [s.compute(b['wind_speed'], rd.OMEGA * 30 / np.pi, 0.0, azimuth=p) for p in range(0, 360, 15)]; Np, Tp, a2 = (np.mean([getattr(x, k) for x in R], 0) for k in ('Np', 'Tp', 'alpha'))
L = g['ccblade_strip_lengths'](r, aero.prebend, aero.sweep, aero.hub_radius, aero.tip_radius); sl = g['ccblade_prebend_cone'](r, aero.prebend, aero.hub_radius, aero.tip_radius)
import re
deck = f'{S}/dyn_shear/of/rig_u_ua0/deck'; import os
bl = re.search(r'"([^"]+)"\s+ADBlFile\(1\)', open(deck + '/AeroDyn15.dat').read()).group(1); bl = bl if os.path.isabs(bl) else os.path.join(deck, bl)
A = np.array([[float(x) for x in l.split()[:7]] for l in open(bl) if re.match(r'^\s*[-+]?\d\.\d+', l) and len(l.split()) >= 7]); ra, pre = A[:, 0] + 3.97, A[:, 1]; ds = np.hypot(np.diff(ra), np.diff(pre)); w = np.concatenate([[0], ds / 2]) + np.concatenate([ds / 2, [0]]); sa = np.arctan(np.gradient(pre, ra))
print('stations: ours', len(r), r[[0, 1, -2, -1]], 'tip radius', aero.tip_radius, '| AeroDyn', len(ra), ra[[0, 1, -2, -1]]); print('lengths: ours', L.sum(), 'AeroDyn', w.sum())
Fi = lambda x, y: np.interp(ra, x, y); print('blade-frame normal force [N]: AeroDyn output', T, '| trapezoid of its own nodes', np.sum(Fx * w), '| our nodes', np.sum(Np * L * np.cos(sl)), '| our nodes on AeroDyn stations and lengths', np.sum(Fi(r, Np) * w))
print('torque: AeroDyn', P, 'ours', np.mean([np.sum(x.Tp * L * (r * np.cos(cone) - aero.prebend * np.sin(cone))) for x in R]))
D = (Fi(r, Np) - Fx) * w
for lo, hi in ((0, .1), (.1, .3), (.3, .6), (.6, .8), (.8, .9), (.9, .97), (.97, 1.001)):
    k = (ra / 120.97 >= lo) & (ra / 120.97 < hi); print(f'  r/R {lo}-{hi}: AeroDyn {np.sum((Fx * w)[k]):10.0f}  difference {np.sum(D[k]):8.0f} = {100 * np.sum(D[k]) / T:+.2f} % of the thrust; largest local {100 * np.max(np.abs(D[k]) / np.maximum(np.abs(Fx * w)[k], 1)):.1f} %')
