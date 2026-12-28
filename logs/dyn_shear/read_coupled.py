"""Rows S1 - S6 of PRESET.md for one mesh: python logs/dyn_shear/read_coupled.py n20 <shear run> <uniform run>"""
import json, os, sys
import numpy as np
sys.path[:0] = ['.', 'tools']
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from tools import dynshear_read as rd
import l5tw_t5d_defs as DF
tag, shear, uniform = sys.argv[1:4]
S = os.environ['SCRATCH'] + '/dyn_shear/of/'
Z = 115.36  # span station of the recorded skin node (ADDENDUM_1)
kp, _, _ = DF.T4.kp_rows(DF.BD_MAIN.read_text()); z = np.asarray(DF.S.arc_to_z(kp[:, 0], kp[:, 2], DF.T4.qp_arcs()))
i = int(np.searchsorted(z, Z)); w = (Z - z[i - 1]) / (z[i] - z[i - 1]); print('BeamDyn nodes', len(z), 'around', z[i - 1], z[i])
def of(n):
    t, p, s, d = rd.read_openfast(S + n + '/deck/run.out')
    for k, c in (('flap', 'TDxr'), ('edge', 'TDyr')): s[k] = (1 - w) * d[f'B1N{i:03d}_{c}'] + w * d[f'B1N{i + 1:03d}_{c}']
    return t, p, {k: s[k] for k in ('torque', 'thrust', 'flap', 'edge')}
def ours(r):
    t, p, s = rd.read_ours(r); return t, p, {'torque': s['torque'], 'thrust': s['thrust'], 'flap': s['flap'], 'edge': -s['edge_x']}
D = {'ours': (ours(uniform), ours(shear)), 'unsteady': (of('flex_u'), of('flex_s')), 'quasi': (of('flex_u_ua0_mu6'), of('flex_s_ua0_mu6'))}
R = {k: [rd.reading(*x) for x in v] for k, v in D.items()}
inc = lambda k, q, n=0: R[k][1][q]['h'][n] - R[k][0][q]['h'][n]
f = lambda c: f"{abs(c):.5g} @ {np.degrees(np.angle(c)):.2f}"
out = {}
for q in ('torque', 'thrust', 'flap', 'edge'):
    print(f"\n{q}: drift ours u/s {R['ours'][0][q]['drift']:.1e} {R['ours'][1][q]['drift']:.1e}")
    for k in ('unsteady', 'quasi'):
        c = rd.compare(inc('ours', q), inc(k, q)); out[q + '_' + k] = {a: (float(b) if a != 'pass' else b) for a, b in c.items()}
        print(f"  increment 1P ours {f(inc('ours', q))} | {k} {f(inc(k, q))} | amp {100 * c['amp']:+.2f} % phase {c['phase_deg']:+.2f} deg {'PASS' if c['pass'] else 'FAIL'}")
    for k in R: print(f"  {k:9s} mean u {R[k][0][q]['mean']:.6g} s {R[k][1][q]['mean']:.6g} change {R[k][1][q]['mean'] - R[k][0][q]['mean']:+.4g} | shear 1P {f(R[k][1][q]['h'][0])} 2P {f(R[k][1][q]['h'][1])} 3P {f(R[k][1][q]['h'][2])}")
json.dump(out, open(f'logs/dyn_shear/coupled_{tag}.json', 'w'), indent=1)
fig, ax = plt.subplots(4, 3, figsize=(15, 13)); st = {'ours': ('k-', 'AeroElast'), 'unsteady': ('C0--', 'OpenFAST, unsteady airfoils'), 'quasi': ('C1:', 'OpenFAST, quasi-steady')}
g = np.linspace(0, 360, 361)
for r, (q, sc, l) in enumerate((('torque', 1e6, 'blade torque [MN m]'), ('thrust', 1e3, 'blade thrust [kN]'), ('flap', 1, 'flap at 115.4 m [m]'), ('edge', 1, 'edge at 115.4 m [m]'))):
    cur = {}
    for k, v in D.items():
        y = []
        for t, p, s in v:
            m = rd.window(t, 1); a = np.degrees(p[m]) % 360; o = np.argsort(a); y.append(np.interp(g, a[o], s[q][m][o] / sc, period=360))
        cur[k] = y; ax[r, 0].plot(v[1][0], v[1][2][q] / sc, st[k][0], lw=1, label=st[k][1]); ax[r, 1].plot(g, y[1] - y[0], st[k][0], lw=2)
    for k in ('unsteady', 'quasi'): ax[r, 2].plot(g, (cur['ours'][1] - cur['ours'][0]) - (cur[k][1] - cur[k][0]), st[k][0], lw=2)
    ax[r, 0].set_ylabel(l); [x.grid(alpha=.3) for x in ax[r]]; [x.set_xticks(range(0, 361, 45)) for x in ax[r, 1:]]
ax[0, 0].legend(fontsize=8); ax[0, 0].set_title('shear runs, history'); ax[0, 1].set_title('increment due to shear, last turn'); ax[0, 2].set_title('AeroElast minus each OpenFAST')
ax[3, 0].set_xlabel('time [s]'); ax[3, 1].set_xlabel('azimuth [deg]'); ax[3, 2].set_xlabel('azimuth [deg]'); plt.tight_layout(); plt.savefig(f'logs/dyn_shear/fig/coupled_{tag}.png', dpi=70)
