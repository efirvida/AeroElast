import sys, os, numpy as np
sys.path.insert(0, '.')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from tools import dynshear_read as rd
from tools.dynshear_rigid import sweep
S = os.environ['SCRATCH'] + '/dyn_shear/of/'
ours = {k: sweep(v) for k, v in (('u', 0.0), ('s', 0.2))}
of = {n: rd.read_openfast(S + n + '/deck/run.out') for n in ('rig_u', 'rig_s', 'rig_u_ua0', 'rig_s_ua0')}
np.savez('logs/dyn_shear/rigid_curves.npz', **{f'ours_{k}_{q}': v for k, o in ours.items() for q, v in (('psi', o[0]), ('thrust', o[1]), ('torque', o[2]['minus']))})
fig, ax = plt.subplots(3, 2, figsize=(12, 11), sharex=True)
for j, (q, sc, lab) in enumerate((('torque', 1e6, 'blade torque [MN m]'), ('thrust', 1e3, 'blade thrust [kN]'))):
    c = {}
    for i, (k, t) in enumerate((('u', 'uniform wind (tilt only)'), ('s', 'shear 0.2'))):
        o = ours[k]; y = (o[1] if q == 'thrust' else o[2]['minus']) / sc
        ax[i, j].plot(np.degrees(o[0]), y, 'k-', lw=2, label='AeroElast (quasi-steady)'); c['ours', k] = (np.degrees(o[0]), y)
        for n, st, l in ((f'rig_{k}', 'C0--', 'AeroDyn, unsteady airfoils'), (f'rig_{k}_ua0', 'C1:', 'AeroDyn, quasi-steady')):
            tt, p, s, _ = of[n]; w = rd.window(tt, 1); a = np.degrees(p[w]) % 360; r = np.argsort(a)
            ax[i, j].plot(a[r], s[q][w][r] / sc, st, lw=2, label=l); c[l, k] = (a[r], s[q][w][r] / sc)
        ax[i, j].set_title(t); ax[i, j].set_ylabel(lab); ax[i, j].grid(alpha=.3)
    x = c['ours', 'u'][0]
    for l, st in (('ours', 'k-'), ('AeroDyn, unsteady airfoils', 'C0--'), ('AeroDyn, quasi-steady', 'C1:')):
        d = [np.interp(x, *c[l, k], period=360) for k in 'us']; ax[2, j].plot(x, d[1] - d[0], st, lw=2)
    ax[2, j].set_title('increment due to shear'); ax[2, j].set_ylabel(lab); ax[2, j].grid(alpha=.3); ax[2, j].set_xlabel('azimuth [deg], 0 = blade up'); ax[2, j].set_xticks(range(0, 361, 45))
ax[0, 0].legend(fontsize=9); plt.tight_layout(); plt.savefig('logs/dyn_shear/fig/rigid.png', dpi=80)
