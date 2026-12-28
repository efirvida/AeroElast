import sys, os, numpy as np
sys.path.insert(0, '.')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from tools import dynshear_read as rd
S = os.environ['SCRATCH'] + '/dyn_shear/of/'
N = ('flex_u', 'flex_s', 'flex_u_mu6', 'flex_s_mu6', 'flex_u_ua0_mu6', 'flex_s_ua0_mu6')
D = {n: rd.read_openfast(S + n + '/deck/run.out') for n in N}
R = {n: rd.reading(d[0], d[1], d[2]) for n, d in D.items()}
inc = lambda k, q: R['flex_s' + k][q]['h'][0] - R['flex_u' + k][q]['h'][0]
f = lambda z: f"{abs(z):.5g} @ {np.degrees(np.angle(z)):.2f}"
for q in ('torque', 'thrust', 'flap', 'edge'):
    c = rd.compare(inc('_mu6', q), inc('_ua0_mu6', q))
    print(q, 'UA3', f(inc('', q)), '| UA3 mu6', f(inc('_mu6', q)), '| UA0 mu6', f(inc('_ua0_mu6', q)), '| UA3-UA0 at mu6: amp %+.2f %% phase %+.2f deg' % (100 * c['amp'], c['phase_deg']), 'drift', [f"{R[n][q]['drift']:.0e}" for n in ('flex_u_ua0_mu6', 'flex_s_ua0_mu6')])
fig, ax = plt.subplots(3, 2, figsize=(13, 10))
for i, (q, sc, l) in enumerate((('torque', 1e6, 'blade torque [MN m]'), ('flap', 1, 'tip flap [m]'), ('edge', 1, 'tip edge [m]'))):
    for n, st in (('flex_s', 'C0-'), ('flex_s_ua0_mu6', 'C1-'), ('flex_s_mu6', 'C2:')):
        t, p, s, _ = D[n]; ax[i, 0].plot(t, s[q] / sc, st, lw=1, label=n)
        w = rd.window(t, 1); a = np.degrees(p[w]) % 360; r = np.argsort(a)
        base = D[n.replace('_s', '_u')][2][q][w]
        ax[i, 1].plot(a[r], (s[q][w] - base)[r] / sc, st, lw=2)
    ax[i, 0].set_ylabel(l); ax[i, 0].grid(alpha=.3); ax[i, 1].grid(alpha=.3); ax[i, 1].set_xticks(range(0, 361, 45))
ax[0, 0].legend(fontsize=8); ax[0, 0].set_title('shear runs, whole history'); ax[0, 1].set_title('increment due to shear, last turn'); ax[2, 0].set_xlabel('time [s]'); ax[2, 1].set_xlabel('azimuth [deg]')
plt.tight_layout(); plt.savefig('logs/dyn_shear/fig/flex_openfast.png', dpi=75)
