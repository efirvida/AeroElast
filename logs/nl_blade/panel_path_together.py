"""Local motion of the thin trailing panel along the converged states of the combined path (centrifugal and aerodynamic load together)."""
import json, os
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
S = os.environ['SCRATCH']; W = S + '/nl_blade/n20_together/'
X = np.load(S + '/l5_twoway/t133/n20/u_fields.npz')['X']; n = 6 * len(X); z = X[:, 2]
st = json.load(open(W + 'march.json'))['states']; mu = np.array([s['mu'] for s in st])
o = np.argsort(z); nc = (n - len(np.load(W + st[0]['file']))) // 6; free = np.setdiff1d(np.arange(n), (o[:nc, None] * 6 + np.arange(6)).ravel())
def full(f): u = np.zeros(n); u[free] = np.load(f); return u.reshape(-1, 6)[:, :3]
U = np.array([full(W + s['file']) for s in st]); print('levels', mu.round(6).tolist())
print('tip flap per unit load', (U[:, np.argmax(z), 1] / mu).round(3).tolist())
# where the path bends most: last increment against the one before, per unit load
v = np.diff(U, axis=0) / np.diff(mu)[:, None, None]; d = np.linalg.norm(v[-1] - v[-2], axis=1); k = np.argsort(-d)
print('largest change of rate at', [(X[i].round(2).tolist(), round(float(d[i]), 2)) for i in k[:6]])
print('nodes whose change of rate exceeds 20 % of the largest: z from', z[d > .2 * d.max()].min().round(2), 'to', z[d > .2 * d.max()].max().round(2), 'count', int((d > .2 * d.max()).sum()))
hot = [k[0]]
for i in k:
    if len(hot) == 3: break
    if min(np.linalg.norm(X[i] - X[j]) for j in hot) > .35: hot.append(i)
fig, ax = plt.subplots(1, 3, figsize=(15, 4)); lim = {}
for h in hot:
    r = np.linalg.norm(X - X[h], axis=1); ring = np.where((r > .5) & (r < 1.))[0]; A = np.column_stack([X[ring], np.ones(len(ring))])
    rel = np.array([w[h] - np.append(X[h], 1) @ np.linalg.lstsq(A, w[ring], rcond=None)[0] for w in U]); e = rel[-1] - rel[-2]; m = 1e3 * rel @ (e / np.linalg.norm(e))
    rate = np.diff(m) / np.diff(mu); mid = (mu[1:] + mu[:-1]) / 2; y = 1 / rate**2; s = np.diff(y) / np.diff(mid); L = mid[1:] - y[1:] / s
    print(X[h].round(2), 'motion [mm]', m.round(3).tolist(), '\n   rate [mm/unit]', rate.round(1).tolist(), '\n   limit load from successive pairs of 1/rate^2', L.round(5).tolist())
    lab = 'z = %.1f m' % X[h][2]; ax[0].plot(mu, m, 'o-', label=lab); ax[1].plot(mid, rate, 'o-'); ax[2].plot(mid, y / y[0], 'o-')
ax[0].set_ylabel('motion relative to its surroundings [mm]'); ax[1].set_ylabel('rate [mm per unit load]'); ax[2].set_ylabel('1 / rate$^2$, relative'); ax[2].axhline(0, c='k', lw=.8)
[a.set_xlabel('fraction of the rated load') for a in ax]; [a.grid(alpha=.3) for a in ax]; ax[0].legend(); plt.tight_layout(); plt.savefig('logs/nl_blade/panel_path_together.png', dpi=80)
p = full(S + '/nl_blade/n20_together_robust/pseudo_last.npy') - U[-1] * .05 / mu[-1]; q = np.linalg.norm(p, axis=1); j = np.argsort(-q)[:4]
print('pseudo-time run at 0.05, last iterate minus the scaled last state [mm]:', [(X[i].round(2).tolist(), round(1e3 * float(q[i]), 2)) for i in j])
