"""Local motion of the soft panel at z 95 m along the converged states of the centrifugal path."""
import json, os, numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
S = os.environ['SCRATCH']; W = S + '/nl_blade/n20/'
X = np.load(S + '/l5_twoway/t133/n20/u_fields.npz')['X']; n = 6 * len(X); z = X[:, 2]; st = [s for s in json.load(open(W + 'march.json'))['states'] if s['lam'] == 0]
o = np.argsort(z); nc = (n - len(np.load(W + st[0]['file']))) // 6; free = np.setdiff1d(np.arange(n), (o[:nc, None] * 6 + np.arange(6)).ravel())
mu, U = [], []
for s in st: u = np.zeros(n); u[free] = np.load(W + s['file']); mu.append(s['mu']); U.append(u.reshape(-1, 6)[:, :3])
mu, U = np.array(mu), np.array(U)
hot = [int(np.argmin(np.linalg.norm(X - p, axis=1))) for p in ([-1.65, -9.02, 94.85], [-1.67, -9.05, 95.03], [-1.5, -8.89, 94.21])]
far = np.linalg.norm(X - X[hot[0]], axis=1); ring = np.where((far > .5) & (far < 1.0))[0]
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for h in hot:  # motion relative to an affine fit of the surrounding ring
    A = np.column_stack([X[ring], np.ones(len(ring))]); r = np.array([v[h] - np.append(X[h], 1) @ np.linalg.lstsq(A, v[ring], rcond=None)[0] for v in U]); w = r @ (r[-1] / np.linalg.norm(r[-1]))
    print(X[h].round(2), 'relative motion [mm]', (1e3 * w).round(3).tolist()); print('   rate per unit mu [mm]', (1e3 * np.diff(w) / np.diff(mu)).round(1).tolist())
    ax[0].plot(mu, 1e3 * w, 'o-', label=str(X[h].round(1))); ax[1].plot(mu[1:], 1e3 * np.diff(w) / np.diff(mu), 'o-')
print('mu', mu.round(5).tolist())
d = U[-1] - U[-2] - (U[-2] - U[-3]) * (mu[-1] - mu[-2]) / (mu[-2] - mu[-3]); k = np.argsort(-np.linalg.norm(d, axis=1))[:5]; print('largest curvature of the path at', [(X[i].round(2).tolist(), float(1e3 * np.linalg.norm(d[i]).round(6))) for i in k])
ax[0].set_ylabel('panel motion relative to its surroundings [mm]'); ax[1].set_ylabel('rate [mm per unit of centrifugal load]'); [a.set_xlabel('fraction of the centrifugal load') for a in ax]; [a.grid(alpha=.3) for a in ax]; ax[0].legend(); plt.tight_layout(); plt.savefig('logs/nl_blade/panel_path.png', dpi=80)
