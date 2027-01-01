"""Twist of the beam under the oscillating part of the load, linear and around the full mean load (PRESET.md)."""
import sys, os, json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import numpy as np
sys.path[:0] = ['.', 'tools']
import l5tw_t133_split as T, l5tw_t53_bd as B
B.SONATA = T.BLADE_0R.resolve(); h = B.harness(); d = json.loads(Path(T._p('n20')['bd']).read_text())
slab = d['config']['slab_m']; k = lambda z: np.floor(np.asarray(z) / slab).astype(int)
tot = np.array(d['rows']['total'], float); q = k(d['z_rows']['total']); pos = {int(a): i for i, a in enumerate(q)}
inc = np.zeros_like(tot); inc[:, 0] = tot[:, 0]
for c, s in (('F', .115), ('E', .245), ('M', .023)):
    r = np.array(d['rows'][c], float)
    for a, row in zip(k(d['z_rows'][c]), r): inc[pos[int(a)], 1:7] += s * row[1:7]
def plus(s): x = tot.copy(); x[:, 1:7] += s * inc[:, 1:7]; return x
work = Path(os.environ['SCRATCH']) / 'beam_increment'; work.mkdir(exist_ok=True)
jobs = {'noload': None, 'lin': B.scaled(inc, .01), 'mean': plus(0), 'plus': plus(1), 'minus': plus(-1), 'plus_half': plus(.5), 'minus_half': plus(-.5)}
# one run at a time: the driver writer of the harness is shared, and four threads mixed up the input of minus_half
with ThreadPoolExecutor(1) as ex: res = dict(zip(jobs, ex.map(lambda n: B.bd_run_full(h, work / n if (work / n).mkdir(exist_ok=True) is None else 0, f'up4_{n}', jobs[n]), jobs)))
A = {n: {a: np.asarray(v) for a, v in B.angles(r).items()} for n, r in res.items()}; z = res['mean']['z']
L = {a: (A['lin'][a] - A['noload'][a]) * 100 for a in ('rdzr', 'flap', 'edge')}; N = {a: (A['plus'][a] - A['minus'][a]) / 2 for a in L}; H = {a: A['plus_half'][a] - A['minus_half'][a] for a in L}
print('r/R | linear | nonlinear around the mean | same, half step   (RDzr deg; flap)')
for x in (.4, .6, .8, .9, .95): i = lambda v: float(np.interp(x * 120.97 - 3.97, z, v)); print(x, *(f'{i(v["rdzr"]):+.4f}' for v in (L, N, H)), '| flap', *(f'{i(v["flap"]):+.4f}' for v in (L, N)))
json.dump({'z': z.tolist(), **{n: {a: np.asarray(v).tolist() for a, v in s.items()} for n, s in (('linear', L), ('nonlinear', N), ('nonlinear_half', H), ('mean', A['mean']), ('noload', A['noload']))}}, open('logs/beam_increment/result.json', 'w'))
