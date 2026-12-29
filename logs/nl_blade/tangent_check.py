"""Is the tangent K_T the derivative of f_int on the real blade? Central differences along random and Newton directions, located by node; energy along the Newton step."""
import json, os, sys, time
sys.path[:0] = ['tools', '.']
import numpy as np
from petsc4py import PETSc
from scipy.sparse import coo_matrix
import l5_oneway_bd_parity as bp, l5tw_t5d_cross as X5, l5tw_t8_core as C8, l5tw_t133_split as T133
t0 = time.time(); say = lambda *a: print('DIAG', f'[{time.time() - t0:5.0f}s]', *a, flush=True)
W = os.environ['SCRATCH'] + '/nl_blade/n20/'
mesh, asm, info = T133.solid_system(T133.RUN['n20'], print); X = np.asarray(mesh.coords_array, float); n = asm.dofs_count
_, free, fcf = X5.rotating_system(asm, mesh, bp); free = np.asarray(free)
mr, _, mv = asm._rust.assemble_m(); m = C8.lumped_translational_mass(np.asarray(mr), np.asarray(mv), 6, mesh.node_count)
kr, kc, kv = (np.asarray(v) for v in C8.ksp_coo(m, 6, bp.AXIS, X5.OMEGA)); Ksp = coo_matrix((kv, (kr, kc)), shape=(n, n)).tocsr(); ref = 1.2215e4
def full(uf): u = np.zeros(n); u[free] = uf; return u
def res(uf, mu): u = full(uf); return (np.asarray(asm._rust.assemble_fint(u, True)) - mu * fcf + mu * (Ksp @ u))[free]
def tangent(uf, mu, pivots=False):
    r, c, v = asm._rust.assemble_kt(full(uf)); K = asm._coo_to_petsc(np.concatenate([np.asarray(r, np.int64), kr]), np.concatenate([np.asarray(c, np.int64), kc]), np.concatenate([np.asarray(v, float), mu * kv]))
    i = PETSc.IS().createGeneral(free.astype(PETSc.IntType)); A = K.createSubMatrix(i, i); neg = None
    if pivots:
        S = A.copy(); S.setOption(PETSc.Mat.Option.SYMMETRIC, True); p = PETSc.PC().create(); p.setOperators(S); p.setType('cholesky'); p.setFactorSolverType('mumps'); p.setUp(); neg = p.getFactorMatrix().getMumpsInfog(12); p.destroy()
    k = PETSc.KSP().create(); k.setOperators(A); k.setType('preonly'); k.getPC().setType('lu'); k.getPC().setFactorSolverType('mumps')
    def solve(b): x, y = A.createVecs(); y.setArray(b); k.solve(y, x); return x.getArray().copy()
    return solve, neg
def where(v, name):
    d = np.linalg.norm(full(v).reshape(-1, 6)[:, :3], axis=1); q = np.linalg.norm(full(v).reshape(-1, 6)[:, 3:], axis=1); o = np.argsort(-d)[:3]; w = np.argsort(-q)[:3]
    say(name, 'transl', [(X[j].round(2).tolist(), float(f'{d[j]:.3g}')) for j in o], 'rot', [(X[j].round(2).tolist(), float(f'{q[j]:.3g}')) for j in w])

st = [s for s in json.load(open(W + 'march.json'))['states'] if s['lam'] == 0]; S = [(s['mu'], np.load(W + s['file'])) for s in st]
fint = lambda uf: np.asarray(asm._rust.assemble_fint(full(uf), True))[free]
def kt(uf):
    r, c, v = asm._rust.assemble_kt(full(uf)); return coo_matrix((np.asarray(v, float), (np.asarray(r), np.asarray(c))), shape=(n, n)).tocsr()[free][:, free]
rng = np.random.default_rng(0)
def check(uf, name, dirs):
    K = kt(uf); say(name, 'asymmetry', float(abs(K - K.T).max() / abs(K).max()))
    for lab, d in dirs:
        for h in (1e-2, 1e-3, 1e-4):
            fd = (fint(uf + h * d) - fint(uf - h * d)) / (2 * h); e = K @ d - fd
            say(name, lab, f'h {h:g} |K d - FD|/|K d| = {np.linalg.norm(e) / np.linalg.norm(K @ d):.3e}; energy d.K.d {d @ (K @ d):.6g} FD {d @ fd:.6g}')
        where(e, f'  {lab} error at')
mu, u = S[-1]; mus, us = S[-2]
target = 0.8625; ustart = u + (u - us) * (target - mu) / (mu - mus)
R = res(ustart, target); solve, neg = tangent(ustart, target, True); du = solve(-R); say('start', f'{np.linalg.norm(R) / ref:.3e}', 'neg', neg); where(du, 'step 1')
u1 = ustart + du; R1 = res(u1, target); solve1, neg1 = tangent(u1, target, True); du1 = solve1(-R1); say('after step 1', f'{np.linalg.norm(R1) / ref:.3e}', 'neg', neg1); where(R1, 'residual 1'); where(du1, 'step 2')
smooth = (u - us) / np.linalg.norm(u - us)
rand = rng.standard_normal(len(free)); rand *= 1e-3 / np.abs(rand).max()
check(u, 'converged', [('path', smooth * np.linalg.norm(u - us)), ('step2', du1), ('random', rand)])
check(u1, 'iterate', [('step2', du1)])
for s in (0, .05, .1, .2, .4, .7, 1.): r = res(u1 + s * du1, target); say('along step 2', s, 'slope', f'{du1 @ r:.5g}', 'residual', f'{np.linalg.norm(r) / ref:.3e}')
# what is at the hot spot
c = np.array([-1.7, -9.05, 94.95]); ids = {nd.id: i for i, nd in enumerate(mesh.nodes)}
sets = {}
for name, es in mesh.element_sets.items():
    for e in es.elements: sets.setdefault(e.id, []).append(name)
hot = sorted(((np.linalg.norm(X[[ids[q.id] for q in e.nodes]].mean(0) - c), e) for e in mesh.elements), key=lambda t: t[0])[:12]
for d, e in hot:
    P = X[[ids[q.id] for q in e.nodes]]; L = np.linalg.norm(np.roll(P, -1, 0) - P, axis=1); say('elem', e.id, len(e.nodes), 'dist', round(float(d), 3), 'edges', L.round(3).tolist(), sets.get(e.id, [])[:3])
