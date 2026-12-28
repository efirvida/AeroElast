"""Why does Newton chatter near 86 % of the centrifugal load? Negative pivots of the tangent, where the step and the residual sit, and whether an extrapolated start cures it."""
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
S = {s['mu']: np.load(W + s['file']) for s in json.load(open(W + 'march.json'))['states'] if s['lam'] == 0}; mus = sorted(S); a, b = mus[-2], mus[-1]
_, neg = tangent(S[b], b, True); say('state', b, 'negative pivots', neg)
def newton(u, mu, name, its=6):
    for i in range(its):
        R = res(u, mu); r = np.linalg.norm(R) / ref; say(name, 'mu', mu, 'it', i, f'residual {r:.3e}')
        if r < 1e-6: return u
        if time.time() - t0 > 950: say('time'); return None
        s, neg = tangent(u, mu, i in (0, 2)); du = s(-R); 
        if neg is not None: say('   negative pivots', neg)
        where(du, '   step'); u = u + du
    return None
ext = lambda mu: S[b] + (S[b] - S[a]) * (mu - b) / (b - a)
u = newton(ext(0.9), 0.9, 'extrapolated')
if u is not None: np.save(W + '../n20_ext_0.9.npy', u); a, b = b, 0.9; S[0.9] = u; newton(ext(1.0), 1.0, 'extrapolated')
