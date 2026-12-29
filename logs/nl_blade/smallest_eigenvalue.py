"""Smallest eigenvalue of the tangent along the converged centrifugal path: K_T(mu) x = lambda K_T(0) x (1 = unloaded stiffness, 0 = limit point)."""
import json, os, sys, time
sys.path[:0] = ['tools', '.']
import numpy as np
from petsc4py import PETSc
from scipy.linalg import eigh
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

st = [s for s in json.load(open(W + 'march.json'))['states'] if s['lam'] == 0]
def matrix(uf, mu):
    r, c, v = asm._rust.assemble_kt(full(uf))
    return coo_matrix((np.concatenate([np.asarray(v, float), mu * kv]), (np.concatenate([np.asarray(r), kr]), np.concatenate([np.asarray(c), kc]))), shape=(n, n)).tocsr()[free][:, free]
K0 = matrix(np.zeros(len(free)), 0.0); Q = np.random.default_rng(0).standard_normal((len(free), 4)); out = []
near = np.linalg.norm(X - [-1.65, -9.02, 94.85], axis=1) < 1.0
for s in st[::-1]:  # the states nearest the limit first: the time limit cuts the uninteresting end
    uf = np.load(W + s['file']); K = matrix(uf, s['mu']); solve, _ = tangent(uf, s['mu']); old = np.inf
    for it in range(40):
        Y = np.column_stack([solve(q) for q in (K0 @ Q).T]); lam, V = eigh(Y.T @ (K @ Y), Y.T @ (K0 @ Y)); Q = Y @ V
        if abs(lam[0] - old) < 1e-5 * abs(lam[0]): break
        old = lam[0]
    x = Q[:, 0]; g = (fcf - Ksp @ full(uf))[free]; d = full(x).reshape(-1, 6)[:, :3]
    row = dict(mu=s['mu'], eigenvalues=lam.tolist(), iterations=it + 1, residual=float(np.linalg.norm(K @ x - lam[0] * (K0 @ x)) / np.linalg.norm(K0 @ x)),
               load_work=float(abs(x @ g)), peak=X[np.argmax((d ** 2).sum(1))].round(2).tolist(), share_within_1m=float((d[near] ** 2).sum() / (d ** 2).sum()))
    out.append(row); say(row); json.dump(out, open('logs/nl_blade/smallest_eigenvalue.json', 'w'), indent=1)
