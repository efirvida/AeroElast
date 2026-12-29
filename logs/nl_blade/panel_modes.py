"""Smallest eigenvalue of the tangent at the converged states of the path with both loads together: K_T x = w2 M x with the lumped mass, whose metric does not change with the load (w2 = 0: limit point)."""
import json, os, sys, time
sys.path[:0] = ['tools', '.']
import numpy as np
from petsc4py import PETSc
from scipy.linalg import eigh
from scipy.sparse import coo_matrix
import l5_oneway_bd_parity as bp, l5tw_t5d_cross as X5, l5tw_t8_core as C8, l5tw_t133_split as T133
t0 = time.time(); say = lambda *a: print('DIAG', f'[{time.time() - t0:5.0f}s]', *a, flush=True)
W = os.environ['SCRATCH'] + '/nl_blade/n20_together/'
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

st = json.load(open(W + 'march.json'))['states']
lz = np.load(T133._p('n20')['loads']); js = T133._match(lz['X'], X); fa = np.zeros(n)
for d in range(3): fa[js * 6 + d] = lz['total'][:, d]
say('aerodynamic load on', len(js), 'nodes of', len(X), 'largest nodal force N', float(np.linalg.norm(lz['total'], axis=1).max()))
def matrix(uf, mu):
    r, c, v = asm._rust.assemble_kt(full(uf))
    return coo_matrix((np.concatenate([np.asarray(v, float), mu * kv]), (np.concatenate([np.asarray(r), kr]), np.concatenate([np.asarray(c), kc]))), shape=(n, n)).tocsr()[free][:, free]
md = np.zeros(n); md[:] = 0.0
for d in range(3): md[d::6] = m
md = md[free]; out = []; uz = np.zeros(len(free))
import gc
elems = [np.array([nd.id for nd in e.nodes]) for e in mesh.elements]
ids = {nd.id: k for k, nd in enumerate(mesh.nodes)}; elems = [np.array([ids[a] for a in e]) for e in elems]
def edge_strain(uf):
    """Mean Green strain of the spanwise element edges, by height and place around the section."""
    U = full(uf).reshape(-1, 6)[:, :3]; E = {}
    for e in elems:
        for a, b in zip(e, np.roll(e, -1)): E[(min(a, b), max(a, b))] = 1
    E = np.array(list(E)); D = X[E[:, 1]] - X[E[:, 0]]; l0 = np.linalg.norm(D, axis=1); keep = np.abs(D[:, 2]) > 0.95 * l0; E, D, l0 = E[keep], D[keep], l0[keep]
    d = D + U[E[:, 1]] - U[E[:, 0]]; g = ((d ** 2).sum(1) / l0 ** 2 - 1) / 2; c = X[E].mean(1); return c, g
for mu, uf in [(0.0, uz)] + [(s['mu'], np.load(W + s['file'])) for s in st]:
    K = matrix(uf, mu); solve, neg = tangent(uf, mu, pivots=True); old = np.full(14, np.inf); Q = np.random.default_rng(0).standard_normal((len(free), 14))
    for it in range(30):
        Y = np.column_stack([solve(q) for q in (md[:, None] * Q).T]); w, V = eigh(Y.T @ (K @ Y), Y.T @ (md[:, None] * Y)); Q = Y @ V
        if np.all(np.abs(w - old)[:12] < 1e-3 * np.abs(w[:12])): break
        old = w
    row = dict(mu=mu, w2=w.tolist(), negative_pivots=neg, iterations=it + 1, modes=[])
    for k in range(14):
        d = full(Q[:, k]).reshape(-1, 6)[:, :3]; e = (d ** 2).sum(1); p = X[np.argmax(e)]
        row['modes'].append(dict(hz=round(float(np.sqrt(max(w[k], 0)) / 6.283185), 3), peak=p.round(2).tolist(), share=round(float(e[np.linalg.norm(X - p, axis=1) < 1].sum() / e.sum()), 3)))
        say(mu, 'mode', k, 'w2 %.4g' % w[k], row['modes'][-1])
    if mu:
        c, g = edge_strain(uf); row['strain'] = []
        for z0 in (94.85, 103.8, 105.4):
            sel = np.abs(c[:, 2] - z0) < 0.5; cc, gg = c[sel], g[sel]
            for y0 in np.arange(np.floor(cc[:, 1].min() * 4) / 4, cc[:, 1].max(), 0.25):
                q = (cc[:, 1] >= y0) & (cc[:, 1] < y0 + 0.25)
                for side, h in (('x<', cc[:, 0] < np.median(cc[:, 0])), ('x>', cc[:, 0] >= np.median(cc[:, 0]))):
                    if (q & h).sum(): row['strain'].append([z0, round(float(y0), 2), side, int((q & h).sum()), float(gg[q & h].mean())]); say('strain', *row['strain'][-1])
    out.append(row); say('neg', neg, 'it', it + 1); json.dump(out, open('logs/nl_blade/panel_modes_mass_metric.json', 'w'), indent=1); gc.collect()
