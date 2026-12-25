"""POST HOC (not in the pre-set), no solve: (1) the unbroken range and spreads extended inboard to z 30 m; (2) box_skin with the fallback heights set aside; (3) the box at 0.95 R on its own cut instead of between strips; (4) failing heights, sign of the last chordwise step; (5) softest modes by place, with steps."""
import json, sys
sys.path.insert(0, 'tools')
import numpy as np
import l5tw_t112 as T112, l5tw_t123 as T, l5tw_t123_read as R123, l5tw_t125_read as R
res = {}
r = json.loads((R.OUT / 'result.json').read_text())
M = {n: R.Mesh(n, R.OUT, R.OUT / f'fields/rings_{n}.npz') for n in T.MESHES}
zz = np.arange(30.0, 85.0, 0.5)
print('(1) z 30 - 84.5 m, flat cut and box on the cut: largest spread four / seven [deg] (height); first height from z 85 INWARD that fails 0.05, four / seven; strict heights passing four / seven of', len(zz))
C = {}
for n, m in M.items():
    cc = [T.cut_operator(m.X, m.skin, m.span, z + m.off) for z in zz]
    C[n] = (cc, [T.cut_regions(c, m.X, m.web, m.span, z + m.off) for c, z in zip(cc, zz)])
e95 = {}
for ld in R.LOADS:
    for op in R.OPS:
        U = {n: m.field(ld, op) for n, m in M.items()}
        for rd in ('R1', 'RB'):
            v = {}
            for n, m in M.items():
                s = m.strip_read(U[n], rd)
                t0 = T112.theta_at_z(m.ref_r, s, T112.z_of_eta(.25))
                f = (lambda c, fr: T.cut_read(c, U[n])) if rd == 'R1' else (lambda c, fr: m._box(c, fr, U[n]))
                v[n] = np.array([f(c, fr) for c, fr in zip(*C[n])]) - t0
                c = T.cut_operator(m.X, m.skin, m.span, R.Z95R + m.off)
                e95.setdefault(f'{rd}_{ld}_{op}', {})[n] = float(f(c, T.cut_regions(c, m.X, m.web, m.span, R.Z95R + m.off)) - t0)
            s7, s4 = np.ptp([v[n] for n in T.MESHES], axis=0), np.ptp([v[n] for n in T.FINEST], axis=0)
            band = np.maximum(.01 * np.abs(v['N40_S30']), .01)
            inw = [next((float(z) for z, s in zip(zz[::-1], q[::-1]) if not s <= .05), None) for q in (s4, s7)]
            i = int(np.argmin(np.abs(zz - 68.5)))
            print(f'  {rd} {ld} {op}: {s4.max():.3f} ({zz[s4.argmax()]}) / {s7.max():.3f} ({zz[s7.argmax()]}); {inw}; {(s4 <= band).sum()} / {(s7 <= band).sum()}; at z 68.5: {s4[i]:.4f} / {s7[i]:.4f}')
            res[f'inboard_{rd}_{ld}_{op}'] = {'z': zz.tolist(), 'four': s4.tolist(), 'seven': s7.tolist()}
print('(3) 0.95 R read on the cut AT z 110.95 m: spread four / seven, N30 - N20, values')
for k, q in e95.items():
    h = T.height_label(q, .05); print(f"  {k}: {h['spread_finest']:.4f} / {h['spread']:.4f}; {h['d_pair']:+.3f};", {n: round(x, 3) for n, x in q.items()})
res['at_095_cut'] = e95
print('(2) + (4)')
for k, c in r['cells'].items():
    n = [h['name'] for h in c['heights']]
    fail = [x for x, l in zip(n, c['engineering']['labels']) if l not in R.LABELS[:2]]
    neg = sum(h['d_chord'] < 0 for h in c['heights'])
    print(f"  {k}: N40 - N30 negative at {neg} of 72; |d_chord| max {np.nanmax([abs(h['d_chord']) for h in c['heights']]):.3f}, |d_span| max {np.nanmax([abs(h['d_span']) for h in c['heights']]):.3f}; fails 0.05 (four) at {fail if len(fail) < 25 else str(len(fail)) + ' heights'}")
nb = {ms: sorted({h for m in g for h in r['no_box'][m]}) for ms, g in (('seven', T.MESHES), ('four', T.FINEST))}
for ld in R.LOADS:
    for op in R.OPS:
        H = r['cells'][f'RS_{ld}_{op}']['heights'][:R.N_GRID]
        out = []
        for ms, key in (('four', 'spread_finest'), ('seven', 'spread')):
            h = [x for x in H if x['name'] not in nb[ms]]
            out.append(R.unbroken([x['z'] for x in h], [x[key] for x in h], .05))
        res[f'RS_no_fallback_{ld}_{op}'] = out; print('  RS without the fallback heights', nb, ld, op, out)
print('(5) modes')
for k, x in r['modes'].items():
    m = x['modes']
    a = [q for q in m if q[1] < 112.0]
    print(f"  {k}: inboard of z 112: {[(round(q[0], 3), round(q[1], 1), q[2]) for q in a[:5]]}; beyond the web end, not web: {[(round(q[0], 3), round(q[1], 1)) for q in m if q[1] >= 112.3 and q[2] != 'web'][:3]}")
(R.OUT / 'posthoc.json').write_text(json.dumps(res, default=float) + '\n')
