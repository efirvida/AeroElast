"""L5 two-way T122 (odd/tasks/l5-two-way.md L263; pre-set ``logs/l5_twoway/t122/README.md``): why the outboard twist does not converge with the mesh.

T119's functions are imported, never edited.  ``min_band_elements`` reaches the mesher through the builder's own keyword argument and the participant's own configuration; nothing under ``src/`` changes and the quality gate stays on.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t122.py mesh  --mesh N20_S20 --mb 3                    # build (and cache) one mesh, quality gate on
    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t122.py solve --mesh N20_S20 --mb 2 [--cap] [--smoke]    # K and K_eff, full 6-dof field stored
    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t122.py eig   --mesh N20_S20 [--nev 40]                 # lowest pairs of K_eff x = mu K x, modal split of the twist
The tables and the words are made by ``tools/l5tw_t122_read.py``.
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import json
import os
import sys
import time
import traceback
from pathlib import Path
from types import SimpleNamespace

import numpy as np

TOOLS = Path(__file__).resolve().parent
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(REPO))

OUT = REPO / "logs/l5_twoway/t122"
ROT = 0.5  # rad, T119's threshold
EDGE_DEG = 30.0  # a node whose attached element normals differ by more has no single normal
TOOL_FILES = ("tools/l5tw_t122.py", "tools/l5tw_t119.py", "tools/l5tw_t98_run.py", "tools/l5tw_t98_core.py", "tools/l5tw_t36_te_mode.py", "tools/l5tw_t39_prestress.py", "tools/l5tw_t112.py", "tools/l5tw_t5d_cross.py", "tools/l5_oneway_bd_parity.py", "tests/support/v2_blade.py")


# ---------------------------------------------------------------------------------------------------------------- pure functions
def _attached(conn, n_nodes: int) -> tuple[np.ndarray, np.ndarray]:
    """(element, node) incidence of ``conn`` (E, 4), -1 = no corner."""
    e, k = np.nonzero(conn >= 0)
    return e, conn[e, k]


def element_normals(X, conn) -> tuple[np.ndarray, np.ndarray]:
    """Unit normals and areas (half the cross product of the diagonals; triangles: of two sides)."""
    X, conn = np.asarray(X, float), np.asarray(conn)
    tri = conn[:, 3] < 0
    p = X[np.where(conn < 0, conn[:, :1], conn)]
    c = np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 1])
    c[tri] = np.cross(p[tri, 1] - p[tri, 0], p[tri, 2] - p[tri, 0])
    a = np.linalg.norm(c, axis=1)
    return c / a[:, None], 0.5 * a


def node_normals(X, conn) -> tuple[np.ndarray, np.ndarray]:
    """Area-weighted node normal and the largest angle [deg] between it-aligned attached element normals (0 on a smooth surface).  Element orientation does not matter: every normal is aligned with the first one attached."""
    n, a = element_normals(X, conn)
    e, i = _attached(np.asarray(conn), len(X))
    order = np.argsort(i, kind="stable")
    e, i = e[order], i[order]
    out, spread = np.full((len(X), 3), np.nan), np.zeros(len(X))
    start = np.flatnonzero(np.r_[True, i[1:] != i[:-1]])
    for s, t in zip(start, np.r_[start[1:], len(i)], strict=True):
        m = n[e[s:t]]
        m = m * np.where(m @ m[0] < 0, -1.0, 1.0)[:, None]
        v = (m * a[e[s:t], None]).sum(0)
        out[i[s]] = v / np.linalg.norm(v)
        spread[i[s]] = np.degrees(np.arccos(np.clip((m @ m.T).min(), -1, 1)))
    spread[spread < 1e-5] = 0.0
    return out, spread


def split_rotation(theta, n) -> tuple[np.ndarray, np.ndarray]:
    """(drilling component along ``n``, bending vector in the tangent plane)."""
    d = np.einsum("ij,ij->i", theta, n)
    return d, theta - d[:, None] * n


def slope_rotation(X, U, conn, n, nodes) -> np.ndarray:
    """The tangent rotation the TRANSLATIONS imply at ``nodes``: ``grad(w) x n`` with ``w = U . n`` and its gradient from a least-squares plane over the nodes of the attached elements (for a rigid rotation it is its tangent part)."""
    conn = np.asarray(conn)
    e, i = _attached(conn, len(X))
    order = np.argsort(i, kind="stable")
    e, i = e[order], i[order]
    lo, hi = np.searchsorted(i, nodes, "left"), np.searchsorted(i, nodes, "right")
    out = np.full((len(nodes), 3), np.nan)
    for k, node in enumerate(nodes):
        nb = np.unique(conn[e[lo[k]:hi[k]]])
        nb = nb[(nb >= 0) & (nb != node)]
        nn = n[node]
        t1 = np.cross(nn, [1.0, 0, 0] if abs(nn[0]) < 0.9 else [0, 1.0, 0])
        t1 /= np.linalg.norm(t1)
        t2 = np.cross(nn, t1)
        d = X[nb] - X[node]
        A = np.column_stack([d @ t1, d @ t2])
        b = (U[nb] - U[node]) @ nn
        g, *_ = np.linalg.lstsq(A, b, rcond=None)
        out[k] = np.cross(g[0] * t1 + g[1] * t2, nn)
    return out


def match_stats(nodal, slope) -> dict:
    """Nodal bending rotation against the one the translations imply (pre-set section 3 (1))."""
    nodal, slope = np.asarray(nodal, float), np.asarray(slope, float)
    ok = np.isfinite(nodal).all(1) & np.isfinite(slope).all(1)
    a, b = nodal[ok], slope[ok]
    if not len(a):
        return {"n": 0, "word": "NOT EVALUABLE"}
    k = float((a * b).sum() / (a * a).sum())
    mis = float(np.median(np.linalg.norm(a - b, axis=1) / np.linalg.norm(a, axis=1)))
    word = "REAL PANEL SLOPE" if 0.8 <= k <= 1.2 and mis < 0.3 else "DECOUPLED" if mis > 0.7 else "PARTLY"
    return {"n": int(len(a)), "slope": k, "median_rel_mismatch": mis, "word": word}


def drilling_word(d, b, edge) -> dict:
    s = ~np.asarray(edge, bool)
    share = d[s] ** 2 / (d[s] ** 2 + (b[s] ** 2).sum(1))
    nd = int((share > 0.5).sum())
    return {"n": int(len(d)), "n_edge": int((~s).sum()), "n_drilling": nd, "n_bending": int(s.sum()) - nd, "median_drill_share": float(np.median(share)) if s.any() else float("nan"),
            "word": "NOT EVALUABLE" if not s.any() else "DRILLING" if nd > 0.5 * s.sum() else "BENDING"}


def panel_deflection(X, U, cap, span) -> dict:
    """In-plane displacement of a section ring relative to its BOX: rigid motion (two translations, rotation, the two tilt terms of a non-planar ring) fitted on the ``cap`` nodes only; ``residual`` (n, 2) for every node."""
    import l5tw_t98_core as C98

    e1, e2, n = C98.section_basis(span)
    d = X - X[cap].mean(0)
    x, y, z = d @ e1, d @ e2, d @ n
    A = np.zeros((2 * len(X), 5))
    A[0::2, 0], A[0::2, 2], A[0::2, 4] = 1.0, -y, z
    A[1::2, 1], A[1::2, 2], A[1::2, 3] = 1.0, x, -z
    r = np.empty(2 * len(X))
    r[0::2], r[1::2] = U @ e1, U @ e2
    m = np.repeat(np.asarray(cap, bool), 2)
    sol, *_ = np.linalg.lstsq(A[m], r[m], rcond=1e-10)
    return {"residual": (r - A @ sol).reshape(-1, 2), "box_rotation_deg": float(np.degrees(sol[2]))}


def mode_location(t, z, region) -> dict:
    """Where a mode lives; ``t`` = translational energy per node."""
    t, z, region = np.asarray(t, float), np.asarray(z, float), np.asarray(region)
    tot = t.sum()
    share = {r: float(t[region == r].sum() / tot) for r in sorted(set(region.tolist()))}
    zm = float((t * z).sum() / tot)
    return {"region": max(share, key=share.get), "region_share": share, "z_peak_m": float(z[int(np.argmax(t))]), "z_mean_m": zm, "z_std_m": float(np.sqrt((t * (z - zm) ** 2).sum() / tot)), "n_eff_nodes": float(tot**2 / (t**2).sum())}


def modal_amplitudes(V, mu, f) -> np.ndarray:
    """``a_i = x_i . f / mu_i`` of ``K_eff u = f`` for K-normalised pairs of ``K_eff x = mu K x`` (``mu = 1``: the K solution)."""
    return (V.T @ f) / mu


def remove_modes(u, V, a, which) -> np.ndarray:
    return u - V[:, which] @ a[which]


def mu_word(mu: float) -> str:
    return "INDEFINITE" if mu <= 0 else "NEAR-CRITICAL" if mu < 0.2 else "STRONGLY AMPLIFIED" if mu < 0.5 else "NOT AN ISSUE"


def shrink_word(before: float, after: float, floor: float = 0.01) -> str:
    """Pre-set words for how much of a mesh difference ``before`` is left as ``after`` (deg); below ``floor`` there is nothing to explain."""
    b, a = abs(before), abs(after)
    if b < floor:
        return "NOTHING TO EXPLAIN"
    r = a / b
    return "MAIN CAUSE" if r < 0.5 else "PARTLY" if r <= 0.75 else "NOT THE CAUSE" if r <= 1.25 else "NOT THE CAUSE (GROWS)"


def principal(sig) -> np.ndarray:
    """(min, max) principal membrane stress of ``[sxx, syy, sxy]`` rows: independent of the element axes."""
    sig = np.asarray(sig, float)
    m, r = 0.5 * (sig[:, 0] + sig[:, 1]), np.hypot(0.5 * (sig[:, 0] - sig[:, 1]), sig[:, 2])
    return np.column_stack([m - r, m + r])


def move_load(X, f, sel) -> np.ndarray:
    """The force and moment resultants of the nodal load ``f`` put on the nodes ``sel`` only, by the production minimum-norm rule (``ForceProjector._distribute``)."""
    from aeroelast.solvers.bem.force_projection import ForceProjector

    c = X.mean(0)
    g = np.zeros_like(f)
    g[sel] = ForceProjector._distribute(SimpleNamespace(node_indices=np.flatnonzero(sel), offsets=X[sel] - c), f.sum(0), np.cross(X - c, f).sum(0))
    return g


# ---------------------------------------------------------------------------------------------------------------- set-up
def check_preset() -> str:
    pairs = [(OUT / "README.md", OUT / "preset_sha256.txt")] + [(p, OUT / f"addendum{p.stem.split('addendum')[-1]}_sha256.txt") for p in sorted(OUT.glob("README_addendum*.md"))]
    for doc, h in pairs:
        if not h.exists() or hashlib.sha256(doc.read_bytes()).hexdigest() != h.read_text().split()[0]:
            print(f"T122: {doc.name} does not match its hash: refusing to run", file=sys.stderr)
            raise SystemExit(3)
    return hashlib.sha256(pairs[0][0].read_bytes()).hexdigest()


def tool_hashes() -> dict:
    return {f: hashlib.sha256((REPO / f).read_bytes()).hexdigest() for f in TOOL_FILES}


@contextlib.contextmanager
def band_elements(mb: int):
    """``min_band_elements`` of the shell builder (keyword argument) and of the participant's configuration, for T119's ``build_context``."""
    import l5_oneway_bd_parity as bp
    import tests.support.v2_blade as V

    ob, oc = V.build_v2_blade, bp.production_cfg

    def build(*a, **kw):
        return ob(*a, **{**kw, "min_band_elements": int(mb)})

    def cfg():
        c = oc()
        c["mesh"]["generator"]["params"]["min_band_elements"] = int(mb)
        return c

    V.build_v2_blade, bp.production_cfg = build, cfg
    try:
        yield
    finally:
        V.build_v2_blade, bp.production_cfg = ob, oc


def context(mesh: str, mb: int):
    import l5tw_t119 as D

    spec = D.mesh_spec(mesh)
    os.environ["V2_BLADE_MESHER"] = "gmsh"
    os.environ["V2_BLADE_CHORD_DIVISIONS"] = str(spec["n"])
    with band_elements(mb):
        cx = D.build_context(spec)
    built = cx.mesh.v2_info.get("min_band_elements")
    if built != mb:
        raise RuntimeError(f"the shell mesh was built with min_band_elements {built}, not {mb}")
    return D, spec, cx


def geometry(cx) -> dict:
    """Connectivity (assembler order), laminate thickness, foam thickness, web flag, node regions and chord position, strip rings in shell indices."""
    import l5tw_t36_te_mode as T36M
    import l5tw_t39_prestress as T39

    mesh, asm = cx.mesh, cx.asm
    id2i = mesh.node_id_to_index
    els = list(asm.elements)
    conn = np.full((len(els), 4), -1)
    for k, e in enumerate(els):
        conn[k, : len(e.node_ids)] = [id2i[n] for n in e.node_ids]
    layup = {s["elementSet"]: s["layup"] for s in mesh.numad_mesh_data["sections"]}
    sec = {e.id: n for n, m in mesh.element_sets.items() if n.startswith("SEC") for e in m.elements}
    h = np.array([sum(t for _, t, _ in layup[sec[e.id]]) for e in els])
    foam = np.array([sum(t for m, t, _ in layup[sec[e.id]] if "foam" in m.lower()) for e in els])
    web_ids = {e.id for e in mesh.element_sets["allWebEls"].elements}
    is_web = np.array([e.id in web_ids for e in els])
    lc = T39.light_case(mesh, asm, cx.Xc, cx.span)
    zn = cx.Xb[:, 2]
    outer = np.unique(conn[~is_web][conn[~is_web] >= 0])
    region = np.full(len(cx.Xc), "web", dtype="<U5")
    region[outer] = "noweb"
    pos = np.full(len(cx.Xc), np.nan)  # chord fraction from the trailing edge
    pte = np.full(len(cx.Xc), np.nan)  # across the TE panel: 0 edge, 1 trailing web
    for z0 in np.arange(np.floor(zn.min()), zn.max(), 1.0):
        nd = outer[(zn[outer] >= z0) & (zn[outer] < z0 + 1.0)]
        fr = T36M.section_frame(lc, nd) if len(nd) >= 8 else None
        if fr is None:
            continue
        region[nd] = T36M.region_of(fr["c"], fr)
        pos[nd] = (fr["c"] - fr["cmin"]) / (fr["cmax"] - fr["cmin"])
        pte[nd] = (fr["c"] - fr["cmin"]) / (fr["te_web"] - fr["cmin"])
    rings = [cx.idx[np.asarray(r)] for r in cx.prod._strip_ring_indices]
    return {"conn": conn, "h": h, "foam": foam, "is_web": is_web, "region": region, "pos": pos, "pte": pte, "z": zn, "ring_flat": np.concatenate(rings), "ring_len": np.array([len(r) for r in rings])}


def cap_only(cx, f3, region) -> tuple[np.ndarray, dict]:
    """Pre-set (5): every strip's force and moment on its cap nodes only; a strip with fewer than 6 cap nodes keeps the production load."""
    g, kept, err = f3.copy(), [], 0.0
    for k, s in enumerate(cx.prod._projector._strips):
        nd = cx.idx[np.asarray(s.node_indices)]
        sel = region[nd] == "cap"
        if sel.sum() < 6:
            kept.append(k)
            continue
        g[nd] = move_load(cx.Xc[nd], f3[nd], sel)
        err = max(err, float(np.linalg.norm(g[nd].sum(0) - f3[nd].sum(0)) / np.linalg.norm(f3[nd].sum(0))))
    return g, {"strips_unchanged": kept, "max_rel_force_error": err}


def node_areas(X, conn, skin) -> np.ndarray:
    """Tributary skin area of every node: each skin element's area shared equally by its corners."""
    _, a = element_normals(X, conn)
    c, a = conn[skin], a[skin] / (conn[skin] >= 0).sum(1)
    out = np.zeros(len(X))
    e, k = np.nonzero(c >= 0)
    np.add.at(out, c[e, k], a[e])
    return out


def area_load(cx, f3, geo) -> tuple[np.ndarray, dict]:
    """Addendum 1: every strip's force and moment re-spread by the minimum-norm rule per unit AREA (T36's ``weighted_min_norm``); unit weights must give the production field back."""
    import l5tw_t36_te_mode as T36M

    w, g, ctl = node_areas(cx.Xc, geo["conn"], ~geo["is_web"]), np.zeros_like(f3), 0.0
    for s in cx.prod._projector._strips:
        nd = cx.idx[np.asarray(s.node_indices)]
        d = cx.Xc[nd] - cx.Xc[nd].mean(0)
        F, M = f3[nd].sum(0), np.cross(d, f3[nd]).sum(0)
        g[nd] = T36M.weighted_min_norm(d, w[nd], F, M)
        ctl = max(ctl, float(np.linalg.norm(T36M.weighted_min_norm(d, np.ones(len(nd)), F, M) - f3[nd]) / np.linalg.norm(f3[nd])))
    return g, {"unit_weights_reproduce_production_rel": ctl}


class ZeroSolver:
    negative_pivots = None

    def solve(self, f):
        return np.zeros_like(f)


def operators(cx):
    """``(K, K_eff, free, f_cf)`` of the production recipe: K_eff = K + K_G + K_SP."""
    import l5tw_t36_te_mode as T36M

    Ke, free, f_cf = cx.X5.rotating_system(cx.asm, cx.mesh, cx.bp)
    return T36M.stiffness_only(cx.asm), Ke, free, f_cf


# ---------------------------------------------------------------------------------------------------------------- drivers
def cmd_mesh(a) -> int:
    import l5tw_t119 as D
    import tests.support.v2_blade as V
    from aeroelast.core.mesh.gmsh_blade import final_quality_gate

    check_preset()
    spec = D.mesh_spec(a.mesh)
    t0 = time.time()
    doc = {"mesh": a.mesh, "mb": a.mb}
    try:
        raw = V.load_raw(0.25, None, (0.0, 1.0), mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=float(spec["n"]), span_aspect=spec["aspect"], min_band_elements=a.mb)
        g = final_quality_gate(raw, V._inset(raw), raise_on_fail=False)
        doc.update(ok=bool(g["passed"]), violations=g["violations"], n_nodes=int(len(raw["nodes"])), n_elements=int(len(raw["elements"])))
    except Exception as exc:  # noqa: BLE001  (a rejection is a result)
        doc.update(ok=False, error_type=type(exc).__name__, error=str(exc)[:700])
    doc["elapsed_s"] = time.time() - t0
    (OUT / f"mesh_{a.mesh}_mb{a.mb}.json").write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps(doc), flush=True)
    return 0


def cmd_solve(a) -> int:
    import l5tw_t112 as T112
    import l5tw_t36_te_mode as T36M

    preset, t0 = check_preset(), time.time()
    say = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    out = OUT / "smoke" if a.smoke else OUT
    (out / "fields").mkdir(parents=True, exist_ok=True)
    try:
        D, spec, cx = context(a.mesh, a.mb)
    except Exception as exc:  # noqa: BLE001
        (out / f"solve_{a.mesh}_mb{a.mb}_REJECTED.json").write_text(json.dumps({"error_type": type(exc).__name__, "error": str(exc)[:900], "tb": traceback.format_exc().splitlines()[-8:]}, indent=1) + "\n")
        raise
    geo = geometry(cx)
    f3 = D.common_load(cx)
    lrep = D.load_report(cx, f3, a.mesh)
    say(f"{a.mesh} mb{a.mb}: {len(cx.Xc)} nodes; load force rel {lrep['conserve']['force_rel']:.1e}; regions " + str({r: int((geo['region'] == r).sum()) for r in sorted(set(geo['region']))}))
    np.savez_compressed(out / "fields" / f"geo_{a.mesh}_mb{a.mb}.npz", X=cx.Xc, sup=cx.sup, span=cx.span, f3=f3, ref_r=cx.ref_r, **geo)
    loads, info = {"base": f3}, {}
    if a.area:
        ga, info["area"] = area_load(cx, f3, geo)
        loads = {"area": ga}
        say(f"area-weighted load: {info['area']}")
    if a.cap:
        loads["cap"], info["cap"] = cap_only(cx, f3, geo["region"])
        say(f"cap-only load: {info['cap']}")
    K, Ke, free, f_cf = operators(cx)
    for op, A in (("K", K), ("Keff", Ke)):
        s = ZeroSolver() if a.smoke else T36M.Solver(cx.asm, A, free)
        say(f"{op}: factorised, negative pivots {s.negative_pivots}")
        for name, f_ in loads.items():
            f = cx.dof(f_) + (f_cf if op == "Keff" else 0.0)
            u = s.solve(f)
            u6 = u.reshape(-1, cx.dpn)
            rec = cx.read(u6[:, :3], f, u)
            tag = f"{a.mesh}_mb{a.mb}_{name}_{op}"
            np.savez_compressed(out / "fields" / f"u6_{tag}.npz", u6=u6)
            bwd = None if a.smoke else T112.backward_error(A, free, u, f)
            doc = {"mesh": a.mesh, "mb": a.mb, "load_case": name, "op": op, "smoke": a.smoke, "preset_sha256": preset, "tool_sha256": tool_hashes(), "job": os.environ.get("SLURM_JOB_ID"), "n_nodes": int(len(cx.Xc)), "n_free": int(len(free)), "negative_pivots": s.negative_pivots,
                   "backward_error": bwd, "load": lrep, "load_info": info.get(name), "v2_info": dict(cx.mesh.v2_info), "ref_r": cx.ref_r.tolist(), "ring_strip_deg": rec["ring_strip_deg"], "box_strip_deg": rec["box_strip_deg"],
                   "summary": D.twist_summary(cx.ref_r, rec["ring_strip_deg"], rec["box_strip_deg"]), "tip_flap_m": rec["tip_flap"], "tip_edge_m": rec["tip_edge"], "work_J": rec["work_J"], "rotations": D.rotation_stats(u6, cx.Xb[:, 2], cx.sup), "elapsed_s": time.time() - t0}
            (out / f"solve_{tag}.json").write_text(json.dumps(doc, default=str) + "\n")
            say(f"saved {tag}: ring {[round(v, 4) for v in doc['summary']['ring_increment_at'].values()]} box {[round(v, 4) for v in doc['summary']['box_increment_at'].values()]}")
        del s
    return 0


def lowest_pairs(A, B, nev: int):
    """The ``nev`` lowest pairs of ``B x = nu A x`` (A = K, positive definite) and all vectors, A-normalised."""
    import l5tw_t39_prestress as T39
    from petsc4py import PETSc
    from slepc4py import SLEPc

    Ap, Bp = T39.to_petsc(((A + A.T) * 0.5).tocsr()), T39.to_petsc(((B + B.T) * 0.5).tocsr())
    eps = SLEPc.EPS().create(PETSc.COMM_SELF)
    eps.setOperators(Bp, Ap)
    eps.setProblemType(SLEPc.EPS.ProblemType.GHEP)
    eps.setWhichEigenpairs(SLEPc.EPS.Which.SMALLEST_REAL)
    eps.setDimensions(nev, 3 * nev)
    eps.setTolerances(1e-8, 1000)
    ksp = eps.getST().getKSP()
    ksp.setType("preonly")
    ksp.getPC().setType("cholesky")
    ksp.getPC().setFactorSolverType("mumps")
    eps.solve()
    n = eps.getConverged()
    x = Ap.createVecs()[0]
    nu, V = np.empty(n), np.empty((A.shape[0], n))
    for i in range(n):
        nu[i] = eps.getEigenpair(i, x).real
        v = x.getArray().copy()
        V[:, i] = v / np.sqrt(v @ (A @ v))
    return nu, V, eps.getIterationNumber()


def cmd_eig(a) -> int:  # noqa: PLR0915
    import l5tw_t36_te_mode as T36M
    from scipy.sparse import csr_matrix

    preset, t0 = check_preset(), time.time()
    say = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    D, spec, cx = context(a.mesh, a.mb)
    geo = geometry(cx)
    f3 = D.common_load(cx)
    K, Ke, free, f_cf = operators(cx)
    say(f"{a.mesh} mb{a.mb}: operators ready")
    sK = T36M.Solver(cx.asm, K, free)
    u_pre, u_k = sK.solve(f_cf), sK.solve(cx.dof(f3))
    piv_k = sK.negative_pivots
    del sK
    sE = T36M.Solver(cx.asm, Ke, free)
    f_eff = cx.dof(f3) + f_cf
    u_e, piv_e = sE.solve(f_eff), sE.negative_pivots
    del sE
    say(f"solved; negative pivots K {piv_k}, K_eff {piv_e}")
    sigma = np.asarray(cx.asm._rust.compute_prestress_field(u_pre))
    r, c, v = cx.asm._rust.assemble_geometric_k(sigma)
    Kg = csr_matrix((np.asarray(v), (np.asarray(r), np.asarray(c))), shape=K.shape)
    Ksp = (Ke - K - Kg).tocoo()
    m = (Ksp.row // cx.dpn == Ksp.col // cx.dpn) & (Ksp.row % cx.dpn < 3) & (Ksp.col % cx.dpn < 3)
    kg_control = {"max_outside_translational_blocks_over_max_Kg": float(np.abs(Ksp.data[~m]).max() / abs(Kg).max())}  # K_eff - K - K_G(sigma) must be the spin softening alone
    p = principal(sigma)
    Kf, Bf = K[free][:, free].tocsr(), (Ke - K)[free][:, free].tocsr()
    nu, V, its = lowest_pairs(Kf, Bf, a.nev)
    mu = 1.0 + nu
    say(f"{len(mu)} pairs in {its} iterations, mu {np.round(mu[:8], 4).tolist()}")
    ff = f_eff[free]
    amp = modal_amplitudes(V, mu, ff)
    check = float(np.abs(V.T @ (Kf @ u_e[free]) - amp).max() / np.abs(amp).max())
    G = V.T @ (Kf @ V)
    conn, h = geo["conn"], geo["h"]

    def twist(u_free):
        full = np.zeros(cx.n_dof)
        full[free] = u_free
        rec = cx.read(full.reshape(-1, cx.dpn)[:, :3])
        s = D.twist_summary(cx.ref_r, rec["ring_strip_deg"], rec["box_strip_deg"])
        return {"ring": s["ring_increment_at"], "box": s["box_increment_at"]}

    modes = []
    for i in range(len(mu)):
        full = np.zeros(cx.n_dof)
        full[free] = V[:, i]
        x6 = full.reshape(-1, cx.dpn)
        t = (x6[:, :3] ** 2).sum(1)
        loc = mode_location(t, geo["z"], geo["region"])
        te = np.where(conn >= 0, t[conn], 0).mean(1) * element_normals(cx.Xc, conn)[1]
        w = te / te.sum()
        modes.append({"mu": float(mu[i]), "word": mu_word(mu[i]), "lambda_cr": float(-1 / nu[i]) if nu[i] < 0 else None, **loc, "mean_thickness_mm": float(1e3 * (w * h).sum()), "prestress_principal_min_max_MPa": [float((w * p[:, k]).sum() * 1e-6) for k in (0, 1)],
                      "amplitude": float(amp[i]), "max_translation_in_response_m": float(np.abs(amp[i]) * np.sqrt(t.max())), "max_rotation_in_response_rad": float(np.abs(amp[i]) * np.abs(x6[:, 3:]).max())})
    tw = {"K_eff": twist(u_e[free]), "K": twist(u_k[free])}
    for lim in (0.2, 0.35, 0.5):
        which = mu < lim
        tw[f"K_eff without modes mu < {lim}"] = {**twist(remove_modes(u_e[free], V, amp, which)), "n_modes": int(which.sum())}
    tw["K_eff without all computed modes"] = {**twist(remove_modes(u_e[free], V, amp, np.ones(len(mu), bool))), "n_modes": int(len(mu)), "highest_mu": float(mu.max())}
    ref = {k: tw["K_eff"][k] for k in ("ring", "box")}
    for i in range(len(mu)):
        w1 = np.arange(len(mu)) == i
        t1 = twist(remove_modes(u_e[free], V, amp, w1))
        modes[i]["twist_share_deg"] = {k: {x: ref[k][x] - t1[k][x] for x in ref[k]} for k in ref}
    # the prestress K_G uses, by region and height
    el_reg = np.where(geo["is_web"], "web", geo["region"][conn[:, 0]])
    zc = np.array([geo["z"][q[q >= 0]].mean() for q in conn])
    ps = []
    for lo, hi in ((80, 88), (88, 92), (92, 96), (96, 104), (104, 111), (111, 113), (113, 117.1)):
        for reg in ("te", "cap", "le", "web", "noweb"):
            q = (zc >= lo) & (zc < hi) & (el_reg == reg)
            if q.sum() > 3:
                ps.append({"z": [lo, hi], "region": reg, "n": int(q.sum()), "h_median_mm": float(1e3 * np.median(h[q])), "principal_min_MPa": [float(1e-6 * x) for x in np.percentile(p[q, 0], (5, 50))], "principal_max_MPa": [float(1e-6 * x) for x in np.percentile(p[q, 1], (50, 95))]})
    doc = {"mesh": a.mesh, "mb": a.mb, "preset_sha256": preset, "tool_sha256": tool_hashes(), "job": os.environ.get("SLURM_JOB_ID"), "negative_pivots": {"K": piv_k, "K_eff": piv_e}, "K_G_control": kg_control, "iterations": its,
           "gates": {"amplitude_check_rel": check, "orthonormality": float(np.abs(G - np.eye(len(mu))).max())}, "n_modes_below": {str(x): int((mu < x).sum()) for x in (0.0, 0.2, 0.35, 0.5)}, "modes": modes, "twist": tw, "prestress": ps, "elapsed_s": time.time() - t0}
    (OUT / f"eig_{a.mesh}_mb{a.mb}.json").write_text(json.dumps(doc, indent=1) + "\n")
    say(f"saved; gates {doc['gates']}; K_G control {kg_control}; n below {doc['n_modes_below']}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name, fn in (("mesh", cmd_mesh), ("solve", cmd_solve), ("eig", cmd_eig)):
        s = sub.add_parser(name)
        s.add_argument("--mesh", choices=("N20_S20", "N30_S30"), required=True)
        s.add_argument("--mb", type=int, choices=(2, 3, 4), default=2)
        if name == "solve":
            s.add_argument("--cap", action="store_true")
            s.add_argument("--area", action="store_true")
            s.add_argument("--smoke", action="store_true")
        if name == "eig":
            s.add_argument("--nev", type=int, default=40)
        s.set_defaults(fn=fn)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
