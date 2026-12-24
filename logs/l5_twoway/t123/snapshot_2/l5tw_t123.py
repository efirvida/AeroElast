"""L5 two-way T123 (odd/tasks/l5-two-way.md L267; pre-set ``logs/l5_twoway/t123/README.md``): do a flat-cut twist read and a per-area strip load give a mesh-converged static twist over the outboard blade?

T119's and T122's functions are imported, never edited; nothing under ``src/`` changes and the quality gate stays on.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t123.py solve --mesh N20_S20 --variants base,F1 [--pressure] [--smoke]    # L0 / L1 (/ L2) under K and K_eff, full fields and geometry stored
    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t123.py eig   --mesh N20_S20 --variant base [--aero]                       # lowest pairs of K_eff x = mu K x; --aero: linear buckling under the aero load
    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t123.py nl    --mesh N20_S20 --load L1 [--cf] --steps 40 --budget-s 9000    # StaticNonlinearSolver as it is
The tables and the words are made by ``tools/l5tw_t123_read.py``.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import os
import sys
import time
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parent
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(REPO))

OUT = REPO / "logs/l5_twoway/t123"
MESHES = ("N15_S30", "N20_S15", "N20_S20", "N20_S25", "N20_S30", "N30_S30", "N40_S30")
FINEST = ("N20_S25", "N20_S30", "N30_S30", "N40_S30")
PARTS = ("box", "cap", "te_suction", "te_pressure", "le")
FLOOR = {"base": None, "F1": 0.001}
TOOL_FILES = ("tools/l5tw_t123.py", "tools/l5tw_t119.py", "tools/l5tw_t122.py", "tools/l5tw_t98_run.py", "tools/l5tw_t98_core.py", "tools/l5tw_t36_te_mode.py", "tools/l5tw_t39_prestress.py", "tools/l5tw_t112.py", "tools/l5tw_t5d_cross.py",
              "tools/l5_oneway_bd_parity.py", "tests/support/v2_blade.py", "src/aeroelast/solvers/elasticity/static_nonlinear.py", "src/aeroelast/solvers/bem/force_projection.py", "src/aeroelast/solvers/bem/section_contour.py")


# ---------------------------------------------------------------------------------------------------------------- R1: the flat cut
def cut_operator(X, conn, span, s0: float) -> dict:
    """The flat cut ``X . span = s0`` of the elements ``conn`` (E, 4; -1 = triangle) as a linear functional of the nodal displacement: two points per cut element, each with half the segment length as weight, affine fit, antisymmetric part.
    ``twist [rad] = sum_i (g1_i U_i . e1 + g2_i U_i . e2)`` over the cut points, ``U_i = (1 - t) U[a] + t U[b]``."""
    import l5tw_t98_core as C98

    e1, e2, n = C98.section_basis(span)
    conn = np.asarray(conn)
    q = np.where(conn < 0, conn[:, :1], conn)
    d = (X @ n)[q] - s0
    below = d < 0
    hit = below != np.roll(below, -1, axis=1)
    el = np.flatnonzero(hit.sum(1) == 2)
    if not len(el):
        raise ValueError(f"no element is cut at {s0}")
    k = np.array([np.flatnonzero(h) for h in hit[el]])  # (m, 2) edge numbers
    r = el[:, None]
    a, b = q[r, k], q[r, (k + 1) % 4]
    da, db = d[r, k], d[r, (k + 1) % 4]
    t = da / (da - db)
    P = X[a] + t[..., None] * (X[b] - X[a])
    L = np.linalg.norm(P[:, 1] - P[:, 0], axis=1)
    w = np.repeat(0.5 * L, 2)
    a, b, t, P = a.ravel(), b.ravel(), t.ravel(), P.reshape(-1, 3)
    x, y = P @ e1, P @ e2
    c = np.array([w @ x, w @ y]) / w.sum()
    A = np.column_stack([x - c[0], y - c[1], np.ones(len(x))])
    G = np.linalg.solve(A.T @ (w[:, None] * A), A.T * w)
    return {"a": a, "b": b, "t": t, "P": P, "x": x, "y": y, "w": w, "el": np.repeat(el, 2), "e1": e1, "e2": e2, "g1": -0.5 * G[1], "g2": 0.5 * G[0], "perimeter": float(L.sum())}


def _plane(c: dict, U) -> tuple[np.ndarray, np.ndarray]:
    u = (1.0 - c["t"])[:, None] * U[c["a"]] + c["t"][:, None] * U[c["b"]]
    return u @ c["e1"], u @ c["e2"]


def cut_read(c: dict, U) -> float:
    """Section rotation about the span [deg]."""
    u1, u2 = _plane(c, U)
    return float(np.degrees(c["g1"] @ u1 + c["g2"] @ u2))


def _te_upper(P, ch, th, te_web: float) -> np.ndarray:
    """Cut points of the trailing cell on the suction (+normal) wall: the wall is followed segment by segment from the box to the trailing edge (the aftmost point), where the two walls are parted."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    n = len(P) // 2
    _, key = np.unique(np.round(P, 7), axis=0, return_inverse=True)
    key = key.ravel()
    tail = key[int(np.argmin(ch))]
    te = ch < te_web
    seg = np.flatnonzero(te[0::2] | te[1::2])
    e = [(2 * i, 2 * i + 1) for i in seg]
    at: dict = {}
    for i in seg:
        for q in (2 * i, 2 * i + 1):
            if te[q] and key[q] != tail:
                at.setdefault(key[q], []).append(q)
    e += [(q[0], x) for q in at.values() for x in q[1:]]
    a = np.array(e).T
    lab = connected_components(coo_matrix((np.ones(a.shape[1]), a), shape=(2 * n, 2 * n)), directed=False)[1]
    parts = [np.flatnonzero((lab == v) & te) for v in np.unique(lab[te])]
    parts.sort(key=len, reverse=True)
    level = [float(th[q].mean()) for q in parts]
    cut = 0.5 * (level[0] + level[1]) if len(parts) > 1 else -np.inf
    up = np.zeros(2 * n, bool)
    for q, v in zip(parts, level, strict=True):
        up[q] = v > cut
    return up


def cut_regions(c: dict, X, web_conn, span, s0: float, gap: float = 0.2) -> dict | None:
    """Region of every cut point from the webs cut by the same plane: ``te_suction`` / ``te_pressure`` behind the trailing web, ``cap`` between the webs, ``le`` ahead; ``None`` where two webs are not cut."""
    if not len(web_conn):
        return None
    try:
        wc = cut_operator(X, web_conn, span, s0)
    except ValueError:
        return None
    P2 = np.column_stack([c["x"], c["y"]])
    m = (c["w"] @ P2) / c["w"].sum()
    ax = np.linalg.eigh((P2 - m).T @ (c["w"][:, None] * (P2 - m)))[1][:, -1]
    ax = ax if ax[0] >= 0 else -ax  # leading edge toward +x
    nx = np.array([-ax[1], ax[0]])
    ch, th = P2 @ ax, P2 @ nx
    W2 = np.column_stack([wc["x"], wc["y"]])
    cw, tw = W2 @ ax, W2 @ nx
    s = np.sort(cw)
    k = int(np.argmax(np.diff(s)))
    if s[k + 1] - s[k] < gap:
        return None
    te_web, le_web = float(s[: k + 1].min()), float(s[k + 1 :].max())
    reg = np.where(ch > le_web, "le", np.where(ch >= te_web, "cap", np.where(_te_upper(c["P"], ch, th, te_web), "te_suction", "te_pressure")))
    return {"region": reg.astype("<U11"), "chord": float(np.ptp(ch)), "te_width": te_web - float(ch.min()), "pos_te": (ch - ch.min()) / (te_web - ch.min()), "normal": nx}


def split_twist(c: dict, fr: dict, U) -> dict:
    """Exact linear split of ``cut_read``: the rigid in-plane motion of the box (wall between the webs, wall-length weights) plus what each region's displacement RELATIVE to that motion adds; and the largest relative deflection of each region."""
    u1, u2 = _plane(c, U)
    m = fr["region"] == "cap"
    w = c["w"][m]
    cx, cy, d1, d2 = (float(w @ v[m] / w.sum()) for v in (c["x"], c["y"], u1, u2))
    x, y = c["x"] - cx, c["y"] - cy
    om = float((w * (x[m] * (u2[m] - d2) - y[m] * (u1[m] - d1))).sum() / (w * (x[m] ** 2 + y[m] ** 2)).sum())
    r1, r2 = u1 - d1 + om * y, u2 - d2 - om * x
    out = {"box": float(np.degrees(om))}
    mag, nrm = np.hypot(r1, r2), r1 * fr["normal"][0] + r2 * fr["normal"][1]
    for p in PARTS[1:]:
        s = fr["region"] == p
        out[p] = float(np.degrees((c["g1"][s] * r1[s] + c["g2"][s] * r2[s]).sum()))
        if s.any():
            i = np.flatnonzero(s)[int(np.argmax(mag[s]))]
            out[f"{p}_max_m"], out[f"{p}_normal_m"], out[f"{p}_pos"], out[f"{p}_el"] = float(mag[i]), float(nrm[i]), float(fr["pos_te"][i]), int(c["el"][i])
    return out


def projected_weights(ring, edges, X, span) -> np.ndarray:
    """R2: ``ring_tributary_lengths`` of the ring with every wall edge projected on the section plane."""
    from aeroelast.solvers.bem.section_contour import ring_tributary_lengths

    n = np.asarray(span, float) / np.linalg.norm(span)
    return ring_tributary_lengths(ring, edges, X - np.outer(X @ n, n))


# ---------------------------------------------------------------------------------------------------------------- loads
def pressure_weight(xi, xi_min: float = 0.01) -> np.ndarray:
    """Thin-airfoil lift loading ``sqrt((1 - xi) / xi)``, ``xi`` from the leading edge (an idealisation, not blade data)."""
    x = np.clip(np.asarray(xi, float), xi_min, 1.0)
    return np.sqrt((1.0 - x) / x)


def respread(cx, f3, weight) -> tuple[np.ndarray, dict]:
    """Every strip's force and moment put back on the strip's nodes with minimum norm per unit ``weight`` (T36's ``weighted_min_norm``); reports the largest strip resultant error and the unit-weight control."""
    import l5tw_t36_te_mode as T36M

    g = np.zeros_like(f3)
    eF = eM = ctl = 0.0
    for k, s in enumerate(cx.prod._projector._strips):
        nd = cx.idx[np.asarray(s.node_indices)]
        d = cx.Xc[nd] - cx.Xc[nd].mean(0)
        F, M = f3[nd].sum(0), np.cross(d, f3[nd]).sum(0)
        g[nd] = T36M.weighted_min_norm(d, weight(k, nd), F, M)
        eF = max(eF, float(np.linalg.norm(g[nd].sum(0) - F) / np.linalg.norm(F)))
        eM = max(eM, float(np.linalg.norm(np.cross(d, g[nd]).sum(0) - M) / (np.linalg.norm(F) * np.linalg.norm(d, axis=1).max())))
        ctl = max(ctl, float(np.linalg.norm(T36M.weighted_min_norm(d, np.ones(len(nd)), F, M) - f3[nd]) / np.linalg.norm(f3[nd])))
    return g, {"strip_force_rel": eF, "strip_moment_rel": eM, "unit_weights_reproduce_production_rel": ctl}


def make_loads(cx, geo, f3, names) -> tuple[dict, dict]:
    import l5tw_t122 as T122

    loads, info = {"L0": f3}, {}
    area = T122.node_areas(cx.Xc, geo["conn"], ~geo["is_web"])
    if "L1" in names:
        loads["L1"], info["L1"] = respread(cx, f3, lambda k, nd: area[nd])
    if "L2" in names:

        def w(k, nd):
            if geo["z"][nd].mean() < 20.0:  # the cylindrical root has no chord loading
                return area[nd]
            P = cx.Xc[nd] - np.outer(cx.Xc[nd] @ cx.span, cx.span)
            e = np.linalg.eigh(np.cov(P.T))[1][:, -1]
            c = P @ (e if e[0] >= 0 else -e)
            return area[nd] * np.maximum(pressure_weight((c.max() - c) / np.ptp(c)), 1e-3)

        loads["L2"], info["L2"] = respread(cx, f3, w)
    return {k: loads[k] for k in names}, info


# ---------------------------------------------------------------------------------------------------------------- the pre-registered rule
def strict_band(q_finest: float) -> float:
    return max(0.01 * abs(float(q_finest)), 0.01)


def height_label(q: dict, band: float) -> dict:
    """README section 3: ``ALL MESHES`` = the seven values within ``band``; ``FOUR FINEST`` = N20_S25, N20_S30, N30_S30, N40_S30 within ``band`` (so both last differences are); else ``NOT CONVERGED``."""
    v = np.array([q[m] for m in MESHES], float)
    f = np.array([q[m] for m in FINEST], float)
    out = {"spread": float(np.ptp(v)), "spread_finest": float(np.ptp(f)), "d_chord": float(q["N40_S30"] - q["N30_S30"]), "d_span": float(q["N20_S30"] - q["N20_S25"]), "d_pair": float(q["N30_S30"] - q["N20_S20"]), "band": band}
    e = 1e-12
    out["label"] = "NOT EVALUABLE" if not np.isfinite(v).all() else "ALL MESHES" if out["spread"] <= band + e else "FOUR FINEST" if out["spread_finest"] <= band + e else "NOT CONVERGED"
    return out


def contiguous(z, ok) -> list[tuple[float, float]]:
    out, start = [], None
    for k, o in enumerate(ok):
        if o and start is None:
            start = k
        if start is not None and (not o or k == len(ok) - 1):
            out.append((float(z[start]), float(z[k if o else k - 1])))
            start = None
    return out


def strip_deflection(p: float, b: float, D: float, A: float, clamped: bool) -> dict:
    """Mid deflection of a long plate strip of width ``b`` under pressure ``p`` with edges that cannot approach each other: linear bending, and bending plus stretching (``p = w / c + 64 A w^3 / (3 b^4)``: exact in both limits)."""
    c = b**4 / (384.0 * D) * (1.0 if clamped else 5.0)
    r = np.roots([64.0 * A / (3.0 * b**4), 0.0, 1.0 / c, -p])
    w = float(r[np.abs(r.imag) < 1e-9 * np.abs(r).max()].real.max())
    return {"linear_m": p * c, "nonlinear_m": w}


# ---------------------------------------------------------------------------------------------------------------- set-up
def check_preset() -> str:
    pairs = [(OUT / "README.md", OUT / "preset_sha256.txt")] + [(p, OUT / f"addendum{p.stem.split('addendum')[-1]}_sha256.txt") for p in sorted(OUT.glob("README_addendum*.md"))]
    for doc, h in pairs:
        if not doc.exists() or not h.exists() or hashlib.sha256(doc.read_bytes()).hexdigest() != h.read_text().split()[0]:
            print(f"T123: {doc.name} is missing or does not match its hash: refusing to run", file=sys.stderr)
            raise SystemExit(3)
    return hashlib.sha256(pairs[0][0].read_bytes()).hexdigest()


def tool_hashes() -> dict:
    return {f: hashlib.sha256((REPO / f).read_bytes()).hexdigest() for f in TOOL_FILES}


def set_variant(D, cx, spec, variant: str) -> None:
    if FLOOR[variant] is not None:
        D.set_floor(cx, spec, FLOOR[variant])


def match(X, Y, tol: float = 1e-6) -> np.ndarray:
    """Row of ``X`` for every row of ``Y`` (coordinates, one to one)."""
    from scipy.spatial import cKDTree

    dist, j = cKDTree(X).query(Y)
    if dist.max() > tol or len(np.unique(j)) != len(j):
        raise RuntimeError(f"nodes do not match one to one: max distance {dist.max():.2e} m")
    return j


def load_gate(cx, f3, mesh: str) -> dict:
    """This process's L0 against T119's stored ``load_<mesh>.npz``: node by node and as resultants."""
    d = np.load(REPO / f"logs/l5_twoway/t119/load_{mesh}.npz")
    g = np.zeros_like(f3)
    g[match(cx.Xc, d["X"])] = d["F"]
    F, M = d["F"].sum(0), np.cross(d["X"], d["F"]).sum(0)
    out = {"node_rel_l2": float(np.linalg.norm(f3 - g) / np.linalg.norm(g)), "force_rel": float(np.linalg.norm(f3.sum(0) - F) / np.linalg.norm(F)), "moment_rel": float(np.linalg.norm(np.cross(cx.Xc, f3).sum(0) - M) / np.linalg.norm(M))}
    out["pass"] = bool(max(out.values()) <= 1e-9)
    return out


def say_from(t0):
    return lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)


# ---------------------------------------------------------------------------------------------------------------- drivers
def cmd_solve(a) -> int:
    import l5tw_t98_core as C98
    import l5tw_t112 as T112
    import l5tw_t122 as T122

    preset, t0 = check_preset(), time.time()
    say = say_from(t0)
    out = OUT / "smoke" if a.smoke else OUT
    (out / "fields").mkdir(parents=True, exist_ok=True)
    D, spec, cx = T122.context(a.mesh, 2)
    f3 = D.common_load(cx)
    gate = load_gate(cx, f3, a.mesh)
    say(f"{a.mesh}: {len(cx.Xc)} nodes; L0 against T119's stored load {gate}")
    if not gate["pass"]:
        raise SystemExit("L0 is not T119's load: stopped")
    names = ["L0", "L1"] + (["L2"] if a.pressure else [])
    loads = None
    for v in a.variants.split(","):
        set_variant(D, cx, spec, v)
        geo = T122.geometry(cx)
        if loads is None:
            loads, info = make_loads(cx, geo, f3, names)
            say(f"loads {info}")
        np.savez_compressed(out / "fields" / f"geo_{a.mesh}_{v}.npz", X=cx.Xc, sup=cx.sup, span=cx.span, ref_r=cx.ref_r, **{f"f_{k}": x for k, x in loads.items()}, **geo)
        K, Ke, free, f_cf = T122.operators(cx)
        for op, A in (("K", K), ("Keff", Ke)):
            s = T122.ZeroSolver() if a.smoke else C98.FactoredSolver(cx.asm, A, free)
            for name, fl in loads.items():
                f = cx.dof(fl) + (f_cf if op == "Keff" else 0.0)
                u = s.solve(f)
                u6 = u.reshape(-1, cx.dpn)
                rec = cx.read(u6[:, :3], f, u)
                tag = f"{a.mesh}_{v}_{name}_{op}"
                np.savez_compressed(out / "fields" / f"u6_{tag}.npz", u6=u6)
                doc = {"mesh": a.mesh, "variant": v, "load": name, "op": op, "smoke": a.smoke, "preset_sha256": preset, "tool_sha256": tool_hashes(), "job": os.environ.get("SLURM_JOB_ID"), "n_nodes": len(cx.Xc), "load_gate": gate, "load_info": info.get(name),
                       "backward_error": None if a.smoke else T112.backward_error(A, free, u, f), "ref_r": cx.ref_r.tolist(), "ring_strip_deg": rec["ring_strip_deg"], "box_strip_deg": rec["box_strip_deg"],
                       "summary": D.twist_summary(cx.ref_r, rec["ring_strip_deg"], rec["box_strip_deg"]), "tip_flap_m": rec["tip_flap"], "work_J": rec["work_J"], "v2_info": dict(cx.mesh.v2_info), "elapsed_s": time.time() - t0}
                (out / f"solve_{tag}.json").write_text(json.dumps(doc, default=str) + "\n")
                say(f"saved {tag}: ring {[round(x, 4) for x in doc['summary']['ring_increment_at'].values()]}")
            del s
    return 0


def _kg(cx, u):
    from scipy.sparse import csr_matrix

    r, c, v = cx.asm._rust.assemble_geometric_k(np.asarray(cx.asm._rust.compute_prestress_field(np.ascontiguousarray(u))))
    return csr_matrix((np.asarray(v), (np.asarray(r), np.asarray(c))), shape=(cx.n_dof, cx.n_dof))


def cmd_eig(a) -> int:
    import l5tw_t98_core as C98
    import l5tw_t122 as T122

    preset, t0 = check_preset(), time.time()
    say = say_from(t0)
    D, spec, cx = T122.context(a.mesh, 2)
    f3 = D.common_load(cx)
    set_variant(D, cx, spec, a.variant)
    geo = T122.geometry(cx)
    loads, _ = make_loads(cx, geo, f3, ["L0", "L1"])
    K, Ke, free, f_cf = T122.operators(cx)
    doc = {"mesh": a.mesh, "variant": a.variant, "preset_sha256": preset, "tool_sha256": tool_hashes(), "job": os.environ.get("SLURM_JOB_ID"), "sets": {}}
    kf = K[free][:, free].tocsr()
    arrays = {}

    def store(tag, nu, V, vec_f=None):
        modes = []
        x3 = np.zeros((len(nu), len(cx.Xc), 3), np.float32)
        for i in range(len(nu)):
            full = np.zeros(cx.n_dof)
            full[free] = V[:, i]
            u6 = full.reshape(-1, cx.dpn)
            x3[i] = u6[:, :3]
            modes.append({"nu": float(nu[i]), **T122.mode_location((u6[:, :3] ** 2).sum(1), geo["z"], geo["region"]), "x_dot_f": {k: float(V[:, i] @ f[free]) for k, f in (vec_f or {}).items()}})
        arrays[tag] = x3
        doc["sets"][tag] = modes
        say(f"{tag}: nu {np.round(nu[:6], 4).tolist()}, z {[round(m['z_peak_m'], 1) for m in modes[:6]]}")

    if not a.aero:
        nu, V, its = T122.lowest_pairs(kf, (Ke - K)[free][:, free].tocsr(), a.nev)
        store("prestress", nu, V, {k: cx.dof(f) + f_cf for k, f in loads.items()})
    else:  # (A + lambda K_G(aero)) x = 0 with A = K (parked) or A = K_eff (rotating), lambda = -1 / nu = the factor on the aero load
        ops = {"parked": K} | ({"rotating": Ke} if a.variant == "F1" else {})  # the unfloored K_eff is indefinite: no buckling problem can be posed on it
        for on, A in ops.items():
            s = C98.FactoredSolver(cx.asm, A, free)
            us = {k: s.solve(cx.dof(f)) for k, f in loads.items()}
            del s
            Af = A[free][:, free].tocsr()
            for k, u in us.items():
                nu, V, its = T122.lowest_pairs(Af, _kg(cx, u)[free][:, free].tocsr(), a.nev)
                store(f"aero_{on}_{k}", nu, V)
    tag = f"{a.mesh}_{a.variant}{'_aero' if a.aero else ''}"
    np.savez_compressed(OUT / "fields" / f"modes_{tag}.npz", X=cx.Xc, **arrays)
    doc["elapsed_s"] = time.time() - t0
    (OUT / f"eig_{tag}.json").write_text(json.dumps(doc, indent=1) + "\n")
    say("saved")
    return 0


# ---------------------------------------------------------------------------------------------------------------- the nonlinear run
class BudgetError(RuntimeError):
    """The observer's wall-clock budget is spent."""


class StepTracker:
    """The load step ``StaticNonlinearSolver`` is trying (its own rule: start at ``1 / steps``, halve on failure, never grow)."""

    def __init__(self, steps: int, max_halvings: int = 8):
        self.lam, self.dlam, self.n, self.max = 0.0, 1.0 / steps, 0, max_halvings

    @property
    def trial(self) -> float:
        return min(1.0, self.lam + self.dlam)

    @property
    def spent(self) -> bool:
        return self.n >= self.max

    def accept(self, lam: float) -> None:
        self.lam = lam

    def fail(self) -> None:
        self.dlam *= 0.5
        self.n += 1


class RustObserver:
    """Passes every call to the Rust assembler unchanged; keeps the history of ``assemble_fint`` and hands the state of an accepted load step (the first state evaluated after the solver logged it) to ``on_state``."""

    def __init__(self, rust, on_state, budget_s: float, stop=None):
        self.stop = stop
        self._r, self._on, self.budget_s, self._t0, self._lam, self.n_fint, self.last_u = rust, on_state, budget_s, time.time(), None, 0, None

    def __getattr__(self, name):
        return getattr(self._r, name)

    def accepted(self, lam: float) -> None:
        self._lam = lam

    def assemble_fint(self, u, nonlinear):
        if self._lam is not None:
            self._on(self._lam, u)
            self._lam = None
        if time.time() - self._t0 > self.budget_s:
            raise BudgetError(f"budget of {self.budget_s:.0f} s spent")
        if self.stop is not None and self.stop.spent:
            raise BudgetError(f"stopped after {self.stop.n} halvings of the load step (addendum 1)")
        self.n_fint += 1
        self.last_u = np.array(u)
        return self._r.assemble_fint(u, nonlinear)


def cmd_nl(a) -> int:
    """``StaticNonlinearSolver`` exactly as it is in ``src/`` (scheme newton), on the floored mesh, under the strip load (``--cf``: plus the centrifugal load of the undeformed position as a dead load)."""
    import l5tw_t98_core as C98
    import l5tw_t122 as T122
    import tests.support.v2_blade as V
    from aeroelast.core.bc import DirichletCondition, NodalLoad
    from aeroelast.elements import ElementFamily
    from aeroelast.solvers.elasticity.static_nonlinear import StaticNonlinearSolver

    preset, t0 = check_preset(), time.time()
    say = say_from(t0)
    D, spec, cx = T122.context(a.mesh, 2)
    f3 = D.common_load(cx)
    kept = {}
    orig = V.mesh_from_raw
    V.mesh_from_raw = lambda *p, **kw: kept.setdefault("r", orig(*p, **kw))
    try:
        D.set_floor(cx, spec, FLOOR["F1"])
    finally:
        V.mesh_from_raw = orig
    props = kept["r"][1]
    geo = T122.geometry(cx)
    loads, _ = make_loads(cx, geo, f3, ["L0", "L1"])
    f = cx.dof(loads[a.load])
    K, _Ke, free, f_cf = T122.operators(cx)
    if a.cf:
        f = f + f_cf
    del _Ke
    tag = f"{a.mesh}_F1_{a.load}{'_cf' if a.cf else ''}"
    span = tuple(float(x) for x in cx.span)
    s = StaticNonlinearSolver(cx.mesh, {"solver": {"scheme": "newton", "continuation_steps": a.steps, "continuation_max_steps": a.max_steps, "newton_max_it": a.max_it, "diagnostics": True}, "elements": {"element_family": ElementFamily.SHELL, "span_direction": span, "properties": props}})
    s.add_dirichlet_conditions([DirichletCondition(sorted(set(range(cx.n_dof)) - set(free.tolist())), 0.0)])
    s.add_nodal_loads([NodalLoad(list(range(cx.n_dof)), f)])
    states, lines = {}, []
    path = OUT / "fields" / f"nl_{tag}.npz"

    def save(lam, u):
        states[f"{lam:.6f}"] = np.array(u).reshape(-1, cx.dpn)
        np.savez_compressed(path, X=cx.Xc, lin_K=states_lin, **{f"lam_{k}": x for k, x in states.items()})

    track = StepTracker(a.steps)
    u_lin = C98.FactoredSolver(cx.asm, K, free).solve(f)
    states_lin = u_lin.reshape(-1, cx.dpn)
    del K
    say("linear K solution of this load vector stored")
    obs = RustObserver(s.domain._rust, save, a.budget_s, track)
    s.domain._rust = obs

    class Handler(logging.Handler):
        def emit(self, rec):
            m = rec.getMessage()
            lines.append(f"[{time.time() - t0:7.0f}s] {m}")
            say(m)
            if m.startswith("[Newton] lambda="):
                track.accept(float(m.split("lambda=")[1].split()[0]))
                obs.accepted(track.lam)
            elif m.startswith("[Newton] corrector failed"):
                track.fail()

    log = logging.getLogger("aeroelast.solvers.elasticity.static_nonlinear")
    log.setLevel(logging.INFO)
    log.addHandler(Handler())
    say(f"{tag}: {len(free)} free dofs, |f| {np.linalg.norm(f):.4e}")
    status = "FULL LOAD"
    try:
        u = s.solve()
        save(1.0, u)
    except (RuntimeError, BudgetError) as exc:
        status = f"{type(exc).__name__}: {exc}"
    lams = sorted(float(k) for k in states)
    doc = {"tag": tag, "status": status, "lambda_reached": lams[-1] if lams else 0.0, "states": lams, "preset_sha256": preset, "tool_sha256": tool_hashes(), "job": os.environ.get("SLURM_JOB_ID"), "solver_params": s.solver_params, "log": lines, "n_fint": obs.n_fint, "elapsed_s": time.time() - t0}
    if status != "FULL LOAD" and obs.last_u is not None:  # where the last (failing) iterate is out of balance
        r = np.zeros(cx.n_dof)
        lam_try = track.lam + (2.0 if track.spent else 1.0) * track.dlam  # the iterate belongs to the attempt before the last halving when the stop rule fired
        r[free] = (np.asarray(obs._r.assemble_fint(np.ascontiguousarray(obs.last_u), True)) - lam_try * f)[free]
        e = (r.reshape(-1, cx.dpn)[:, :3] ** 2).sum(1)
        k = int(np.argmax(e))
        doc["failing_iterate"] = {"z_of_largest_residual_m": float(geo["z"][k]), "region": str(geo["region"][k]), "share_within_1m": float(e[np.abs(geo["z"] - geo["z"][k]) <= 1.0].sum() / e.sum()), "max_rotation_rad": float(np.abs(obs.last_u.reshape(-1, cx.dpn)[:, 3:]).max())}
    (OUT / f"nl_{tag}.json").write_text(json.dumps(doc, indent=1, default=str) + "\n")
    say(f"saved: {status}; reached {doc['lambda_reached']}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name, fn in (("solve", cmd_solve), ("eig", cmd_eig), ("nl", cmd_nl)):
        s = sub.add_parser(name)
        s.add_argument("--mesh", choices=MESHES, required=True)
        s.set_defaults(fn=fn)
        if name == "solve":
            s.add_argument("--variants", default="base")
            s.add_argument("--pressure", action="store_true")
            s.add_argument("--smoke", action="store_true")
        elif name == "eig":
            s.add_argument("--variant", choices=sorted(FLOOR), default="base")
            s.add_argument("--aero", action="store_true")
            s.add_argument("--nev", type=int, default=14)
        else:
            s.add_argument("--load", choices=("L0", "L1"), required=True)
            s.add_argument("--cf", action="store_true")
            s.add_argument("--steps", type=int, default=40)
            s.add_argument("--max-steps", type=int, default=80)
            s.add_argument("--max-it", type=int, default=15)
            s.add_argument("--budget-s", type=float, default=19800.0)
    a = ap.parse_args(argv)
    if getattr(a, "variants", "base") and any(v not in FLOOR for v in getattr(a, "variants", "base").split(",")):
        raise SystemExit(f"unknown variant in {a.variants}")
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
