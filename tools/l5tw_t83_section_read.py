"""L5 T83 (odd/tasks/l5-two-way.md T78 / T81 follow-up; README logs/l5_twoway/t83/README.md): which read is ADMISSIBLE as "the section twist" -- by physical criteria C1 (rigid-motion exactness),
C2 (mesh convergence) and C3 (purity against a trailing-edge-panel bulge), with no reference value anywhere.  Stored fields only: no solve, no coupled run, no production change.

The definitions, tolerances and gates are the PRE-SET of the README (written before any number); this tool implements them and nothing else::

    # 1. login node, one process per mesh (three fields per mesh: stored, rigid motion, rigid motion + measured panel bulge; reads R1 single ring, R2 +-1 chord average, R3 box_skin, R4 T33 box):
    for t in n20 n30 n15; do scripts/aeroenv.sh env PYTHONPATH=$SCRATCH/tmp/l5_t69/snap/src:$PWD python -u tools/l5tw_t83_section_read.py reads --tag $t; done
    # 2. G2: box_skin re-read on the stored mean field of the production box_skin run 11791379 (implementation closure only)
    scripts/aeroenv.sh env PYTHONPATH=$SCRATCH/tmp/l5_t69/snap/src:$PWD python -u tools/l5tw_t83_section_read.py closure
    # 3. gates G1-G4, then the result (refused with exit 4 when a gate failed or no gate record exists; nothing is written then)
    scripts/aeroenv.sh python -u tools/l5tw_t83_section_read.py gates
    scripts/aeroenv.sh python -u tools/l5tw_t83_section_read.py result

Exit codes: 0 read; 4 a gate failed / no gate record / a stored input missing."""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t81_ring_sampling as T81  # noqa: E402

LOGS = REPO / "logs/l5_twoway"
OUT = LOGS / "t83"
SCRATCH = Path(os.environ.get("SCRATCH", ""))
DEFAULT_SNAP = T81.DEFAULT_SNAP
MESHES = T81.MESHES  # ("n20", "n30", "n15")
STATIONS = (0.6, 0.8, 0.95)
SKEY = [f"{s:g}" for s in STATIONS]  # "0.6" "0.8" "0.95"
THETA_DEG = 2.0  # README 3 C1
TRANSLATION = np.array([0.30, -0.20, 0.50])
TOL = {"c1": 1.0e-6, "c2": 0.05, "c3": 0.02}  # README 3 [deg]
READS = ("single", "avg", "box_skin")  # graded
REPORTED = ("box_t33",)  # ungraded fourth column (the T81 "box")
FIELDS = ("stored", "rigid", "bulge")
BOX_RUN = LOGS / "t68/long_box/means.npz"  # run 11791379: G2 only
RUN_BOX = "11791379"
G2_TOL, G3_TOL, G4_TOL, G1_TOL = 2.0e-3, 1.0e-9, 1.0e-12, 1.0e-9
T73 = LOGS / "t73"
R_MIN_PANEL = 0.7  # r/R from which the analytic profile is printed
BANDS = (("W1", 0.5, 0.7), ("W2", 0.7, 0.875), ("W3", 0.875, 1.0001))


# ---------------------------------------------------------------------------------------------------------------- pure arithmetic
def rigid_field(X, span, theta_deg: float, t, x0, linear: bool = True) -> np.ndarray:
    """Displacement of the rigid motion ``X -> x0 + R (X - x0) + t``, ``R`` a rotation of ``theta_deg`` about ``span``.  ``linear``: the small-rotation field ``t + theta span x (X - x0)`` (C1: the field the shell's
    linear kinematics represents); otherwise the finite rotation (Rodrigues)."""
    X = np.asarray(X, float)
    k = np.asarray(span, float) / np.linalg.norm(span)
    d = X - np.asarray(x0, float)
    th = math.radians(theta_deg)
    if linear:
        return np.asarray(t, float) + th * np.cross(k, d)
    rot = d * math.cos(th) + np.cross(k, d) * math.sin(th) + np.outer(d @ k, k) * (1.0 - math.cos(th))
    return rot - d + np.asarray(t, float)


def rigid_fit_residual(X, U) -> float:
    """Largest component of the residual of the least-squares rigid fit ``U = t + w x (X - c)`` over all nodes [m] (G4: 0 for a rigid field)."""
    X, U = np.asarray(X, float), np.asarray(U, float)
    d = X - X.mean(axis=0)
    n = len(X)
    A = np.zeros((3 * n, 6))
    for k in range(3):
        A[k::3, k] = 1.0
    A[0::3, 4], A[0::3, 5] = d[:, 2], -d[:, 1]
    A[1::3, 5], A[1::3, 3] = d[:, 0], -d[:, 2]
    A[2::3, 3], A[2::3, 4] = d[:, 1], -d[:, 0]
    y = U.reshape(-1)
    sol = np.linalg.lstsq(A, y, rcond=None)[0]
    return float(np.abs(A @ sol - y).max())


def _affine_fit(P, D, w):
    """Weighted LS ``D ~ t + A (P - c)`` over the nodes with ``w > 0``: ``(coef (3, 2), c)`` (rows ``dx, dy, 1``), as ``l5tw_t33_twist_diag.wfit``."""
    keep = w > 0.0
    c = (w[keep] @ P[keep]) / w[keep].sum()
    sw = np.sqrt(w[keep])[:, None]
    coef = np.linalg.lstsq(np.column_stack([P - c, np.ones(len(P))])[keep] * sw, D[keep] * sw, rcond=None)[0]
    return coef, c


def panel_bulge(P, D, w, panel):
    """The trailing-edge-panel bulge of one ring (README 3, C3): the in-plane displacement ``D`` (n, 2) of the ``panel`` nodes minus the weighted affine fit (weights ``w``) of the non-panel nodes, zero on
    the non-panel nodes.  Returns ``(bulge (n, 2), ok)``: ``ok`` False (and a zero bulge) when fewer than three positively weighted non-panel nodes (or a rank-deficient fit) cannot define the fit; no panel: zero, ok."""
    P, D, w, panel = np.asarray(P, float), np.asarray(D, float), np.asarray(w, float), np.asarray(panel, bool)
    out = np.zeros_like(D)
    if not panel.any():
        return out, True
    rest = (~panel) & (w > 0.0)
    if rest.sum() < 3 or np.linalg.matrix_rank(np.column_stack([P[rest] - P[rest].mean(axis=0), np.ones(int(rest.sum()))])) < 3:
        return out, False
    coef, c = _affine_fit(P, D, np.where(rest, w, 0.0))
    pred = np.column_stack([P - c, np.ones(len(P))]) @ coef
    out[panel] = D[panel] - pred[panel]
    return out, True


def bulge_stats(b, w, panel, n) -> dict:
    """Weighted rms of ``|b|`` over the panel nodes and the largest chord-normal component ``|b . n|`` [same unit as ``b``]; zeros without a panel."""
    b, w, panel, n = np.asarray(b, float), np.asarray(w, float), np.asarray(panel, bool), np.asarray(n, float)
    if not panel.any():
        return {"rms": 0.0, "max_normal": 0.0, "n_panel": 0}
    bp, wp = b[panel], w[panel]
    wp = wp if wp.sum() > 0.0 else np.ones(len(bp))
    return {"rms": float(np.sqrt((wp @ (bp**2).sum(axis=1)) / wp.sum())), "max_normal": float(np.abs(bp @ n).max()), "n_panel": int(panel.sum())}


def chord_frame(P):
    """Principal (chord) axis, its in-plane normal and the extent along the chord of a ring's in-plane points ``P`` (n, 2)."""
    c = P - P.mean(axis=0)
    e1 = np.linalg.eigh(np.cov(c.T))[1][:, -1]
    return e1, np.array([-e1[1], e1[0]]), float(np.ptp(c @ e1))


def box_skin_nodes(skin, full, coords, edges, span, borrowed=None):
    """The ``box_skin`` nodes of one strip ring (production rule, README 2 R3): the ``skin`` nodes whose chord fraction on the ``full`` ring (skin plus web-row interiors) lies between the outer shear-web junctions, junctions
    included.  ``borrowed`` is the window of the nearest regular ring, used when the ring has none of its own.  Returns ``(nodes or None, window or None)``: ``None`` nodes without a window or with fewer than three."""
    from aeroelast.solvers.bem.section_contour import box_window_mask, ring_chord_fractions, ring_edge_positions, web_junction_window

    skin, full = np.asarray(skin, dtype=np.intp), np.asarray(full, dtype=np.intp)
    fractions = ring_chord_fractions(np.asarray(coords)[full], span)
    window = web_junction_window(fractions, ring_edge_positions(full, edges))
    if window is None:
        window = borrowed
    if window is None:
        return None, None
    order = np.argsort(full, kind="stable")
    pos = order[np.searchsorted(full[order], skin)]
    keep = skin[box_window_mask(fractions[pos], window)]
    return (keep if len(keep) >= 3 else None), window


def flap_effectiveness(E: float) -> float:
    """Thin-airfoil flap effectiveness ``tau = 1 - (theta_h - sin theta_h) / pi`` of a trailing-edge flap of chord fraction ``E`` (``cos theta_h = 2E - 1``): the equivalent angle of attack per radian of flap angle."""
    E = min(max(float(E), 0.0), 1.0)
    th = math.acos(2.0 * E - 1.0)
    return 1.0 - (th - math.sin(th)) / math.pi


def delta_alpha_eq_deg(E: float, c: float, delta: float, shape: str) -> float:
    """Equivalent angle of attack [deg] of a trailing-edge deflection ``delta`` [m] of a panel of chord fraction ``E`` on a chord ``c`` [m], thin-airfoil zero-lift shift
    ``(1/pi) integral_{theta_h}^{pi} |s| (1 - cos theta) d theta`` of the deflected mean-line slope ``s``: ``rigid`` = constant slope ``delta / L_p``, ``parabola`` = ``y = delta ((x - x_h) / L_p)^2``."""
    if shape not in ("rigid", "parabola"):
        raise ValueError(f"shape must be rigid or parabola, got {shape!r}")
    E = float(E)
    if E <= 0.0 or delta == 0.0:
        return 0.0
    lp, xh = E * c, c * (1.0 - E)
    th = np.linspace(math.acos(2.0 * min(E, 1.0) - 1.0), math.pi, 20001)
    x = 0.5 * c * (1.0 - np.cos(th))
    s = np.full_like(th, abs(delta) / lp) if shape == "rigid" else 2.0 * abs(delta) * np.clip(x - xh, 0.0, None) / lp**2
    return math.degrees(float(np.trapezoid(s * (1.0 - np.cos(th)), th) / math.pi))


def flap_angle_deg(E: float, c: float, delta: float) -> float:
    """Rigid-flap angle [deg] of a tip deflection ``delta`` [m] over the panel length ``L_p = E c`` [m]: ``atan(delta / L_p)`` (0 without a panel or a deflection)."""
    return 0.0 if E <= 0.0 or delta == 0.0 else math.degrees(math.atan(abs(delta) / (E * c)))


def alpha_bound_deg(E: float, c: float, delta: float) -> float:
    """The bound of README 5 at one strip: the larger of the two assumed shapes."""
    return max(delta_alpha_eq_deg(E, c, delta, "rigid"), delta_alpha_eq_deg(E, c, delta, "parabola"))


def weighted_mean(v, w) -> float:
    v, w = np.asarray(v, float), np.asarray(w, float)
    if v.shape != w.shape or w.sum() <= 0.0:
        raise ValueError("weights must match the values and have a positive sum")
    return float((w @ v) / w.sum())


def band_sensitivity(effect: float, increments, weights) -> float:
    """``S = effect / (weighted mean of the fed increment)`` [pp per deg]: the T73 band swap ``effect`` [pp] over the weighted mean twist offset it applied (README 5)."""
    inc, w = np.asarray(increments, float), np.asarray(weights, float)
    if inc.shape != w.shape:
        raise ValueError("increments and weights must have the same shape")
    m = weighted_mean(inc, w)
    if abs(m) < 1.0e-12:
        raise ValueError("a zero mean increment has no sensitivity")
    return float(effect / m)


def judge(name: str, value: float) -> bool:
    """``|value| <= TOL[name]`` (boundary included); a NaN or an infinity never passes; ``KeyError`` for a criterion that is not pre-set."""
    tol = TOL[name]
    return bool(np.isfinite(value) and abs(value) <= tol)


def c2_differences(reads: dict) -> dict:
    """N20 - N30 of a read's station values (first minus second), per station."""
    return {s: reads["n20"][s] - reads["n30"][s] for s in reads["n20"]}


def admissible(r: dict) -> dict:
    """``r`` = ``{"c1": {mesh: [err per station]}, "c2": [N20 - N30 per station], "c3": {mesh: [err per station]}}``: admissible iff every value of the three passes its pre-set tolerance (README 3)."""
    ok = {"c1": all(judge("c1", v) for e in r["c1"].values() for v in e), "c2": all(judge("c2", v) for v in r["c2"]), "c3": all(judge("c3", v) for e in r["c3"].values() for v in e)}
    failed = [k for k in ("c1", "c2", "c3") if not ok[k]]
    return {"admissible": not failed, "failed": failed, **{f"{k}_pass": v for k, v in ok.items()}}


def statement(adm: dict) -> str:
    """The plain admissibility statement of README 3: none, exactly one, or more than one read."""
    names = [k for k, v in adm.items() if v]
    if not names:
        return "NONE of the reads is admissible."
    if len(names) == 1:
        return f"exactly ONE read is admissible: {names[0]}."
    return f"MORE THAN ONE read is admissible: {', '.join(names)}."


# ---------------------------------------------------------------------------------------------------------------- stages that read stored files
def _t33(tag: str | None, snap: Path):
    return T81._t33(tag, snap)


def _ring_geometry_frame(m, T33, skin):
    """Section-plane frame quantities of one strip / physical ring: ``full``, T33 geometry ``g``, window ``win`` (own or borrowed), labels."""
    full = m.full_ring(skin)
    g = T33.ring_geometry(m, full)
    return full, g


def physical_rings(label) -> list[np.ndarray]:
    """Every group of at least three nodes of one ring label (``label >= 0``) at ANY height, ascending label: the production donor set of the ``box_skin`` window borrow (every ring of every strip band of the blade).
    T33 ``Mesh.groups`` keeps only z >= 36.5 m and is not the donor set (G2, strip 11)."""
    label = np.asarray(label)
    idx = np.flatnonzero(label >= 0)
    srt = idx[np.argsort(label[idx], kind="stable")]
    return [np.sort(g) for g in np.split(srt, np.flatnonzero(np.diff(label[srt])) + 1) if len(g) >= 3]


def nearest_window(donors, z: float, borrow: float):
    """The window of the donor nearest to ``z`` (by mean span coordinate) when it lies within ``borrow``, else ``None`` (production ``_init_twist_estimator``)."""
    if not donors:
        return None
    zd, wd = min(donors, key=lambda d: abs(d[0] - z))
    return wd if abs(zd - z) <= borrow else None


def build_box_plan(T33, m) -> dict:
    """R3: the box nodes of every strip (production rule, README 2): donors = the windows of every ring of the blade that has exactly four junctions, by mean span coordinate, borrow within ``BOX_SKIN_WINDOW_BORROW_M``."""
    from aeroelast.solvers.bem.fsi_participant import BOX_SKIN_WINDOW_BORROW_M

    coords, edges, span = m.X, m.st["all_edges"], m.span
    donors = []
    for skin in physical_rings(m.st["ring_label"]):
        _, win = box_skin_nodes(skin, m.full_ring(skin), coords, edges, span)
        if win is not None:
            donors.append((float((coords[skin] @ span).mean()), win))
    boxes, own = [], []
    for ring in m.strip_rings:
        ring = np.asarray(ring, dtype=np.intp)
        box, win_own = None, False
        if len(ring) >= 3:
            full = m.full_ring(ring)
            box, win = box_skin_nodes(ring, full, coords, edges, span)
            win_own = win is not None
            if win is None:
                wd = nearest_window(donors, float((coords[ring] @ span).mean()), BOX_SKIN_WINDOW_BORROW_M)
                if wd is not None:
                    box, _ = box_skin_nodes(ring, full, coords, edges, span, borrowed=wd)
        boxes.append(box)
        own.append(win_own)
    return {"boxes": boxes, "own_window": own, "n_donors": len(donors), "borrow_m": BOX_SKIN_WINDOW_BORROW_M}


def box_skin_profile(rd, m, plan) -> tuple[np.ndarray, list[int], int]:
    """R3 on the current field: the production ``_strip_rotation`` rule: the box read, else the ring read; returns ``(deg per strip, fallback strips (no box), runtime fallbacks (box read None))``."""
    out, fb, rt = np.full(len(m.strip_rings), math.nan), [], 0
    for k, ring in enumerate(m.strip_rings):
        box = plan["boxes"][k]
        if box is None:
            fb.append(k)
            out[k] = rd.deg(rd.skin, ring)
            continue
        v = rd.deg(rd.skin, box)
        if not np.isfinite(v):
            rt += 1
            v = rd.deg(rd.skin, ring)
        out[k] = v
    return out, fb, rt


def field_profiles(T33, m, rd, plan, with_box33: bool) -> dict:
    """The four reads on the 53 strips of the CURRENT field ``m.U`` (``rd`` built on it): R1 single, R2 average over every physical ring of the window, R3 box_skin, R4 T33 box."""
    cols = list(m.strip_cols)
    chord = m.strips[:, cols.index("chord[m]")]
    z_rings = np.array([z for z, _ in m.groups])
    v_rings = np.array([rd.deg(rd.skin, skin) for _, skin in m.groups])
    single = np.array([rd.deg(rd.skin, ring) for ring in m.strip_rings])
    zc = np.array([float(m.Xb[ring, 2].mean()) for ring in m.strip_rings])
    avg, n_used = [], []
    for k in range(len(single)):
        if not T81.window_mask(z_rings, float(zc[k]), float(chord[k])).any():  # strips below the ring map (z < 36.5 m, root): no window, not read (all stations are at r/R >= 0.6)
            avg.append(math.nan), n_used.append(0)
            continue
        a = T81.ring_average(z_rings, v_rings, float(zc[k]), float(chord[k]))
        avg.append(a["mean"]), n_used.append(a["n_used"])
    bs, fb, rt = box_skin_profile(rd, m, plan)
    out = {"single": single.tolist(), "avg": avg, "box_skin": bs.tolist(), "avg_n_used": n_used, "box_skin_fallback_strips": fb, "box_skin_runtime_fallbacks": rt, "n_rings_read": len(z_rings)}
    if with_box33:
        out["box_t33"] = [T33.ring_reads(rd, ring, m.full_ring(ring), float(zc[k]))["box"] for k, ring in enumerate(m.strip_rings)]
    return out


def ring_bulge(T33, m, U, skin, z):
    """The C3 bulge of one physical / strip ring on the field ``U``: ``(B3 (n, 3) at the ``skin`` nodes, panel mask on them, ok, stats-or-None, geometry)``; zero without a junction window."""
    from aeroelast.solvers.bem.section_contour import ring_tributary_lengths, section_plane_axes

    skin = np.asarray(skin, dtype=np.intp)
    full = m.full_ring(skin)
    g = T33.ring_geometry(m, full)
    win = m.window(z, g)
    zero = np.zeros((len(skin), 3))
    if win is None:
        return zero, np.zeros(len(skin), bool), True, None, None
    lab = T33.region_labels(m, full, g, win)
    panel = (lab == "te")[np.searchsorted(full, skin)]
    u_ax, v_ax = section_plane_axes(m.span)
    P = np.column_stack([m.X[skin] @ u_ax, m.X[skin] @ v_ax])
    D = np.column_stack([U[skin] @ u_ax, U[skin] @ v_ax])
    w = ring_tributary_lengths(skin, m.st["skin_edges"], m.X)
    dev, ok = panel_bulge(P, D, w, panel)
    e1, n, extent = chord_frame(P)
    stats = bulge_stats(dev, w, panel, n)
    geo = {"E": float(win[3]), "c_ring": float(np.ptp(g["c"])), "chord_extent_section_plane": extent, "window_own": bool(T33.junction_window(g) is not None)}
    return dev[:, :1] * u_ax + dev[:, 1:] * v_ax, panel, ok, stats, geo


def build_bulge(T33, m, U) -> tuple[np.ndarray, dict]:
    """``B`` (N, 3): the C3 bulge on every physical ring with a window; plus the per-strip statistics of the strip rings (amplitude, E, chord)."""
    B = np.zeros_like(U)
    n_bad = 0
    for z, skin in m.groups:
        b3, _, ok, _, _ = ring_bulge(T33, m, U, skin, z)
        B[skin] = b3
        n_bad += 0 if ok else 1
    strips = []
    for ring in m.strip_rings:
        z = float(m.Xb[ring, 2].mean())
        _, _, ok, st, geo = ring_bulge(T33, m, U, ring, z)
        strips.append({"ok": bool(ok), **(st or {"rms": 0.0, "max_normal": 0.0, "n_panel": 0}), **(geo or {"E": None, "c_ring": None, "window_own": False})})
    return B, {"rings_with_failed_fit": n_bad, "strips": strips}


def cmd_reads(a) -> int:
    T33 = _t33(a.tag, a.snap)
    m = T33.Mesh(a.tag + "r")
    stored = m.U.copy()
    x0 = m.X.mean(axis=0)
    rigid = rigid_field(m.X, m.span, THETA_DEG, TRANSLATION, x0)
    plan = build_box_plan(T33, m)
    B, bstats = build_bulge(T33, m, stored)
    fields = {"stored": stored, "rigid": rigid, "bulge": rigid + B}
    doc = {"tag": a.tag, "run": T81.RUN_ID[a.tag], "means": str(T81.MEANS[a.tag].relative_to(REPO)), "aeroelast": sys.modules["aeroelast"].__file__, "theta_deg": THETA_DEG, "translation_m": TRANSLATION.tolist(),
           "g4_rigid_fit_residual_m": rigid_fit_residual(m.X, rigid), "ref_r": m.ref_r.tolist(), "chord_m": m.strips[:, list(m.strip_cols).index("chord[m]")].tolist(),
           "shell_nodes": int(len(m.X)), "n_physical_rings": len(m.groups), "box_plan": {"n_donors": plan["n_donors"], "own_window_strips": int(sum(plan["own_window"])), "no_box_strips": [k for k, b in enumerate(plan["boxes"]) if b is None]},
           "bulge": bstats, "profiles": {}}
    for name, U in fields.items():
        m.U = U
        rd = T33.Readers(m)
        doc["profiles"][name] = field_profiles(T33, m, rd, plan, with_box33=(name == "stored"))
        print(a.tag, name, "single[39]", doc["profiles"][name]["single"][T81.STRIP], "avg[39]", doc["profiles"][name]["avg"][T81.STRIP], "box_skin[39]", doc["profiles"][name]["box_skin"][T81.STRIP], flush=True)
    m.U = stored
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / f"reads_{a.tag}.json").write_text(json.dumps(doc, indent=1) + "\n")
    return 0


def cmd_closure(a) -> int:
    """G2: R3 on the stored mean field of the production box_skin run vs its own csv-mean strip twist."""
    T33 = _t33("n20", a.snap)
    T33.FIELDS["n20bx"] = ("n20", BOX_RUN)
    m = T33.Mesh("n20bx")
    plan = build_box_plan(T33, m)
    rd = T33.Readers(m)
    bs, fb, rt = box_skin_profile(rd, m, plan)
    csv = m.csv_twist_deg()
    d = bs - csv
    doc = {"run": RUN_BOX, "means": str(BOX_RUN.relative_to(REPO)), "max_abs_deg": float(np.nanmax(np.abs(d))), "worst_strip": int(np.nanargmax(np.abs(d))), "n_strips": len(d), "fallback_strips": fb, "runtime_fallbacks": rt,
           "box_skin_deg": bs.tolist(), "csv_deg": csv.tolist(), "X_vs_t64_max_abs_m": float(np.abs(m.X - np.load(T81.MEANS["n20"])["X"]).max())}
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "closure_box_run.json").write_text(json.dumps(doc, indent=1) + "\n")
    print("closure box_skin vs csv of run", RUN_BOX, "max |d| deg", doc["max_abs_deg"], "worst strip", doc["worst_strip"], "fallback strips", fb)
    return 0


def _j(path: Path) -> dict:
    return json.loads(Path(path).read_text())


def station_values(r_m, profile) -> dict:
    """The station reads of one strip profile (README 2): ``C5.at_rR`` on the rigid twin's ``r_m``, the W1 / W2 / W3 row definition."""
    return {k: float(C5.at_rR(np.asarray(r_m, float), np.asarray(profile, float), s)) for k, s in zip(SKEY, STATIONS, strict=True)}


def cmd_gates(a) -> int:
    g, missing = [], []
    t81 = _j(T81.OUT / "gates.json")
    g.append({"gate": "G1 T81 gates.json all_pass", "value": 0.0 if t81.get("all_pass") else 1.0, "tol": 0.0, "pass": bool(t81.get("all_pass"))})
    prim = _j(T81.OUT / "result.json")["primary"]["per_mesh"]
    for k in MESHES:
        f = a.dir / f"reads_{k}.json"
        if not f.exists():
            missing.append(str(f))
            continue
        d = _j(f)["profiles"]["stored"]
        for key, mine, theirs in (("s", d["single"][T81.STRIP], prim[k]["s"]), ("A", d["avg"][T81.STRIP], prim[k]["A"]), ("b", d["box_t33"][T81.STRIP], prim[k]["b"])):
            g.append(T81.gate_record(f"G1 {k} strip 39 {key}: T83 recomputation vs T81 result.json", mine - theirs, G1_TOL))
        g.append(T81.gate_record(f"G4 {k} rigid field fit residual [m]", _j(f)["g4_rigid_fit_residual_m"], G4_TOL))
    fc = a.dir / "closure_box_run.json"
    if fc.exists():
        c = _j(fc)
        g.append(T81.gate_record(f"G2 box_skin re-read vs csv of run {RUN_BOX}, 53 strips, max [deg] (fallback strips {c['fallback_strips']})", c["max_abs_deg"], G2_TOL))
        g.append(T81.gate_record("G3 X of the box run vs t64 means [m]", c["X_vs_t64_max_abs_m"], G3_TOL))
    else:
        missing.append(str(fc))
    failed = [x["gate"] for x in g if not x["pass"]]
    doc = {"all_pass": not failed and not missing, "failed": failed, "missing_inputs": missing, "gates": g}
    a.dir.mkdir(parents=True, exist_ok=True)
    (a.dir / "gates.json").write_text(json.dumps(doc, indent=1) + "\n")
    for x in g:
        print(("PASS " if x["pass"] else "FAIL ") + f"{x['gate']}: {x['value']:+.3e} (tol {x['tol']:.0e})")
    print("ALL PASS" if doc["all_pass"] else f"NOT ALL PASS: failed {failed}, missing {missing}")
    return 0 if doc["all_pass"] else 4


def evaluate(data: dict, r_m) -> dict:
    """C1, C2, C3 of every read from the per-mesh profile files (``data[mesh]`` = ``reads_<mesh>.json``): station values, errors, kappa, the admissibility of each graded read."""
    st = {k: {f: {r: station_values(r_m, data[k]["profiles"][f][r]) for r in (*READS, *(REPORTED if f == "stored" else ()))} for f in FIELDS} for k in data}
    amp = {}
    for k in data:
        rms = np.array([s["rms"] for s in data[k]["bulge"]["strips"]], float) * 1.0e3  # mm
        rR = np.array(data[k]["ref_r"]) / C5.R_ROTOR
        amp[k] = {"at_station_mm": dict(zip(SKEY, (float(C5.at_rR(np.asarray(r_m, float), rms, s)) for s in STATIONS), strict=True)), "max_over_strips_ge_0.7R_mm": float(rms[rR >= R_MIN_PANEL].max())}
    res = {"station_values": st, "amplitude": amp, "reads": {}}
    for r in READS:
        c1 = {k: [st[k]["rigid"][r][s] - THETA_DEG for s in SKEY] for k in data}
        c3 = {k: [st[k]["bulge"][r][s] - THETA_DEG for s in SKEY] for k in data}
        c2 = [c2_differences({k: st[k]["stored"][r] for k in ("n20", "n30")})[s] for s in SKEY]
        kappa = {k: {s: ((c3[k][i]) / (amp[k]["at_station_mm"][s] / 100.0) if amp[k]["at_station_mm"][s] >= 1.0 else None) for i, s in enumerate(SKEY)} for k in data}
        worst = {k: {s: (None if kappa[k][s] is None else kappa[k][s] * amp[k]["max_over_strips_ge_0.7R_mm"] / 100.0) for s in SKEY} for k in data}
        adm = admissible({"c1": c1, "c2": c2, "c3": c3})
        res["reads"][r] = {"c1_err_deg": c1, "c2_n20_minus_n30_deg": c2, "c3_err_deg": c3, "kappa_deg_per_100mm": kappa, "c3_err_at_max_amplitude_deg": worst, "judgement": adm,
                           "c2_n15_minus_n20": {s: st["n15"]["stored"][r][s] - st["n20"]["stored"][r][s] for s in SKEY} if "n15" in st else None,
                           "c2_n30_minus_n15": {s: st["n30"]["stored"][r][s] - st["n15"]["stored"][r][s] for s in SKEY} if "n15" in st else None,
                           "c1_max_all_strips_deg": {k: float(np.nanmax(np.abs(np.array(data[k]["profiles"]["rigid"][r]) - THETA_DEG))) for k in data}}
    res["diagnostic_strips_0.95R"] = {k: {"strips": [45, 46, 47], "r_over_R": [float(data[k]["ref_r"][i]) / C5.R_ROTOR for i in (45, 46, 47)],
                                          **{r: [data[k]["profiles"]["stored"][r][i] for i in (45, 46, 47)] for r in (*READS, *REPORTED)},
                                          "box_skin_fallback_strips": data[k]["profiles"]["stored"]["box_skin_fallback_strips"]} for k in data}
    res["statement"] = statement({r: res["reads"][r]["judgement"]["admissible"] for r in READS})
    return res


def analytic(data: dict, r_m) -> dict:
    """README 5: thin-airfoil bound per strip (r/R >= 0.7) from the stored-field panel statistics, station values at 0.8 / 0.95, band means, and the T73 sensitivities -> pp of D1-D3."""
    bands, tab = _j(T73 / "bands.json"), _j(T73 / "table.json")
    n20 = np.load(T81.MEANS["n20"])
    cols = list(n20["strip_cols"])
    r_strip, dr_strip = n20["strips"][:, cols.index("r[m]")], n20["strips"][:, cols.index("dr[m]")]
    w_all = r_strip**2 * dr_strip
    sens = {}
    for name, key in (("W1", "twist_W1"), ("W2", "twist_W2"), ("W3", "twist_W3")):
        idx = [i for i, b in enumerate(bands["bands"]["strip_band"]) if b == name and bands["bands"]["valid_strip"][i]]
        inc = np.array([bands["variants"][key]["omega_fed_deg"][i] - bands["bands"]["ours_omega_deg"][i] for i in idx])
        eff = next(r for r in tab["rows"] if r["id"] == name)["effect"]["nodal"]
        sens[name] = {"n_strips": len(idx), "mean_increment_deg_weighted": weighted_mean(inc, w_all[idx]), "effect_D1_pp": eff["D1"], "effect_D3_pp": eff["D3"],
                      "S_D1_pp_per_deg": band_sensitivity(eff["D1"], inc, w_all[idx]), "S_D3_pp_per_deg": band_sensitivity(eff["D3"], inc, w_all[idx])}
    s_max = {d: max(abs(v[f"S_{d}_pp_per_deg"]) for v in sens.values()) for d in ("D1", "D3")}
    out = {"sensitivity": sens, "S_max_abs": s_max, "meshes": {}}
    rR_strip = np.array(bands["bands"]["strip_rR"])
    for k in data:
        strips = data[k]["bulge"]["strips"]
        alpha = np.array([alpha_bound_deg(s["E"], s["c_ring"], s["max_normal"]) if s.get("E") else 0.0 for s in strips])
        a_rigid = np.array([delta_alpha_eq_deg(s["E"], s["c_ring"], s["max_normal"], "rigid") if s.get("E") else 0.0 for s in strips])
        a_par = np.array([delta_alpha_eq_deg(s["E"], s["c_ring"], s["max_normal"], "parabola") if s.get("E") else 0.0 for s in strips])
        alpha_rms = np.array([alpha_bound_deg(s["E"], s["c_ring"], s["rms"]) if s.get("E") else 0.0 for s in strips])  # POST HOC (README 7): the panel rms taken as the tip deflection, a lower bracket
        band = {}
        for name, lo, hi in BANDS[1:]:
            sel = [i for i in range(len(alpha)) if lo <= rR_strip[i] < hi]
            mean_alpha, mean_rms = weighted_mean(alpha[sel], w_all[sel]), weighted_mean(alpha_rms[sel], w_all[sel])
            band[name] = {"n_strips": len(sel), "n_no_window": int(sum(1 for i in sel if not strips[i].get("E"))), "mean_bound_deg": mean_alpha, "max_bound_deg": float(alpha[sel].max()),
                          "dD1_bound_pp": s_max["D1"] * mean_alpha, "dD3_bound_pp": s_max["D3"] * mean_alpha, "posthoc_rms_tip_mean_deg": mean_rms, "posthoc_rms_tip_dD1_pp": s_max["D1"] * mean_rms,
                          "posthoc_rms_tip_dD3_pp": s_max["D3"] * mean_rms}
        at = lambda arr, x: float(C5.at_rR(np.asarray(r_m, float), np.asarray(arr, float), x))  # noqa: E731
        detail = {}
        for lab, x in (("0.8", 0.8), ("0.95", 0.95)):
            E_, c_ = at([q["E"] or math.nan for q in strips], x), at([q["c_ring"] or math.nan for q in strips], x)
            dmax, rms = at([q["max_normal"] for q in strips], x), at([q["rms"] for q in strips], x)
            detail[lab] = {"E": E_, "c_ring_m": c_, "panel_length_m": E_ * c_, "tip_deflection_max_normal_mm": 1e3 * dmax, "panel_rms_mm": 1e3 * rms, "rigid_flap_angle_deg": flap_angle_deg(E_, c_, dmax),
                           "alpha_rigid_deg": delta_alpha_eq_deg(E_, c_, dmax, "rigid"), "alpha_parabola_deg": delta_alpha_eq_deg(E_, c_, dmax, "parabola"), "posthoc_rms_tip_alpha_deg": alpha_bound_deg(E_, c_, rms)}
        out["meshes"][k] = {"alpha_bound_deg": alpha.tolist(), "alpha_rigid_deg": a_rigid.tolist(), "alpha_parabola_deg": a_par.tolist(), "station_bound_deg": {s: float(C5.at_rR(np.asarray(r_m, float), alpha, x)) for s, x in (("0.8", 0.8), ("0.95", 0.95))},
                            "delta_max_normal_mm": {s: float(C5.at_rR(np.asarray(r_m, float), np.array([q["max_normal"] for q in strips]) * 1e3, x)) for s, x in (("0.8", 0.8), ("0.95", 0.95))},
                            "E_at_station": {s: float(C5.at_rR(np.asarray(r_m, float), np.array([q["E"] or math.nan for q in strips]), x)) for s, x in (("0.8", 0.8), ("0.95", 0.95))}, "station_detail": detail, "bands": band}
    return out


def _f(x, nd=4):
    return "n/a" if x is None or (isinstance(x, float) and not np.isfinite(x)) else f"{x:+.{nd}f}"


def render(res: dict, ana: dict) -> str:
    names = ["n20", "n30", "n15"]
    L = ["# L5 T83 RESULT tables (generated by tools/l5tw_t83_section_read.py; definitions README 2-5)\n", "## Station reads on the stored mean fields (deg, mesh sense; row definition `at_rR` on the rigid twin's r_m)\n",
         "| read | station | " + " | ".join(n.upper() for n in names) + " | N20 - N30 | C2 (<= 0.05) |", "|---|---|" + "---|" * (len(names) + 2)]
    for r in (*READS, *REPORTED):
        for s in SKEY:
            v = [res["station_values"][n]["stored"][r][s] for n in names]
            d = v[0] - v[1]
            L.append(f"| {r} | {s} R | " + " | ".join(_f(x) for x in v) + f" | {_f(d)} | " + ("(ungraded)" if r in REPORTED else ("PASS" if judge("c2", d) else "FAIL")) + " |")
    L += ["\n## C1 rigid motion (error = read - 2.0 deg) and C3 purity (error with the measured bulge), deg\n", "| read | mesh | station | C1 err | C1 | C3 err | C3 | panel rms at station [mm] | kappa [deg / 100 mm] |", "|---|---|---|---|---|---|---|---|---|"]
    for r in READS:
        x = res["reads"][r]
        for n in names:
            for i, s in enumerate(SKEY):
                L.append(f"| {r} | {n.upper()} | {s} R | {x['c1_err_deg'][n][i]:+.2e} | {'PASS' if judge('c1', x['c1_err_deg'][n][i]) else 'FAIL'} | {_f(x['c3_err_deg'][n][i], 5)} | "
                         f"{'PASS' if judge('c3', x['c3_err_deg'][n][i]) else 'FAIL'} | {res['amplitude'][n]['at_station_mm'][s]:.2f} | {_f(x['kappa_deg_per_100mm'][n][s], 4)} |")
    L += ["\n## Admissibility (C1 and C3 on all three meshes and stations, C2 on N20 - N30 at the three stations)\n", "| read | C1 | C2 | C3 | admissible | failed |", "|---|---|---|---|---|---|"]
    for r in READS:
        j = res["reads"][r]["judgement"]
        L.append(f"| {r} | {'PASS' if j['c1_pass'] else 'FAIL'} | {'PASS' if j['c2_pass'] else 'FAIL'} | {'PASS' if j['c3_pass'] else 'FAIL'} | {'YES' if j['admissible'] else 'NO'} | {', '.join(j['failed']) or '-'} |")
    L += ["\n## Diagnostic (ungraded): the strips bracketing 0.95 R, stored fields, deg\n", "| mesh | strip (r/R) | single | avg | box_skin | box_t33 |", "|---|---|---|---|---|---|"]
    for n in names:
        d = res["diagnostic_strips_0.95R"][n]
        for i, k in enumerate(d["strips"]):
            L.append(f"| {n.upper()} | {k} ({d['r_over_R'][i]:.3f}) | " + " | ".join(_f(d[r][i]) for r in (*READS, *REPORTED)) + " |")
    L += [f"\n**{res['statement']}**\n", "## Analytic bound (derived, README 5; no pass / fail)\n"]
    for n in names:
        a = ana["meshes"][n]
        L.append(f"* {n.upper()}: chord-normal tip deflection of the panel at 0.8 / 0.95 R {a['delta_max_normal_mm']['0.8']:.1f} / {a['delta_max_normal_mm']['0.95']:.1f} mm, E {a['E_at_station']['0.8']:.3f} / {a['E_at_station']['0.95']:.3f}; "
                 f"equivalent angle of attack bound {a['station_bound_deg']['0.8']:.3f} / {a['station_bound_deg']['0.95']:.3f} deg; bands " + "; ".join(f"{b}: mean {v['mean_bound_deg']:.3f} deg, max {v['max_bound_deg']:.3f}, |dD1| <= {v['dD1_bound_pp']:.3f} pp, |dD3| <= {v['dD3_bound_pp']:.3f} pp" for b, v in a["bands"].items()))
    L += ["\nStation detail from the stored field (N = mesh): panel length L_p = E c, tip deflection (largest chord-normal component of the bulge), rigid-flap angle, the two shape values and, POST HOC (README 7), the panel rms taken as the tip deflection:\n",
          "| mesh | station | E | c_ring [m] | L_p [m] | tip defl. [mm] | panel rms [mm] | flap angle [deg] | alpha rigid [deg] | alpha parabola [deg] | POST HOC alpha (rms as tip) [deg] |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for n in names:
        for s_, d in ana["meshes"][n]["station_detail"].items():
            L.append(f"| {n.upper()} | {s_} R | {d['E']:.3f} | {d['c_ring_m']:.3f} | {d['panel_length_m']:.3f} | {d['tip_deflection_max_normal_mm']:.1f} | {d['panel_rms_mm']:.1f} | {d['rigid_flap_angle_deg']:.2f} | {d['alpha_rigid_deg']:.3f} | {d['alpha_parabola_deg']:.3f} | {d['posthoc_rms_tip_alpha_deg']:.3f} |")
    L.append("\nPOST HOC bracket by band (rms taken as the tip deflection; same S): " + "; ".join(f"{n.upper()} {b}: mean {v['posthoc_rms_tip_mean_deg']:.3f} deg, |dD1| <= {v['posthoc_rms_tip_dD1_pp']:.3f}, |dD3| <= {v['posthoc_rms_tip_dD3_pp']:.3f} pp" for n in names for b, v in ana["meshes"][n]["bands"].items()))
    L.append("\nT73 sensitivities (pp per deg of the r^2 dr-weighted mean twist offset): " + "; ".join(f"{b}: D1 {v['S_D1_pp_per_deg']:+.3f}, D3 {v['S_D3_pp_per_deg']:+.3f}" for b, v in ana["sensitivity"].items()))
    return "\n".join(L) + "\n"


def cmd_result(a) -> int:
    gf = a.dir / "gates.json"
    if not gf.exists():
        print(f"REFUSED: no gate record {gf}; run the `gates` stage first", file=sys.stderr)
        return 4
    gates = _j(gf)
    if not gates.get("all_pass"):
        print(f"REFUSED: gates failed {gates.get('failed')} / missing inputs {gates.get('missing_inputs')}; the numbers they guard are not read", file=sys.stderr)
        return 4
    r_m = np.array(_j(T81.RIGID["n20"])["r_m"])
    data = {k: _j(a.dir / f"reads_{k}.json") for k in MESHES}
    res = evaluate(data, r_m)
    ana = analytic(data, r_m)
    (a.dir / "result.json").write_text(json.dumps({"c1_c2_c3": res, "analytic": ana, "gates": str(gf.relative_to(REPO)) if gf.is_relative_to(REPO) else str(gf)}, indent=1) + "\n")
    text = render(res, ana)
    (a.dir / "result.md").write_text(text)
    print(text)
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("reads")
    r.add_argument("--tag", choices=MESHES, required=True)
    r.add_argument("--snap", type=Path, default=DEFAULT_SNAP)
    r.add_argument("--out", type=Path, default=OUT)
    c = sub.add_parser("closure")
    c.add_argument("--snap", type=Path, default=DEFAULT_SNAP)
    c.add_argument("--out", type=Path, default=OUT)
    for name in ("gates", "result"):
        s = sub.add_parser(name)
        s.add_argument("--dir", type=Path, default=OUT)
    a = ap.parse_args(argv)
    return {"reads": cmd_reads, "closure": cmd_closure, "gates": cmd_gates, "result": cmd_result}[a.cmd](a)


if __name__ == "__main__":
    raise SystemExit(main())
