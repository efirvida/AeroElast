"""L5 T134 (odd/tasks/l5-two-way.md T134, S26, L307; pre-set ``logs/l5_twoway/t134/README.md``): section kinematics of the shell against beam kinematics (U2) and the shell's direct shear centre (U1).

Existing tools are imported and none is edited.  Frame of every number: blade frame, mesh convention (x chordwise, + toward the leading edge; y flap; z span), mm / m / deg.

    u2                    (login)  no twist read: BeamDyn linear rigid-section kinematics at the shell's own cut points against the shell's mean displacement; rigid-fit residual = distortion
    solve --tag n20|n30   (job)    K_eff factorised once; per station unit force / unit torque, introductions R (rigid section) and S (skin, aerodynamic shape); parked K control
    bd                    (job)    the same unit force / unit torque on BeamDyn linear (0R blade)
    u1                    (login)  shear-centre tables from the stored responses
"""

from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(
    os.environ.get("T134_REPO", Path(__file__).resolve().parents[1])
)  # a job runs a copy of this file taken at submission
sys.path.insert(0, str(REPO / "tools"))

SCRATCH = Path(os.environ.get("SCRATCH", ""))
L5 = REPO / "logs/l5_twoway"
OUT = L5 / "t134"
RUNDIR = SCRATCH / "l5_twoway/t134"
T133DIR = SCRATCH / "l5_twoway/t133"
TAGS = ("n20", "n30")
RUN = {
    "n20": SCRATCH / "l5_twoway/t126/cut_n20-11800099",
    "n30": SCRATCH / "l5_twoway/t126/cut_n30-11800097",
}
MEANS = {t: L5 / f"t128/cut_{t}/long/means.npz" for t in TAGS}
BLADE_0R = L5 / "t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat"
R_ROTOR, HUB, PRECONE = 120.97, 3.97, -4.0
U2_STATIONS = (0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95)
U1_STATIONS = (0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)
PARKED_STATIONS = (0.5, 0.8)
LIN_SCALE = 0.01
BD_UNIT = 5000.0  # N and N m of the BeamDyn unit cases
Z_IN_MARGIN = 0.25  # m inboard of the innermost loaded node of the S band


# ---- pure functions (tools/tests/test_l5tw_t134_section.py) -------------------------------------------------------------
def _edges(cells) -> tuple[np.ndarray, np.ndarray]:
    """``(a, b)`` (E, 4) end nodes of the edges of quads / triangles (fourth corner -1: the triangle repeats its first corner and that edge is degenerate)."""
    c = np.asarray(cells, np.int64).reshape(-1, 4)
    cyc = np.where(c < 0, c[:, :1], c)
    return cyc, np.roll(cyc, -1, axis=1)


def _edge_key(a, b, n: int) -> np.ndarray:
    return np.minimum(a, b) * np.int64(n) + np.maximum(a, b)


def junction_edges(cells) -> tuple[np.ndarray, int]:
    """``(sorted keys of the edges shared by three or more elements, key base)``: the skin / web junction lines."""
    a, b = _edges(cells)
    n = int(max(a.max(), b.max())) + 1
    key = _edge_key(a, b, n)[a != b]
    k, cnt = np.unique(key, return_counts=True)
    return k[cnt >= 3], n


def skin_elements(cells, is_skin_node) -> np.ndarray:
    """Mask of the skin elements.  Elements are grouped into sheets (connected through edges shared by exactly two elements; sheets meet only on junction edges); a sheet is a WEB
    when it holds a node that is not a skin (coupling) node, or when every one of its nodes lies on a junction edge (a web one element high between two junction lines)."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    a, b = _edges(cells)
    jk, n = junction_edges(cells)
    key = _edge_key(a, b, n)
    el = np.repeat(np.arange(len(a)), 4)
    ok = ((a != b) & ~np.isin(key, jk)).ravel()
    k, e = key.ravel()[ok], el[ok]
    o = np.argsort(k, kind="stable")
    k, e = k[o], e[o]
    pair = np.flatnonzero(k[1:] == k[:-1])
    _, sheet = connected_components(
        coo_matrix((np.ones(len(pair)), (e[pair], e[pair + 1])), shape=(len(a), len(a))),
        directed=False,
    )
    on_j = np.zeros(n, bool)
    on_j[np.unique(np.concatenate([jk // n, jk % n]))] = True
    skin_node = np.zeros(n, bool)
    skin_node[: len(is_skin_node)] = np.asarray(is_skin_node, bool)[:n]
    web = np.zeros(sheet.max() + 1, bool)
    np.logical_or.at(web, sheet, (~skin_node[a]).any(axis=1))
    all_j = np.ones(sheet.max() + 1, bool)
    np.logical_and.at(all_j, sheet, on_j[a].all(axis=1))
    return ~(web | all_j)[sheet]


def cut_plane(X, cells, z0: float, junctions=None) -> dict:
    """The cut ``z = z0`` of the elements ``cells``: one point per crossed edge (``P = X_a + t (X_b - X_a)``), tributary weight ``w`` (half of each cut segment ending there),
    the segments ``seg`` (m, 2) and the loop ``order`` (``closed`` iff the cut is one closed loop); ``junction`` marks the points on junction edges.  A node on the plane counts as above."""
    X = np.asarray(X, float)
    a, b = _edges(cells)
    da, db = X[a, 2] - z0, X[b, 2] - z0
    crossed = (da < 0.0) != (db < 0.0)
    el = np.flatnonzero(crossed.sum(axis=1) == 2)
    if el.size < 3:
        return {"closed": False, "P": np.zeros((0, 3)), "n_cut_elements": int(el.size)}
    n = len(X)
    idx = np.array([np.flatnonzero(r) for r in crossed[el]])
    ea, eb = a[el[:, None], idx], b[el[:, None], idx]
    key, first, inv = np.unique(
        _edge_key(ea, eb, n).ravel(), return_index=True, return_inverse=True
    )
    seg = inv.reshape(-1, 2)
    pa, pb = ea.ravel()[first], eb.ravel()[first]
    t = (z0 - X[pa, 2]) / (X[pb, 2] - X[pa, 2])
    P = X[pa] + t[:, None] * (X[pb] - X[pa])
    length = np.linalg.norm(P[seg[:, 0]] - P[seg[:, 1]], axis=1)
    w = np.zeros(len(P))
    np.add.at(w, seg.ravel(), np.repeat(0.5 * length, 2))
    order = _loop(seg, len(P))
    jmask = np.zeros(len(P), bool)
    if junctions is not None:
        jk, base = junctions
        jmask = np.isin(_edge_key(pa, pb, base), jk)
    return {
        "a": pa,
        "b": pb,
        "t": t,
        "P": P,
        "w": w,
        "seg": seg,
        "order": order,
        "closed": order is not None,
        "junction": jmask,
        "z": float(z0),
    }


def _loop(seg, n: int) -> np.ndarray | None:
    """The points of a single closed loop in order, or ``None`` (a point not shared by exactly two segments, or more than one loop)."""
    if len(seg) != n or np.any(np.bincount(seg.ravel(), minlength=n) != 2):
        return None
    nb = [[] for _ in range(n)]
    for i, j in seg:
        nb[i].append(j)
        nb[j].append(i)
    order, prev = [0], -1
    while True:
        cur = order[-1]
        nxt = nb[cur][0] if nb[cur][0] != prev else nb[cur][1]
        if nxt == 0:
            break
        order.append(nxt)
        prev = cur
        if len(order) > n:
            return None
    return np.array(order) if len(order) == n else None


def cut_values(cut: dict, U) -> np.ndarray:
    """Nodal values interpolated to the cut points: ``(1 - t) U_a + t U_b``."""
    U = np.asarray(U, float)
    t = cut["t"][:, None]
    return (1.0 - t) * U[cut["a"]] + t * U[cut["b"]]


def section_points(cut: dict) -> dict:
    """Indices into the cut points (README 1): ``te`` / ``le`` (ends of the longest chord; TE = the one of smaller x), ``te1`` / ``te2`` (one and two segments from TE, each side),
    ``corners`` (junction points, the outer two per side), ``box`` (points whose chordwise coordinate lies between the outer junctions), ``s`` (chordwise coordinate from TE, m)."""
    P, order = cut["P"][:, :2], cut["order"]
    d = np.linalg.norm(P[:, None] - P[None], axis=2)
    i, j = np.unravel_index(np.argmax(d), d.shape)
    te, le = (i, j) if P[i, 0] < P[j, 0] else (j, i)
    e = (P[le] - P[te]) / d[te, le]
    s = (P - P[te]) @ e
    h = (P - P[te]) @ np.array([-e[1], e[0]])
    pos = int(np.flatnonzero(order == te)[0])
    ring = lambda k: int(order[(pos + k) % len(order)])  # noqa: E731
    out = {
        "te": int(te),
        "le": int(le),
        "te1": [ring(1), ring(-1)],
        "te2": [ring(2), ring(-2)],
        "s": s,
        "h": h,
        "chord_cut": float(d[te, le]),
    }
    jn = np.flatnonzero(cut["junction"])
    corners = []
    for side in (
        (jn[h[jn] >= np.median(h[jn])], jn[h[jn] < np.median(h[jn])]) if len(jn) >= 4 else ()
    ):
        if len(side) >= 2:
            corners += [int(side[np.argmin(s[side])]), int(side[np.argmax(s[side])])]
    out["corners"] = corners
    out["n_junction_points"] = int(len(jn))
    out["box"] = (
        np.flatnonzero((s >= s[corners].min() - 1e-9) & (s <= s[corners].max() + 1e-9)).tolist()
        if len(corners) == 4
        else []
    )
    return out


def rigid_fit(P, U, w) -> dict:
    """Weighted least-squares rigid in-plane motion ``u = a + theta e_z x (P - c)`` (``c`` = weighted centroid): ``a`` (2,), ``theta`` [rad], ``c`` (2,), ``residual`` (n, 2) = distortion,
    ``rms`` (weighted) and the out-of-plane ``warp`` (n,) = residual of the weighted plane fit of ``u_z``."""
    P, U, w = np.asarray(P, float), np.asarray(U, float), np.asarray(w, float)
    c = (w @ P[:, :2]) / w.sum()
    x, y = (P[:, :2] - c).T
    A = np.zeros((2 * len(P), 3))
    A[0::2, 0], A[1::2, 1], A[0::2, 2], A[1::2, 2] = 1.0, 1.0, -y, x
    ww = np.repeat(w, 2)
    q = np.linalg.solve(A.T @ (ww[:, None] * A), A.T @ (ww * U[:, :2].ravel()))
    res = (U[:, :2].ravel() - A @ q).reshape(-1, 2)
    out = {
        "a": q[:2],
        "theta": float(q[2]),
        "c": c,
        "residual": res,
        "rms": float(np.sqrt((w @ (res**2).sum(axis=1)) / w.sum())),
    }
    if U.shape[1] > 2:
        B = np.column_stack([np.ones(len(P)), x, y])
        qz = np.linalg.solve(B.T @ (w[:, None] * B), B.T @ (w * U[:, 2]))
        out["warp"] = U[:, 2] - B @ qz
    return out


def rigid_at(fit: dict, xy) -> np.ndarray:
    """In-plane displacement of the fitted rigid motion at the point ``xy``; a (n, 2) array gives (n, 2)."""
    d = np.asarray(xy, float) - fit["c"]
    return fit["a"] + fit["theta"] * np.stack([-d[..., 1], d[..., 0]], axis=-1)


def affine_rotation(P, U, w) -> float:
    """Antisymmetric part ``(a21 - a12) / 2`` of the weighted affine fit of the in-plane displacement: the ``flat_cut`` definition (``section_contour.flat_cut_rotation_operator``) [rad]."""
    P, U, w = np.asarray(P, float), np.asarray(U, float), np.asarray(w, float)
    d = P[:, :2] - (w @ P[:, :2]) / w.sum()
    D = np.column_stack([d, np.ones(len(P))])
    coef = np.linalg.solve(
        D.T @ (w[:, None] * D), D.T @ (w[:, None] * U[:, :2])
    )  # rows: d/dx, d/dy, 1; columns: u_x, u_y
    return float(0.5 * (coef[0, 1] - coef[1, 0]))


def wm_to_rotvec(c) -> np.ndarray:
    """Rotation vectors ``phi n`` of Wiener-Milenkovic parameters ``c = 4 tan(phi / 4) n`` (rows)."""
    c = np.asarray(c, float)
    norm = np.linalg.norm(c, axis=1)
    safe = np.where(norm > 0.0, norm, 1.0)
    return c * (np.where(norm > 0.0, 4.0 * np.arctan(norm / 4.0) / safe, 1.0))[:, None]


class BeamAxis:
    """Rigid-section kinematics of a beam (README 1): axis points ``axis`` (n, 3), translations ``u`` and rotation vectors ``theta`` at the stations ``z`` (strictly increasing),
    cubic splines in ``z``.  ``displacement(P) = u(s) + theta(s) x (P - a(s))`` with ``a(s)`` the foot of ``P`` on the axis (``(P - a) . t = 0``)."""

    def __init__(self, z, axis, u, theta):
        from scipy.interpolate import CubicSpline

        self._a, self._u, self._th = (
            CubicSpline(np.asarray(z, float), np.asarray(v, float)) for v in (axis, u, theta)
        )
        self._zr = (float(z[0]), float(z[-1]))

    def foot_z(self, P) -> float:
        P = np.asarray(P, float)
        s = float(np.clip(P[2], *self._zr))
        for _ in range(20):
            t = self._a(s, 1)
            step = float((P - self._a(s)) @ t / (t @ t))
            s = float(np.clip(s + step, *self._zr))
            if abs(step) < 1e-13:
                break
        return s

    def at(self, s: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        return self._a(s), self._u(s), self._th(s)

    def displacement(self, P) -> np.ndarray:
        P = np.asarray(P, float)
        s = self.foot_z(P)
        return self._u(s) + np.cross(self._th(s), P - self._a(s))


def rigid_loads(P, w, kind: str) -> np.ndarray:
    """Cut-point forces (n, 3) of the rigid-section introduction R (README 3): ``force`` = unit +y through the weighted centroid, ``f_i = w_i e_y / sum(w)``;
    ``torque`` = unit couple about +z, ``f_i = w_i e_z x (P_i - c) / sum(w |P - c|^2)``.  The work-conjugates of :func:`rigid_fit`."""
    P, w = np.asarray(P, float), np.asarray(w, float)
    f = np.zeros((len(P), 3))
    if kind == "force":
        f[:, 1] = w / w.sum()
    elif kind == "torque":
        d = P[:, :2] - (w @ P[:, :2]) / w.sum()
        f[:, 0], f[:, 1] = -w * d[:, 1], w * d[:, 0]
        f /= w @ (d**2).sum(axis=1)
    else:
        raise ValueError(kind)
    return f


def to_nodes(cut: dict, f_points, n_nodes: int) -> np.ndarray:
    """Cut-point forces to the end nodes of their edges, ``(1 - t, t)``: force and moment are conserved exactly (the point lies on the edge)."""
    f = np.asarray(f_points, float)
    out = np.zeros((n_nodes, 3))
    np.add.at(out, cut["a"], (1.0 - cut["t"])[:, None] * f)
    np.add.at(out, cut["b"], cut["t"][:, None] * f)
    return out


def resultant(X, f, ref) -> tuple[np.ndarray, np.ndarray]:
    """Force resultant and moment about ``ref`` of the forces ``f`` at the positions ``X``."""
    X, f = np.asarray(X, float), np.asarray(f, float)
    return f.sum(axis=0), np.cross(X - np.asarray(ref, float), f).sum(axis=0)


def line_of_action(X, f, ref) -> float:
    """Chordwise position (x from ``ref``, + toward the leading edge) of the line of action of a flap force: ``M_z / F_y``."""
    F, M = resultant(X, f, ref)
    return float(M[2] / F[1])


def shear_centre_position(x_applied: float, theta_f: float, theta_t: float) -> float:
    """README 3: ``x_sc = x_applied - theta_F / theta_T`` (twist per unit flap force applied at ``x_applied`` over twist per unit torque); + toward the leading edge."""
    if theta_t == 0.0:
        raise ValueError("zero twist per unit torque")
    return float(x_applied - theta_f / theta_t)


def weighted_sc(z, x_sc, gj) -> np.ndarray:
    """Compliance-weighted mean of the shear-centre line inboard of every ``z``: ``int_0^z (x_sc / GJ) / int_0^z (1 / GJ)`` (trapezoid); the first value is the local one."""
    z, x_sc, c = np.asarray(z, float), np.asarray(x_sc, float), 1.0 / np.asarray(gj, float)
    cum = lambda v: np.concatenate([[0.0], np.cumsum(0.5 * (v[1:] + v[:-1]) * np.diff(z))])  # noqa: E731
    num, den = cum(x_sc * c), cum(c)
    return np.concatenate([[x_sc[0]], num[1:] / den[1:]])


def band_sc(x_applied: float, theta_f, theta_t) -> float:
    """Band-local shear centre from the twist increments between two read sections inboard of the load: ``x_applied - d theta_F / d theta_T``."""
    return shear_centre_position(
        x_applied, float(theta_f[1] - theta_f[0]), float(theta_t[1] - theta_t[0])
    )


# ---- data (login and job) -----------------------------------------------------------------------------------------------
def _j(p) -> dict:
    return json.loads(Path(p).read_text())


def _w(p: Path, doc) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(
        json.dumps(
            doc, indent=1, default=lambda v: v.tolist() if hasattr(v, "tolist") else float(v)
        )
        + "\n"
    )


def _stamper():
    t0 = time.time()
    return lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)


def station_z(rr: float) -> float:
    return rr * R_ROTOR - HUB


def load_shell(tag: str) -> dict:
    """Blade-frame geometry and mean field of one mesh: ``Xb``, ``Ub`` (mean displacement), ``cells`` (E, 4; -1 pads a triangle), ``skin`` (element mask), ``junctions``,
    ``is_skin_node``, the rotor-frame ``X`` and the strips table.  Connectivity from ``results/60/fields.vtu`` (its points minus its ``U``) matched to ``means.npz`` by coordinates."""
    import meshio

    import l5tw_t5d_core as C5D
    from l5tw_t133_split import _match

    mz = np.load(MEANS[tag])
    X = np.asarray(mz["X"], float)
    m = meshio.read(RUN[tag] / "results/60/fields.vtu")
    to = _match(
        np.asarray(m.points, float) - np.asarray(m.point_data["U"], float), X
    )  # the file stores the deformed positions X + U
    cells = []
    for blk in m.cells:
        d = to[np.asarray(blk.data)]
        if blk.type == "quad":
            cells.append(d)
        elif blk.type == "triangle":
            cells.append(np.column_stack([d, -np.ones(len(d), np.int64)]))
        else:
            raise SystemExit(f"unexpected cell type {blk.type}")
    cells = np.vstack(cells)
    lz = np.load(T133DIR / tag / "loads.npz")
    is_skin = np.zeros(len(X), bool)
    is_skin[_match(lz["X"], X)] = True
    return {
        "X": X,
        "Xb": C5D.to_blade_frame_points(X, PRECONE, (0.0, 0.0, -HUB)),
        "Ub": C5D.to_blade_frame_vectors(mz["U"], PRECONE),
        "cells": cells,
        "skin": skin_elements(cells, is_skin),
        "junctions": junction_edges(cells),
        "is_skin_node": is_skin,
        "strips": np.asarray(lz["strips"], float),
        "ref_r": np.asarray(lz["ref_r"], float),
    }


def chord_at(sh: dict, rr: float) -> float:
    return float(np.interp(rr * R_ROTOR, sh["strips"][:, 0], sh["strips"][:, 2]))


def bd_case(case: Path) -> dict:
    """One stored BeamDyn case re-read (no run): output points ``qp`` (BD frame), translations ``td`` and rotation vectors ``rv`` (BD root frame)."""
    import twist_p1 as tp

    primary = (case / "bd_primary.dat").read_text()
    kp = tp.read_keypoints(primary)
    deck = tp.Deck(kp[:, :3], case / "IEA-15-240-RWT_BeamDyn_blade.dat", kp[:, 3])
    names, data = tp.read_out(case / "bd_driver.out")
    td, rd = tp.node_fields(names, tp.pick_row(data, True), len(deck.eta))
    return {
        "qp": deck.qp.copy(),
        "td": td,
        "rv": wm_to_rotvec(rd),
        "rdzr_deg": np.degrees(tp.wm_z_angle(rd[:, 2])),
    }


def bd_linear(base: dict, loaded: dict, scale: float) -> BeamAxis:
    """BeamDyn linear at full load as a :class:`BeamAxis` in the blade frame, mesh convention: ``base + (loaded - base) / scale`` on translations and rotation vectors."""
    import twist_p1 as tp

    if not np.array_equal(base["qp"], loaded["qp"]):
        raise SystemExit("output points differ between the BeamDyn cases")
    m = tp.MESH_TO_BD
    u = base["td"] + (loaded["td"] - base["td"]) / scale
    th = base["rv"] + (loaded["rv"] - base["rv"]) / scale
    return BeamAxis(base["qp"][:, 2], base["qp"] @ m, u @ m, th @ m)


def stored_reads(tag: str, rr: float) -> dict:
    """The stored reads of the mean field (``logs/l5_twoway/t130/<tag>/field.json``, per strip, mesh sense, deg) interpolated in r to a station."""
    d = _j(L5 / f"t130/{tag}/field.json")
    r = np.asarray(d["ref_r"], float)
    return {
        k: float(np.interp(rr * R_ROTOR, r, v)) for k, v in d["profiles_mesh_sense_deg"].items()
    }


# ---- U2 (login; no twist read, no solve) --------------------------------------------------------------------------------
def u2_station(sh: dict, beam: BeamAxis, rr: float, U=None) -> dict:
    """README 1 at one station: (i) shell minus beam kinematics at the box, (ii) the rigid-fit residuals (distortion), and the rotations of the four fits on the same cut."""
    z0, chord = station_z(rr), chord_at(sh, rr)
    cut = cut_plane(sh["Xb"], sh["cells"][sh["skin"]], z0, sh["junctions"])
    if not cut["closed"]:
        return {"r_R": rr, "z": z0, "read": False, "why": "the skin cut is not one closed loop"}
    pts = section_points(cut)
    if len(pts["corners"]) != 4:
        return {
            "r_R": rr,
            "z": z0,
            "read": False,
            "why": f"{pts['n_junction_points']} junction points on the cut",
        }
    P, w = cut["P"], cut["w"]
    u = cut_values(cut, sh["Ub"] if U is None else U)
    ub = np.array([beam.displacement(p) for p in P])
    d = u - ub
    box, cor = np.array(pts["box"]), np.array(pts["corners"])
    axis = beam.at(beam.foot_z(np.array([0.0, 0.0, z0])))[0]
    fit_d = rigid_fit(P[box], d[box], w[box])
    fa, fb = rigid_fit(P, u, w), rigid_fit(P[box], u[box], w[box])
    res_b = u[:, :2] - rigid_at(fb, P[:, :2])  # every point relative to the rigid box
    mm = lambda v: float(1e3 * np.linalg.norm(v))  # noqa: E731
    named = {
        "corner_max": cor,
        "le": [pts["le"]],
        "te": [pts["te"]],
        "te1": pts["te1"],
        "te2": pts["te2"],
    }
    dist = {
        k: {
            "fit_all_mm": max(mm(fa["residual"][i]) for i in ix),
            "rel_box_mm": max(mm(res_b[i]) for i in ix),
            "warp_all_mm": max(abs(1e3 * fa["warp"][i]) for i in ix),
        }
        for k, ix in named.items()
    }
    for v in dist.values():
        v["fit_all_deg"], v["rel_box_deg"] = (
            float(np.degrees(v[k] * 1e-3 / chord)) for k in ("fit_all_mm", "rel_box_mm")
        )
    return {
        "r_R": rr,
        "z": z0,
        "read": True,
        "chord": chord,
        "chord_cut": pts["chord_cut"],
        "n_points": len(P),
        "n_box": len(box),
        "contour_m": float(w.sum()),
        "corner_xy_from_axis": (P[cor, :2] - axis[:2]).tolist(),
        "i": {
            "corner_d_mm": (1e3 * d[cor]).tolist(),
            "corner_mean_mm": (1e3 * d[cor].mean(axis=0)).tolist(),
            "corner_max_mm": max(mm(v) for v in d[cor]),
            "fit_translation_at_axis_mm": (1e3 * rigid_at(fit_d, axis[:2])).tolist(),
            "fit_rotation_deg": float(np.degrees(fit_d["theta"])),
            "fit_residual_corner_max_mm": max(mm(v) for v in fit_d["residual"][np.isin(box, cor)]),
            "shell_at_axis_m": rigid_at(fb, axis[:2]).tolist(),
            "beam_at_axis_m": beam.at(beam.foot_z(np.array([0.0, 0.0, z0])))[1].tolist(),
        },
        "ii": dist
        | {
            "rms_all_mm": 1e3 * fa["rms"],
            "rms_box_mm": 1e3 * fb["rms"],
            "box_corner_in_box_fit_mm": max(mm(v) for v in fb["residual"][np.isin(box, cor)]),
        },
        "rot_deg": {
            "rigid_all": float(np.degrees(fa["theta"])),
            "rigid_box": float(np.degrees(fb["theta"])),
            "affine_all": float(np.degrees(affine_rotation(P, u, w))),
            "affine_box": float(np.degrees(affine_rotation(P[box], u[box], w[box]))),
        },
    }


def t133_static_total(tag: str, sh: dict) -> np.ndarray:
    """T133's static total field (``K_eff u = f``) on the node order of ``sh``, blade frame (control C-U2c)."""
    import l5tw_t5d_core as C5D
    from l5tw_t133_split import _match

    fz = np.load(T133DIR / tag / "u_fields.npz")
    return C5D.to_blade_frame_vectors(
        np.asarray(fz["total"], float)[_match(sh["X"], fz["X"]), :3], PRECONE
    )


def cmd_u2(a) -> int:
    stamp, doc = _stamper(), {}
    for tag in a.tags:
        sh = load_shell(tag)
        stamp(
            f"{tag}: {len(sh['Xb'])} nodes, {len(sh['cells'])} elements, {int(sh['skin'].sum())} skin, {len(sh['junctions'][0])} junction edges"
        )
        bd = T133DIR / tag / "bd"
        base, loaded = bd_case(bd / "up4_noload"), bd_case(bd / "up4_total")
        stored_z = np.asarray(_j(L5 / f"t133/{tag}/bd.json")["z"], float)
        if not np.allclose(base["qp"][:, 2], stored_z, atol=1e-9):
            raise SystemExit("the re-read BeamDyn output points are not those of T133")
        beam = bd_linear(base, loaded, LIN_SCALE)
        u_static = t133_static_total(tag, sh)
        rows = []
        for rr in U2_STATIONS:
            row = u2_station(sh, beam, rr)
            if row["read"]:
                alt = u2_station(sh, beam, rr, U=u_static)
                row["C_U2c_static_minus_mean_mm"] = {
                    "i_corner_max": alt["i"]["corner_max_mm"] - row["i"]["corner_max_mm"],
                    "ii_te_fit_all": alt["ii"]["te"]["fit_all_mm"] - row["ii"]["te"]["fit_all_mm"],
                    "ii_corner_rel_box": alt["ii"]["corner_max"]["rel_box_mm"]
                    - row["ii"]["corner_max"]["rel_box_mm"],
                }
                st = stored_reads(tag, rr)
                rot = row["rot_deg"]
                spread = st["box_skin"] - st["flat_cut"]
                term = rot["affine_box"] - rot["affine_all"]
                row["reads"] = {
                    "stored": st,
                    "C_U2a_affine_all_minus_stored_flat_cut": rot["affine_all"] - st["flat_cut"],
                    "stored_box_minus_cut": spread,
                    "stored_ring_minus_cut": st["ring"] - st["flat_cut"],
                    "distortion_term_affine_box_minus_all": term,
                    "rigid_box_minus_rigid_all": rot["rigid_box"] - rot["rigid_all"],
                    "share": term / spread if abs(spread) > 1e-12 else None,
                    "remainder": spread - term,
                }
            rows.append(row)
            stamp(
                f"{tag} {rr}: read {row['read']}"
                + (
                    f" corners {row['i']['corner_max_mm']:.2f} mm, TE fit-all {row['ii']['te']['fit_all_mm']:.2f} mm"
                    if row["read"]
                    else f" ({row['why']})"
                )
            )
        doc[tag] = rows
    _w(OUT / "u2.json", doc)
    (OUT / "u2_tables.md").write_text(render_u2(doc))
    stamp(f"wrote {OUT / 'u2.json'} and u2_tables.md")
    return 0


def render_u2(doc: dict) -> str:
    f = lambda v, n=2: "-" if v is None else f"{v:+.{n}f}"  # noqa: E731
    out = [
        "# T134 U2 tables (blade frame: x toward the leading edge, y flap, z span; mm, deg; mean field of the coupled run; BeamDyn linear 0R)\n"
    ]
    for tag, rows in doc.items():
        out.append(
            f"\n## {tag}: (i) shell minus beam kinematics at the box corners; rigid motion fitted to the difference on the box points\n"
        )
        out.append(
            "| r/R | corner mean dx, dy, dz [mm] | corner max [mm] | fit dx, dy at the axis [mm] | fit rotation [deg] | corner residual of that fit [mm] | shell / beam flap at the axis [m] |"
        )
        out.append("|---|---|---|---|---|---|---|")
        for r in rows:
            if not r["read"]:
                out.append(f"| {r['r_R']} | not read: {r['why']} | | | | | |")
                continue
            i = r["i"]
            out.append(
                f"| {r['r_R']} | {', '.join(f(v) for v in i['corner_mean_mm'])} | {i['corner_max_mm']:.2f} | {', '.join(f(v) for v in i['fit_translation_at_axis_mm'])} | {f(i['fit_rotation_deg'], 3)} | {i['fit_residual_corner_max_mm']:.2f} | {i['shell_at_axis_m'][1]:.4f} / {i['beam_at_axis_m'][1]:.4f} |"
            )
        out.append(
            f"\n## {tag}: (ii) distortion = residual of ONE rigid in-plane motion; mm (deg = residual / chord)\n"
        )
        out.append(
            "| r/R | chord | fit ALL skin: corners, LE, TE, TE1, TE2 | rms all | relative to the rigid BOX: corners, LE, TE, TE1, TE2 | rms box | warp (all) max corner / TE |"
        )
        out.append("|---|---|---|---|---|---|---|")
        for r in rows:
            if not r["read"]:
                continue
            d, keys = r["ii"], ("corner_max", "le", "te", "te1", "te2")
            out.append(
                f"| {r['r_R']} | {r['chord']:.2f} | {' / '.join(f'{d[k]["fit_all_mm"]:.2f}' for k in keys)} ({d['te']['fit_all_deg']:.3f} deg at TE) | {d['rms_all_mm']:.2f} | "
                f"{' / '.join(f'{d[k]["rel_box_mm"]:.2f}' for k in keys)} ({d['te']['rel_box_deg']:.3f} deg at TE) | {d['rms_box_mm']:.3f} | {d['corner_max']['warp_all_mm']:.2f} / {d['te']['warp_all_mm']:.2f} |"
            )
        out.append(f"\n## {tag}: rotations on the same cut and the stored reads [deg]\n")
        out.append(
            "| r/R | rigid all | rigid box | affine all | affine box | stored flat_cut / box_skin / ring | C-U2a | stored box - cut | distortion term | share | remainder | C-U2c [mm] |"
        )
        out.append("|---|---|---|---|---|---|---|---|---|---|---|---|")
        for r in rows:
            if not r["read"]:
                continue
            q, s, c = r["rot_deg"], r["reads"], r["C_U2c_static_minus_mean_mm"]
            out.append(
                f"| {r['r_R']} | {f(q['rigid_all'], 3)} | {f(q['rigid_box'], 3)} | {f(q['affine_all'], 3)} | {f(q['affine_box'], 3)} | {f(s['stored']['flat_cut'], 3)} / {f(s['stored']['box_skin'], 3)} / {f(s['stored']['ring'], 3)} | "
                f"{f(s['C_U2a_affine_all_minus_stored_flat_cut'], 3)} | {f(s['stored_box_minus_cut'], 3)} | {f(s['distortion_term_affine_box_minus_all'], 3)} | {f(s['share'])} | {f(s['remainder'], 3)} | {max(abs(v) for v in c.values()):.3f} |"
            )
    return "\n".join(out) + "\n"


def cmd_u2comp(a) -> int:
    """Addendum 3 (post hoc): the displacement relative to the rigid box per load component of T133's static fields."""
    import l5tw_t5d_core as C5D
    from l5tw_t133_split import COMPONENTS, _match

    doc = {}
    for tag in a.tags:
        sh = load_shell(tag)
        fz = np.load(T133DIR / tag / "u_fields.npz")
        to = _match(sh["X"], fz["X"])
        fields = {
            k: C5D.to_blade_frame_vectors(np.asarray(fz[k], float)[to, :3], PRECONE)
            for k in (*COMPONENTS, "total")
        }
        rows = []
        for rr in U2_STATIONS:
            cut = cut_plane(sh["Xb"], sh["cells"][sh["skin"]], station_z(rr), sh["junctions"])
            pts = section_points(cut)
            box, P, w = np.array(pts["box"]), cut["P"], cut["w"]
            row, acc = {"r_R": rr}, 0.0
            for k, U in fields.items():
                u = cut_values(cut, U)
                fb = rigid_fit(P[box], u[box], w[box])
                rel = u[:, :2] - rigid_at(fb, P[:, :2])
                acc = acc + (rel if k != "total" else -rel)
                j = int(np.argmax(np.linalg.norm(rel, axis=1)))
                row[k] = {
                    "te_rel_box_mm": (1e3 * rel[pts["te"]]).tolist(), "max_rel_box_mm": (1e3 * rel[j]).tolist(), "max_at_s_over_chord": float(pts["s"][j] / pts["chord_cut"]),
                    "max_side": "suction" if pts["h"][j] >= 0 else "pressure", "rigid_box_deg": float(np.degrees(fb["theta"])),
                    "affine_all_deg": float(np.degrees(affine_rotation(P, u, w))), "rigid_all_deg": float(np.degrees(rigid_fit(P, u, w)["theta"])),
                }  # fmt: skip
            row["superposition_residual_mm"] = float(1e3 * np.abs(acc).max())
            rows.append(row)
        doc[tag] = rows
    _w(OUT / "u2_components.json", doc)
    lines = [
        "# T134 addendum 3 (post hoc): displacement relative to the rigid box per load component (T133 static fields); mm, blade frame (x, y)\n"
    ]
    for tag, rows in doc.items():
        lines += [
            f"\n## {tag}\n",
            "| r/R | component | TE rel. box (x, y) | largest rel. box (x, y) at s/c, side | rigid box [deg] | affine all skin [deg] |",
            "|---|---|---|---|---|---|",
        ]
        for r in rows:
            for k in ("F", "E", "M", "C", "total"):
                c = r[k]
                lines.append(f"| {r['r_R']} | {k} | {c['te_rel_box_mm'][0]:+.1f}, {c['te_rel_box_mm'][1]:+.1f} | {c['max_rel_box_mm'][0]:+.1f}, {c['max_rel_box_mm'][1]:+.1f} at {c['max_at_s_over_chord']:.2f}, {c['max_side']} | {c['rigid_box_deg']:+.3f} | {c['affine_all_deg']:+.3f} |")  # fmt: skip
        lines.append(
            f"\nsuperposition residual, max over stations: {max(r['superposition_residual_mm'] for r in rows):.2e} mm"
        )
    (OUT / "u2_components.md").write_text("\n".join(lines) + "\n")
    print(f"wrote {OUT / 'u2_components.md'}")
    return 0


# ---- U1, step solve (job) -----------------------------------------------------------------------------------------------
def band_loads(sh: dict, lz: dict, rr: float) -> dict:
    """Addendum 2: the production nodal loads (blade frame, node order of ``sh``) on the nodes of the span band of the strip nearest the station: ``F`` (component F) and ``M`` (component M)."""
    import l5tw_t5d_core as C5D
    from l5tw_t133_split import _match

    r = np.asarray(lz["ref_r"], float)
    edges = np.concatenate([[r[0] - 1.0], 0.5 * (r[1:] + r[:-1]), [r[-1] + 1.0]])
    k = int(np.argmin(np.abs(r - rr * R_ROTOR)))
    to = _match(lz["X"], sh["X"])
    zr = sh["Xb"][to, 2] + HUB
    m = (zr >= edges[k]) & (zr < edges[k + 1])
    out = {
        "strip": k,
        "strip_r": float(r[k]),
        "band": [float(edges[k]), float(edges[k + 1])],
        "n_nodes": int(m.sum()),
    }
    for c in ("F", "M"):
        f = np.zeros((len(sh["X"]), 3))
        f[to[m]] = C5D.to_blade_frame_vectors(np.asarray(lz[c], float)[m], PRECONE)
        f[:, 2] = (
            0.0  # in-section parts (the components are in-section already; this removes round-off only)
        )
        out[c] = f
    loaded = np.flatnonzero((np.abs(out["F"]) + np.abs(out["M"])).sum(axis=1) > 0.0)
    out["z_in"] = float(sh["Xb"][loaded, 2].min() - Z_IN_MARGIN)
    out["z_range"] = [float(sh["Xb"][loaded, 2].min()), float(sh["Xb"][loaded, 2].max())]
    return out


def station_cases(sh: dict, lz: dict, beam_axis, rr: float) -> tuple[dict, dict]:
    """The four unit load cases of one station (README 3, addendum 2), nodal, blade frame: ``R_F``, ``R_T``, ``S_F``, ``S_T``, and their exact resultants about the reference axis at the station."""
    z0 = station_z(rr)
    ref = np.array([*beam_axis(z0)[:2], z0])
    cut = cut_plane(sh["Xb"], sh["cells"][sh["skin"]], z0, sh["junctions"])
    if not cut["closed"]:
        raise SystemExit(f"the skin cut at {rr} R is not one closed loop")
    band = band_loads(sh, lz, rr)
    n = len(sh["Xb"])
    cases = {
        k: to_nodes(cut, rigid_loads(cut["P"], cut["w"], kind), n)
        for k, kind in (("R_F", "force"), ("R_T", "torque"))
    }
    Fs, _ = resultant(sh["Xb"], band["F"], ref)
    _, Ms = resultant(sh["Xb"], band["M"], ref)
    cases["S_F"], cases["S_T"] = band["F"] / Fs[1], band["M"] / Ms[2]
    info = {
        "r_R": rr,
        "z_st": z0,
        "ref_axis_xy": ref[:2].tolist(),
        "z_in": band["z_in"],
        "band": {k: band[k] for k in ("strip", "strip_r", "band", "n_nodes", "z_range")},
    }
    info["band"] |= {"F_flap_resultant_N": float(Fs[1]), "M_torque_resultant_Nm": float(Ms[2])}
    for k, f in cases.items():
        F, M = resultant(sh["Xb"], f, ref)
        info[k] = {
            "force": F.tolist(),
            "moment_about_axis": M.tolist(),
            "x_applied": float(M[2] / F[1]) if k.endswith("_F") else None,
        }
    return cases, info


def cmd_solve(a) -> int:
    import l5tw_t68_span as SP

    for m in ("aeroelast", "_aeroelast"):
        SP.import_proof(m, a.snap_src)
    import scipy.sparse as sp

    import l5_oneway_bd_parity as bp
    import l5tw_t5d_core as C5D
    import l5tw_t5d_cross as X5
    import l5tw_t98_core as C98
    from l5tw_t133_split import _match, backward_error, solid_system

    stamp, tag = _stamper(), a.tag
    print(
        "env overrides that reach the mesher:",
        {k: v for k, v in os.environ.items() if k.startswith(("V2_BLADE", "GMSH", "MESH"))},
        flush=True,
    )
    sh = load_shell(tag)
    lz = {
        k: np.asarray(v)
        for k, v in np.load(T133DIR / tag / "loads.npz").items()
        if k != "strip_cols"
    }
    kp = bp.ref_axis_mesh  # reference axis in the mesh blade frame from BeamDyn's key points
    import twist_p1 as tp

    kp_bd = tp.read_keypoints((T133DIR / tag / "bd/up4_noload/bd_primary.dat").read_text())[:, :3]
    axis = lambda z: kp(kp_bd, np.array([z]))[0]  # noqa: E731
    cases, info = {}, {}
    for rr in U1_STATIONS:
        c, info[str(rr)] = station_cases(sh, lz, axis, rr)
        cases |= {f"{rr}_{k}": v for k, v in c.items()}
        i = info[str(rr)]
        stamp(
            f"{rr} R loads: R_F {np.round(i['R_F']['force'], 12).tolist()} x {i['R_F']['x_applied']:+.4f}; R_T Mz {i['R_T']['moment_about_axis'][2]:.12f} |F| {np.linalg.norm(i['R_T']['force']):.1e}; "
            f"S_F {np.round(i['S_F']['force'], 4).tolist()} x {i['S_F']['x_applied']:+.4f}; S_T Mz {i['S_T']['moment_about_axis'][2]:.6f} F {np.round(i['S_T']['force'], 6).tolist()}; band {i['band']}"
        )
    mesh, asm, sinfo = solid_system(RUN[tag], stamp)
    js = _match(sh["X"], np.asarray(mesh.coords_array, float))
    dpn, n_dof = asm.dofs_per_node, asm.dofs_count
    K, free, _f_cf = X5.rotating_system(asm, mesh, bp)
    stamp(f"K_eff = K + K_G + K_SP assembled: {n_dof} dofs, {len(free)} free")
    rot = C5D.cone_rotation(PRECONE)

    def run(solver, Kmat, f_blade) -> tuple[np.ndarray, float]:
        f = np.zeros(n_dof)
        f3 = np.asarray(f_blade, float) @ rot.T  # blade frame -> rotor frame
        for d in range(3):
            f[js * dpn + d] = f3[:, d]
        u = solver.solve(f)
        return C5D.to_blade_frame_vectors(u.reshape(-1, dpn)[js, :3], PRECONE), backward_error(
            Kmat, free, u, f
        )

    fields, berr = {}, {}
    solver = C98.FactoredSolver(asm, K, free)
    stamp("K_eff factorised")
    for k, f in cases.items():
        fields[k], berr[k] = run(solver, K, f)
    stamp(f"{len(cases)} solves on K_eff; worst backward error {max(berr.values()):.2e}")
    del solver
    r, c, v = asm._rust.assemble_k()
    K0 = sp.coo_matrix(
        (np.asarray(v), (np.asarray(r), np.asarray(c))), shape=(n_dof, n_dof)
    ).tocsr()
    solver0 = C98.FactoredSolver(asm, K0, free)
    stamp("parked K factorised")
    for rr in PARKED_STATIONS:
        for k in ("R_F", "R_T", "S_F", "S_T"):
            fields[f"parked_{rr}_{k}"], berr[f"parked_{rr}_{k}"] = run(
                solver0, K0, cases[f"{rr}_{k}"]
            )
    stamp(f"parked solves; worst backward error {max(berr.values()):.2e}")
    RUNDIR.joinpath(tag).mkdir(parents=True, exist_ok=True)
    np.savez_compressed(RUNDIR / tag / "u1_fields.npz", X=sh["X"], **fields)
    _w(
        OUT / tag / "u1_solve.json",
        {
            "job": os.environ.get("SLURM_JOB_ID"),
            "solid": sinfo
            | {
                "n_dof": int(n_dof),
                "n_free": int(len(free)),
                "operator": "K + K_G + K_SP (l5tw_t5d_cross.rotating_system); parked control: K alone",
            },
            "loads": info,
            "backward_error": berr,
        },
    )
    stamp(f"wrote {RUNDIR / tag / 'u1_fields.npz'} and {OUT / tag / 'u1_solve.json'}")
    return 0


# ---- U1, step bd (job): the same unit cases on BeamDyn linear ----------------------------------------------------------
def cmd_bd(a) -> int:
    import l5tw_t53_bd as B
    import l7c_cone_beamdyn as L7C

    stamp = _stamper()
    B.SONATA = BLADE_0R.resolve()
    if (B.PRECONE, B.HUB, B.R_ROTOR) != (PRECONE, HUB, R_ROTOR):
        raise SystemExit("constants of l5tw_t53_bd changed")
    h = B.harness()
    kp = np.asarray(h["kp_bd"], float)
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))])
    order = int(a.order)
    eta_n = L7C.gll_eta(order)
    z_n = np.interp(eta_n, arc / arc[-1], kp[:, 2])
    work = RUNDIR / "bd"
    work.mkdir(parents=True, exist_ok=True)
    base = B.bd_run_full(h, work, "up4_noload", None)
    z = base["z"]
    doc = {"config": {"blade": str(B.SONATA), "order": order, "unit": BD_UNIT, "omega": B.OMEGA, "up_deg": B.UP, "job": os.environ.get("SLURM_JOB_ID")}, "z": z.tolist(),
           "gll_eta": eta_n.tolist(), "gll_z": z_n.tolist(), "base_rdzr_deg": B.angles(base)["rdzr"].tolist(), "cases": {}}  # fmt: skip
    for rr in U1_STATIONS:
        j = int(np.flatnonzero(z_n >= station_z(rr) - 1e-9)[0])
        for kind, col in (("F", 1), ("T", 6)):
            row = np.zeros((1, 7))
            row[0, 0], row[0, col] = eta_n[j], BD_UNIT
            got = B.bd_run_full(h, work, f"up4_{rr}_{kind}", row)
            if not np.array_equal(got["z"], z):
                raise SystemExit("quadrature points differ between runs")
            doc["cases"][f"{rr}_{kind}"] = {"node": j, "node_eta": float(eta_n[j]), "node_z": float(z_n[j]),
                                            "rdzr_per_unit_deg": ((B.angles(got)["rdzr"] - B.angles(base)["rdzr"]) / BD_UNIT).tolist(),
                                            "rv_per_unit": ((wm_to_rotvec(got["rd"]) - wm_to_rotvec(base["rd"])) / BD_UNIT).tolist(),
                                            "td_per_unit": ((got["td"] - base["td"]) / BD_UNIT).tolist()}  # fmt: skip
        stamp(f"{rr} R: GLL node {j} at z {z_n[j]:.3f} (station {station_z(rr):.3f})")
    _w(OUT / "u1_bd.json", doc)
    stamp(f"wrote {OUT / 'u1_bd.json'}")
    return 0


# ---- U1 table (login) ---------------------------------------------------------------------------------------------------
def sonata_sc() -> dict:
    """The 0R 6x6 shear-centre line in blade-frame x (+ toward the leading edge) at BeamDyn's stations: local ``x_sc = -S[5,0] / S[5,5]`` and its compliance-weighted mean inboard of every z (README 3)."""
    import twist_p1 as tp
    from l5tw_t133_split import parse_bd_blade, shear_centre

    eta, K = parse_bd_blade(BLADE_0R)
    kp = tp.read_keypoints((T133DIR / "n20/bd/up4_noload/bd_primary.dat").read_text())[:, :3]
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))])
    z = np.interp(eta, arc / arc[-1], kp[:, 2])
    sc = [shear_centre(k) for k in K]
    x_loc, gj = np.array([-c["y_sc"] for c in sc]), np.array([c["GJ_eff"] for c in sc])
    zf = np.linspace(
        z[0], z[-1], 4001
    )  # K is linear between stations in BeamDyn; x_sc and 1 / GJ are interpolated here, a fine grid for the integral
    xf, gf = np.interp(zf, z, x_loc), np.interp(zf, z, gj)
    return {"z": zf, "local": xf, "weighted": weighted_sc(zf, xf, gf), "gj": gf}


def cut_rotations(sh: dict, z0: float, U) -> dict:
    """Rigid-fit rotation about z [rad] of a field on the cut ``z0``: box points and all skin points."""
    cut = cut_plane(sh["Xb"], sh["cells"][sh["skin"]], z0, sh["junctions"])
    pts = section_points(cut) if cut["closed"] else {"corners": []}
    if len(pts["corners"]) != 4:
        return {"box": float("nan"), "all": float("nan")}
    u, box = cut_values(cut, U), np.array(pts["box"])
    return {
        "box": rigid_fit(cut["P"][box], u[box], cut["w"][box])["theta"],
        "all": rigid_fit(cut["P"], u, cut["w"])["theta"],
    }


def u1_tag(tag: str, son: dict, bd: dict) -> dict:
    from scipy.interpolate import CubicSpline

    sh, sol = load_shell(tag), _j(OUT / tag / "u1_solve.json")
    fz = np.load(RUNDIR / tag / "u1_fields.npz")
    if np.abs(fz["X"] - sh["X"]).max() > 1e-9:
        raise SystemExit("u1_fields.npz is not on the node order of means.npz")
    zb = np.asarray(bd["z"], float)
    bd_th = lambda key, z: float(
        CubicSpline(zb, np.radians(bd["cases"][key]["rdzr_per_unit_deg"]))(z)
    )  # noqa: E731
    rows = []
    for rr in U1_STATIONS:
        info = sol["loads"][str(rr)]
        z_st, z_in = info["z_st"], info["z_in"]
        row = {
            "r_R": rr,
            "z_st": z_st,
            "z_in": z_in,
            "x_applied": {k: info[k]["x_applied"] for k in ("R_F", "S_F")},
            "S_T_net_force": info["S_T"]["force"][:2],
            "band": info["band"],
        }
        th = {f"{pre}{k}@{name}": cut_rotations(sh, z, fz[f"{pre}{rr}_{k}"]) for pre in ("", "parked_") if f"{pre}{rr}_R_F" in fz.files for k in ("R_F", "R_T", "S_F", "S_T") for name, z in (("st", z_st), ("in", z_in))}  # fmt: skip
        row["theta_rad_per_unit"] = th
        sc = {}
        for pre in ("", "parked_"):
            if f"{pre}R_F@st" not in th:
                continue
            for name in ("st", "in"):
                for read in ("box", "all"):
                    g = lambda k: th[f"{pre}{k}@{name}"][read]  # noqa: B023, E731
                    sc[f"{pre}R@{name}:{read}"] = shear_centre_position(
                        info["R_F"]["x_applied"], g("R_F"), g("R_T")
                    )
                    sc[f"{pre}S@{name}:{read}"] = shear_centre_position(
                        info["S_F"]["x_applied"], g("S_F"), g("S_T")
                    )
                    sc[f"{pre}Smixed@{name}:{read}"] = shear_centre_position(
                        info["S_F"]["x_applied"], g("S_F"), g("R_T")
                    )
        row["x_sc"] = sc
        row["torsion_S_over_R"] = {
            f"{name}:{read}": th[f"S_T@{name}"][read] / th[f"R_T@{name}"][read]
            for name in ("st", "in")
            for read in ("box", "all")
        }
        row["sonata"] = {
            f"{k}@{name}": float(np.interp(z, son["z"], son[k]))
            for k in ("local", "weighted")
            for name, z in (("st", z_st), ("in", z_in))
        }
        row["beamdyn"] = {
            name: shear_centre_position(0.0, bd_th(f"{rr}_F", z), bd_th(f"{rr}_T", z))
            for name, z in (("st", z_st), ("in", z_in))
        }
        row["beamdyn_theta_T_rad_per_Nm"] = {
            name: bd_th(f"{rr}_T", z) for name, z in (("st", z_st), ("in", z_in))
        }
        row["beamdyn_node_z"] = bd["cases"][f"{rr}_F"]["node_z"]
        rows.append(row)
    # declared secondary: band-local values from the twist increments between consecutive read stations, load at 0.9 R (R introduction; box read; BeamDyn; 6x6)
    top = U1_STATIONS[-1]
    info = sol["loads"][str(top)]
    zs = [station_z(r) for r in U1_STATIONS]
    tf = [cut_rotations(sh, z, fz[f"{top}_R_F"]) for z in zs]
    tt = [cut_rotations(sh, z, fz[f"{top}_R_T"]) for z in zs]
    sf = [cut_rotations(sh, z, fz[f"{top}_S_F"]) for z in zs[:-1]]
    st_ = [cut_rotations(sh, z, fz[f"{top}_S_T"]) for z in zs[:-1]]
    bands = []
    for i in range(len(zs) - 1):
        b = {"band": [U1_STATIONS[i], U1_STATIONS[i + 1]]}
        for read in ("box", "all"):
            b[f"R:{read}"] = band_sc(
                info["R_F"]["x_applied"],
                [tf[i][read], tf[i + 1][read]],
                [tt[i][read], tt[i + 1][read]],
            )
            if i + 1 < len(sf):
                b[f"S:{read}"] = band_sc(
                    info["S_F"]["x_applied"],
                    [sf[i][read], sf[i + 1][read]],
                    [st_[i][read], st_[i + 1][read]],
                )
            b[f"GJ_ratio_shell_over_bd:{read}"] = (
                bd_th(f"{top}_T", zs[i + 1]) - bd_th(f"{top}_T", zs[i])
            ) / (tt[i + 1][read] - tt[i][read])
        b["beamdyn"] = band_sc(
            0.0,
            [bd_th(f"{top}_F", zs[i]), bd_th(f"{top}_F", zs[i + 1])],
            [bd_th(f"{top}_T", zs[i]), bd_th(f"{top}_T", zs[i + 1])],
        )
        m = (son["z"] >= zs[i]) & (son["z"] <= zs[i + 1])
        b["sonata_weighted_in_band"] = float(
            np.trapezoid(son["local"][m] / son["gj"][m], son["z"][m])
            / np.trapezoid(1.0 / son["gj"][m], son["z"][m])
        )
        bands.append(b)
    return {
        "stations": rows,
        "bands_load_at_0.9R": bands,
        "solid": sol["solid"],
        "backward_error_max": max(sol["backward_error"].values()),
        "job": sol["job"],
    }


def cmd_u1(a) -> int:
    son, bd = sonata_sc(), _j(OUT / "u1_bd.json")
    doc = {tag: u1_tag(tag, son, bd) for tag in a.tags}
    _w(OUT / "u1.json", doc)
    (OUT / "u1_tables.md").write_text(render_u1(doc))
    print(f"wrote {OUT / 'u1.json'} and u1_tables.md")
    return 0


def lever_fit(e, lever) -> dict:
    """Addendum 4: least squares of ``e_k = x_sc - b L_k``: the shear centre with the bend-twist part removed, ``b`` [m per m of lever] and the largest residual."""
    e, lever = np.asarray(e, float), np.asarray(lever, float)
    A = np.column_stack([np.ones(len(e)), -lever])
    q = np.linalg.lstsq(A, e, rcond=None)[0]
    return {
        "x_sc": float(q[0]),
        "b": float(q[1]),
        "residual_max": float(np.abs(e - A @ q).max()),
        "n": len(e),
        "e": e.tolist(),
        "lever": lever.tolist(),
    }


def cmd_u1bt(a) -> int:
    """Addendum 4 (post hoc): shear centre and bend-twist slope per band from the dependence of the band's twist increments on the load station.  The first band runs from the root (zero rotation) to the first station."""
    from scipy.interpolate import CubicSpline

    bd = _j(OUT / "u1_bd.json")
    zb = np.asarray(bd["z"], float)
    zs = [0.0, *(station_z(r) for r in U1_STATIONS)]  # read sections; index 0 = the clamped root
    name = [0.0, *U1_STATIONS]
    n = len(U1_STATIONS)
    mid = lambda j: 0.5 * (zs[j] + zs[j + 1])  # noqa: E731
    bd_th = lambda key, z: (
        float(CubicSpline(zb, np.radians(bd["cases"][key]["rdzr_per_unit_deg"]))(z))
        if z > 0.0
        else 0.0
    )  # noqa: E731
    doc = {"beamdyn": []}
    for j in range(
        n - 1
    ):  # band (j, j + 1); loads at the stations k >= j (0-based station index); k = j is the load on the band's outer edge
        ks = list(range(j, n))
        e = [
            -(bd_th(f"{U1_STATIONS[k]}_F", zs[j + 1]) - bd_th(f"{U1_STATIONS[k]}_F", zs[j]))
            / (bd_th(f"{U1_STATIONS[k]}_T", zs[j + 1]) - bd_th(f"{U1_STATIONS[k]}_T", zs[j]))
            for k in ks
        ]
        doc["beamdyn"].append(
            {"band": [name[j], name[j + 1]]}
            | lever_fit(e, [bd["cases"][f"{U1_STATIONS[k]}_F"]["node_z"] - mid(j) for k in ks])
        )
        doc["beamdyn"][-1]["dtheta_T_mean"] = float(
            np.mean(
                [
                    bd_th(f"{U1_STATIONS[k]}_T", zs[j + 1]) - bd_th(f"{U1_STATIONS[k]}_T", zs[j])
                    for k in ks
                ]
            )
        )
    zero = {"box": 0.0, "all": 0.0}
    for tag in a.tags:
        sh, sol = load_shell(tag), _j(OUT / tag / "u1_solve.json")
        fz = np.load(RUNDIR / tag / "u1_fields.npz")
        th = {
            f"{pre}{r}_{c}": [zero, *(cut_rotations(sh, z, fz[f"{pre}{r}_{c}"]) for z in zs[1:])]
            for pre in ("", "parked_")
            for r in U1_STATIONS
            for c in ("R_F", "R_T")
            if f"{pre}{r}_{c}" in fz.files
        }
        u2 = {r["r_R"]: r for r in _j(OUT / "u2.json")[tag]}
        rows = []
        for j in range(n - 1):
            row = {"band": [name[j], name[j + 1]]}
            for pre, ks in (
                ("", list(range(j, n))),
                ("parked_", [k for k in range(j, n) if U1_STATIONS[k] in PARKED_STATIONS]),
            ):
                for read in ("box", "all"):
                    if len(ks) < 2:
                        continue
                    dt = [
                        th[f"{pre}{U1_STATIONS[k]}_R_T"][j + 1][read]
                        - th[f"{pre}{U1_STATIONS[k]}_R_T"][j][read]
                        for k in ks
                    ]
                    df = [
                        th[f"{pre}{U1_STATIONS[k]}_R_F"][j + 1][read]
                        - th[f"{pre}{U1_STATIONS[k]}_R_F"][j][read]
                        for k in ks
                    ]
                    e = [
                        sol["loads"][str(U1_STATIONS[k])]["R_F"]["x_applied"] - f_ / t_
                        for k, f_, t_ in zip(ks, df, dt, strict=True)
                    ]
                    lev = [zs[k + 1] - mid(j) for k in ks]
                    row[f"{pre}{read}"] = lever_fit(e, lev) | {
                        "dtheta_T_spread_rel": float(np.ptp(dt) / abs(np.mean(dt))),
                        "edge_load_included": ks[0] == j,
                    }
                    if len(ks) > 2 and not pre:  # without the load on the band's own outer edge
                        row[f"{read}_without_edge_load"] = lever_fit(e[1:], lev[1:]) | {
                            "dtheta_T_spread_rel": float(np.ptp(dt[1:]) / abs(np.mean(dt[1:]))),
                            "dtheta_T_mean": float(np.mean(dt[1:])),
                        }
            if j > 0:
                xc = [
                    float(np.mean([c[0] for c in u2[name[q]]["corner_xy_from_axis"]]))
                    for q in (j, j + 1)
                ]
                row["box_centre_x_from_axis"], row["box_centre_slope"] = (
                    xc,
                    (xc[1] - xc[0]) / (zs[j + 1] - zs[j]),
                )
            else:
                row["box_centre_slope"] = float("nan")
            rows.append(row)
        doc[tag] = rows
    _w(OUT / "u1_bendtwist.json", doc)
    f = lambda v, n=3: f"{v:+.{n}f}"  # noqa: E731
    lines = [
        "# T134 addendum 4 (post hoc): per band, e_k = x_applied - d theta_F / d theta_T against the lever of the load; e = x_sc - b L (x_sc m, + toward the leading edge; b m/m)\n"
    ]
    lines += [
        "\n## BeamDyn linear (control)\n",
        "| band | x_sc | b | max residual m | n loads |",
        "|---|---|---|---|---|",
    ]
    lines += [
        f"| {r['band'][0]} - {r['band'][1]} | {f(r['x_sc'])} | {f(r['b'], 5)} | {r['residual_max']:.4f} | {r['n']} |"
        for r in doc["beamdyn"]
    ]
    for tag in a.tags:
        lines += [f"\n## {tag} (R introduction; K_eff)\n", "| band | box: x_sc | b | max residual | spread of d theta_T | all skin: x_sc | b | box without the edge load: x_sc | b | parked box: x_sc | b | x_sc(box) - BeamDyn | b(box) - b(BeamDyn) | without the edge load: x_sc - BeamDyn | b - b(BeamDyn) | max residual | spread of d theta_T | box centre slope s | parked fit holds an edge load |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]  # fmt: skip
        for r, c in zip(doc[tag], doc["beamdyn"], strict=True):
            w_, pk = r.get("box_without_edge_load"), r.get("parked_box")
            lines.append(
                f"| {r['band'][0]} - {r['band'][1]} | {f(r['box']['x_sc'])} | {f(r['box']['b'], 5)} | {r['box']['residual_max']:.4f} | {r['box']['dtheta_T_spread_rel']:.1e} | {f(r['all']['x_sc'])} | {f(r['all']['b'], 5)} | "
                f"{f(w_['x_sc']) if w_ else '-'} | {f(w_['b'], 5) if w_ else '-'} | {f(pk['x_sc']) if pk else '-'} | {f(pk['b'], 5) if pk else '-'} | {f(r['box']['x_sc'] - c['x_sc'])} | {f(r['box']['b'] - c['b'], 5)} | "
                + (
                    f"{f(w_['x_sc'] - c['x_sc'])} | {f(w_['b'] - c['b'], 5)} | {w_['residual_max']:.4f} | {w_['dtheta_T_spread_rel']:.1e}"
                    if w_
                    else "- | - | - | -"
                )
                + f" | {f(r['box_centre_slope'], 5)} | {'yes' if pk and pk['edge_load_included'] else 'no' if pk else '-'} |"
            )
    (OUT / "u1_bendtwist.md").write_text("\n".join(lines) + "\n")
    print(f"wrote {OUT / 'u1_bendtwist.md'}")
    return 0


def cmd_u1check(a) -> int:
    """Addendum 7 (post hoc): do the fitted band shear centre, lever slope and torsional compliance reproduce the twist increments under T133's real flap-force component?"""
    import l5tw_t5d_core as C5D
    from scipy.interpolate import CubicSpline

    import l5_oneway_bd_parity as bp
    import twist_p1 as tp
    from l5tw_t133_split import _match

    bt = _j(OUT / "u1_bendtwist.json")
    kp_bd = tp.read_keypoints((T133DIR / "n20/bd/up4_noload/bd_primary.dat").read_text())[:, :3]
    doc = {}
    for tag in a.tags:
        sh = load_shell(tag)
        lz = np.load(T133DIR / tag / "loads.npz")
        to = _match(lz["X"], sh["X"])
        Xf, Ff = sh["Xb"][to], C5D.to_blade_frame_vectors(np.asarray(lz["F"], float), PRECONE)
        fz = np.load(T133DIR / tag / "u_fields.npz")
        UF = C5D.to_blade_frame_vectors(
            np.asarray(fz["F"], float)[_match(sh["X"], fz["X"]), :3], PRECONE
        )
        b133 = _j(L5 / f"t133/{tag}/bd.json")
        bd_F = CubicSpline(
            np.asarray(b133["z"], float), np.radians(b133["increments"]["F"]["rdzr"])
        )
        rows = []
        for r, c in zip(bt[tag], bt["beamdyn"], strict=True):
            w = r.get("box_without_edge_load")
            if r["band"][0] < 0.3 or w is None:
                continue
            z0, z1 = station_z(r["band"][0]), station_z(r["band"][1])
            zm = 0.5 * (z0 + z1)
            ax = bp.ref_axis_mesh(kp_bd, np.array([zm]))[0]
            m = Xf[:, 2] > zm
            fy, arm, lev = Ff[m, 1], Xf[m, 0] - ax[0], Xf[m, 2] - zm
            model = lambda q, cc: float(cc * np.sum(fy * ((arm - q["x_sc"]) + q["b"] * lev)))  # noqa: E731
            sh_act = cut_rotations(sh, z1, UF)["box"] - cut_rotations(sh, z0, UF)["box"]
            bd_act = float(bd_F(z1) - bd_F(z0))
            sh_mod, bd_mod = model(w, w["dtheta_T_mean"]), model(c, c["dtheta_T_mean"])
            step1 = model(
                {"x_sc": w["x_sc"], "b": c["b"]}, c["dtheta_T_mean"]
            )  # BeamDyn with the shell's shear centre
            step2 = model(w, c["dtheta_T_mean"])  # ... and the shell's lever slope
            deg = lambda v: float(np.degrees(v))  # noqa: E731
            rows.append({
                "band": r["band"], "shear_force_N": float(fy.sum()), "flap_moment_Nm": float(fy @ lev), "F_arm_m": float(fy @ arm / fy.sum()),
                "shell_actual_deg": deg(sh_act), "shell_model_deg": deg(sh_mod), "beamdyn_actual_deg": deg(bd_act), "beamdyn_model_deg": deg(bd_mod),
                "d_actual_deg": deg(sh_act - bd_act), "d_model_deg": deg(sh_mod - bd_mod),
                "part_shear_centre_deg": deg(step1 - bd_mod), "part_lever_slope_deg": deg(step2 - step1), "part_compliance_deg": deg(sh_mod - step2),
            })  # fmt: skip
        doc[tag] = rows
    _w(OUT / "u1_check.json", doc)
    f = lambda v: f"{v:+.4f}"  # noqa: E731
    lines = [
        "# T134 addendum 7 (post hoc): twist increments per band under T133's flap-force component F; actual against the band model (x_sc, b, c); deg, mesh sense\n"
    ]
    for tag, rows in doc.items():
        lines += [f"\n## {tag}\n", "| band | shell actual | shell model | BeamDyn actual | BeamDyn model | d actual | d model | part: shear centre | part: lever slope b | part: compliance | F arm m | shear force kN | flap moment kN m |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]  # fmt: skip
        for r in rows:
            lines.append(
                f"| {r['band'][0]} - {r['band'][1]} | {f(r['shell_actual_deg'])} | {f(r['shell_model_deg'])} | {f(r['beamdyn_actual_deg'])} | {f(r['beamdyn_model_deg'])} | {f(r['d_actual_deg'])} | {f(r['d_model_deg'])} | "
                f"{f(r['part_shear_centre_deg'])} | {f(r['part_lever_slope_deg'])} | {f(r['part_compliance_deg'])} | {r['F_arm_m']:+.3f} | {r['shear_force_N'] / 1e3:.1f} | {r['flap_moment_Nm'] / 1e3:.0f} |"
            )
    (OUT / "u1_check.md").write_text("\n".join(lines) + "\n")
    print(f"wrote {OUT / 'u1_check.md'}")
    return 0


def render_u1(doc: dict) -> str:
    f = lambda v, n=3: "-" if v is None or not np.isfinite(v) else f"{v:+.{n}f}"  # noqa: E731
    out = [
        "# T134 U1 tables: shear centre x_sc [m] from the reference axis, + toward the leading edge; x_sc = x_applied - theta_F / theta_T (rigid-fit rotation about z of the named support)\n",
        "Operator K_eff = K + K_G + K_SP (7.56 rpm). R = rigid-section introduction on the cut at the station; S = production nodal loads of the span band (addendum 2).",
        "`st` = read on the cut at the station; `in` = read on the cut 0.25 m inboard of the S band. The method is cumulative: compare with BeamDyn (same method) and the 6x6 weighted mean.\n",
    ]
    for tag, d in doc.items():
        out.append(
            f"\n## {tag} (job {d['job']}; worst backward error {d['backward_error_max']:.1e})\n"
        )
        out.append(
            "| r/R | x_applied R / S | x_sc(R) st: box / all | x_sc(S) st: box / all | x_sc(R) in: box / all | x_sc(S) in: box / all | S mixed in: box | BeamDyn st / in | 6x6 weighted st / in | 6x6 local st |"
        )
        out.append("|---|---|---|---|---|---|---|---|---|---|")
        for r in d["stations"]:
            x, a = r["x_sc"], r["x_applied"]
            out.append(
                f"| {r['r_R']} | {f(a['R_F'])} / {f(a['S_F'])} | {f(x['R@st:box'])} / {f(x['R@st:all'])} | {f(x['S@st:box'])} / {f(x['S@st:all'])} | {f(x['R@in:box'])} / {f(x['R@in:all'])} | {f(x['S@in:box'])} / {f(x['S@in:all'])} | "
                f"{f(x['Smixed@in:box'])} | {f(r['beamdyn']['st'])} / {f(r['beamdyn']['in'])} | {f(r['sonata']['weighted@st'])} / {f(r['sonata']['weighted@in'])} | {f(r['sonata']['local@st'])} |"
            )
        out.append(f"\n### {tag}: differences [m] and the torsion response\n")
        out.append(
            "| r/R | R - BeamDyn (in, box) | R - BeamDyn (st, box) | S - R (in, box) | S - R (st, box) | S - R (in, all) | BeamDyn - 6x6 weighted (st) | twist per unit torque S / R (in, box) | shell R / BeamDyn twist per unit torque (st, box) |"
        )
        out.append("|---|---|---|---|---|---|---|---|---|")
        for r in d["stations"]:
            x = r["x_sc"]
            ratio = r["theta_rad_per_unit"]["R_T@st"]["box"] / r["beamdyn_theta_T_rad_per_Nm"]["st"]
            out.append(
                f"| {r['r_R']} | {f(x['R@in:box'] - r['beamdyn']['in'])} | {f(x['R@st:box'] - r['beamdyn']['st'])} | {f(x['S@in:box'] - x['R@in:box'])} | {f(x['S@st:box'] - x['R@st:box'])} | {f(x['S@in:all'] - x['R@in:all'])} | "
                f"{f(r['beamdyn']['st'] - r['sonata']['weighted@st'])} | {r['torsion_S_over_R']['in:box']:.4f} | {ratio:.4f} |"
            )
        out.append(f"\n### {tag}: parked K control (x_sc with K alone minus with K_eff) [m]\n")
        out.append("| r/R | R st box | R in box | S in box | R st all |")
        out.append("|---|---|---|---|---|")
        for r in d["stations"]:
            x = r["x_sc"]
            if "parked_R@st:box" in x:
                out.append(
                    f"| {r['r_R']} | "
                    + " | ".join(
                        f(x[f"parked_{k}"] - x[k], 4)
                        for k in ("R@st:box", "R@in:box", "S@in:box", "R@st:all")
                    )
                    + " |"
                )
        out.append(
            f"\n### {tag}: band-local values from twist increments, load at 0.9 R (declared secondary) [m]\n"
        )
        out.append(
            "| band | R box | R all | S box | BeamDyn | 6x6 weighted in the band | R box - BeamDyn | S box - R box | GJ shell / BeamDyn (box) |"
        )
        out.append("|---|---|---|---|---|---|---|---|---|")
        for b in d["bands_load_at_0.9R"]:
            sb = b.get("S:box")
            out.append(
                f"| {b['band'][0]} - {b['band'][1]} | {f(b['R:box'])} | {f(b['R:all'])} | {f(sb)} | {f(b['beamdyn'])} | {f(b['sonata_weighted_in_band'])} | {f(b['R:box'] - b['beamdyn'])} | "
                f"{f(None if sb is None else sb - b['R:box'])} | {b['GJ_ratio_shell_over_bd:box']:.3f} |"
            )
    return "\n".join(out) + "\n"


def main(argv=None) -> int:
    import argparse

    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("u2")
    s.add_argument("--tags", nargs="+", default=list(TAGS))
    s.set_defaults(fn=cmd_u2)
    s = sub.add_parser("u2comp")
    s.add_argument("--tags", nargs="+", default=list(TAGS))
    s.set_defaults(fn=cmd_u2comp)
    s = sub.add_parser("u1")
    s.add_argument("--tags", nargs="+", default=list(TAGS))
    s.set_defaults(fn=cmd_u1)
    s = sub.add_parser("u1bt")
    s.add_argument("--tags", nargs="+", default=list(TAGS))
    s.set_defaults(fn=cmd_u1bt)
    s = sub.add_parser("u1check")
    s.add_argument("--tags", nargs="+", default=list(TAGS))
    s.set_defaults(fn=cmd_u1check)
    s = sub.add_parser("solve")
    s.add_argument("--tag", required=True, choices=TAGS)
    s.add_argument("--snap-src", required=True)
    s.set_defaults(fn=cmd_solve)
    s = sub.add_parser("bd")
    s.add_argument("--order", default=10)
    s.set_defaults(fn=cmd_bd)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    raise SystemExit(main())
