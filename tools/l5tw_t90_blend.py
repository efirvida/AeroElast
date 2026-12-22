"""L5 T90b (logs/l5_twoway/t90/README_b.md): the pure part of the SONATA blend confirmation.

* ``resample_master``: bring an airfoil coordinate list (TE -> LE -> TE, the yaml order) to a COMMON parametrisation: the same point count, the leading edge at the same index and a common (cosine)
  chordwise distribution on each side, by cubic-spline interpolation of the original outline.  SONATA c067e7a blends two master airfoils by point INDEX (``Airfoil.normalize_points`` +
  ``interpolate_shapes``); lists with the same count, LE index and chordwise distribution are paired by chordwise position, so the blend of thicknesses is the thickness of the blend (T90 section 5).
* ``index_blend``: that SONATA blend, restated in numpy (flip rule, index-uniform resampling, linear blend, TE y re-centred).
* ``unit_chord_frame`` / ``outline_tc``: the relative thickness of a closed outline in ANY frame (rotated, scaled, translated, either orientation, any start point): the chord is LE -> TE midpoint.
* ``derive_yaml``: write a copy of the windIO yaml whose airfoil coordinate lists are resampled; every other key is untouched and the source file is never written.

No SONATA, no aeroelast import (numpy, scipy, PyYAML).
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import yaml
from scipy.interpolate import CubicSpline
from scipy.spatial import ConvexHull, cKDTree


# --------------------------------------------------------------------------------------------- resampling to a common parametrisation
def _dense_side(side: np.ndarray, n: int = 20001) -> np.ndarray:
    s = np.concatenate([[0.0], np.cumsum(np.hypot(*np.diff(side, axis=0).T))])
    return CubicSpline(s, side, bc_type="natural")(np.linspace(0.0, s[-1], n))


def _densify(poly: np.ndarray, sub: int = 64) -> np.ndarray:
    t = np.linspace(0.0, 1.0, sub, endpoint=False)[None, :, None]
    return np.vstack([(poly[:-1, None, :] * (1 - t) + poly[1:, None, :] * t).reshape(-1, 2), poly[-1:]])


def _seg_max(p: np.ndarray) -> float:
    return float(np.hypot(*np.diff(p, axis=0).T).max())


def _side_points(side: np.ndarray, targets_x: np.ndarray) -> np.ndarray:
    """Points of the outline ``side`` (ordered from the LE outward, x increasing) at the chordwise positions ``targets_x`` (cubic spline in arc length, inverted on a dense grid)."""
    s = np.concatenate([[0.0], np.cumsum(np.hypot(*np.diff(side, axis=0).T))])
    cs = CubicSpline(s, side, bc_type="natural")
    sd = np.linspace(0.0, s[-1], 200001)
    x = np.maximum.accumulate(cs(sd)[:, 0]) + 1e-13 * np.arange(len(sd))
    return cs(np.interp(targets_x, x, sd))


def resample_master(coords, n: int = 201, i_le: int = 100):
    """``(new (n, 2), info)``: ``coords`` (TE -> LE -> TE, LE = the point of minimum x) resampled to ``n`` points with the LE at index ``i_le`` and, on each side, the chordwise distribution
    x = x_LE + (x_TE,side - x_LE) * (1 -+ cos(pi k / m)) / 2 (cosine, dense at both ends).  The end points of the two sides keep their own x and y (an open TE stays open).
    ``info``: max distance of the new points to the original outline and of the original points to the new one, and the largest segment of each list (the 'point spacing')."""
    P = np.asarray(coords, float)
    k = int(np.argmin(P[:, 0]))
    upper, lower = P[: k + 1][::-1], P[k:]  # both from the LE outward
    m_u, m_l = i_le, n - 1 - i_le
    t_u = 0.5 * (1.0 - np.cos(np.pi * np.arange(m_u + 1) / m_u))  # LE -> TE
    t_l = 0.5 * (1.0 - np.cos(np.pi * np.arange(m_l + 1) / m_l))
    x_le = P[k, 0]
    new_u = _side_points(upper, x_le + t_u * (upper[-1, 0] - x_le))
    new_l = _side_points(lower, x_le + t_l * (lower[-1, 0] - x_le))
    new_u[0] = new_l[0] = P[k]
    new_u[-1], new_l[-1] = upper[-1], lower[-1]
    new = np.vstack([new_u[::-1], new_l[1:]])
    old_dense = np.vstack([_dense_side(upper)[::-1], _dense_side(lower)[1:]])
    d_new, _ = cKDTree(old_dense).query(new)
    d_old, _ = cKDTree(_densify(new)).query(P)
    return new, {"max_dev_new_to_old": float(d_new.max()), "max_dev_old_to_new": float(d_old.max()), "max_spacing_old": _seg_max(P), "max_spacing_new": _seg_max(new)}


# --------------------------------------------------------------------------------------------- SONATA's blend (numpy statement of Airfoil.interpolate_shapes)
def _normalize_points(shape: np.ndarray, n: int) -> np.ndarray:
    t, tn = np.linspace(0, 1, len(shape)), np.linspace(0, 1, n)
    return np.stack([np.interp(tn, t, shape[:, 0]), np.interp(tn, t, shape[:, 1])], 1)


def index_blend(a1, a2, t: float) -> np.ndarray:
    """SONATA c067e7a ``Airfoil.interpolate_shapes``: flip a list whose mean y over the 2nd sixth to the 3rd is negative, resample both to the larger count BY INDEX, blend linearly, re-centre the TE y."""
    a1, a2 = np.asarray(a1, float), np.asarray(a2, float)
    if np.mean(a1[int(len(a1) / 6) : int(len(a1) / 3), 1]) < 0:
        a1 = np.flip(a1, 0)
    if np.mean(a2[int(len(a2) / 6) : int(len(a2) / 3), 1]) < 0:
        a2 = np.flip(a2, 0)
    n = max(len(a1), len(a2))
    out = (1 - t) * _normalize_points(a1, n) + t * _normalize_points(a2, n)
    avg = (out[0, 1] + out[-1, 1]) / 2.0
    out[0, 1] -= avg
    out[-1, 1] -= avg
    return out


# --------------------------------------------------------------------------------------------- outline frame and relative thickness
def frame_params(points):
    """``(le, u, v, chord)``: LE point, chord direction (LE -> TE midpoint), its normal and the chord length of a closed outline, whatever its frame, orientation or start point."""
    P = np.asarray(points, float)
    if np.allclose(P[0], P[-1], atol=1e-12):
        P = P[:-1]
    H = P[ConvexHull(P).vertices]
    dd = np.hypot(H[:, None, 0] - H[None, :, 0], H[:, None, 1] - H[None, :, 1])
    i, j = np.unravel_index(int(np.argmax(dd)), dd.shape)
    a, b = H[i], H[j]
    u = (b - a) / np.hypot(*(b - a))
    v = np.array([-u[1], u[0]])
    w = (P - a) @ v
    along = (P - a) @ u
    length = float(np.hypot(*(b - a)))
    ext_a = np.ptp(w[along <= 0.03 * length])
    ext_b = np.ptp(w[along >= 0.97 * length])
    le, te_tip = (a, b) if ext_a >= ext_b else (b, a)
    for _ in range(4):  # TE midpoint = middle of the two TE corners (the last point of each side along the chord); LE = the point farthest from it
        u = (te_tip - le) / np.hypot(*(te_tip - le))
        v = np.array([-u[1], u[0]])
        pr = (P - le) @ u
        last = P[pr >= pr.max() - 0.01 * (pr.max() - pr.min())]
        wl = (last - le) @ v
        side = wl >= 0.5 * (wl.max() + wl.min())
        corners = [grp[int(np.argmax((grp - le) @ u))] for grp in (last[side], last[~side]) if len(grp)]  # the TE corner of each side: its last point along the chord
        te_mid = np.mean(corners, axis=0)
        le = P[int(np.argmax(np.hypot(*(P - te_mid).T)))]
        te_tip = te_mid
    c = float(np.hypot(*(te_mid - le)))
    u = (te_mid - le) / c
    return le, u, np.array([-u[1], u[0]]), c


def unit_chord_frame(points):
    """``(xy, chord)``: the outline in the unit-chord frame (LE at the origin, TE midpoint at (1, 0)); physical units in, chord length out."""
    P = np.asarray(points, float)
    if np.allclose(P[0], P[-1], atol=1e-12):
        P = P[:-1]
    le, u, v, c = frame_params(P)
    return np.stack([(P - le) @ u, (P - le) @ v], 1) / c, c


def mesh_tc(outline, nodes, width: float = 0.004) -> float:
    """Maximum thickness / chord of a MESH: ``nodes`` mapped into the unit-chord frame of ``outline`` and the largest (max y - min y) over chordwise bins of ``width`` (the mesh's own extent, not the curve)."""
    le, u, v, c = frame_params(outline)
    q = np.asarray(nodes, float) - le
    x, y = q @ u / c, q @ v / c
    b = np.floor(x / width).astype(int)
    best = 0.0
    for k in np.unique(b[(x >= 0.0) & (x <= 1.0)]):
        m = b == k
        best = max(best, float(y[m].max() - y[m].min()))
    return best


def outline_tc(points) -> float:
    """Maximum thickness / chord of a closed outline: the two sides (TE-most point to the LE and back) are interpolated in x of the unit-chord frame and the largest gap is returned."""
    xy, _ = unit_chord_frame(points)
    xy = np.roll(xy, -int(np.argmax(xy[:, 0])), axis=0)
    k = int(np.argmin(xy[:, 0]))
    s1, s2 = xy[: k + 1], xy[k:]
    xs = np.linspace(0.0, min(s1[:, 0].max(), s2[:, 0].max()), 4001)
    ys = []
    for s in (s1, s2):
        o = np.argsort(s[:, 0])
        ys.append(np.interp(xs, s[o, 0], s[o, 1]))
    return float(np.max(np.abs(ys[0] - ys[1])))


def hausdorff(a, b) -> float:
    """Symmetric Hausdorff distance of two polylines (both densified), in the units of the inputs."""
    da, db = _densify(np.asarray(a, float)), _densify(np.asarray(b, float))
    return float(max(cKDTree(db).query(da)[0].max(), cKDTree(da).query(db)[0].max()))


# --------------------------------------------------------------------------------------------- derived yaml
def derive_yaml(src, dst, n: int = 201, i_le: int = 100) -> dict:
    """Write ``dst`` = the yaml ``src`` with every ``airfoils[*].coordinates`` resampled by ``resample_master``; nothing else changes.  The source is read only; ``dst`` may not be ``src``."""
    src, dst = Path(src), Path(dst)
    if dst.resolve() == src.resolve():
        raise ValueError("the derived yaml may not overwrite its source")
    doc = yaml.safe_load(src.read_text())
    masters = []
    for af in doc["airfoils"]:
        xy = np.stack([af["coordinates"]["x"], af["coordinates"]["y"]], 1).astype(float)
        new, info = resample_master(xy, n=n, i_le=i_le)
        af["coordinates"] = {"x": [float(v) for v in new[:, 0]], "y": [float(v) for v in new[:, 1]]}
        masters.append({"name": af["name"], "n_old": len(xy), "i_le_old": int(np.argmin(xy[:, 0])), **info})
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(yaml.safe_dump(doc, sort_keys=False, default_flow_style=False, width=10**6))
    return {"source": str(src), "source_sha256": hashlib.sha256(src.read_bytes()).hexdigest(), "derived": str(dst),
            "derived_sha256": hashlib.sha256(dst.read_bytes()).hexdigest(), "n": n, "i_le": i_le, "masters": masters}
