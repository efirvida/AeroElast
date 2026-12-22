"""L5 T99 (logs/l5_twoway/t99/README.md section 3): a 2D triangle mesh of a blade cross-section (and of the verification sections), with a material and a wall-normal per triangle.  No solver is imported.

Two layers.
* ``mesh_faces``: any list of shapely faces (each with a material, a thickness for the element size, a wall normal) -> one conforming ``triangle`` mesh.  The boundaries of all faces are noded together (shapely
  ``unary_union`` with a 1e-9 m snap-rounding grid), so a shared interface carries the same nodes on both sides; cavities (material ``None``) and faces of area < 1e-8 m^2 are holes.
* ``station_mesh``: the yaml station of ``l5tw_t79_yaml`` (airfoil blended on a common normalised arc-length grid = windIO issue #97, layers grown inward from the OML in the yaml order, webs, the T79
  nearest-outline truncation) turned into faces: interface curves marched along the OML normals, cut lines at the exact layer arcs, the trailing-edge wedge bonded along ONE medial polyline, the webs clipped to the
  cavity, and (variant C) SONATA's converter trim + adhesive fill.  Frame of ``l5tw_t79_yaml``: c toward the TE, h toward the suction side, origin on the reference axis; b3_secfem is fed in (x, y) = (-h, c).

    scripts/aeroenv.sh python -c "import l5tw_t99_mesh"            # from tools/
"""

from __future__ import annotations

import sys
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import shapely
import triangle
import yaml
from shapely.geometry import LineString, MultiLineString, Point, Polygon
from shapely.ops import polygonize

sys.path.insert(0, str(Path(__file__).resolve().parent))

GRID = 1e-6  # snap-rounding grid of the noding [m]: merges the near-coincident vertices (web-foot and wedge intersections) that otherwise leave elements of 1e-7 m; every real feature is >= 1 mm
TINY_AREA = 1e-8  # faces below this area [m^2] are carved out
BISECT = 1e-5  # tolerance of the medial radius [m]
TE_OVERSHOOT = 3e-3  # [m] layer interfaces are continued this far past the flat trailing edge (see _skin_geometry)


# ---------------------------------------------------------------------------------------------------- data
@dataclass(frozen=True)
class Level:
    """Mesh level of README section 6: vertex spacing along the interface lines, elements across a layer (a = min(H, f t)), largest edge in the bulk."""

    name: str
    ds_line: float
    f: float
    H: float


LEVELS = {
    "m1": Level("m1", 0.012, 2.0, 0.024),
    "m2": Level("m2", 0.008, 1.4, 0.016),
    "m3": Level("m3", 0.005, 1.0, 0.011),
    "m4": Level("m4", 0.003, 0.7, 0.008),
}


@dataclass
class FaceSpec:
    """``mat`` None = hole.  ``t`` = the layer thickness that sets the element size.  ``normal`` = a constant (nc, nh), a callable (points (n, 2)) -> (n, 2), or None."""

    mat: int | None
    t: float
    normal: object = None


@dataclass
class Mesh:
    nodes: np.ndarray  # (n, 2) in the (c, h) frame of T79
    tris: np.ndarray  # (m, 3) counter-clockwise
    mat: np.ndarray  # (m,) index into material_names
    normal: np.ndarray  # (m, 2) outward wall normal (c, h) of the triangle's wall
    face: np.ndarray  # (m,) index of the face it came from
    material_names: list = field(default_factory=list)
    meta: dict = field(default_factory=dict)


def tri_areas(nodes, tris):
    p = nodes[tris]
    return 0.5 * ((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1]) - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))


# ---------------------------------------------------------------------------------------------------- mapping to b3_secfem
def to_secfem_xy(nodes_ch: np.ndarray) -> np.ndarray:
    """(x, y) = (-h, c): a proper rotation by +90 deg, so the counter-clockwise outline stays counter-clockwise and K_secfem is the BeamDyn-frame 6x6."""
    a = np.asarray(nodes_ch, float)
    return np.stack([-a[:, 1], a[:, 0]], axis=1)


def beta_deg_from_normal(normal_ch: np.ndarray) -> np.ndarray:
    """b3_secfem placement R = Rz(beta) Ry(90 deg): mat_3 -> (cos beta, sin beta), mat_2 -> (-sin beta, cos beta) in the section plane.  mat_3 = the wall normal, so beta = the angle of the
    normal in the (x, y) = (-h, c) frame: atan2(n_y, n_x) = atan2(n_c, -n_h)."""
    n = np.asarray(normal_ch, float).reshape(-1, 2)
    return np.degrees(np.arctan2(n[:, 0], -n[:, 1]))


def rotate_mesh(mesh: Mesh, deg: float) -> Mesh:
    """Rotate nodes and normals by ``deg`` about the (c, h) origin (used to run a verification case with the roles of c and h exchanged)."""
    a = np.radians(deg)
    R = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
    return Mesh(mesh.nodes @ R.T, mesh.tris.copy(), mesh.mat.copy(), mesh.normal @ R.T, mesh.face.copy(), list(mesh.material_names), dict(mesh.meta))


# ---------------------------------------------------------------------------------------------------- the generic mesher
def _coords_pairs(geom):
    parts = getattr(geom, "geoms", [geom])
    for g in parts:
        c = np.asarray(g.coords)
        for a, b in zip(c[:-1], c[1:], strict=True):
            yield a, b


def mesh_faces(faces, specs, level: Level, *, min_angle: float = 20.0, node: bool = True, names=None) -> Mesh:
    """Conforming triangle mesh of ``faces`` (shapely Polygons, interiors disjoint).  The area bound of a face is 0.5 a^2 with a = min(H, f t)."""
    if len(faces) != len(specs):
        raise ValueError("faces and specs differ in length")
    bounds = [f.boundary for f in faces]
    noded = shapely.union_all(bounds, grid_size=GRID) if node else MultiLineString([g for b in bounds for g in getattr(b, "geoms", [b])])
    vid: dict = {}
    segs: list = []

    def vkey(p):
        return (round(float(p[0]) / GRID), round(float(p[1]) / GRID))

    for a, b in _coords_pairs(noded):
        ia, ib = [vid.setdefault(vkey(p), len(vid)) for p in (a, b)]
        if ia == ib:
            continue
        segs.append((ia, ib))
    verts = np.zeros((len(vid), 2))
    for k, i in vid.items():
        verts[i] = (k[0] * GRID, k[1] * GRID)
    segs = np.unique(np.sort(np.asarray(segs), axis=1), axis=0)
    regions, holes = [], []
    carved = []
    for i, (f, sp) in enumerate(zip(faces, specs, strict=True)):
        p = f.representative_point()
        if sp.mat is None or f.area < TINY_AREA:
            holes.append([p.x, p.y])
            carved.append(i)
            continue
        a = min(level.H, level.f * sp.t) if sp.t > 0 else level.H
        regions.append([p.x, p.y, i + 1, 0.5 * a * a])
    tri = {"vertices": verts, "segments": segs, "regions": np.asarray(regions)}
    if holes:
        tri["holes"] = np.asarray(holes)
    out = triangle.triangulate(tri, f"pq{min_angle:g}Aa")
    attr = np.rint(out["triangle_attributes"][:, 0]).astype(int)
    if (attr <= 0).any():
        raise ValueError(f"{int((attr <= 0).sum())} triangles lie in no seeded face (a gap or a leak in the planar graph)")
    face = attr - 1
    nodes, tris = np.asarray(out["vertices"], float), np.asarray(out["triangles"], int)
    used = np.unique(tris)
    remap = -np.ones(len(nodes), int)
    remap[used] = np.arange(len(used))
    nodes, tris = nodes[used], remap[tris]
    a = tri_areas(nodes, tris)
    flip = a < 0
    if flip.any():
        tris[flip] = tris[flip][:, [0, 2, 1]]
    mat = np.array([specs[i].mat for i in face], int)
    cen = nodes[tris].mean(axis=1)
    normal = np.zeros((len(tris), 2))
    for i in np.unique(face):
        sp = specs[i]
        sel = face == i
        if sp.normal is None:
            continue
        normal[sel] = sp.normal(cen[sel]) if callable(sp.normal) else np.asarray(sp.normal, float)
    nm = names if names is not None else [f"m{k}" for k in range(int(mat.max()) + 1)]
    return Mesh(nodes, tris, mat, normal, face, list(nm), {"n_tris": len(tris), "n_nodes": len(nodes), "carved_faces": carved, "level": level.name})


def faces_from_lines(lines):
    """Faces of the planar arrangement of ``lines`` (noded with the snap grid); dangles are dropped."""
    noded = shapely.union_all(list(lines), grid_size=GRID)
    return list(polygonize(noded))


# ---------------------------------------------------------------------------------------------------- verification geometries (README section 4)
def _ring_faces(center, outer_poly, inner_poly):
    return outer_poly.difference(inner_poly), inner_poly


def _translated(poly, center):
    return shapely.affinity.translate(poly, xoff=center[0], yoff=center[1])


def rectangle_mesh(width: float, height: float, center, level: Level, mat: int = 0) -> Mesh:
    """Isotropic rectangle, width along c, height along h, centroid at ``center`` = (c, h)."""
    from shapely.geometry import box

    f = _translated(box(-width / 2, -height / 2, width / 2, height / 2), center)
    return mesh_faces([f], [FaceSpec(mat, min(width, height), (0.0, 1.0))], level)


def tube_mesh(r_mid: float, t: float, center, level: Level, mat: int = 0) -> Mesh:
    """Thin circular tube: mid radius ``r_mid``, wall ``t``, a polygon with at least 128 sides; the wall normal is radial."""
    n = max(128, int(np.ceil(2 * np.pi * (r_mid + t / 2) / level.ds_line)))
    th = np.linspace(0.0, 2 * np.pi, n, endpoint=False)
    outer = Polygon(np.c_[(r_mid + t / 2) * np.cos(th), (r_mid + t / 2) * np.sin(th)] + np.asarray(center))
    inner = Polygon(np.c_[(r_mid - t / 2) * np.cos(th), (r_mid - t / 2) * np.sin(th)] + np.asarray(center))
    c0 = np.asarray(center, float)

    def radial(p):
        d = p - c0
        return d / np.hypot(d[:, 0], d[:, 1])[:, None]

    return mesh_faces([outer.difference(inner), inner], [FaceSpec(mat, t, radial), FaceSpec(None, 0.0)], level)


def box_mesh(width: float, height: float, left: float, right: float, top: float, bottom: float, center, level: Level, mat: int = 0) -> Mesh:
    """Single-cell box with unequal walls (``left`` at -c, ``right`` at +c), one isotropic material."""
    from shapely.geometry import box

    outer = box(-width / 2, -height / 2, width / 2, height / 2)
    inner = box(-width / 2 + left, -height / 2 + bottom, width / 2 - right, height / 2 - top)
    cen = np.asarray(center, float)

    def nearest_side(p):
        q = p - cen
        d = np.stack([q[:, 0] + width / 2, width / 2 - q[:, 0], q[:, 1] + height / 2, height / 2 - q[:, 1]], 1)
        k = np.argmin(d, axis=1)
        n = np.array([[-1.0, 0.0], [1.0, 0.0], [0.0, -1.0], [0.0, 1.0]])
        return n[k]

    wall = _translated(outer.difference(inner), center)
    cav = _translated(inner, center)
    return mesh_faces([wall, cav], [FaceSpec(mat, min(left, right, top, bottom), nearest_side), FaceSpec(None, 0.0)], level)


def two_cell_box_mesh(width, height, web_c, web_t, left, right, top, bottom, center=(0.0, 0.0), level: Level = LEVELS["m1"], web_mat: int = 0) -> Mesh:
    """Two-cell box, outer ``width`` (c) x ``height`` (h) about ``center``; ``left`` / ``right`` / ``top`` / ``bottom`` = stacks [(mat, t), ...] from the OUTER surface inward; the web (material
    ``web_mat``, thickness ``web_t``) at ``web_c`` from the centre of the box; the flanges own the corners."""
    from shapely.geometry import box

    tl, tr = sum(t for _, t in left), sum(t for _, t in right)
    tt, tb = sum(t for _, t in top), sum(t for _, t in bottom)
    x0, x1, y0, y1 = -width / 2, width / 2, -height / 2, height / 2
    faces, specs = [], []

    def add(poly, mat, t, normal):
        faces.append(_translated(poly, center))
        specs.append(FaceSpec(mat, t, normal))

    z = 0.0
    for m_, t in top:
        add(box(x0, y1 - z - t, x1, y1 - z), m_, t, (0.0, 1.0))
        z += t
    z = 0.0
    for m_, t in bottom:
        add(box(x0, y0 + z, x1, y0 + z + t), m_, t, (0.0, -1.0))
        z += t
    yl, yh = y0 + tb, y1 - tt
    z = 0.0
    for m_, t in left:
        add(box(x0 + z, yl, x0 + z + t, yh), m_, t, (-1.0, 0.0))
        z += t
    z = 0.0
    for m_, t in right:
        add(box(x1 - z - t, yl, x1 - z, yh), m_, t, (1.0, 0.0))
        z += t
    add(box(web_c - web_t / 2, yl, web_c + web_t / 2, yh), web_mat, web_t, (1.0, 0.0))
    for a, b in ((x0 + tl, web_c - web_t / 2), (web_c + web_t / 2, x1 - tr)):
        faces.append(_translated(box(a, yl, b, yh), center))
        specs.append(FaceSpec(None, 0.0))
    return mesh_faces(faces, specs, level)


# ---------------------------------------------------------------------------------------------------- materials (windIO ordering)
def yaml_materials(path) -> dict:
    """The yaml's own 3D data.  windIO ``turbine_schema.yaml``: E = [E11, E22, E33], G = [G12, G13, G23], nu = [nu12, nu13, nu23]; axis 1 = fibre, 2 = in-plane transverse, 3 = through the thickness."""
    raw = yaml.safe_load(Path(path).read_text())
    out = {}
    for m in raw["materials"]:
        if m.get("orth"):
            e, g, nu = m["E"], m["G"], m["nu"]
            out[m["name"]] = {"kind": "orth", "name": m["name"], "E1": float(e[0]), "E2": float(e[1]), "E3": float(e[2]), "G12": float(g[0]), "G13": float(g[1]), "G23": float(g[2]),
                              "nu12": float(nu[0]), "nu13": float(nu[1]), "nu23": float(nu[2]), "rho": float(m["rho"])}
        else:
            e, nu = float(m["E"]), float(m["nu"])
            out[m["name"]] = {"kind": "iso", "name": m["name"], "E": e, "nu": nu, "G": float(m["G"]) if m.get("G") else e / (2 * (1 + nu)), "rho": float(m["rho"])}
    return out


def stiffness_matrix(mat: dict) -> np.ndarray:
    """6x6 stiffness in the material frame, Voigt (11, 22, 33, 23, 13, 12) with engineering shear strains."""
    if mat["kind"] == "iso":
        E, nu = mat["E"], mat["nu"]
        lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
        C = np.zeros((6, 6))
        C[:3, :3] = lam
        C[0, 0] = C[1, 1] = C[2, 2] = lam + 2 * mu
        C[3, 3] = C[4, 4] = C[5, 5] = mu
        return C
    E1, E2, E3, nu12, nu13, nu23 = (mat[k] for k in ("E1", "E2", "E3", "nu12", "nu13", "nu23"))
    nu21, nu31, nu32 = nu12 * E2 / E1, nu13 * E3 / E1, nu23 * E3 / E2
    S = np.array([[1 / E1, -nu21 / E2, -nu31 / E3], [-nu12 / E1, 1 / E2, -nu32 / E3], [-nu13 / E1, -nu23 / E2, 1 / E3]])
    C = np.zeros((6, 6))
    C[:3, :3] = np.linalg.inv(S)
    C[3, 3], C[4, 4], C[5, 5] = mat["G23"], mat["G13"], mat["G12"]
    return C


# ---------------------------------------------------------------------------------------------------- the blade station
@dataclass
class _Layer:
    name: str
    material: str
    a: float
    b: float
    t: float


def _active_layers(blade, st, variant: str):
    """Non-web layers of the yaml in list order with their arcs and thickness at the station (T79's rule: t > 1e-9 and b > a); variant C applies the converter trim."""
    ext = min(0.04, 0.04 / st.chord)
    out = []
    for layer in blade.layers:
        if layer.get("web"):
            continue
        a, b, t = st.layer_arcs[layer["name"]]
        if variant == "C":
            if a < ext and b < 0.5:
                a = ext
            elif b > 1.0 - ext and a > 0.5:
                b = 1.0 - ext
        if t <= 1e-9 or b <= a:
            continue
        out.append(_Layer(layer["name"], layer["material"], a, b, t))
    return out, ext


def _interp(out, s):
    s = np.asarray(s, float)
    P = np.stack([np.interp(s, out.sd, out.Pd[:, 0]), np.interp(s, out.sd, out.Pd[:, 1])], axis=-1)
    N = np.stack([np.interp(s, out.sd, out.Nd[:, 0]), np.interp(s, out.sd, out.Nd[:, 1])], axis=-1)
    N = N / np.hypot(N[..., 0], N[..., 1])[..., None]
    return P, N


def medial_radius(out, P, N, tmax: float, dn: float = 2.5e-4, tol: float = 1e-4) -> np.ndarray:
    """Largest depth n <= tmax along the inward normal at which the point still belongs to its own outline sample (T79's rule: the nearest outline point is at distance >= n - tol)."""
    ns = np.arange(dn, tmax + dn, dn)
    pts = P[:, None, :] - ns[None, :, None] * N[:, None, :]
    d, _ = out.tree.query(pts.reshape(-1, 2))
    ok = d.reshape(len(P), len(ns)) >= ns[None, :] - tol
    r = np.full(len(P), tmax)
    bad = ~ok.all(axis=1)
    if bad.any():
        kf = np.argmax(~ok[bad], axis=1)
        lo = np.where(kf > 0, ns[np.maximum(kf - 1, 0)], 0.0)
        hi = ns[kf]
        Pb, Nb = P[bad], N[bad]
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            dm, _ = out.tree.query(Pb - mid[:, None] * Nb)
            good = dm >= mid - tol
            lo = np.where(good, mid, lo)
            hi = np.where(good, hi, mid)
            if (hi - lo).max() < BISECT:
                break
        r[bad] = lo
    return np.minimum(r, tmax)


def _extend_to(end, direction, target: LineString, max_dist: float = 0.25, extra: float = 1e-3):
    """The point ``extra`` beyond where the ray from ``end`` along ``direction`` meets ``target`` (``end`` itself if it never does within ``max_dist``: then a 3 mm continuation is used)."""
    d = np.asarray(direction, float)
    d = d / max(np.hypot(*d), 1e-12)
    ray = LineString([end, end + max_dist * d])
    hit = ray.intersection(target)
    if hit.is_empty or hit.geom_type != "Point":
        return end + TE_OVERSHOOT * d
    return np.array([hit.x, hit.y]) + extra * d


def _te_end(pts, t_out, flat: LineString) -> np.ndarray:
    """Drop the trailing vertices of an offset curve that fold back against the outward tangent ``t_out`` (the outline normals turn quickly in the last millimetres), then continue the curve along ``t_out`` through the flat TE."""
    pts = np.asarray(pts, float)
    fwd = np.diff(pts, axis=0) @ t_out
    j = len(pts) - 1
    while j > 1 and fwd[j - 1] <= 1e-9:
        j -= 1
    pts = pts[: j + 1]
    return np.vstack([pts, _extend_to(pts[-1], t_out, flat)])


def _lines_of(coords):
    c = np.asarray(coords, float)
    keep = np.r_[True, np.hypot(*np.diff(c, axis=0).T) > 1e-12]
    c = c[keep]
    return LineString(c) if len(c) >= 2 else None


def _collect(geom):
    """The LineStrings of a shapely result (LineString, MultiLineString, GeometryCollection)."""
    if geom is None or geom.is_empty:
        return []
    if geom.geom_type == "LineString":
        return [geom]
    return [g for part in getattr(geom, "geoms", []) for g in _collect(part)]


@dataclass
class _Station:
    out: object
    layers: list
    breakpoints: np.ndarray
    s_le: float
    seg: list  # per segment: dict(s0, s1, stack, c)
    stack_at: object
    skin_lines: list
    section: Polygon
    wedge: Polygon | None
    flat_back: LineString
    oml: np.ndarray


def _stack_at(layers, nd):
    return [L for L in layers if L.a <= nd <= L.b]


def _skin_geometry(st, layers, level: Level) -> _Station:
    out = st.outline
    perim = out.perimeter
    s_le = float(out.sd[int(np.argmin(out.Pd[:, 0]))])
    bps = {0.0, perim, s_le}
    for L in layers:
        for nd in (L.a, L.b):
            s = float(out.s_of_nd(nd))
            if 1e-9 < s < perim - 1e-9:
                bps.add(round(s, 12))
    bps = np.array(sorted(bps))
    segs = []
    for s0, s1 in zip(bps[:-1], bps[1:], strict=True):
        if s1 - s0 < 1e-7:
            continue
        stack = _stack_at(layers, float(out.nd_of_s(0.5 * (s0 + s1))))
        c = np.concatenate([[0.0], np.cumsum([L.t for L in stack])])
        n = max(2, int(np.ceil((s1 - s0) / level.ds_line)))
        segs.append({"s0": s0, "s1": s1, "stack": stack, "c": c, "s": np.linspace(s0, s1, n + 1)})
    all_s = np.concatenate([g["s"] for g in segs])
    P, N = _interp(out, all_s)
    tmax = max(g["c"][-1] for g in segs) + 1e-3
    r = medial_radius(out, P, N, tmax)
    k0 = 0
    for g in segs:
        m = len(g["s"])
        g["P"], g["N"], g["r"] = P[k0:k0 + m], N[k0:k0 + m], r[k0:k0 + m]
        k0 += m
    # trailing-edge wedge: the suction-side vertices whose stack is cut by the medial axis (r < T).  Every maximal run of such vertices (in the order from the TE) gives one polygon between the OML and the
    # medial polyline M = P - r N, computed ONCE from the suction side; the pressure-side curves are cut where they cross it (README section 3 item 3, addendum 1).
    ss_v = []
    for g in segs:
        if g["s0"] >= s_le - 1e-9:
            break
        T = g["c"][-1]
        for j in range(len(g["s"])):
            if ss_v and abs(g["s"][j] - ss_v[-1][0]) < 1e-12:
                continue
            ss_v.append((g["s"][j], g["P"][j], g["N"][j], g["r"][j], T))
    runs, cur = [], []
    for v in ss_v:
        if v[3] < v[4] - 1e-6:
            cur.append(v)
        elif cur:
            runs.append(cur + [v])  # the first vertex whose stack fits closes the run at depth T (the cavity tip)
            cur = []
    if cur:
        runs.append(cur)
    polys = []
    for run in runs:
        if len(run) < 2:
            continue
        oml_w = np.array([v[1] for v in run])
        m_w = np.array([v[1] - min(v[3], v[4]) * v[2] for v in run])
        poly = Polygon(np.vstack([oml_w, m_w[::-1]]))
        poly = poly if poly.is_valid else poly.buffer(0)
        if poly.area > 0:
            polys.append(poly)
    wedge = shapely.union_all(polys) if polys else None
    # lines
    lines = []
    oml = []
    flat_line = LineString([segs[-1]["P"][-1], segs[0]["P"][0]])  # the flat trailing edge between the two outline ends
    for g in segs:
        ss = g["s"] < s_le + 1e-9
        for k, ck in enumerate(g["c"]):
            D = np.where(ss, np.minimum(ck, g["r"]), ck) if k > 0 else np.zeros(len(g["s"]))
            pts = g["P"] - D[:, None] * g["N"]
            if k == 0:
                oml.append(pts)
            if k > 0:  # the layer interfaces run out through the flat TE: continue each end along the OML tangent until it CROSSES the closing line (a proper crossing nodes robustly; the part outside is a dangle)
                if g is segs[0]:
                    t_out = -np.array([-g["N"][0][1], g["N"][0][0]])
                    pts = _te_end(pts[::-1], t_out, flat_line)[::-1]
                if g is segs[-1]:
                    t_out = np.array([-g["N"][-1][1], g["N"][-1][0]])
                    pts = _te_end(pts, t_out, flat_line)
            ln = _lines_of(pts)
            if ln is not None:
                lines.append((ln, not ss.all()))
        g["ss"] = ss
    # cut lines at the breakpoints (both sides' depth sets, truncated by the same radius)
    for k in range(len(segs) - 1):
        gl, gr = segs[k], segs[k + 1]
        Pb, Nb, rb = gl["P"][-1], gl["N"][-1], gl["r"][-1]
        is_ss = gl["s1"] <= s_le + 1e-9
        depths = np.unique(np.concatenate([gl["c"], gr["c"]]))
        if is_ss:
            depths = np.unique(np.minimum(depths, rb))
        ln = _lines_of(Pb - depths[:, None] * Nb)
        if ln is not None:
            lines.append((ln, not is_ss))
    oml_pts = np.vstack([o if i == 0 else o[1:] for i, o in enumerate(oml)])
    section = Polygon(oml_pts)
    if not section.is_valid:
        section = section.buffer(0)
    flat = LineString([oml_pts[-1], oml_pts[0]])
    section_wide = section.buffer(5e-3)
    skin_lines = []
    for ln, ps in lines:
        piece = ln.intersection(section_wide)
        if ps and wedge is not None:
            piece = shapely.union_all(_collect(piece)).difference(wedge) if _collect(piece) else piece
        skin_lines += _collect(piece)
    skin_lines.append(LineString(oml_pts))
    skin_lines.append(flat)
    return _Station(out, layers, bps, s_le, segs, lambda nd: _stack_at(layers, nd), skin_lines, section, wedge, flat, oml_pts)


def _web_geometry(st_t79):
    webs = []
    for w in st_t79.webs:
        a, b = np.asarray(w.a, float), np.asarray(w.b, float)
        L = float(np.hypot(*(b - a)))
        u = (b - a) / L
        el = np.array([-u[1], u[0]])
        plies = [(m, t) for m, t in w.plies if t > 0.0]
        W = sum(t for _, t in plies)
        webs.append({"a": a, "b": b, "u": u, "el": el, "plies": plies, "W": W, "L": L})
    return webs


OVERSHOOT = 5e-4  # [m] a web ply line is clipped to the cavity and then continued this far into the shell, so that it CROSSES the inner skin surface properly (a proper crossing nodes robustly; an endpoint on a segment does not)


def _clip_to_cavity(ln: LineString, cavity) -> list:
    """The parts of ``ln`` inside the cavity, each continued ``OVERSHOOT`` past both ends so that it crosses the cavity boundary properly."""
    out = []
    for piece in _collect(ln.intersection(cavity)):
        c = np.asarray(piece.coords)
        d0, d1 = c[1] - c[0], c[-1] - c[-2]
        out.append(LineString(np.vstack([c[0] - OVERSHOOT * d0 / np.hypot(*d0), c, c[-1] + OVERSHOOT * d1 / np.hypot(*d1)])))
    return out


def _web_lines(webs, cavity):
    lines = []
    for w in webs:
        cum = 0.0
        for k in range(len(w["plies"]) + 1):
            v = w["W"] / 2.0 - cum
            lines += _clip_to_cavity(LineString([w["a"] + v * w["el"] - 0.002 * w["u"], w["b"] + v * w["el"] + 0.002 * w["u"]]), cavity)
            if k < len(w["plies"]):
                cum += w["plies"][k][1]
    return lines


class _Classifier:
    """T79's ownership rule: a point belongs to the wall of its NEAREST outline point; the stack gives the layer by depth; beyond the stack it is cavity, a web strip, or the variant-C adhesive."""

    def __init__(self, st: _Station, webs, te_cell: Polygon | None):
        self.st, self.webs, self.te_cell = st, webs, te_cell
        self.sec_b = st.section.buffer(1e-9)

    def foot(self, pts):
        d, k = self.st.out.tree.query(pts)
        return d, k

    def classify(self, p):
        o = self.st.out
        if not self.sec_b.contains(Point(p)):
            return ("outside", None, 0.0, None, None)
        d, k = self.foot(np.asarray(p, float))
        stack = self.st.stack_at(float(o.nd_of_s(o.sd[k])))
        z = 0.0
        for L in stack:
            if d < z + L.t:
                return ("skin", L.material, L.t, tuple(o.Nd[k]), L.name)
            z += L.t
        for i, w in enumerate(self.webs):
            q = np.asarray(p, float) - w["a"]
            if -1e-9 <= q @ w["u"] <= w["L"] + 1e-9 and abs(q @ w["el"]) <= w["W"] / 2.0:
                cum = 0.0
                v = q @ w["el"]
                for m, t in w["plies"]:
                    if w["W"] / 2.0 - cum - t <= v <= w["W"] / 2.0 - cum:
                        return ("web", m.name, t, tuple(w["el"]), f"web{i}:{m.name}")
                    cum += t
                m, t = w["plies"][-1]
                return ("web", m.name, t, tuple(w["el"]), f"web{i}:{m.name}")
        if self.te_cell is not None and self.te_cell.contains(Point(p)):
            return ("adhesive", "adhesive", 0.0, (0.0, 1.0), "adhesive")
        return ("cavity", None, 0.0, None, None)


def station_mesh(blade, eta: float, variant: str = "Y", level: Level = LEVELS["m1"], interp: str = "linear", st=None) -> Mesh:
    """README section 3 + addendum 1: the mesh of the yaml station ``eta`` for the trailing-edge variant
    ``Y``  the yaml's layers to the TE arc, the TE cavity aft of the closing line (outline points at nd = adhesive_extent and 1 - adhesive_extent) filled with the yaml's ``adhesive`` (the bond; primary),
    ``C``  SONATA's converter: the same adhesive fill and the TE reinforcement layers trimmed to start at adhesive_extent,
    ``O``  the yaml's layers literally, nothing added: where the stacks leave a gap to the TE it stays open (the open-slit sensitivity)."""
    import l5tw_t79_yaml as Y

    if variant not in ("Y", "C", "O"):
        raise ValueError("variant must be 'Y', 'C' or 'O'")
    st79 = st or Y.station(blade, eta, 4000, interp)
    layers, ext = _active_layers(blade, st79, "C" if variant == "C" else "Y")
    sk = _skin_geometry(st79, layers, level)
    out = sk.out
    webs = _web_geometry(st79)
    # pass 1: skin faces only -> the cavity polygon (webs are not yet known to be part of anything: they live inside the cavity)
    clf = _Classifier(sk, [], None)
    faces1 = [f for f in faces_from_lines(sk.skin_lines) if f.area > 0.0]
    cav_faces = [f for f in faces1 if clf.classify((f.representative_point().x, f.representative_point().y))[0] == "cavity"]
    if not cav_faces:
        raise ValueError("no cavity found")
    cavity = shapely.union_all(cav_faces).buffer(0)
    lines = list(sk.skin_lines) + _web_lines(webs, cavity)
    te_cell = None
    if variant in ("Y", "C"):
        s_a, s_b = float(out.s_of_nd(ext)), float(out.s_of_nd(1.0 - ext))
        pa, _ = _interp(out, s_a)
        pb, _ = _interp(out, s_b)
        lines += _clip_to_cavity(LineString([pa, pb]), cavity)
        ss_pts = sk.oml[np.nonzero(_cum_s(sk) <= s_a + 1e-9)[0]]
        ps_pts = sk.oml[np.nonzero(_cum_s(sk) >= s_b - 1e-9)[0]]
        te_cell = Polygon(np.vstack([ss_pts, ps_pts])).buffer(0)
    clf = _Classifier(sk, webs, te_cell)
    faces = [f for f in faces_from_lines(lines) if f.area > 0.0]
    specs, labels, names = [], [], []

    def mat_index(name):
        if name not in names:
            names.append(name)
        return names.index(name)

    nd = out.Nd
    tree = out.tree

    def skin_normal(p):
        _, k = tree.query(p)
        return nd[k]

    keep_faces = []
    for f in faces:
        p = f.representative_point()
        kind, mname, t, normal, label = clf.classify((p.x, p.y))
        if kind == "outside":
            continue
        keep_faces.append(f)
        labels.append(label if label else kind)
        if kind == "cavity":
            specs.append(FaceSpec(None, 0.0))
        elif kind == "skin":
            specs.append(FaceSpec(mat_index(mname), t, skin_normal))
        else:
            specs.append(FaceSpec(mat_index(mname), t, normal))
    mesh = mesh_faces(keep_faces, specs, level, names=None, node=True)
    mesh.material_names = list(names)
    mesh.meta.update({"eta": eta, "variant": variant, "interp": interp, "chord": st79.chord, "adhesive_extent": ext, "n_faces": len(keep_faces), "face_labels": labels, "wedge": sk.wedge is not None})
    cen = mesh.nodes[mesh.tris].mean(axis=1)
    stride = max(1, len(cen) // 4000)
    fl = np.asarray(labels, dtype=object)[mesh.face]
    bad = [(x, y, lb) for (x, y), lb in zip(cen[::stride], fl[::stride], strict=True) if clf.classify((x, y))[0] in ("cavity", "outside") ]
    mesh.meta["cavity_triangles"] = len(bad)
    mesh.meta["cavity_triangle_examples"] = bad[:5]
    a = tri_areas(mesh.nodes, mesh.tris)
    mesh.meta["area_by_name"] = {n: float(a[mesh.mat == k].sum()) for k, n in enumerate(names)}
    return mesh


def _cum_s(sk: _Station) -> np.ndarray:
    """Arc position of every vertex of ``sk.oml`` (concatenation of the segment grids without the repeated breakpoints)."""
    s = np.concatenate([g["s"] if i == 0 else g["s"][1:] for i, g in enumerate(sk.seg)])
    return s


def probe_inward(mesh: Mesh, point, normal, depth: float, step: float = 2e-4):
    """March from ``point`` along ``-normal`` and return the runs [(material name, thickness)] of the triangles met (points outside the mesh are skipped)."""
    from scipy.spatial import cKDTree

    cen = mesh.nodes[mesh.tris].mean(axis=1)
    tree = cKDTree(cen)
    runs: list = []
    for z in np.arange(step / 2, depth, step):
        p = np.asarray(point, float) - z * np.asarray(normal, float)
        _, cand = tree.query(p, k=12)
        hit = None
        for i in cand:
            a, b, c = mesh.nodes[mesh.tris[i]]
            det = (b[1] - c[1]) * (a[0] - c[0]) + (c[0] - b[0]) * (a[1] - c[1])
            l1 = ((b[1] - c[1]) * (p[0] - c[0]) + (c[0] - b[0]) * (p[1] - c[1])) / det
            l2 = ((c[1] - a[1]) * (p[0] - c[0]) + (a[0] - c[0]) * (p[1] - c[1])) / det
            if l1 >= -1e-12 and l2 >= -1e-12 and 1 - l1 - l2 >= -1e-12:
                hit = int(i)
                break
        if hit is None:
            continue
        name = mesh.material_names[mesh.mat[hit]]
        if runs and runs[-1][0] == name:
            runs[-1][1] += step
        else:
            runs.append([name, step])
    return [(n, float(t)) for n, t in runs]


# ---------------------------------------------------------------------------------------------------- npz
def save_mesh(mesh: Mesh, path) -> None:
    np.savez_compressed(path, nodes=mesh.nodes, tris=mesh.tris, mat=mesh.mat, normal=mesh.normal, face=mesh.face, material_names=np.array(mesh.material_names), meta=np.array([repr(mesh.meta)]))


def load_mesh(path) -> Mesh:
    d = np.load(path, allow_pickle=False)
    return Mesh(d["nodes"], d["tris"], d["mat"], d["normal"], d["face"], [str(x) for x in d["material_names"]], {"meta_repr": str(d["meta"][0])})
