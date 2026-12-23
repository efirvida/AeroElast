"""L5 two-way T115, addendum 1 (``logs/l5_twoway/t115/README_addendum1.md``, hashed before any number of it): the box read at strip 47 of the stored N20 / N30 / N30s / N40s fields, and the large rotations of the K_eff
fields.  STORED products only (the displacement fields of ``logs/l5_twoway/t115/fields``, the stored structure files of T33 / T35); no solve.

    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> python tools/l5tw_t115_strip47.py read --out logs/l5_twoway/t115/strip47.json      # control C1, strips 44 - 48, z-scan, strip 47 / 48 re-reads, verdict, ring read at 0.95 R
    scripts/aeroenv.sh python tools/l5tw_t115_strip47.py rotations --out logs/l5_twoway/t115/rotations.json                       # the nodes with a rotation above 0.5 rad

The estimator is the production ``box_skin`` (``BEMFSIParticipant._init_twist_estimator``) re-indexed to the shell nodes of a stored field as T33 re-indexes the participant: the section functions of
``aeroelast.solvers.bem.section_contour`` and ``BEMFSIParticipant._section_rotation`` are called, the window / donor bookkeeping is re-implemented and checked by control C1 (it must reproduce the stored
``box_strip_deg``, ``ring_strip_deg`` and the fallback strips of every field).
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parent
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
T115 = REPO / "logs/l5_twoway/t115"
T33, T35 = REPO / "logs/l5_twoway/t33", REPO / "logs/l5_twoway/t35"
# field -> (stored structure file, the stored file whose node order the structure indexes)
REFS = {"N20_t14": (T33 / "structure_n20.npz", REPO / "logs/l5_twoway/t24/tight60_false_means.npz"), "N30_t14": (T33 / "structure_n30.npz", REPO / "logs/l5_twoway/t28/means.npz"),
        "N30s": (T33 / "structure_n30.npz", REPO / "logs/l5_twoway/t28/means.npz"), "N40s": (T35 / "structure_n40.npz", T35 / "proxy_n40s.npz")}
BORROW_M = 1.0  # a ring without a window borrows the nearest donor within this span distance (BOX_SKIN_WINDOW_BORROW_M)
WIN_TOL, SHARE_TOL = 0.01, 0.05  # addendum section 3: window fractions differ by more than 0.01 / the box share of the ring by more than 0.05
D_ART, D_REAL = 0.05, 0.10  # deg: addendum section 3 thresholds of verdict (i) and (ii)
HUB, R_ROTOR = 3.97, 120.97


# ---------------------------------------------------------------------------------------------------------------- pure rules
def borrow_window(own, z: float, donors: list, borrow: float = BORROW_M):
    """``(window, source, donor_z)``: the ring's own window, else the window of the donor nearest in span coordinate within ``borrow`` metres (inclusive), else none.  ``donors``: ``[(z, window)]``."""
    if own is not None:
        return own, "own", None
    if donors:
        z_d, w_d = min(donors, key=lambda d: abs(d[0] - z))
        if abs(z_d - z) <= borrow + 1e-12:
            return w_d, "borrowed", z_d
    return None, "none", None


def windows_differ(a: dict, b: dict) -> bool:
    """Addendum section 3: the window fractions differ by more than 0.01 (either bound), or one mesh is on the box and the other on the ring, or the box share of the ring differs by more than 0.05."""
    if a["fallback"] != b["fallback"]:
        return True
    if a["window"] is None or b["window"] is None:
        return (a["window"] is None) != (b["window"] is None)
    if max(abs(a["window"][0] - b["window"][0]), abs(a["window"][1] - b["window"][1])) > WIN_TOL + 1e-12:
        return True
    return abs(a["box_share"] - b["box_share"]) > SHARE_TOL + 1e-12


def verdict(d_own: float, d_w30: float, d_w40: float, windows_differ: bool, c1_ok: bool) -> tuple[str, str]:  # noqa: FBT001
    """Addendum section 3: ``(i / ii / iii, reason)`` for the N30s - N40s difference ``d_own`` of the box read at strip 47.  (i) read artefact: the windows / fallback differ AND both common-window differences are
    <= 0.05 deg; (ii) real field difference: both common-window differences are >= 0.10 deg; (iii) otherwise, and whenever control C1 failed."""
    if not c1_ok:
        return "iii", "control C1 failed: not decidable"
    a30, a40 = abs(d_w30), abs(d_w40)
    if windows_differ and max(a30, a40) <= D_ART + 1e-12:
        return "i", f"windows / fallback differ and the difference vanishes under a common window (|D_W30| {a30:.4f}, |D_W40| {a40:.4f} <= {D_ART})"
    if min(a30, a40) >= D_REAL - 1e-12:
        return "ii", f"the difference persists under either common window (|D_W30| {a30:.4f}, |D_W40| {a40:.4f} >= {D_REAL})"
    return "iii", f"mixed: |D_own| {abs(d_own):.4f}, |D_W30| {a30:.4f}, |D_W40| {a40:.4f}, windows differ {windows_differ}"


def plane_normal(points: np.ndarray) -> np.ndarray:
    """Unit normal of the least-squares plane through ``points`` (the smallest principal axis of their covariance)."""
    p = np.asarray(points, float)
    return np.linalg.eigh(np.cov((p - p.mean(axis=0)).T))[1][:, 0]


def large_rotations(u6: np.ndarray, normals: np.ndarray, threshold: float = 0.5) -> dict:
    """The rotation dofs ``u6[:, 3:]`` above ``threshold`` [rad]: count, nodes, the largest (node, component, value) and the part of each such node's rotation vector along its shell normal."""
    rot = np.asarray(u6, float)[:, 3:6]
    above = np.abs(rot) > threshold
    nodes = np.flatnonzero(above.any(axis=1))
    k = np.unravel_index(np.argmax(np.abs(rot)), rot.shape)
    return {"threshold": threshold, "n_dofs_above": int(above.sum()), "n_nodes": int(len(nodes)), "nodes": [int(i) for i in nodes], "max_abs": float(np.abs(rot[k])), "max_node": int(k[0]), "max_component": "xyz"[k[1]],
            "normal_part": {int(i): float(rot[i] @ normals[i]) for i in nodes}}


# ---------------------------------------------------------------------------------------------------------------- one stored field with its read structure
@dataclass
class Field:
    name: str
    X: np.ndarray  # coordinates in the STRUCTURE's node order (the matched nodes carry the field's own coordinates)
    U: np.ndarray  # translations in the structure's node order (the field's at the matched nodes, 0 at the web nodes of the run mesh that the t14 mesh does not have: the box_skin read never reads them)
    coupling: np.ndarray
    strip_rings: list
    groups: list  # [(mean span coordinate, skin nodes)] of the physical rings with >= 3 nodes
    row: np.ndarray
    in_row: np.ndarray
    touches_web: np.ndarray
    skin_edges: np.ndarray
    all_edges: np.ndarray
    span: np.ndarray
    ref_r: np.ndarray
    reader: object
    table: tuple
    perm: np.ndarray  # structure node -> field node (valid where ``matched``)
    matched: np.ndarray
    n_unmatched: int
    n_unmatched_coupling: int


def load_field(name: str) -> Field:
    """The stored K field ``name`` read through the stored structure of its mesh, in the structure's node order.  The structure (ring labels, strip rings, web rows, edges) belongs to the run's mesh; the t14 mesh of the
    stored field has the same skin (coupling) nodes and other web nodes, so the field's translations are mapped onto the structure's nodes by coordinates (1e-6 m) and the web interiors, which only fix the window
    geometry and are never read, keep the structure's own coordinates."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree

    from aeroelast.solvers.bem.force_projection import RING_EDGE_SLOPE
    from aeroelast.solvers.bem.fsi_participant import BEMFSIParticipant

    d = np.load(T115 / "fields" / f"{name}_K.npz")
    Xf, u6 = np.asarray(d["X"], float), np.asarray(d["u"], float)
    st_path, ref_path = REFS[name]
    st = dict(np.load(st_path))
    X = np.asarray(np.load(ref_path)["X"], float).copy()
    dist, perm = cKDTree(Xf).query(X)  # structure node -> field node
    ok = dist <= 1e-6
    n = len(X)
    span = np.asarray(st["span_dir"], float)
    X[ok] = Xf[perm[ok]]
    U = np.zeros((n, 3))
    U[ok] = u6[perm[ok], :3]
    coupling = np.zeros(n, bool)
    coupling[np.asarray(st["coupling_idx"], dtype=np.intp)] = True
    label = np.asarray(st["ring_label"])
    ptr, idx = st["ring_ptr"], st["ring_idx"]
    strip_rings = [np.sort(idx[ptr[k] : ptr[k + 1]]) for k in range(len(ptr) - 1)]
    web = np.asarray(st["web_edges"], dtype=np.intp)
    skin_e, all_e = np.asarray(st["skin_edges"], dtype=np.intp), np.asarray(st["all_edges"], dtype=np.intp)
    s = X @ span
    length = np.linalg.norm(X[web[:, 0]] - X[web[:, 1]], axis=1)
    flat = web[np.abs(s[web[:, 0]] - s[web[:, 1]]) < RING_EDGE_SLOPE * length]
    _, row = connected_components(coo_matrix((np.ones(len(flat)), (flat[:, 0], flat[:, 1])), shape=(n, n)), directed=False)
    in_row = np.zeros(n, bool)
    in_row[flat.ravel()] = True
    touches_web = np.bincount(web.ravel(), minlength=n) > 0
    sel = np.flatnonzero(label >= 0)
    srt = sel[np.argsort(label[sel], kind="stable")]
    parts = np.split(srt, np.flatnonzero(np.diff(label[srt])) + 1)
    groups = [(float(s[g].mean()), np.sort(g)) for g in parts if len(g) >= 3]
    p = object.__new__(BEMFSIParticipant)
    p._ref_coords, p._span_dir, p._strip_ring_indices = X, span, strip_rings
    p._skin_edges, p._ring_weight_cache = skin_e, {}
    table = p._section_kinematics_table(U)
    return Field(name, X, U, coupling, strip_rings, groups, row, in_row, touches_web, skin_e, all_e, span, np.asarray(st["ref_r"], float), p, table, perm, ok, int((~ok).sum()), int((~ok & coupling).sum()))


def ring_window(f: Field, ring: np.ndarray):
    """``(window or None, fractions of the full ring, members, n junctions)`` of the skin ring ``ring`` (the full ring adds the interior nodes of the web rows that end on its junctions)."""
    from aeroelast.solvers.bem.section_contour import ring_chord_fractions, ring_edge_positions, web_junction_window

    junction = ring[f.touches_web[ring] & f.in_row[ring]]
    interior = np.flatnonzero(np.isin(f.row, f.row[junction]) & f.in_row & ~f.coupling)
    members = np.union1d(ring, interior)
    fractions = ring_chord_fractions(f.X[members], f.span)
    pos = ring_edge_positions(members, f.all_edges)
    deg = np.bincount(pos.ravel(), minlength=len(members))
    return web_junction_window(fractions, pos), fractions, members, int((deg >= 3).sum())


def donors_of(f: Field) -> list:
    out = []
    for z, g in f.groups:
        w, _, _, _ = ring_window(f, g)
        if w is not None:
            out.append((z, w))
    return out


def deg(f: Field, nodes: np.ndarray) -> float:
    w = f.reader._section_rotation(f.U, np.asarray(nodes), f.table)
    return float("nan") if w is None else float(np.degrees(w))


def read_ring(f: Field, ring: np.ndarray, donors: list, window_override=None) -> dict:
    """The box_skin decision and reads of one skin ring: window (own / borrowed / none / forced), box nodes, fallback, box read, ring read [deg]."""
    from aeroelast.solvers.bem.section_contour import box_window_mask

    own, fractions, members, n_junction = ring_window(f, ring)
    z = float(np.mean(f.X[ring] @ f.span))
    window, source, donor_z = borrow_window(own, z, donors)
    if window_override is not None:
        window, source = window_override, "forced"
    box = None
    if window is not None:
        keep = ring[box_window_mask(fractions[np.searchsorted(members, ring)], window)]
        box = keep if len(keep) >= 3 else None
    ring_deg = deg(f, ring)
    box_deg = None if box is None else deg(f, box)
    fallback = box is None or box_deg is None or np.isnan(box_deg)
    return {"z": z, "n_ring": int(len(ring)), "n_full": int(len(members)), "n_junctions": n_junction, "window": None if window is None else [float(window[0]), float(window[1])], "source": source,
            "donor_z": donor_z, "donor_distance_m": None if donor_z is None else abs(donor_z - z), "n_box": 0 if box is None else int(len(box)), "box_share": 0.0 if box is None else len(box) / len(ring),
            "fallback": bool(fallback), "box_deg": box_deg, "ring_deg": ring_deg, "read_deg": ring_deg if fallback else box_deg}


def strip_reads(f: Field) -> dict:
    """Every production strip: the stored-format reads ``box_strip_deg`` / ``ring_strip_deg`` (control C1), the fallback strips and the per-strip decision records."""
    donors = donors_of(f)
    recs = [read_ring(f, r, donors) for r in f.strip_rings]
    return {"box_strip_deg": [r["read_deg"] for r in recs], "ring_strip_deg": [r["ring_deg"] for r in recs], "fallback_strips": [k for k, r in enumerate(recs) if r["fallback"]], "strips": recs, "donors": donors}


# ---------------------------------------------------------------------------------------------------------------- the read stage
def control_c1(name: str, reads: dict) -> dict:
    js = json.loads((T115 / f"shell_{name}_K.json").read_text())
    nb, ob = np.array(reads["box_strip_deg"], float), np.array(js["box_strip_deg"], float)
    nr, orr = np.array(reads["ring_strip_deg"], float), np.array(js["ring_strip_deg"], float)
    same_nan = bool(np.array_equal(np.isnan(nb), np.isnan(ob)) and np.array_equal(np.isnan(nr), np.isnan(orr)))
    db = float(np.nanmax(np.abs(nb - ob))) if same_nan else float("nan")
    dr = float(np.nanmax(np.abs(nr - orr))) if same_nan else float("nan")
    fb = reads["fallback_strips"] == js["config"]["box_fallback_strips"]
    return {"max_box_diff_deg": db, "max_ring_diff_deg": dr, "nan_pattern_equal": same_nan, "fallback_equal": bool(fb), "fallback_new": reads["fallback_strips"], "fallback_stored": js["config"]["box_fallback_strips"],
            "pass": bool(same_nan and db <= 1e-9 and dr <= 1e-9 and fb)}


def theta_at(ref_r, vals, z: float) -> float:
    import l5tw_t112 as T112

    return T112.theta_at_z(ref_r, vals, z)


def cmd_read(a) -> int:
    import l5tw_t112 as T112

    names = ("N20_t14", "N30_t14", "N30s", "N40s")
    out: dict = {"fields": {}}
    fl, rd = {}, {}
    for n in names:
        fl[n] = load_field(n)
        rd[n] = strip_reads(fl[n])
        out["fields"][n] = {"c1": control_c1(n, rd[n]), "n_unmatched_structure_nodes": fl[n].n_unmatched, "n_unmatched_structure_coupling_nodes": fl[n].n_unmatched_coupling, "strips_44_48": {str(k): rd[n]["strips"][k] for k in range(44, 49)}}
    # z-scan between strips 46 and 48: the mesh's own physical rings
    for n in names:
        f, r = fl[n], rd[n]
        z0, z1 = r["strips"][46]["z"], r["strips"][48]["z"]
        scan = []
        for z, g in f.groups:
            if z0 - 1e-9 <= z <= z1 + 1e-9:
                rec = read_ring(f, g, r["donors"])
                scan.append({k: rec[k] for k in ("z", "n_ring", "n_junctions", "window", "source", "n_box", "fallback", "box_deg", "ring_deg")})
        out["fields"][n]["z_scan_46_48"] = scan
        out["fields"][n]["at_0p95R"] = {"z_m": T112.z_of_frac(0.95), "box_deg": theta_at(f.ref_r, r["box_strip_deg"], T112.z_of_frac(0.95)), "ring_deg": theta_at(f.ref_r, r["ring_strip_deg"], T112.z_of_frac(0.95)),
                                        "box_deg_at_eta0.25": theta_at(f.ref_r, r["box_strip_deg"], T112.z_of_eta(0.25)), "ring_deg_at_eta0.25": theta_at(f.ref_r, r["ring_strip_deg"], T112.z_of_eta(0.25))}
    # re-reads of strips 47 and 48 with a forced window
    rer: dict = {}
    for k in (47, 48):
        row = {}
        for n in ("N30s", "N40s"):
            f, r = fl[n], rd[n]
            ring = f.strip_rings[k]
            row[n] = {"own": r["strips"][k]}
            for tag, src in (("W30", "N30s"), ("W40", "N40s")):
                w = rd[src]["strips"][k]["window"]
                row[n][tag] = read_ring(f, ring, r["donors"], window_override=None if w is None else tuple(w)) if w is not None else None
        d = {"D_own": row["N30s"]["own"]["box_deg"] - row["N40s"]["own"]["box_deg"] if row["N30s"]["own"]["box_deg"] is not None and row["N40s"]["own"]["box_deg"] is not None else None,
             "D_read": row["N30s"]["own"]["read_deg"] - row["N40s"]["own"]["read_deg"], "D_ring": row["N30s"]["own"]["ring_deg"] - row["N40s"]["own"]["ring_deg"]}
        for tag in ("W30", "W40"):
            a_, b_ = row["N30s"][tag], row["N40s"][tag]
            d[f"D_{tag}"] = None if a_ is None or b_ is None or a_["box_deg"] is None or b_["box_deg"] is None else a_["box_deg"] - b_["box_deg"]
        rer[str(k)] = {"reads": row, "differences_N30s_minus_N40s": d}
    out["strip47_48_rereads"] = rer
    d47 = rer["47"]["differences_N30s_minus_N40s"]
    differ = windows_differ(rer["47"]["reads"]["N30s"]["own"], rer["47"]["reads"]["N40s"]["own"])
    c1_ok = all(out["fields"][n]["c1"]["pass"] for n in ("N30s", "N40s"))
    if None in (d47["D_own"], d47["D_W30"], d47["D_W40"]):
        out["verdict_strip47"] = {"verdict": "iii", "reason": "a read at strip 47 has no box (fallback): not decidable", "windows_differ": differ}
    else:
        v, why = verdict(d47["D_own"], d47["D_W30"], d47["D_W40"], differ, c1_ok)
        out["verdict_strip47"] = {"verdict": v, "reason": why, "windows_differ": differ, "c1_ok_N30s_N40s": c1_ok}
    # strips <= 46 box / ring differences N30s - N40s (the verifier's context) and the K_eff repeat of strips 44 - 48 is left to the stored K_eff reads
    out["N30s_minus_N40s_per_strip"] = {"box": [a_ - b_ for a_, b_ in zip(rd["N30s"]["box_strip_deg"], rd["N40s"]["box_strip_deg"], strict=True)], "ring": [a_ - b_ for a_, b_ in zip(rd["N30s"]["ring_strip_deg"], rd["N40s"]["ring_strip_deg"], strict=True)]}
    # the ring read at 0.95 R: W3's definition, N20 / N30 own loads and N30s / N40s common load, stored K and K_eff fields
    ring95 = {}
    for op in ("K", "Keff"):
        for n in ("N20_t14", "N30_t14", "N30s", "N40s"):
            js = json.loads((T115 / f"shell_{n}_{op}.json").read_text())
            z95, z25 = T112.z_of_frac(0.95), T112.z_of_eta(0.25)
            ring95[f"{n}_{op}"] = {"ring_deg": theta_at(js["ref_r"], js["ring_strip_deg"], z95), "ring_deg_eta0.25": theta_at(js["ref_r"], js["ring_strip_deg"], z25), "box_deg": theta_at(js["ref_r"], js["box_strip_deg"], z95), "box_deg_eta0.25": theta_at(js["ref_r"], js["box_strip_deg"], z25)}
    out["ring_read_0p95R"] = ring95
    out["addendum_sha256"] = (T115 / "addendum1_sha256.txt").read_text().split()[0]
    a.out.write_text(json.dumps(out, indent=1, default=float) + "\n")
    print(json.dumps({"c1": {n: out["fields"][n]["c1"]["pass"] for n in names}, "verdict": out["verdict_strip47"], "D47": d47}, default=float))
    return 0


# ---------------------------------------------------------------------------------------------------------------- the large rotations
def locate_rotations(X: np.ndarray, sup: np.ndarray, u6: np.ndarray, span: np.ndarray, threshold: float = 0.5, k: int = 10, half_window: float = 0.1) -> dict:
    """Where the rotation dofs above ``threshold`` [rad] are: per node the part (``skin`` = coupling node, ``non-coupling`` = web interior / cap), the span coordinate, the chord fraction among the nodes within
    ``half_window`` [m] of its span coordinate (its section layer), the component of the largest rotation, the rotation vector's part along the local shell normal (plane fit through the ``k`` nearest nodes) and
    its part tangent to the surface.  Rows by node index."""
    from scipy.spatial import cKDTree

    from aeroelast.solvers.bem.section_contour import ring_chord_fractions

    X, u6 = np.asarray(X, float), np.asarray(u6, float)
    rot = u6[:, 3:6]
    big = np.abs(rot) > threshold
    nodes = np.flatnonzero(big.any(axis=1))
    tree, s = cKDTree(X), X @ span
    rows = []
    for nd in nodes:
        _, nb = tree.query(X[nd], k=min(k + 1, len(X)))
        n = plane_normal(X[nb])
        rv = rot[nd]
        sel = np.flatnonzero(np.abs(s - s[nd]) <= half_window)
        if len(sel) < 8:
            sel = np.argsort(np.abs(s - s[nd]))[:12]
        fr = ring_chord_fractions(X[sel], span)
        c = int(np.argmax(np.abs(rv)))
        rows.append({"node": int(nd), "part": "skin" if sup[nd] else "non-coupling", "x": X[nd].tolist(), "span_m": float(s[nd]), "chord_fraction": float(fr[int(np.flatnonzero(sel == nd)[0])]), "component": "xyz"[c],
                     "value": float(rv[c]), "rotation_xyz": rv.tolist(), "normal": n.tolist(), "normal_part": float(rv @ n), "tangential_norm": float(np.linalg.norm(rv - (rv @ n) * n)),
                     "translation_xyz": u6[nd, :3].tolist()})
    return {"threshold": threshold, "n_dofs_above": int(big.sum()), "n_nodes_above": int(len(nodes)), "rows": rows}


def cmd_rotations(a) -> int:
    out: dict = {}
    for n in ("N20_t14", "N30_t14", "N30s", "N40s"):
        st = np.load(REFS[n][0])
        span = np.asarray(st["span_dir"], float)
        for op in ("K", "Keff"):
            d = np.load(T115 / "fields" / f"{n}_{op}.npz")
            X, u6, sup = np.asarray(d["X"], float), np.asarray(d["u"], float), np.asarray(d["sup"], bool)
            rot = np.abs(u6[:, 3:6])
            loc = locate_rotations(X, sup, u6, span, threshold=0.5)
            loc["rows"].sort(key=lambda r: -abs(r["value"]))
            hist = {f"> {t}": int((rot > t).sum()) for t in (0.1, 0.5, 1.0, 2.0, 5.0)}
            top = np.unravel_index(np.argmax(rot), rot.shape)
            # the same count by part and component
            big = rot > 0.5
            by = {"skin": int(big[sup].sum()), "non-coupling": int(big[~sup].sum()), "x": int(big[:, 0].sum()), "y": int(big[:, 1].sum()), "z": int(big[:, 2].sum())}
            out[f"{n}_{op}"] = {"n_nodes": len(X), "n_coupling_nodes": int(sup.sum()), "max_rotation_abs": float(rot.max()), "max_rotation_node": int(top[0]), "max_rotation_component": "xyz"[top[1]], "max_translation_abs": float(np.abs(u6[:, :3]).max()),
                                "median_rotation_abs": float(np.median(rot)), "histogram_dofs": hist, "above_0.5_by": by, "n_dofs_above": loc["n_dofs_above"], "n_nodes_above": loc["n_nodes_above"], "rows": loc["rows"][:40]}
    a.out.write_text(json.dumps(out, indent=1, default=float) + "\n")
    print(json.dumps({k: {x: v[x] for x in ("max_rotation_abs", "max_translation_abs", "n_dofs_above", "n_nodes_above", "above_0.5_by")} for k, v in out.items()}))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("read")
    s.add_argument("--out", type=Path, default=T115 / "strip47.json")
    s.set_defaults(fn=cmd_read)
    s = sub.add_parser("rotations")
    s.add_argument("--out", type=Path, default=T115 / "rotations.json")
    s.set_defaults(fn=cmd_rotations)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
