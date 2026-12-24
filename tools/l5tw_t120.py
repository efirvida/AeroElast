"""L5 two-way T120 (odd/tasks/l5-two-way.md S5 S6; pre-set ``logs/l5_twoway/t120/README.md``, sha256 in ``preset_sha256.txt``): is T119's mesh spread of the ring twist read in the read or in the section rotation?
No structural solve: T119's stored displacement fields, plus the node lists of the rings rebuilt by the production participant on each mesh (``rings``, a job).  Nothing here is a production estimator.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t120.py rings --mesh N20_S20 --out-dir <dir>      # the participant only: coordinates, ring labels, strip rings, skin edges, box nodes of every ring
    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l5tw_t120.py read --rings-dir <dir>                       # gates, measures, verdicts -> result.json, tables.md
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parent
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(REPO))
import l5tw_t112 as T112  # noqa: E402
import l5tw_t119 as T119  # noqa: E402

T120 = REPO / "logs/l5_twoway/t120"
W = 2.39  # m, half-width of the local quadratic (one strip spacing)
W_NODE = 1.195  # m, half-width of the node window
MIN_RINGS = 7
RANGE3 = 1.693  # expected range of three independent normal draws, in sigma
GATE_DEG = 1.0e-9
RIGID_TOL_DEG = 1.0e-6
RIGID_Z = (5.0, 112.0)
PROFILE_Z = (30.0, 108.0)
ASSOC_Z = (60.0, 112.0)
OPS = ("K", "Keff")
FAMILIES = {"chordwise (S30)": (T119.CHORD_FAMILY, "chord"), "spanwise (N20)": (T119.SPAN_FAMILIES[20], "span")}
READS = ("strip", "smooth", "smooth_half", "smooth_double", "wskin", "wbox", "box")


def check_preset() -> str:
    """README.md and every addendum of T120 must match their recorded hashes (exit 3 otherwise)."""
    pairs = [(T120 / "README.md", T120 / "preset_sha256.txt")]
    pairs += [(p, T120 / f"addendum{p.stem.split('addendum')[-1]}_sha256.txt") for p in sorted(T120.glob("README_addendum*.md"))]
    for doc, h in pairs:
        if not doc.exists() or not h.exists() or hashlib.sha256(doc.read_bytes()).hexdigest() != h.read_text().split()[0]:
            print(f"{doc.name} of T120 is missing or does not match its hash: refusing to run", file=sys.stderr)
            raise SystemExit(3)
    return hashlib.sha256(pairs[0][0].read_bytes()).hexdigest()


# ---------------------------------------------------------------------------------------------------------------- pure measures
def ring_spacing(z) -> np.ndarray:
    """Half the distance between the two neighbours of each ring (the whole distance to the only one at the ends)."""
    return np.gradient(np.asarray(z, float))


def local_quadratic(z, q, at, half: float) -> np.ndarray:
    """Local quadratic least squares of ``q(z)`` (``z`` increasing; NaN rings skipped), tricube kernel of half-width ``half`` times the ring spacing, evaluated at ``at``; NaN with fewer than ``MIN_RINGS`` rings."""
    z, q = np.asarray(z, float), np.asarray(q, float)
    ok = np.isfinite(q)
    z, q = z[ok], q[ok]
    out = np.full(len(at), np.nan)
    if len(z) < MIN_RINGS:
        return out
    sp = np.abs(ring_spacing(z))
    for i, c in enumerate(np.asarray(at, float)):
        d = (z - c) / half
        sel = np.abs(d) < 1.0
        if sel.sum() < MIN_RINGS:
            continue
        w = np.sqrt((1.0 - np.abs(d[sel]) ** 3) ** 3 * sp[sel])
        out[i] = np.linalg.lstsq(np.vander(d[sel], 3) * w[:, None], q[sel] * w, rcond=None)[0][2]
    return out


def window_rotation(s, x, y, ux, uy, w) -> float:
    """Rotation [rad] about the span at s = 0 from all nodes of a window: each in-plane component on ``[1, s, s^2, x', y', s x', s y']``, x', y' relative to a quadratic centroid line; half the antisymmetric x', y'
    part; NaN when the nodes cannot determine it."""
    s, x, y, w = (np.asarray(a, float) for a in (s, x, y, w))
    keep = w > 0.0
    if keep.sum() < 14:
        return float("nan")
    s, x, y, ux, uy, rw = s[keep], x[keep], y[keep], np.asarray(ux, float)[keep], np.asarray(uy, float)[keep], np.sqrt(w[keep])
    ls = float(np.abs(s).max())
    if not ls > 0.0:
        return float("nan")
    t = s / ls
    P = np.column_stack([np.ones_like(t), t, t * t])
    c = np.linalg.lstsq(P * rw[:, None], np.column_stack([x, y]) * rw[:, None], rcond=None)[0]
    xy = np.column_stack([x, y]) - P @ c
    lr = float(np.abs(xy).max())
    if not lr > 0.0:
        return float("nan")
    e = xy / lr
    A = np.column_stack([P, e, e * t[:, None]]) * rw[:, None]
    sol, _r, rank, _sv = np.linalg.lstsq(A, np.column_stack([ux, uy]) * rw[:, None], rcond=1e-10)
    return float(0.5 * (sol[3, 1] - sol[4, 0]) / lr) if rank == 7 else float("nan")


def increment_weights(ref_r, frac: float) -> np.ndarray:
    """The weights ``w`` with ``w @ strip_deg`` = T119's twist increment from eta 0.25 at ``frac`` R (at most four strips)."""
    r = np.asarray(ref_r, float)
    out = np.zeros(len(r))
    for z, sign in ((T112.z_of_frac(frac), 1.0), (T112.z_of_eta(T119.ETA_REF), -1.0)):
        x = z + T119.HUB
        hi = int(np.clip(np.searchsorted(r, x, side="left"), 1, len(r) - 1))
        t = (x - r[hi - 1]) / (r[hi] - r[hi - 1])
        out[hi - 1] += sign * (1.0 - t)
        out[hi] += sign * t
    return out


def sigma_quantity(weights, sigma) -> float:
    weights, sigma = np.asarray(weights, float), np.asarray(sigma, float)
    sel = weights != 0.0
    return float(np.sqrt(np.sum((weights[sel] * sigma[sel]) ** 2)))


def match_nodes(X, stored_X, tol: float = 1.0e-6) -> np.ndarray:
    """``j`` with ``stored_X[j]`` = ``X``, one to one within ``tol`` m; raises otherwise.  By coordinates, not by the stored ``idx``: the node order of the participant's coupling mesh changes from process to process."""
    from scipy.spatial import cKDTree

    X, stored_X = np.asarray(X, float), np.asarray(stored_X, float)
    dist, j = cKDTree(stored_X).query(X)
    if len(X) != len(stored_X) or dist.max() > tol or len(np.unique(j)) != len(X):
        raise RuntimeError(f"the rebuilt coupling nodes are not the stored ones: {len(X)} against {len(stored_X)}, max distance {dist.max():.2e} m")
    return j


# ---------------------------------------------------------------------------------------------------------------- the pre-set's rules
def spread(q, last: int = 3) -> float:
    q = np.asarray(q, float)[-last:]
    return float(q.max() - q.min()) if np.all(np.isfinite(q)) else float("nan")


def spread_label(alt: float, strip: float, band: float) -> str:
    if not (np.isfinite(alt) and np.isfinite(strip)):
        return "NOT EVALUABLE"
    if alt <= band and alt <= 0.5 * strip:
        return "SUPPORTS"
    if alt > band and alt > 0.5 * strip:
        return "REFUTES"
    return "UNDECIDED"


def reconcile(primary: str, others) -> str:
    """UNDECIDED when any other reading has the opposite label."""
    opposite = {"SUPPORTS": "REFUTES", "REFUTES": "SUPPORTS"}.get(primary)
    return "UNDECIDED" if opposite is not None and opposite in others else primary


def roughness_label(strip_spread: float, sigma: float) -> dict:
    rho = strip_spread / (RANGE3 * sigma) if np.isfinite(sigma) and sigma > 0.0 else float("nan")
    lab = "NOT EVALUABLE" if not np.isfinite(rho) else "TOO SMALL" if rho > 3.0 else "LARGER THAN NEEDED" if rho < 1.0 / 3.0 else "CONSISTENT"
    return {"rho": float(rho), "sigma_deg": float(sigma), "label": lab}


def cell_verdict(strip_spread: float, band: float, m1: str, m4: str, m2: str) -> str:
    if strip_spread <= band:
        return "NOTHING TO EXPLAIN"
    if m1 == m4 == "SUPPORTS" and m2 in ("CONSISTENT", "LARGER THAN NEEDED"):
        return "SUPPORTED"
    return "REFUTED" if m1 == m4 == "REFUTES" else "UNDECIDED"


def radius_verdict(cells) -> str:
    t = [c for c in cells if c != "NOTHING TO EXPLAIN"]
    if not t:
        return "NOTHING TO EXPLAIN"
    return t[0] if len(set(t)) == 1 else "UNDECIDED"


def association_label(r: float) -> str:
    return "ASSOCIATED" if r >= 0.5 else "NOT ASSOCIATED" if r <= 0.2 else "WEAK"


# ---------------------------------------------------------------------------------------------------------------- the ring export (job)
def cmd_rings(a) -> int:
    """The production participant of one mesh, as T119's ``Context`` configures it, without the shell assembly or a solve."""
    check_preset()
    import l5_oneway_bd_parity as bp
    import l7a_common as c
    from aeroelast.cli.run_bem_fsi import _build_mesh
    from aeroelast.solvers.bem.force_projection import physical_ring_labels

    t0 = time.time()
    spec = T119.mesh_spec(a.mesh)
    os.environ["V2_BLADE_CHORD_DIVISIONS"] = str(spec["n"])
    cfg = T119.cfg_with_sizing(bp.production_cfg(), spec["n"], spec["aspect"])
    cfg["bem"].update(cone_structure=True, deformed_twist=True, twist_estimator="box_skin")
    cmesh, viz, _ep = _build_mesh(cfg, bp.FLUID_YAML)
    prod = c.make_participant(cfg, cmesh, viz, None)
    labels = physical_ring_labels(prod._mesh, prod._mesh_span, prod._projector._ring_gap_tolerance)
    strip_rings = [np.asarray(r, dtype=np.intp) for r in prod._strip_ring_indices]
    strip_box = [np.zeros(0, np.intp) if b is None else np.asarray(b) for b in prod._strip_box_indices]
    rings = sorted((np.flatnonzero(labels == lab) for lab in np.unique(labels)), key=lambda g: float(prod._mesh_span[g].mean()))
    rings = [g for g in rings if len(g) >= 3]
    prod._strip_ring_indices = rings  # this process only: the participant's own box rule on every ring
    prod._init_twist_estimator()
    ring_box = [np.zeros(0, np.intp) if b is None else np.asarray(b) for b in prod._strip_box_indices]

    def pack(name, lists):
        return {f"{name}_nodes": np.concatenate(lists), f"{name}_len": np.array([len(v) for v in lists])}

    a.out_dir.mkdir(parents=True, exist_ok=True)
    out = a.out_dir / f"rings_{a.mesh}.npz"
    np.savez_compressed(out, X=prod._ref_coords, span=prod._span_dir, ref_r=prod._ref_r, skin_edges=prod._skin_edges, weights_mode=str(prod.section_weights_mode), **pack("strip_ring", strip_rings), **pack("strip_box", strip_box),
                        **pack("ring", rings), **pack("ring_box", ring_box), aeroelast=sys.modules["aeroelast"].__file__, tool_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    print(f"{a.mesh}: {len(prod._ref_coords)} coupling nodes, {len(rings)} rings, {sum(len(b) > 0 for b in ring_box)} with a box, {time.time() - t0:.0f} s", flush=True)
    return 0


# ---------------------------------------------------------------------------------------------------------------- the reads on one mesh
def _unpack(d, name) -> list[np.ndarray]:
    return np.split(d[f"{name}_nodes"], np.cumsum(d[f"{name}_len"])[:-1])


class Rings:
    """One mesh's rebuilt rings with the production estimator (the package's own functions, called as ``BEMFSIParticipant._section_rotation`` calls them)."""

    def __init__(self, path: Path):
        from aeroelast.solvers.bem import section_contour as S

        d = np.load(path)
        self.S, self.X, self.span, self.ref_r, self.edges = S, d["X"], d["span"], d["ref_r"], d["skin_edges"]
        self.strip, self.strip_box, self.rings, self.boxes = (_unpack(d, n) for n in ("strip_ring", "strip_box", "ring", "ring_box"))
        self.s = self.X @ self.span
        self.u_axis, self.v_axis = S.section_plane_axes(self.span)
        self.x, self.y = self.X @ self.u_axis, self.X @ self.v_axis
        self.w_ring, self.w_box, self.w_strip, self.w_strip_box = ([S.ring_tributary_lengths(r, self.edges, self.X) for r in lst] for lst in (self.rings, self.boxes, self.strip, self.strip_box))
        self.z = np.array([self.s[r].mean() for r in self.rings])  # span coordinate (rotor frame origin: blade height + hub)
        self.z_strip = np.array([self.s[r].mean() for r in self.strip])
        self.perimeter = np.array([w.sum() for w in self.w_ring])
        self.extent = np.array([np.ptp(self.s[r]) for r in self.rings])
        sp = np.abs(ring_spacing(self.z))
        n = len(self.X)
        self.node_w_skin, self.node_w_box = np.zeros(n), np.zeros(n)
        for r, w, b, wb, h in zip(self.rings, self.w_ring, self.boxes, self.w_box, sp, strict=True):
            self.node_w_skin[r] = w * h
            if len(b):
                self.node_w_box[b] = wb * h
        self.windows = [np.flatnonzero(np.abs(self.s - c) <= W_NODE) for c in self.z_strip]

    def table(self, U):
        rs = [r for r in self.strip if len(r) >= 3]
        cen, dis = np.array([self.X[r].mean(axis=0) for r in rs]), np.array([U[r].mean(axis=0) for r in rs])
        theta, tangent = self.S.span_section_kinematics(cen, dis, self.span)
        pos = cen @ self.span
        o = np.argsort(pos, kind="stable")
        return pos[o], theta[o], tangent[o]

    def _bt(self, ring, table):
        pos, theta, tangent = table
        here = float(self.X[ring].mean(axis=0) @ self.span)
        b, t = (np.array([np.interp(here, pos, m[:, a]) for a in range(3)]) for m in (theta, tangent))
        return b, t / np.linalg.norm(t)

    def rotation(self, U, ring, w, table) -> float:
        """Degrees; NaN when the estimator has no value."""
        if len(ring) < 3:
            return float("nan")
        b, t = self._bt(ring, table)
        v = self.S.ring_section_rotation(self.X[ring], U[ring], self.span, weights=w, bending=b, tangent=t)
        return float("nan") if v is None else float(np.degrees(v))

    def nonaffine(self, U, ring, w, table) -> float:
        """Rms non-affine in-plane displacement of the ring's fit over its radius of gyration, in degrees (bending field removed as in the estimator)."""
        b, _t = self._bt(ring, table)
        k = w > 0.0
        p, wk = self.X[ring][k], w[k] / w[k].sum()
        rel = p - wk @ p
        d = U[ring][k] - np.cross(b, rel)
        ax = np.column_stack([self.u_axis, self.v_axis])
        e, dd, rw = rel @ ax, d @ ax, np.sqrt(wk)[:, None]
        A = np.column_stack([e, np.ones(len(e))])
        res = dd - A @ np.linalg.lstsq(A * rw, dd * rw, rcond=None)[0]
        return float(np.degrees(np.sqrt((wk @ (res**2)).sum() / (wk @ (e**2)).sum())))

    def windowed(self, U, box: bool) -> np.ndarray:
        nw, ux, uy = self.node_w_box if box else self.node_w_skin, U @ self.u_axis, U @ self.v_axis
        return np.degrees([window_rotation(self.s[i] - c, self.x[i], self.y[i], ux[i], uy[i], nw[i]) for i, c in zip(self.windows, self.z_strip, strict=True)])

    def strip_reads(self, U, table) -> tuple[np.ndarray, np.ndarray]:
        """The production ring read and the box_skin read (ring where the strip has no box or the box has no value)."""
        ring = np.array([self.rotation(U, r, w, table) for r, w in zip(self.strip, self.w_strip, strict=True)])
        box = np.array([self.rotation(U, r, w, table) for r, w in zip(self.strip_box, self.w_strip_box, strict=True)])
        return ring, np.where(np.isfinite(box), box, ring)

    def reads(self, U) -> dict:
        tab = self.table(U)
        ring, box = self.strip_reads(U, tab)
        prof = np.array([self.rotation(U, r, w, tab) for r, w in zip(self.rings, self.w_ring, strict=True)])
        out = {"strip": ring, "box": box, "profile": prof, "wskin": self.windowed(U, False), "wbox": self.windowed(U, True)}
        for tag, h in (("smooth", W), ("smooth_half", W / 2), ("smooth_double", 2 * W)):
            out[tag] = local_quadratic(self.z, prof, self.z_strip, h)
        out["residual"] = prof - local_quadratic(self.z, prof, self.z, W)
        out["sigma_strip"] = np.array([np.sqrt(np.nanmean(out["residual"][np.abs(self.z - c) <= W] ** 2)) for c in self.z_strip])
        out["nonaffine"] = np.array([self.nonaffine(U, r, w, tab) for r, w in zip(self.rings, self.w_ring, strict=True)])
        return out


# ---------------------------------------------------------------------------------------------------------------- gates
def gates_mesh(name: str, m: Rings, reads: dict) -> dict:
    """The gates of one mesh (pre-set section 4); ``reads``: op -> reads of the stored field."""
    g: dict = {}
    for op in OPS:
        doc = json.loads((T119.T119 / f"shell_{name}_base_{op}.json").read_text())
        path = T119.T119 / "fields" / f"{name}_base_{op}.npz"
        f = np.load(path)
        g[f"hash_{op}"] = hashlib.sha256(path.read_bytes()).hexdigest() == doc["config"]["fields_sha256"]
        g[f"coords_{op}_m"] = float(np.linalg.norm(f["X"][match_nodes(m.X, f["X"])] - m.X, axis=1).max())
        for tag, key in (("strip", "ring_strip_deg"), ("box", "box_strip_deg")):
            want, got = np.array(doc[key], float), reads[op][tag]
            g[f"repro_{tag}_{op}_deg"] = float(np.nanmax(np.abs(want - got))) if np.array_equal(np.isnan(want), np.isnan(got)) else float("inf")
    full = {r.tobytes() for r in m.rings}
    g["strip_rings_in_list"] = all(np.sort(r).astype(m.rings[0].dtype).tobytes() in full for r in m.strip)
    # a rigid rotation: 1 deg about the span, 5 deg about the edge axis
    theta = np.radians(1.0) * m.span + np.radians(5.0) * m.v_axis
    U = np.cross(theta, m.X - m.X[0])
    tab = m.table(U)
    sel = (m.z_strip - T119.HUB >= RIGID_Z[0]) & (m.z_strip - T119.HUB <= RIGID_Z[1])
    rg = {"ring": m.strip_reads(U, tab)[0], "wskin": m.windowed(U, False), "wbox": m.windowed(U, True)}
    g["rigid_deg"] = {k: float(np.nanmax(np.abs(v[sel] - 1.0))) for k, v in rg.items()}
    g["rigid_n_values"] = {k: int(np.isfinite(v[sel]).sum()) for k, v in rg.items()}
    q = 1.0 - 0.05 * m.z - 2e-4 * m.z**2
    g["smooth_deg"] = max(float(np.nanmax(np.abs(local_quadratic(m.z, q, m.z_strip, h) - (1.0 - 0.05 * m.z_strip - 2e-4 * m.z_strip**2)))) for h in (W, W / 2, 2 * W))
    g["pass"] = bool(all(g[f"hash_{o}"] and g[f"coords_{o}_m"] <= 1e-6 and g[f"repro_strip_{o}_deg"] <= GATE_DEG and g[f"repro_box_{o}_deg"] <= GATE_DEG for o in OPS)
                     and g["strip_rings_in_list"] and max(g["rigid_deg"].values()) <= RIGID_TOL_DEG and g["smooth_deg"] <= GATE_DEG)
    return g


# ---------------------------------------------------------------------------------------------------------------- the measures over the families
def residual_statistics(m: Rings, rd: dict) -> dict:
    """Lag-1 autocorrelation of the ring residuals and the Spearman associations of the pre-set's M3, over the rings of ``ASSOC_Z``."""
    from scipy.stats import spearmanr

    sel = (m.z - T119.HUB >= ASSOC_Z[0]) & (m.z - T119.HUB <= ASSOC_Z[1]) & np.isfinite(rd["residual"])
    r = rd["residual"][sel]
    out = {"n_rings": int(sel.sum()), "rms_deg": float(np.sqrt(np.mean(r**2))), "max_abs_deg": float(np.abs(r).max()), "lag1": float(np.corrcoef(r[:-1], r[1:])[0, 1])}
    for tag, v in (("nonaffine", rd["nonaffine"]), ("perimeter", m.perimeter), ("extent", m.extent)):
        dev = np.abs(v - local_quadratic(m.z, v, m.z, W))[sel]
        ok = np.isfinite(dev)
        out[f"rho_{tag}"] = float(spearmanr(np.abs(r[ok]), dev[ok]).statistic)
    return out


def cross_mesh_correlation(ma: Rings, ra, mb: Rings, rb) -> float:
    """Correlation of the residual profile of mesh a with mesh b's interpolated to a's ring heights (rings of ``ASSOC_Z``)."""
    ok = np.isfinite(rb)
    sel = (ma.z - T119.HUB >= ASSOC_Z[0]) & (ma.z - T119.HUB <= ASSOC_Z[1]) & np.isfinite(ra)
    return float(np.corrcoef(ra[sel], np.interp(ma.z[sel], mb.z[ok], rb[ok]))[0, 1])


def cell(meshes: dict, data: dict, fam, kind: str, op: str, frac: float) -> dict:
    h = T119.family_h(fam, kind)
    q = {rd: [float(increment_weights(meshes[n].ref_r, frac) @ np.where(increment_weights(meshes[n].ref_r, frac) != 0.0, data[n][op][rd], 0.0)) for n in fam] for rd in READS}
    bnd = T119.band(q["strip"][-1])
    sp = {rd: spread(v) for rd, v in q.items()}
    lab = {rd: spread_label(sp[rd], sp["strip"], bnd) for rd in READS if rd != "strip"}
    sig = [sigma_quantity(increment_weights(meshes[n].ref_r, frac), data[n][op]["sigma_strip"]) for n in fam]
    m1 = reconcile(lab["smooth"], [lab["smooth_half"], lab["smooth_double"]])
    m4 = reconcile(lab["wskin"], [lab["wbox"]])
    m2 = roughness_label(sp["strip"], float(np.sqrt(np.mean(np.square(sig[-3:])))))
    return {"values": q, "band_deg": bnd, "spread_last3": sp, "spread_all4": {rd: spread(v, 4) for rd, v in q.items()}, "labels": lab, "M1": m1, "M2": m2, "M4": m4, "sigma_per_mesh_deg": sig,
            "verdict": cell_verdict(sp["strip"], bnd, m1, m4, m2["label"]), "t119_verdict": {rd: T119.verdict(v, h) for rd, v in q.items()}}


def profile_counts(meshes: dict, data: dict, fam, kind: str, op: str) -> dict:
    """Per read over the strips of ``PROFILE_Z``: increments from eta 0.25, the spread against the band, T119's labels."""
    r = meshes[fam[0]].ref_r
    sel = (r - T119.HUB >= PROFILE_Z[0]) & (r - T119.HUB <= PROFILE_Z[1])
    z0 = T112.z_of_eta(T119.ETA_REF)
    out = {"n_strips": int(sel.sum())}
    for rd in ("strip", "smooth", "wskin", "wbox", "box"):
        q = np.array([data[n][op][rd] - T112.theta_at_z(r, data[n][op][rd], z0) for n in fam])[:, sel]
        sp = np.array([spread(c) for c in q.T])
        v = [x["label"] for x in T119.profile_verdicts(q, T119.family_h(fam, kind))]
        out[rd] = {"n_spread_within_band": int(sum(s <= T119.band(c) for s, c in zip(sp, q[-1], strict=True))), "median_spread_deg": float(np.nanmedian(sp)), "max_spread_deg": float(np.nanmax(sp)), "n_nan": int(np.isnan(sp).sum()),
                   "n_converged": v.count("CONVERGED"), "n_within_band_label": sum(x.startswith("WITHIN") for x in v)}
    return out


# ---------------------------------------------------------------------------------------------------------------- the read
def cmd_read(a) -> int:
    preset = check_preset()
    meshes = {n: Rings(a.rings_dir / f"rings_{n}.npz") for n in T119.MESHES}
    data: dict = {}
    for n, m in meshes.items():
        data[n] = {}
        for op in OPS:
            f = np.load(T119.T119 / "fields" / f"{n}_base_{op}.npz")
            data[n][op] = m.reads(f["U"][match_nodes(m.X, f["X"])])
        print("read", n, flush=True)
    gates = {n: gates_mesh(n, m, data[n]) for n, m in meshes.items()}
    ok = all(g["pass"] for g in gates.values())
    a.out_dir.mkdir(parents=True, exist_ok=True)
    (a.out_dir / "gates.json").write_text(json.dumps({"pass": ok, "preset_sha256": preset, "meshes": gates}, indent=1) + "\n")
    print("gates", "PASS" if ok else "FAIL")
    if not ok:
        print("a gate failed: every measure and verdict is WITHHELD (gates.json)")
        return 1
    cells = {f"{op}|{fam}|{fr}": cell(meshes, data, *FAMILIES[fam], op, fr) for fr in T119.FRACS for op in OPS for fam in FAMILIES}
    radii = {str(fr): radius_verdict([c["verdict"] for k, c in cells.items() if k.endswith(f"|{fr}")]) for fr in T119.FRACS}
    stats = {n: {op: residual_statistics(meshes[n], data[n][op]) for op in OPS} for n in meshes}
    fine = [n for n in meshes if T119.MESHES[n][0] >= 20]
    assoc = {op: {t: {"median": (v := float(np.median([stats[n][op][f"rho_{t}"] for n in fine]))), "label": association_label(v)} for t in ("nonaffine", "perimeter", "extent")} for op in OPS}
    cross = {op: {f"{x} / {y}": cross_mesh_correlation(meshes[x], data[x][op]["residual"], meshes[y], data[y][op]["residual"]) for fam, _k in FAMILIES.values() for x, y in zip(fam[:-1], fam[1:], strict=True)} for op in OPS}
    prof = {f"{op}|{fam}": profile_counts(meshes, data, *FAMILIES[fam], op) for op in OPS for fam in FAMILIES}
    doc = {"preset_sha256": preset, "tool_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), "gates_pass": ok, "radius_verdicts": radii, "cells": cells, "residual_statistics": stats, "association": assoc,
           "cross_mesh_residual_correlation": cross, "profile": prof,
           "strip_values": {n: {op: {rd: data[n][op][rd].tolist() for rd in (*READS, "sigma_strip")} for op in OPS} for n in meshes}, "strip_ring_span_m": {n: m.z_strip.tolist() for n, m in meshes.items()}}
    (a.out_dir / "result.json").write_text(json.dumps(doc) + "\n")
    np.savez_compressed(a.out_dir / "profiles.npz", **{f"{n}_{op}_{k}": data[n][op][k] for n in meshes for op in OPS for k in ("profile", "residual", "nonaffine")}, **{f"{n}_{k}": getattr(m, k) for n, m in meshes.items() for k in ("z", "perimeter", "extent")})
    (a.out_dir / "tables.md").write_text(render(doc))
    print(json.dumps(radii))
    return 0


def render(doc: dict) -> str:
    L = ["# T120 tables (generated by tools/l5tw_t120.py; every read except `strip` is NOT the production read)", "", "## Cells: spread over the last three levels, deg", "",
         "| cell | band | strip | smooth W | W/2 | 2W | wskin | wbox | box (T119) | M1 | M2 (rho, sigma) | M4 | verdict |", "|" + "---|" * 13]
    for k, c in doc["cells"].items():
        s = c["spread_last3"]
        L.append(f"| {k.replace('|', ' / ')} R | {c['band_deg']:.4f} | " + " | ".join(f"{s[r]:.4f}" for r in ("strip", "smooth", "smooth_half", "smooth_double", "wskin", "wbox", "box"))
                 + f" | {c['M1']} | {c['M2']['label']} ({c['M2']['rho']:.2f}, {c['M2']['sigma_deg']:.4f}) | {c['M4']} | **{c['verdict']}** |")
    L += ["", "## Values per level (coarse to fine), deg, and T119's convergence label", "", "| cell | read | values | all-4 spread | label |", "|---|---|---|---|---|"]
    for k, c in doc["cells"].items():
        for r in ("strip", "smooth", "wskin", "wbox"):
            v = c["t119_verdict"][r]
            L.append(f"| {k.replace('|', ' / ')} R | {r} | " + " / ".join(f"{x:.4f}" for x in c["values"][r]) + f" | {c['spread_all4'][r]:.4f} | {v['label']} |")
    L += ["", "## Ring residuals about the smooth profile, z 60 - 112 m", "", "| mesh | op | rings | rms deg | max deg | lag-1 | rho nonaffine | rho perimeter | rho extent |", "|" + "---|" * 9]
    for n, d in doc["residual_statistics"].items():
        for op, s in d.items():
            L.append(f"| {n} | {op} | {s['n_rings']} | {s['rms_deg']:.4f} | {s['max_abs_deg']:.4f} | {s['lag1']:.2f} | {s['rho_nonaffine']:.2f} | {s['rho_perimeter']:.2f} | {s['rho_extent']:.2f} |")
    L += ["", "Association (median, meshes N >= 20): " + json.dumps(doc["association"]), "", "Residual correlation between meshes: " + json.dumps(doc["cross_mesh_residual_correlation"]), "", "## Profile, strips z 30 - 108 m", "",
          "| op / family | read | strips | spread within band | median spread | max spread | CONVERGED | within-band labels | no value |", "|" + "---|" * 9]
    for k, p in doc["profile"].items():
        for r in ("strip", "smooth", "wskin", "wbox", "box"):
            x = p[r]
            L.append(f"| {k.replace('|', ' / ')} | {r} | {p['n_strips']} | {x['n_spread_within_band']} | {x['median_spread_deg']:.4f} | {x['max_spread_deg']:.4f} | {x['n_converged']} | {x['n_within_band_label']} | {x['n_nan']} |")
    return "\n".join([*L, "", "Radius verdicts: " + json.dumps(doc["radius_verdicts"]), ""])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("rings")
    s.add_argument("--mesh", choices=sorted(T119.MESHES), required=True)
    s.add_argument("--out-dir", type=Path, required=True)
    s.set_defaults(fn=cmd_rings)
    s = sub.add_parser("read")
    s.add_argument("--rings-dir", type=Path, default=T120 / "rings")
    s.add_argument("--out-dir", type=Path, default=T120)
    s.set_defaults(fn=cmd_read)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
