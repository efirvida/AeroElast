"""L5 two-way T119 (odd/tasks/l5-two-way.md S5 S6; pre-set ``logs/l5_twoway/t119/README.md``, sha256 in ``preset_sha256.txt``): the mesh convergence study of the blade's twist PROFILE as a quantity of its own, static, K operator
(K_eff as a second, labelled operator), ONE common load field on every mesh (no coupled run).  This file holds the matrix, the pure rules (tested in ``tools/tests/test_l5tw_t119.py``) and the drivers; the tables
and the verdicts are produced by ``tools/l5tw_t119_read.py`` from the stored products.

The builders, the read and the solve are the existing ones, imported: T98's ``Context`` (the production participant, the shell mesh, the coupling index, ``read``), T112's ``backward_error`` / ``theta_at_z`` /
``z_of_frac``, T113's ``provenance``, T115's ``conservation``, T35's way of putting the same strip load on a mesh (the strips of the N30 run through the mesh's OWN production projector).  Nothing under ``src/`` or
``crates/`` is changed: the sizing arguments reach the mesher through the builder's own keyword arguments (``span_aspect``) and the participant's configuration; the web-thickness floor is the mesher's own function
``floor_web_thickness`` applied to the raw arrays by a wrapper in this file.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t119.py mesh-one --mesh N20_S20 --out <json> [--floors]                    # J1: the mesh as the code builds it, no solve
    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t119.py shell --mesh N20_S20 --variants base,F1,F5 --ops K,Keff --out-dir <dir> [--smoke]
    scripts/aeroenv.sh python tools/l5tw_t119.py snapshot --dir <dir> [--extra <file> ...]                                                     # manifest, sha256 list and byte copies of the files a job runs
"""

from __future__ import annotations

import argparse
import contextlib
import dataclasses
import hashlib
import json
import os
import shutil
import sys
import time
import traceback
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parent
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(REPO))
import l5tw_t112 as T112  # noqa: E402
import l5tw_t113 as B  # noqa: E402
import l5tw_t115_read as R115  # noqa: E402

T119 = REPO / "logs/l5_twoway/t119"
WORK_ROOT = "l5_twoway/t119"  # under $SCRATCH
HUB = T112.HUB
STRIPS_FROM = REPO / "logs/l5_twoway/t28/means.npz"  # T35's strip source: the N30 coupled run's mean strip loads
REF_LOAD = REPO / "logs/l5_twoway/t35/proxy_n30s.npz"  # the same strips through the N30 projector (T35), the reference of the conservation gate and the load control
T115_REF = {"K": REPO / "logs/l5_twoway/t115/shell_N30s_K.json", "Keff": REPO / "logs/l5_twoway/t115/shell_N30s_Keff.json"}  # T115's N30s runs: the control of the whole chain

# ---------------------------------------------------------------------------------------------------------------- the matrix (pre-set section 2)
MESHES: dict[str, tuple[int, int]] = {  # name -> (N, S): chordwise size c / N, spanwise size c / S (span_aspect = N / S); the meshes that are SOLVED: every one passed the quality gate in the scans J1 / J1b
    "N15_S30": (15, 30), "N20_S15": (20, 15), "N20_S20": (20, 20), "N20_S25": (20, 25), "N20_S30": (20, 30), "N30_S30": (30, 30), "N40_S30": (40, 30)}
GATE_REJECTED: dict[str, tuple[int, int]] = {  # scanned (J1 11797828, J1b 11797858) and REJECTED by the mesher's quality gate (aspect ratio above 10): never solved, never repaired; `mesh-one` only
    "N20_S35": (20, 35), "N20_S40": (20, 40), "N30_S20": (30, 20), "N30_S25": (30, 25), "N30_S35": (30, 35), "N30_S40": (30, 40)}
CHORD_FAMILY = ("N15_S30", "N20_S30", "N30_S30", "N40_S30")  # chordwise refinement at the fixed spanwise size c / 30
SPAN_FAMILIES = {20: ("N20_S15", "N20_S20", "N20_S25", "N20_S30")}  # spanwise refinement at the fixed chordwise size c / 20; at c / 30 only S30 passes the gate, so no N30 spanwise family exists
FLOORS = {"F1": 0.001, "F5": 0.005}  # web_min_thickness [m]: 1 mm is the value of the production run meshes, 5 mm the largest of T40
FLOOR_MESHES = ("N20_S20", "N30_S30")
VARIANTS = ("base", *FLOORS)
CTL_VARIANT, CTL_MESH = "ctl", "N30_S30"  # addendum 2: the chain control, N30_S30 unfloored under T35's STORED field (the load T115 applied), not under the common load

CONSERVE_FORCE = 1.0e-9  # relative force-resultant difference of a mapped load against the reference load (3-vector norms)
CONSERVE_MOMENT = 1.0e-3  # relative moment-resultant difference about the hub
LOAD_CTL = 1.0e-9  # relative L2 difference of the load field of N30_S30 against T35's stored N30s field, node by node
CTL_T115_DEG = 1.0e-9  # N30_S30 base reproduces T115's N30s strip reads
BE_TOL = 1.0e-12  # normwise backward error of every solve (infinity norm), as T115's G-store-BE
BAND_REL = 0.01  # S6: |q(N) - q(N30)| <= 1 % ...
BAND_ABS_DEG = 0.01  # ... with an absolute floor where 1 % of the local twist is smaller than this
NEUTRAL_Z_MAX_M = 105.0  # web-floor neutrality: strips up to this height (about 2.5 chords of the tip region below the web end at 112.2 m)
NEUTRAL_TOL_DEG = 0.005
ROT_THRESHOLD = 0.5  # rad
WEB_END_WINDOW = (112.0, 112.35)  # m, the height of the webs' free end (eta 0.9592 = 112.22 m)
FRACS = (0.6, 0.8, 0.95)
ETA_REF = 0.25


def mesh_spec(name: str) -> dict:
    n, s = {**MESHES, **GATE_REJECTED}[name]
    return {"name": name, "n": n, "s": s, "aspect": n / s, "h_chord_over_c": 1.0 / n, "h_span_over_c": 1.0 / s}


def family_h(family, kind: str) -> list[float]:
    """The refinement parameter of each member: ``1 / N`` (``chord``) or ``1 / S`` (``span``)."""
    if kind not in ("chord", "span"):
        raise ValueError(f"kind must be chord or span, got {kind!r}")
    return [1.0 / MESHES[m][0 if kind == "chord" else 1] for m in family]


def check_preset() -> str:
    """README.md and every ``README_addendum*.md`` of T119 must match their recorded hashes (exit 3 otherwise); returns the README's hash."""
    pairs = [(T119 / "README.md", T119 / "preset_sha256.txt")]
    pairs += [(p, T119 / f"addendum{p.stem.split('addendum')[-1]}_sha256.txt") for p in sorted(T119.glob("README_addendum*.md"))]
    for doc, h in pairs:
        if not doc.exists() or not h.exists() or hashlib.sha256(doc.read_bytes()).hexdigest() != h.read_text().split()[0]:
            print(f"{doc.name} of T119 is missing or does not match its hash: refusing to run", file=sys.stderr)
            raise SystemExit(3)
    return hashlib.sha256(pairs[0][0].read_bytes()).hexdigest()


# ---------------------------------------------------------------------------------------------------------------- sizing and the web floor
def cfg_with_sizing(cfg: dict, n: int, aspect: float) -> dict:
    """A copy of the participant's configuration with the chordwise division ``n`` and the span aspect of the mesh (the shell builder gets the same through its keyword arguments)."""
    out = json.loads(json.dumps(cfg))
    params = out["mesh"]["generator"]["params"]
    params["chord_divisions"], params["span_aspect"] = int(n), float(aspect)
    return out


def floored_raw(raw: dict, floor: float | None) -> dict:
    """The raw arrays of a blade mesh with the web laminate floored at ``floor`` [m] where the webs taper to zero: the mesher's own ``floor_web_thickness`` (``src/aeroelast/core/mesh/gmsh_blade.py``), applied to a copy;
    coordinates, connectivity and areas are the unfloored mesh's."""
    from aeroelast.core.mesh.gmsh_blade import floor_web_thickness

    if floor is None:
        raise ValueError("floored_raw: floor is None; the unfloored mesh is the raw arrays themselves")
    return floor_web_thickness(dict(raw), float(floor))


@contextlib.contextmanager
def blade_builder(aspect: float, floor: float | None):
    """``tests.support.v2_blade.build_v2_blade`` with the span aspect of the mesh and, when ``floor`` is given, the web floor applied to the raw arrays before the mesh is made; restored afterwards (T14's
    ``build_shell`` imports it at call time, so the cone, the assembler and the section properties stay the existing ones)."""
    import tests.support.v2_blade as V

    orig = V.build_v2_blade

    def patched(element_size=0.25, collapse_ratio=None, skin_reference="mid", *, eta_bounds=(0.0, 1.0), mesher=None, es_range=None, chord_divisions=None, **kw):
        if floor is None:
            return orig(element_size, collapse_ratio, skin_reference, eta_bounds=eta_bounds, mesher=mesher, es_range=es_range, chord_divisions=chord_divisions, span_aspect=aspect, **kw)
        raw = V.load_raw(element_size, collapse_ratio, eta_bounds, mesher=mesher, es_range=es_range, chord_divisions=chord_divisions, span_aspect=aspect, **kw)
        return V.mesh_from_raw(floored_raw(raw, floor), skin_reference)

    V.build_v2_blade = patched
    try:
        yield
    finally:
        V.build_v2_blade = orig


# ---------------------------------------------------------------------------------------------------------------- the load gate
def conserve_gate(Xa, Fa, Xb, Fb) -> dict:
    """T115's ``conservation`` (force resultant and moment resultant about the hub of load ``b`` against ``a``, relative to ``a``) judged against THIS unit's tolerances."""
    r = R115.conservation(Xa, Fa, Xb, Fb)
    r["pass"] = bool(r["force_rel"] <= CONSERVE_FORCE and r["moment_rel"] <= CONSERVE_MOMENT)
    r["tolerances"] = {"force": CONSERVE_FORCE, "moment": CONSERVE_MOMENT}
    return r


# ---------------------------------------------------------------------------------------------------------------- the twist profile
def twist_summary(ref_r, ring_deg, box_deg) -> dict:
    """Twist increments from eta 0.25 of the production RING read and of the box_skin read: at every strip (the value of the strip minus the value at eta 0.25 interpolated between its strips) and at 0.6 / 0.8 /
    0.95 R (T112's ``theta_at_z``: linear between the two strips that bracket the radius, NaN when either has no read)."""
    ref_r = np.asarray(ref_r, float)
    out: dict = {}
    for tag, deg in (("ring", ring_deg), ("box", box_deg)):
        deg = np.asarray(deg, float)
        z0 = T112.z_of_eta(ETA_REF)
        t0 = T112.theta_at_z(ref_r, deg, z0)
        out[f"{tag}_at_eta025"] = float(t0)
        out[f"{tag}_increment_strip_deg"] = (deg - t0).tolist()
        out[f"{tag}_at"] = {str(f): float(T112.theta_at_z(ref_r, deg, T112.z_of_frac(f))) for f in FRACS}
        out[f"{tag}_increment_at"] = {str(f): float(out[f"{tag}_at"][str(f)] - t0) for f in FRACS}
    return out


def rotation_stats(u6, z, sup, threshold: float = ROT_THRESHOLD) -> dict:
    """The rotation dofs (columns 3:6 of the nodal displacement, rad): the maximum and where it is, how many dofs and nodes exceed ``threshold`` (strictly), split by coupling / non-coupling nodes, and the web-end
    group (non-coupling nodes in ``WEB_END_WINDOW`` m of the blade axis)."""
    u6, z, sup = np.asarray(u6, float), np.asarray(z, float), np.asarray(sup, bool)
    rot = np.abs(u6[:, 3:6])
    above = rot > threshold
    per_node = rot.max(axis=1)
    k = int(np.argmax(per_node))
    in_w = (~sup) & (z >= WEB_END_WINDOW[0]) & (z <= WEB_END_WINDOW[1])
    return {"threshold_rad": threshold, "max_rot_rad": float(per_node[k]), "node_of_max": k, "z_of_max_m": float(z[k]), "max_at_coupling_node": bool(sup[k]),
            "n_dofs_above": int(above.sum()), "n_nodes_above": int(above.any(axis=1).sum()), "n_dofs_above_coupling": int(above[sup].sum()), "n_dofs_above_noncoupling": int(above[~sup].sum()),
            "n_nodes": int(len(z)), "web_end": {"window_m": list(WEB_END_WINDOW), "n_nodes": int(in_w.sum()), "n_nodes_above": int(above[in_w].any(axis=1).sum()), "n_dofs_above": int(above[in_w].sum()),
                                                "max_rot_rad": float(per_node[in_w].max()) if in_w.any() else 0.0}}


# ---------------------------------------------------------------------------------------------------------------- the convergence verdict (pre-set section 4)
def band(q_fine: float) -> float:
    """The band of a quantity at a radius: ``BAND_REL`` of the finest-level value, not smaller than ``BAND_ABS_DEG`` (deg)."""
    v = abs(float(q_fine))
    return BAND_ABS_DEG if not np.isfinite(v) else max(BAND_REL * v, BAND_ABS_DEG)


def _ratio_of_order(p: float, h1: float, h2: float, h3: float) -> float:
    return (h1**p - h2**p) / (h2**p - h3**p)


def observed_order(q1: float, q2: float, q3: float, h1: float, h2: float, h3: float, p_max: float = 8.0, p_min: float = 0.05) -> float | None:
    """The order p of ``q = q_inf + C h^p`` from three levels (h1 > h2 > h3, unequal ratios allowed): solves ``(q2 - q1) / (q3 - q2) = (h1^p - h2^p) / (h2^p - h3^p)``; None when the differences have opposite signs or
    shrink more slowly than any order above ``p_min`` allows; capped at ``p_max`` when they shrink faster."""
    d1, d2 = q2 - q1, q3 - q2
    if d1 * d2 <= 0.0:
        return None
    ratio = d1 / d2
    if ratio <= _ratio_of_order(p_min, h1, h2, h3):
        return None
    if ratio >= _ratio_of_order(p_max, h1, h2, h3):
        return p_max
    lo, hi = p_min, p_max
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if _ratio_of_order(mid, h1, h2, h3) < ratio:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _verdict3(q3, h3) -> dict:
    q1, q2, q3_ = (float(x) for x in q3)
    h1, h2, h3_ = (float(x) for x in h3)
    d1, d2 = q2 - q1, q3_ - q2
    bnd = band(q3_)
    out = {"label": None, "diffs_deg": [d1, d2], "band_deg": bnd, "last_diff_pct_of_finest": 100.0 * abs(d2) / abs(q3_) if q3_ != 0.0 else float("nan"), "monotone": bool(d1 * d2 >= 0.0), "order": None,
           "extrapolated_error_deg": None, "levels_used": 3}
    if not np.all(np.isfinite([q1, q2, q3_])):
        out.update(label="NOT EVALUABLE", monotone=None)
        return out
    if abs(d2) > bnd:
        out["label"] = "NOT CONVERGED"
        return out
    if not out["monotone"]:
        out["label"] = "WITHIN BAND, NON-MONOTONE"
        return out
    if d2 == 0.0 and d1 == 0.0:
        out.update(label="CONVERGED", extrapolated_error_deg=0.0)
        return out
    if abs(d2) > abs(d1):
        out["label"] = "WITHIN BAND, NOT CONTRACTING"
        return out
    p = observed_order(q1, q2, q3_, h1, h2, h3_)
    if p is None and d2 != 0.0:
        out["label"] = "WITHIN BAND, NOT CONTRACTING"
        return out
    out["order"] = p
    if d2 == 0.0:
        out.update(label="CONVERGED", extrapolated_error_deg=0.0, order=None)
        return out
    out["extrapolated_error_deg"] = float(abs(d2) * h3_**p / (h2**p - h3_**p))
    out["label"] = "CONVERGED" if out["extrapolated_error_deg"] <= bnd else "NOT CONVERGED"
    return out


def verdict(q, h) -> dict:
    """The per-radius convergence verdict of one quantity along one family (levels coarse to fine, ``h`` decreasing): the successive differences (deg and % of the finest value) against the band; monotonicity; the
    observed order and the Richardson estimate of the remaining error of the finest level, from the LAST THREE levels (a four-level family also reports its first three).  CONVERGED needs: last difference within the band,
    the last two differences of one sign and not growing, an order that exists and a remaining error within the band.  Non-monotone within the band is reported as such, never as converged; two levels give no order."""
    q = np.asarray(q, float)
    h = np.asarray(h, float)
    n = len(q)
    diffs = [float(q[i + 1] - q[i]) for i in range(n - 1)]
    if n < 2:
        return {"label": "NOT EVALUABLE", "diffs_deg": diffs, "levels_used": n, "monotone": None, "order": None, "extrapolated_error_deg": None, "band_deg": band(float("nan")), "last_diff_pct_of_finest": float("nan"), "first_three": None}
    if n == 2:
        lab = "NOT EVALUABLE" if not np.all(np.isfinite(q)) else "TWO LEVELS: NO ORDER"
        return {"label": lab, "diffs_deg": diffs, "levels_used": 2, "monotone": None, "order": None, "extrapolated_error_deg": None, "band_deg": band(q[-1]),
                "last_diff_pct_of_finest": 100.0 * abs(diffs[-1]) / abs(q[-1]) if q[-1] != 0.0 and np.isfinite(diffs[-1]) else float("nan"), "first_three": None}
    out = _verdict3(q[-3:], h[-3:])
    out["diffs_deg"] = diffs
    out["first_three"] = _verdict3(q[:3], h[:3]) if n >= 4 else None
    return out


def profile_verdicts(levels, h) -> list[dict]:
    """``verdict`` for every column of ``levels`` (shape (level, strip))."""
    levels = np.asarray(levels, float)
    return [verdict(levels[:, k], h) for k in range(levels.shape[1])]


# ---------------------------------------------------------------------------------------------------------------- the web floor against its baseline
def neutral_inboard(base, floored, z, z_max: float = NEUTRAL_Z_MAX_M, tol: float = NEUTRAL_TOL_DEG) -> dict:
    """The floor must leave the twist alone away from the web end: the largest |floored - base| over the strips up to ``z_max`` m that both reads have; passes iff there is at least one such strip and it is within
    ``tol`` (inclusive)."""
    base, floored, z = np.asarray(base, float), np.asarray(floored, float), np.asarray(z, float)
    sel = (z <= z_max) & np.isfinite(base) & np.isfinite(floored)
    if not sel.any():
        return {"pass": False, "max_abs_deg": float("nan"), "worst_strip": None, "n_strips": 0, "z_max_m": z_max, "tol_deg": tol}
    d = np.abs(floored - base)
    d[~sel] = -1.0
    k = int(np.argmax(d))
    return {"pass": bool(d[k] <= tol), "max_abs_deg": float(d[k]), "worst_strip": k, "n_strips": int(sel.sum()), "z_max_m": z_max, "tol_deg": tol}


# ---------------------------------------------------------------------------------------------------------------- J1: the mesh as built
def _mesh_facts(name: str, floors: bool) -> dict:  # noqa: PLR0915
    """The configuration the code builds for one matrix mesh: the sizing arguments, the cache state, counts, spanwise rings and spacing, the aspect-ratio statistics, the quality gate on the final mesh and the
    participant's own mesh (the production path) against the shell mesh's coordinates."""
    spec = mesh_spec(name)
    import tests.support.v2_blade as V
    from aeroelast.core.mesh.gmsh_blade import final_quality_gate
    from aeroelast.models.blade.numad.mesh_gen.gmsh_skin import element_metrics

    sizing = {"chord_divisions": float(spec["n"]), "span_aspect": spec["aspect"], "min_band_elements": 2, "min_band_fraction": 1.0, "h_range": [0.05, 0.25], "skin_reference": "mid", "mesher": "gmsh"}
    doc: dict = {"mesh": name, **{k: spec[k] for k in ("n", "s", "aspect")}, "sizing_arguments": sizing, "env": {k: v for k, v in sorted(os.environ.items()) if k.startswith(("V2_BLADE", "OMP_", "SLURM_JOB_ID", "SCRATCH"))}}
    key = V.cache_key(0.25, None, (0.0, 1.0), V.DEFAULT_YAML, V.MIN_STRIP_M, "gmsh", chord_divisions=float(spec["n"]), span_aspect=spec["aspect"], min_band_elements=2, min_band_fraction=1.0)
    path = V.cache_path(key)
    doc["cache"] = {"key": key[:24], "existed_before": path.exists()}
    t0 = time.time()
    raw = V.load_raw(0.25, None, (0.0, 1.0), mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=float(spec["n"]), span_aspect=spec["aspect"])
    mesh, _props = V.mesh_from_raw(raw, "mid")
    doc["builder_s"] = time.time() - t0
    doc["cache"]["file_mb"] = path.stat().st_size / 1e6 if path.exists() else None
    x = np.asarray(mesh.coords_array, float)
    doc["n_nodes"], doc["n_elements"] = int(len(x)), int(mesh.elements_count)
    doc["element_sets"] = {k: len(v.elements) for k, v in mesh.element_sets.items() if not k.startswith("SEC")}
    xi = V._inset(raw)
    gate = final_quality_gate(raw, xi, raise_on_fail=False)
    doc["quality_gate_final"] = {"passed": bool(gate["passed"]), "violations": gate["violations"], "limits": gate["limits"], "per_surface": gate["per_surface"]}
    met = element_metrics(xi, np.asarray(raw["elements"]), np.asarray(raw["normals"], float))
    surf = np.array([str(s) for s in raw["surfaces"]])
    doc["aspect_ratio"] = {}
    for tag, sel in (("all", np.ones(len(surf), bool)), ("skin", surf == "skin"), ("web", np.char.startswith(surf, "web"))):
        if sel.any():
            ar, ang = np.asarray(met["aspect"])[sel], np.asarray(met["min_angle"])[sel]
            doc["aspect_ratio"][tag] = {"n": int(sel.sum()), "mean": float(ar.mean()), "median": float(np.median(ar)), "p95": float(np.percentile(ar, 95)), "max": float(ar.max()), "min_angle_deg_min": float(ang.min())}
    from production_rings import mesh_rings

    rings = mesh_rings(mesh)
    zr = np.array([x[g, 2].mean() for g in rings])
    sizes = np.array([len(g) for g in rings])
    chord = _chord_at_z
    dz = np.diff(zr)
    doc["rings"] = {"n_rings": len(rings), "ring_nodes_min_med_max": [int(sizes.min()), int(np.median(sizes)), int(sizes.max())], "z_first_last_m": [float(zr[0]), float(zr[-1])], "spacing_m": {"mean": float(dz.mean()), "median": float(np.median(dz)), "min": float(dz.min()), "max": float(dz.max())}}
    doc["spacing_over_chord_at_z"] = {}
    for zq in (20.0, 40.0, 60.0, 80.0, 100.0, 110.0):
        k = int(np.argmin(np.abs(zr - zq)))
        lo, hi = max(k - 1, 0), min(k + 1, len(zr) - 1)
        loc = float((zr[hi] - zr[lo]) / max(hi - lo, 1))
        doc["spacing_over_chord_at_z"][str(zq)] = {"z_ring_m": float(zr[k]), "chord_m": chord(float(zr[k])), "local_spacing_m": loc, "chord_over_spacing": chord(float(zr[k])) / loc, "ring_nodes": int(sizes[k])}
    if floors and name in FLOOR_MESHES:
        doc["web_floor"] = {}
        for tag, f in FLOORS.items():
            fr = floored_raw(raw, f)["web_floor"]
            doc["web_floor"][tag] = {"min_thickness_m": f, "n_changed": fr["n_changed"], "added_mass_kg": fr["added_mass_kg"],
                                      "per_web": {w: {k: v for k, v in e.items() if k in ("n_elements", "n_changed", "thinnest_before_m", "eta_centre_range_changed")} for w, e in fr["per_web"].items()}}
    doc["participant"] = _participant_check(spec, mesh)
    return doc


def _chord_at_z(z: float) -> float:
    from scipy.interpolate import PchipInterpolator
    import yaml

    chord = yaml.load(T112.SRC_YAML.read_bytes(), Loader=yaml.Loader)["components"]["blade"]["outer_shape"]["chord"]
    return float(PchipInterpolator(chord["grid"], chord["values"])(min(max(z / 117.0, 0.0), 1.0)))


def _participant_check(spec: dict, builder_mesh) -> dict:
    """The mesh the production participant builds for this sizing (``_build_mesh`` on the fluid yaml with the sizing replaced; its own quality gate) against the builder mesh coned the same way: every coupling node of
    the participant's mesh is a vertex of the shell mesh (the rule of ``l7a_common.coupling_index``)."""
    import copy

    import l5_oneway_bd_parity as bp
    from aeroelast.cli.run_bem_fsi import _build_mesh
    from aeroelast.core.mesh.cone import cone_mesh
    from scipy.spatial import cKDTree

    out: dict = {}
    t0 = time.time()
    try:
        cfg = cfg_with_sizing(bp.production_cfg(), spec["n"], spec["aspect"])
        cfg["bem"]["cone_structure"] = True
        cmesh, viz, _ep = _build_mesh(cfg, bp.FLUID_YAML)
        out["participant_mesh_s"] = time.time() - t0
        shell = copy.deepcopy(builder_mesh)
        cone_mesh(shell, -4.0, (0.0, 0.0, -HUB))
        xc, xs = np.asarray(cmesh.coords_array, float), np.asarray(shell.coords_array, float)
        dist, idx = cKDTree(xs).query(xc)
        out.update({"ok": True, "n_coupling_nodes": int(len(xc)), "max_dist_m": float(dist.max()), "unique": bool(len(np.unique(idx)) == len(xc)), "subset": bool(dist.max() <= 1e-6 and len(np.unique(idx)) == len(xc)),
                    "viz_nodes": None if viz is None else int(viz.node_count)})
    except Exception as exc:  # noqa: BLE001  (a rejection by the gate is a result of the scan)
        out.update({"ok": False, "error_type": type(exc).__name__, "error": str(exc)[:600], "traceback_tail": traceback.format_exc().splitlines()[-6:]})
    return out


def cmd_mesh_one(a) -> int:
    """J1 runs BEFORE the pre-set exists (the mesh facts are what the pre-set states), so this command does not check it."""
    os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
    t0 = time.time()
    try:
        doc = _mesh_facts(a.mesh, a.floors)
        doc["build_ok"] = True
    except Exception as exc:  # noqa: BLE001  (the scan records a rejected mesh)
        doc = {"mesh": a.mesh, **{k: mesh_spec(a.mesh)[k] for k in ("n", "s", "aspect")}, "build_ok": False, "error_type": type(exc).__name__, "error": str(exc)[:800], "traceback_tail": traceback.format_exc().splitlines()[-8:]}
    doc.update({"T119_tool_sha256": B.sha256_of(Path(__file__)), "elapsed_s": time.time() - t0})
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(f"mesh {a.mesh}: " + (f"{doc['n_nodes']} nodes, {doc['n_elements']} elements, rings {doc['rings']['n_rings']}, final gate {doc['quality_gate_final']['passed']}, participant {doc['participant'].get('subset')}" if doc["build_ok"]
                                else f"REJECTED {doc['error_type']}: {doc['error'][:200]}") + f" ({doc['elapsed_s']:.0f} s)", flush=True)
    return 0


# ---------------------------------------------------------------------------------------------------------------- the shell runs
@contextlib.contextmanager
def _patched_context(spec: dict):
    """What ``tools/l5tw_t98_run.Context`` builds for N20 gets this mesh's sizing: the shell builder with the span aspect, the participant's configuration with both divisions, the stored n20 structure only as a file the
    constructor loads (its ``ref_r`` is replaced by the participant's afterwards)."""
    import l5_oneway_bd_parity as bp
    import l5tw_t33_twist_diag as T33
    import l5tw_t98_run as R98

    saved = (bp.production_cfg, T33.structure_path, R98.R14.build_shell)
    orig_cfg, orig_build = bp.production_cfg, R98.R14.build_shell
    bp.production_cfg = lambda: cfg_with_sizing(orig_cfg(), spec["n"], spec["aspect"])
    T33.structure_path = lambda _m: saved[1]("n20")

    def build_shell(cone, chord_divisions):
        with blade_builder(spec["aspect"], None):
            return orig_build(cone, chord_divisions)

    R98.R14.build_shell = build_shell
    try:
        yield
    finally:
        bp.production_cfg, T33.structure_path, R98.R14.build_shell = saved


def build_context(spec: dict):
    import l5tw_t98_run as R98

    with _patched_context(spec):
        cx = R98.Context("t14", T112.MEANS[20], chord_divisions=float(spec["n"]))
    cx.ref_r = np.asarray(cx.prod._ref_r, float)
    cx.k_near = {str(x): int(np.argmin(np.abs(cx.ref_r - x * R98.R_ROTOR))) for x in cx.fracs}
    return cx


def set_floor(cx, spec: dict, floor: float | None) -> None:
    """The shell mesh and assembler of this context with the web floor (``None``: the unfloored mesh); the nodes must be the context's."""
    import l5tw_t98_run as R98

    with blade_builder(spec["aspect"], floor):
        mesh, asm = R98.R14.build_shell(cx.cone, float(spec["n"]))
    if not np.array_equal(np.asarray(mesh.coords_array, float), cx.Xc):
        raise RuntimeError("the floored shell mesh does not have the unfloored mesh's nodes")
    cx.mesh, cx.asm, cx.n_dof = mesh, asm, asm.dofs_count


def common_load(cx) -> np.ndarray:
    """T35's load: the mean strip loads Np / Tp / Mp of the N30 coupled run through THIS mesh's own production projector, on the shell indexing ``(n, 3)`` (rotor frame)."""
    src = np.load(STRIPS_FROM)
    cols = list(src["strip_cols"])
    sc = {k: src["strips"][:, i] for i, k in enumerate(cols)}
    prod = cx.prod
    res0 = prod._bem_solver.compute(float(prod._bem_cfg["wind_speed"]), cx.X5.OMEGA * 60.0 / (2 * np.pi), float(prod._bem_cfg.get("pitch", 0.0)), azimuth=0.0)
    if len(sc["r[m]"]) != len(np.asarray(res0.r)):
        raise RuntimeError("the load source does not have this participant's number of BEM strips")
    # addendum 1: the source's r[m] is the DEFORMED radius of the coupled run (up to about 0.5 m from the undeformed strip radius at the tip), so the strips are matched by index, as T35 did, and the difference is recorded
    cx.strip_r_max_abs_diff_m = float(np.abs(sc["r[m]"] - np.asarray(res0.r, float)).max())
    f = np.zeros((len(cx.Xc), 3))
    f[cx.idx] = prod._projector.project(dataclasses.replace(res0, Np=sc["Np[N/m]"], Tp=sc["Tp[N/m]"], Mp=sc["Mp[N.m/m]"]))
    return f


def load_report(cx, f3: np.ndarray, name: str) -> dict:
    """The load gates of one mesh: G-conserve against T35's N30s field (force and moment about the hub), the strips' own radii equal to the reference's, and for N30_S30 the node-by-node control against the stored field."""
    ref = np.load(REF_LOAD)
    sel = np.linalg.norm(f3, axis=1) > 0.0
    gate = conserve_gate(np.asarray(ref["X"], float), np.asarray(ref["F"], float), cx.Xc[sel], f3[sel])
    rep: dict = {"mesh": name, "n_loaded_nodes": int(sel.sum()), "conserve": gate, "resultant_force_N": f3.sum(axis=0).tolist(), "resultant_moment_Nm": np.cross(cx.Xc[sel], f3[sel]).sum(axis=0).tolist(),
                 "strip_r_max_abs_diff_vs_source_m": getattr(cx, "strip_r_max_abs_diff_m", None)}
    try:
        stored = cx.means_field(REF_LOAD)
        rep["node_by_node_vs_t35_n30s"] = {"matched": True, "rel_l2": float(np.linalg.norm(f3 - stored) / np.linalg.norm(stored)), "max_abs_N": float(np.abs(f3 - stored).max())}
    except RuntimeError as exc:
        rep["node_by_node_vs_t35_n30s"] = {"matched": False, "why": str(exc)[:200]}
    return rep


def _solve_one(cx, op: str, f3: np.ndarray, smoke: bool):
    import l5tw_t36_te_mode as T36M
    import l5tw_t98_core as C98

    if op == "Keff":
        K, free, f_cf = cx.X5.rotating_system(cx.asm, cx.mesh, cx.bp)
        f = cx.dof(f3) + f_cf
    else:
        K, free = T36M.stiffness_only(cx.asm), T112.free_dofs_clamped_root(cx.asm, cx.mesh)
        f = cx.dof(f3)
    solver = type("Zero", (), {"solve": staticmethod(lambda rhs: np.zeros_like(rhs))})() if smoke else C98.FactoredSolver(cx.asm, K, free)
    u = solver.solve(f)
    bwd = None if smoke else T112.backward_error(K, free, u, f)
    return u, f, free, bwd


def cmd_shell(a) -> int:  # noqa: PLR0915
    """One matrix mesh: the participant and the shell built once, the common load mapped once, then each variant (base / floors) and operator solved, read and stored."""
    preset = check_preset()
    spec = mesh_spec(a.mesh)
    os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
    os.environ["V2_BLADE_CHORD_DIVISIONS"] = str(spec["n"])
    variants, ops = a.variants.split(","), a.ops.split(",")
    for v in variants:
        if v == CTL_VARIANT and a.mesh == CTL_MESH:
            continue
        if v not in VARIANTS or (v != "base" and a.mesh not in FLOOR_MESHES):
            raise SystemExit(f"variant {v!r} is not defined for {a.mesh}")
    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    cx = build_context(spec)
    ref_t115 = json.loads(T115_REF["K"].read_text())
    strips_ok = bool(len(cx.ref_r) == len(ref_t115["ref_r"]) and np.allclose(cx.ref_r, ref_t115["ref_r"], atol=1e-9))
    stamp(f"{a.mesh}: {len(cx.Xc)} nodes, {cx.n_dof} dofs, {len(cx.prod._strip_ring_indices)} strips (same strip radii as T115: {strips_ok}), box fallback strips {list(cx.box_fallback)}")
    f3 = common_load(cx)
    lrep = load_report(cx, f3, a.mesh)
    stamp(f"common load: force rel {lrep['conserve']['force_rel']:.2e} moment rel {lrep['conserve']['moment_rel']:.2e} pass {lrep['conserve']['pass']}; node-by-node vs T35 N30s: {lrep['node_by_node_vs_t35_n30s']}")
    a.out_dir.mkdir(parents=True, exist_ok=True)
    (a.out_dir / f"load_{a.mesh}.json").write_text(json.dumps(lrep, indent=1) + "\n")
    sel = np.linalg.norm(f3, axis=1) > 0.0
    np.savez_compressed(a.out_dir / f"load_{a.mesh}.npz", X=cx.Xc[sel], F=f3[sel])
    zb = cx.Xb[:, 2]
    base_xyz = cx.Xc.copy()
    for v in variants:
        floor = FLOORS.get(v)  # None for base and for the control
        if floor is not None or getattr(cx, "_floor", None) is not None:
            set_floor(cx, spec, floor)
            cx._floor = floor
        f3v = np.asarray(cx.means_field(REF_LOAD), float) if v == CTL_VARIANT else f3
        for op in ops:
            tag = f"{a.mesh}_{v}_{op}"
            t1 = time.time()
            u, f, free, bwd = _solve_one(cx, op, f3v, a.smoke)
            u6 = np.asarray(u, float).reshape(-1, cx.dpn)
            Ur = np.column_stack([u[d :: cx.dpn] for d in range(3)])
            rec = cx.read(Ur, f, u, profile=False)
            fields = a.fields_dir / f"{tag}.npz"
            fields.parent.mkdir(parents=True, exist_ok=True)
            np.savez_compressed(fields, X=cx.Xc[cx.sup], U=Ur[cx.sup], idx=cx.idx)
            doc = {"config": {"mesh": a.mesh, "variant": v, "floor_m": FLOORS.get(v), "load_field": "T35 stored proxy_n30s.npz" if v == CTL_VARIANT else "common load (this mesh's current production projector)", "op": op, **{k: spec[k] for k in ("n", "s", "aspect")}, "preset_sha256": preset, "node_count": int(len(cx.Xc)), "n_dof": int(cx.n_dof),
                                "n_free": int(len(free)), "n_coupling_nodes": int(cx.sup.sum()), "n_strips": int(len(cx.ref_r)), "strips_equal_t115": strips_ok, "box_fallback_strips": list(cx.box_fallback), "smoke": bool(a.smoke),
                                "env": {k: val for k, val in sorted(os.environ.items()) if k.startswith(("V2_BLADE", "IEA15", "OMP_", "SLURM_JOB_ID"))}, "aeroelast": sys.modules["aeroelast"].__file__,
                                "T119_tool_sha256": B.sha256_of(Path(__file__)), "fields_file": str(fields), "fields_sha256": B.sha256_of(fields), "backward_error": bwd, "nodes_equal_unfloored": bool(np.array_equal(cx.Xc, base_xyz))},
                   "ref_r": cx.ref_r.tolist(), "ring_z_blade_m": [float(cx.Xb[cx.idx[np.asarray(r)], 2].mean()) for r in cx.prod._strip_ring_indices], "ring_strip_deg": rec["ring_strip_deg"], "box_strip_deg": rec["box_strip_deg"], "summary": twist_summary(cx.ref_r, rec["ring_strip_deg"], rec["box_strip_deg"]),
                   "tip_flap_m": rec["tip_flap"], "tip_edge_m": rec["tip_edge"], "slab": rec["slab"], "rotations": rotation_stats(u6, zb, cx.sup), "work_J": rec["work_J"], "load_resultant_rotor_frame_N": f3v.sum(axis=0).tolist(),
                   "load": lrep, "timing": {"solve_read_s": time.time() - t1, "elapsed_s": time.time() - t0}}
            (a.out_dir / f"shell_{tag}.json").write_text(json.dumps(doc) + "\n")
            stamp(f"saved {tag}: ring 0.95R increment {doc['summary']['ring_increment_at']['0.95']:+.4f} deg, box {doc['summary']['box_increment_at']['0.95']:+.4f}, max rot {doc['rotations']['max_rot_rad']:.2f} rad, "
                  f"backward error {None if bwd is None else format(bwd['eta'], '.1e')}")
    return 0


# ---------------------------------------------------------------------------------------------------------------- provenance
def cmd_snapshot(a) -> int:
    """The files a job runs, frozen: the manifest (sha256, git state of every imported tool file), ``tools_sha256.txt`` (checked by the sbatch script before it runs) and byte copies of every uncommitted file and of ``--extra``."""
    for mod in ("l5tw_t119", "l5tw_t112", "l5tw_t115_read", "l5tw_t98_run", "l5tw_t98_core", "l5tw_t33_twist_diag", "l5tw_t36_te_mode", "production_rings", "l5_oneway_bd_parity", "l5tw_t14_core", "l5tw_t14_run", "l5tw_t53_core",
                "l5tw_t5d_core", "l5tw_t5d_cross", "l5tw_t5d_defs", "l7a_common", "twist_p1", "tests.support.v2_blade"):
        __import__(mod)
    os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
    doc = B.provenance()
    a.dir.mkdir(parents=True, exist_ok=True)
    (a.dir / "manifest.json").write_text(json.dumps(doc, indent=1) + "\n")
    (a.dir / "tools_sha256.txt").write_text("".join(f"{r['sha256']}  {r['file']}\n" for r in doc["files"]))
    (a.dir / "files").mkdir(exist_ok=True)
    copied = []
    for rel in [r["file"] for r in doc["files"] if r["dirty"]] + list(a.extra or []):
        dst = a.dir / "files" / rel
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(REPO / rel, dst)
        copied.append(rel)
    (a.dir / "README.txt").write_text(f"T119 snapshot, git HEAD {doc['git_head_short']}; tools_sha256.txt is checked by the sbatch script before the job runs; byte copies of the uncommitted files: {copied}\n")
    print(json.dumps({"git_head": doc["git_head_short"], "n_files": len(doc["files"]), "copied": copied}))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("mesh-one")
    s.add_argument("--mesh", choices=sorted({**MESHES, **GATE_REJECTED}), required=True)
    s.add_argument("--out", type=Path, required=True)
    s.add_argument("--floors", action="store_true", help="also report the web floor on this mesh (FLOOR_MESHES only)")
    s.set_defaults(fn=cmd_mesh_one)
    s = sub.add_parser("shell")
    s.add_argument("--mesh", choices=sorted(MESHES), required=True)
    s.add_argument("--variants", default="base")
    s.add_argument("--ops", default="K,Keff")
    s.add_argument("--out-dir", type=Path, required=True)
    s.add_argument("--fields-dir", type=Path, required=True)
    s.add_argument("--smoke", action="store_true")
    s.set_defaults(fn=cmd_shell)
    s = sub.add_parser("snapshot")
    s.add_argument("--dir", type=Path, required=True)
    s.add_argument("--extra", nargs="*")
    s.set_defaults(fn=cmd_snapshot)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
