"""Measurement-only quality report of a gmsh blade shell mesh.

The mesher's gate (``gmsh_skin.quality_gate``) checks aspect ratio, corner angles and the Jacobian sign of every element.
It does not see what a shell model of a blade is sensitive to beyond that: the faceting of the leading edge, the kink
the node-averaged mid-surface inset leaves at a thickness step, the size jump between neighbours, how thick the laminate
is against the element, where the triangles sit.  :func:`mesh_quality_report` measures those on the arrays of
``gmsh_blade.raw_to_arrays`` (nodes on the outer mould line).  It rejects nothing and changes nothing.

Definitions (h = sqrt(element area)):

aspect          longest / shortest edge (quads)
skew_deg        largest deviation of a corner angle from 90 deg (quads)
taper           largest ratio of two opposite edges (quads)
warp            distance of the fourth corner from the plane of the diagonals, over h (quads)
t_over_h        laminate thickness over h
dihedral_deg    angle between the normals of two skin elements that share an edge (0 = coplanar)
sagitta_m       chordal error of that pair seen as two facets of an arc: h_mean * dihedral / 8 (an estimate from the
                mesh alone; the loft is not evaluated)
midplane_step_m |offset_i - offset_j| of two skin neighbours: the jump of the laminate mid-plane the shared nodes
                have to average (``gmsh_blade.inset``)
step_over_h     that jump over h_mean
size_jump       larger h over smaller h of two skin neighbours
eccentricity_m  per skin element, its own mid-plane offset minus the mean of the node-averaged offsets of its corners:
                how far the element's laminate mid-plane is from the surface its nodes are moved to
"""

from __future__ import annotations

import json
from collections import defaultdict
from typing import Any, Dict, Sequence

import numpy as np

PERCENTILES = (50, 95, 99, 100)
ETA_BINS = (0.0, 0.05, 0.15, 0.3, 0.5, 0.7, 0.85, 0.95, 0.98, 1.0)


def _unit(v: np.ndarray) -> np.ndarray:
    return v / np.maximum(np.linalg.norm(v, axis=-1, keepdims=True), 1e-300)


def _percentiles(values: np.ndarray) -> Dict[str, float]:
    values = np.asarray(values, float)
    values = values[np.isfinite(values)]
    if not values.size:
        return {f"p{p}": float("nan") for p in PERCENTILES}
    return {f"p{p}": float(np.percentile(values, p)) for p in PERCENTILES}


def element_measures(arrays: Dict[str, Any]) -> Dict[str, np.ndarray]:
    """Per-element arrays: ``quad``, ``h``, ``eta``, ``thickness``, ``aspect``, ``skew_deg``, ``taper``, ``warp`` (NaN on triangles)."""
    x = np.asarray(arrays["nodes"], float)
    el = np.asarray(arrays["elements"])
    quad = el[:, 3] >= 0
    p = x[np.where(el >= 0, el, el[:, :1])]  # a triangle repeats its first corner
    tables = json.loads(bytes(arrays["tables_json"]).decode())
    thickness = np.array([sum(layer[1] for layer in layup) for layup in tables["layups"]])[np.asarray(arrays["layup_id"])]
    params = np.asarray(arrays["params"], float)
    eta = np.nanmean(params[:, :, 0], axis=1)
    h = np.sqrt(np.asarray(arrays["areas"], float))
    edges = np.stack([p[:, (k + 1) % 4] - p[:, k] for k in range(4)], axis=1)
    length = np.linalg.norm(edges, axis=2)
    with np.errstate(divide="ignore", invalid="ignore"):
        aspect = length.max(1) / length.min(1)
        cos = np.stack([np.einsum("ij,ij->i", _unit(edges[:, k]), -_unit(edges[:, k - 1])) for k in range(4)], axis=1)
        skew = np.abs(np.degrees(np.arccos(np.clip(cos, -1.0, 1.0))) - 90.0).max(1)
        taper = np.maximum(length[:, [0, 2]].max(1) / length[:, [0, 2]].min(1), length[:, [1, 3]].max(1) / length[:, [1, 3]].min(1))
        normal = _unit(np.cross(p[:, 2] - p[:, 0], p[:, 3] - p[:, 1]))
        warp = np.abs(np.einsum("ij,ij->i", p[:, 1] - p[:, 0], normal)) / h
    nan = np.where(quad, 1.0, np.nan)
    return {"quad": quad, "h": h, "eta": eta, "thickness": thickness, "aspect": aspect * nan, "skew_deg": skew * nan,
            "taper": taper * nan, "warp": warp * nan}


def skin_neighbour_measures(arrays: Dict[str, Any], h: np.ndarray) -> Dict[str, np.ndarray]:
    """Per pair of skin elements sharing an edge: ``i``, ``j``, ``dihedral_deg``, ``sagitta_m``, ``midplane_step_m``, ``step_over_h``, ``size_jump``."""
    el = np.asarray(arrays["elements"])
    skin = np.nonzero(np.asarray(arrays["surfaces"]) == "skin")[0]
    owners = defaultdict(list)
    for i in skin:
        v = [int(k) for k in el[i] if k >= 0]
        for a, b in zip(v, v[1:] + v[:1], strict=True):
            owners[(min(a, b), max(a, b))].append(int(i))
    pairs = np.array([o for o in owners.values() if len(o) == 2], dtype=np.int64).reshape(-1, 2)
    i, j = pairs[:, 0], pairs[:, 1]
    normals = _unit(np.asarray(arrays["normals"], float))
    offsets = np.asarray(arrays["offsets"], float)
    dihedral = np.arccos(np.clip(np.einsum("ij,ij->i", normals[i], normals[j]), -1.0, 1.0))
    h_mean = 0.5 * (h[i] + h[j])
    step = np.abs(offsets[i] - offsets[j])
    return {"i": i, "j": j, "dihedral_deg": np.degrees(dihedral), "sagitta_m": h_mean * dihedral / 8.0, "midplane_step_m": step,
            "step_over_h": step / h_mean, "size_jump": np.maximum(h[i], h[j]) / np.minimum(h[i], h[j])}


def skin_eccentricity(arrays: Dict[str, Any]) -> np.ndarray:
    """Per element (NaN off the skin): own mid-plane offset minus the mean node-averaged offset of its corners [m]."""
    el = np.asarray(arrays["elements"])
    skin = np.asarray(arrays["surfaces"]) == "skin"
    offsets, areas = np.asarray(arrays["offsets"], float), np.asarray(arrays["areas"], float)
    osum, wsum = np.zeros(len(arrays["nodes"])), np.zeros(len(arrays["nodes"]))
    for k in np.nonzero(skin)[0]:
        ids = el[k][el[k] >= 0]
        osum[ids] += areas[k] * offsets[k]
        wsum[ids] += areas[k]
    nodal = osum / np.maximum(wsum, 1e-300)
    out = np.full(len(el), np.nan)
    for k in np.nonzero(skin)[0]:
        out[k] = offsets[k] - nodal[el[k][el[k] >= 0]].mean()
    return out


def mesh_quality_report(arrays: Dict[str, Any], eta_bins: Sequence[float] = ETA_BINS) -> Dict[str, Any]:
    """Quality measures of the mesh ``arrays`` (see the module docstring); a JSON-able dictionary."""
    surfaces = np.asarray(arrays["surfaces"])
    m = element_measures(arrays)
    quad, h, eta = m["quad"], m["h"], m["eta"]
    skin = surfaces == "skin"
    pair = skin_neighbour_measures(arrays, h)
    ecc = skin_eccentricity(arrays)
    t_over_h = m["thickness"] / h
    per_surface = {}
    for name in dict.fromkeys(surfaces.tolist()):
        sel = surfaces == name
        per_surface[name] = {"elements": int(sel.sum()), "triangles": int((sel & ~quad).sum()),
                             **{k: _percentiles(m[k][sel]) for k in ("aspect", "skew_deg", "taper", "warp")},
                             "t_over_h": _percentiles(t_over_h[sel])}
    pair_eta = 0.5 * (eta[pair["i"]] + eta[pair["j"]])
    span = []
    for lo, hi in zip(eta_bins[:-1], eta_bins[1:], strict=True):
        sel = skin & (eta >= lo) & ((eta < hi) | (hi == eta_bins[-1]))
        psel = (pair_eta >= lo) & ((pair_eta < hi) | (hi == eta_bins[-1]))
        if not sel.any():
            continue
        span.append({"eta": [float(lo), float(hi)], "elements": int(sel.sum()), "triangles": int((sel & ~quad).sum()),
                     "h_median_m": float(np.median(h[sel])), "aspect_p95": _percentiles(m["aspect"][sel])["p95"],
                     "skew_deg_p95": _percentiles(m["skew_deg"][sel])["p95"], "t_over_h_max": float(t_over_h[sel].max()),
                     "dihedral_deg_max": float(pair["dihedral_deg"][psel].max()) if psel.any() else float("nan"),
                     "sagitta_m_max": float(pair["sagitta_m"][psel].max()) if psel.any() else float("nan"),
                     "midplane_step_m_max": float(pair["midplane_step_m"][psel].max()) if psel.any() else float("nan"),
                     "eccentricity_m_max": float(np.nanmax(np.abs(ecc[sel])))})
    return {"nodes": int(len(arrays["nodes"])), "elements": int(len(surfaces)), "triangles": int((~quad).sum()), "surfaces": per_surface,
            "skin_neighbours": {k: _percentiles(pair[k]) for k in ("dihedral_deg", "sagitta_m", "midplane_step_m", "step_over_h", "size_jump")},
            "skin_eccentricity_m": _percentiles(np.abs(ecc[skin])), "span": span}


def format_report(report: Dict[str, Any]) -> str:
    """The report as a fixed-width text table."""
    cols = " ".join(f"{'p' + str(p):>9}" for p in PERCENTILES)
    row = lambda name, d, scale=1.0: f"  {name:<22}" + " ".join(f"{scale * d['p' + str(p)]:9.3f}" for p in PERCENTILES)  # noqa: E731
    lines = [f"nodes {report['nodes']}  elements {report['elements']}  triangles {report['triangles']}"]
    for name, s in report["surfaces"].items():
        lines += [f"{name}: {s['elements']} elements, {s['triangles']} triangles", f"  {'':<22}{cols}",
                  *(row(k, s[k]) for k in ("aspect", "skew_deg", "taper", "warp", "t_over_h"))]
    n = report["skin_neighbours"]
    lines += ["skin neighbour pairs", f"  {'':<22}{cols}", row("dihedral_deg", n["dihedral_deg"]), row("sagitta_mm", n["sagitta_m"], 1e3),
              row("midplane_step_mm", n["midplane_step_m"], 1e3), row("step_over_h", n["step_over_h"]), row("size_jump", n["size_jump"]),
              row("eccentricity_mm", report["skin_eccentricity_m"], 1e3),
              "skin by span:   eta        n_el  tri   h_med  AR_p95 skew_p95 t/h_max dihed_max sag_mm step_mm ecc_mm"]
    for s in report["span"]:
        lines.append(f"  {s['eta'][0]:5.2f}-{s['eta'][1]:4.2f} {s['elements']:10d} {s['triangles']:4d} {s['h_median_m']:7.3f} {s['aspect_p95']:7.2f} "
                     f"{s['skew_deg_p95']:8.1f} {s['t_over_h_max']:7.3f} {s['dihedral_deg_max']:9.1f} {1e3 * s['sagitta_m_max']:6.1f} "
                     f"{1e3 * s['midplane_step_m_max']:7.1f} {1e3 * s['eccentricity_m_max']:6.1f}")
    return "\n".join(lines)
