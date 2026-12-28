"""The gmsh skin mesher as a production blade mesh generator.

``GmshBladeMesh`` has the contract of ``BladeMesh`` that the framework relies on (``generate()`` returns a ``MeshModel``;
``numad_mesh_data`` carries the materials and sections for ``build_rust_properties``) and builds the blade with
``numad.mesh_gen.gmsh_skin.generate_mesh_gmsh`` from a windIO 2.x YAML.  The mesh arrays -> ``MeshModel`` conversion is the one the
validation tests used (``tests/support/v2_blade.py``), moved here so production and tests share it.

Mesh sets: nodes ``RootNodes`` / ``TipNodes`` (minimum / maximum chart ``eta``), ``allOuterShellNods``, ``allWebNods``; elements one
``SEC<i>`` per laminate, ``allOuterShellEls``, ``allWebEls``, one set per web and ``TipCapEls`` (the shell elements that close the
open tip ring, see :func:`add_tip_cap`; not part of any web or outer-shell set).  The shell is built on the mid-surface
(``skin_reference="mid"``, the default and the configuration every structural validation anchor is measured on) or left on the outer
mould line (``"oml"``).

Opt-in mesher options (all OFF by default: the default mesh is the one every anchor was measured on): ``tip_cap`` (default on, see
:func:`add_tip_cap`) and ``web_min_thickness`` (:func:`floor_web_thickness`: a floor on the laminate thickness of the web elements at
the free outboard end of each web, where the windIO layup tapers the whole laminate to zero).
"""

from __future__ import annotations

import json
import logging
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import numpy as np

from aeroelast.core.config import GmshBladeMeshParams

SKIN_REFERENCES = ("mid", "oml")


def element_areas(x: np.ndarray, elements: np.ndarray) -> np.ndarray:
    """3-D area of every element (quads padded with -1 for triangles)."""
    areas = np.empty(len(elements))
    for k, el in enumerate(elements):
        p = x[el[el >= 0]]
        cross = np.cross(p[2] - p[0], p[-1] - p[1]) / 2 if len(p) == 4 else np.cross(p[1] - p[0], p[2] - p[0]) / 2
        areas[k] = np.linalg.norm(cross)
    return areas


def raw_to_arrays(raw) -> Dict[str, Any]:
    """Plain arrays and JSON-able tables from a ``RawMesh`` with material stacks (what ``generate_mesh_gmsh`` returns)."""
    ne = len(raw.elements)
    params = np.full((ne, 4, 2), np.nan)
    for k in range(ne):
        p = np.asarray(raw.element_parameters[k], float)
        params[k, : len(p)] = p
    surfaces = [str(s) for s in raw.surfaces]
    layups, layup_index = [], {}
    layup_id = np.empty(ne, dtype=np.int64)
    normals = np.empty((ne, 3))
    offsets = np.empty(ne)
    materials: Dict[str, Any] = {}
    for k, stack in enumerate(raw.material_stacks):
        layers = []
        for layer in stack.layers:
            s = layer.source
            layers.append([s.material_name, round(float(s.thickness_m), 14), float(s.fiber_angle_deg)])
            if s.material_name not in materials:
                m = s.material
                tup = lambda v: [float(t) for t in np.atleast_1d(np.asarray(v, float))]  # noqa: E731
                materials[s.material_name] = {
                    "E": tup(m["E"]) if np.ndim(m["E"]) else float(m["E"]),
                    "nu": tup(m["nu"]) if np.ndim(m["nu"]) else float(m["nu"]),
                    "G": (tup(m["G"]) if np.ndim(m["G"]) else float(m["G"])) if "G" in m else None,
                    "rho": float(np.mean(np.asarray(m["rho"], float))),
                }
        key = json.dumps(layers)
        if key not in layup_index:
            layup_index[key] = len(layups)
            layups.append(layers)
        layup_id[k] = layup_index[key]
        normals[k] = np.asarray(stack.physical_normal, float)
        offsets[k] = float(stack.midplane_offset_m)
    nodes = np.asarray(raw.nodes, float)
    elements = np.asarray(raw.elements, dtype=np.int64)
    tables = {"layups": layups, "materials": materials, "surfaces": sorted(set(surfaces), key=surfaces.index)}
    return {
        "nodes": nodes,
        "elements": elements,
        "surfaces": np.array(surfaces),
        "params": params,
        "layup_id": layup_id,
        "normals": normals,
        "offsets": offsets,
        "areas": element_areas(nodes, elements),
        "tables_json": np.frombuffer(json.dumps(tables).encode(), dtype=np.uint8),
    }


def inset(arrays: Dict[str, Any]) -> np.ndarray:
    """Outer mould line -> mid-surface node coordinates (area-weighted mean mid-plane offset along the area-weighted normal).

    Nodes used only by web elements (not on a skin element) follow the skin: with chart ``(eta, q)`` they move by
    ``(1 - q) d0(eta) + q d1(eta)``, where ``d0`` / ``d1`` are the skin displacements along that web's ``q = 0`` / ``q = 1``
    attachment line, interpolated linearly in ``eta``.  ``tip_cap`` elements are neither skin nor web here.
    """
    x = np.array(arrays["nodes"], float)
    surfaces = [str(s) for s in arrays["surfaces"]]
    nsum, osum, wsum = np.zeros_like(x), np.zeros(len(x)), np.zeros(len(x))
    for k, el in enumerate(arrays["elements"]):
        if surfaces[k] != "skin":
            continue
        ids = el[el >= 0]
        a = arrays["areas"][k]
        nsum[ids] += a * arrays["normals"][k]
        osum[ids] += a * arrays["offsets"][k]
        wsum[ids] += a
    moved = wsum > 0
    norm = np.maximum(np.linalg.norm(nsum[moved], axis=1), 1e-300)[:, None]
    x[moved] += (osum[moved] / wsum[moved])[:, None] * nsum[moved] / norm
    d = x - np.asarray(arrays["nodes"], float)
    elements, params = np.asarray(arrays["elements"]), np.asarray(arrays["params"])
    for web in sorted({s for s in surfaces if s not in ("skin", "tip_cap")}):
        eta, q = {}, {}
        for k in np.nonzero(np.array(surfaces) == web)[0]:
            for j, i in enumerate(elements[k][elements[k] >= 0]):
                eta[int(i)], q[int(i)] = params[k, j, 0], params[k, j, 1]
        ids = np.array(sorted(eta))
        qs, es = np.array([q[i] for i in ids]), np.array([eta[i] for i in ids])
        lines = []
        for edge in (0.0, 1.0):
            sel = ids[qs == edge]
            order = np.argsort([eta[i] for i in sel], kind="stable")
            sel = sel[order]
            lines.append((np.array([eta[i] for i in sel]), d[sel]))
        if any(len(e) == 0 for e, _ in lines):
            continue
        free = (~moved[ids]) & (qs != 0.0) & (qs != 1.0)
        for i, e, qq in zip(ids[free], es[free], qs[free], strict=True):
            d0, d1 = (np.array([np.interp(e, le, ld[:, c]) for c in range(3)]) for le, ld in lines)
            x[i] += (1 - qq) * d0 + qq * d1
    return x


def numad_data(tables: Dict[str, Any], layup_names: list) -> Dict[str, Any]:
    """Materials and sections in the dictionary layout ``build_rust_properties`` reads."""
    materials = []
    for name, m in tables["materials"].items():
        elastic = {"E": m["E"], "nu": m["nu"]}
        if m["G"] is not None:
            elastic["G"] = m["G"]
        materials.append({"name": name, "density": m["rho"], "elastic": elastic})
    sections = [{"elementSet": name, "layup": layup} for name, layup in zip(layup_names, tables["layups"], strict=True)]
    return {"materials": materials, "sections": sections}


def check_web_min_thickness(value: Any) -> Optional[float]:
    """``value`` as a float [m], or None (no floor).  Anything that is not a finite, strictly positive number raises ``ValueError``.

    A bool, a string, NaN, +-inf, zero and negative values are rejected by name instead of being coerced (``float(True)`` is 1.0, and a
    non-finite or negative floor would silently do nothing or something unphysical); "no floor" is spelled None.
    """
    if value is None:
        return None
    if isinstance(value, bool) or not isinstance(value, (int, float, np.integer, np.floating)):
        raise ValueError(f"web_min_thickness must be a number of metres or None, got {value!r} ({type(value).__name__})")
    v = float(value)
    if not np.isfinite(v) or v <= 0.0:
        raise ValueError(f"web_min_thickness must be finite and > 0 metres (None for no floor), got {value!r}")
    return v


def _ply_stack_stiffness(layers, materials) -> Tuple[float, float]:
    """``(EA, D)`` [N/m, N m] of a ply stack about its own mid-plane: sum E1 t and sum E1 t_k z_k^2 + E1 t_k^3 / 12 (E1 = the ply
    modulus along its axis; a size indicator for the floor report, not the shell element's ABD matrix)."""
    t = np.array([float(l[1]) for l in layers])
    e1 = np.array([float(np.atleast_1d(materials[l[0]]["E"])[0]) for l in layers])
    z = np.concatenate([[0.0], np.cumsum(t)]) - t.sum() / 2
    zc = (z[1:] + z[:-1]) / 2
    return float((e1 * t).sum()), float((e1 * (t * zc**2 + t**3 / 12)).sum())


def floor_web_thickness(arrays: Dict[str, Any], min_thickness: float) -> Dict[str, Any]:
    """New arrays where the web elements at the free outboard end of each web are at least ``min_thickness`` [m] thick.

    Why: the windIO layup tapers the whole web laminate (both biax faces and the foam core) linearly to zero between two ``eta``
    stations, and the mesher keeps every row of positive thickness, so the last rows are 0.3-0.5 mm thick (IEA-15, N20-N30).  Under the
    centrifugal geometric stiffness the rotation of those free-end cells is a negative mode of ``K + K_G + K_SP``
    (odd/tasks/l5-two-way.md L39 e, L41; logs/l5_twoway/t15/README.md sections 8-10).

    Which elements: per web, the elements below the floor (total ply thickness < ``min_thickness``) whose centre lies outboard of the
    web's thickest element (``eta`` of the element nodes, mean).  The thin inboard start of a web (inboard of its thickest element), the
    skin, the tip cap and every element at or above the floor are not touched.  Centres, not row edges: the gmsh rows of a web are
    staggered by ~1e-5 in ``eta`` at N30, so "outboard of every full element" misses the second thin row there.

    How, on the plies: the CORE ply is made thicker and nothing else.  The core is the thickest ply of the web's thickest element (the
    foam, 20 of 21 mm, on the official IEA-15 blade); it must be the centre ply of a stack that is symmetric in materials (so the shell
    mid-plane, and with it ``offsets``, does not move).  The deficit ``min_thickness - total`` is added to the core of the element;
    face plies keep the thickness the windIO layup gives them at that station.  Consequences, reported in ``result["web_floor"]``: added
    mass (core density x area x deficit), and the membrane (EA) and bending (D) stiffness of the stack of the thinnest element before and
    after (the bending stiffness grows by the square of the face spacing: the floor is a stiffening of the free-end cells, which is
    the point, and it is the price).  Node coordinates, connectivity, ``eta`` parameters, areas, normals and offsets are not changed;
    layups used by no element afterwards are dropped (dense renumbering keeping the order, new layups last).

    Raises ``ValueError`` for an invalid floor (:func:`check_web_min_thickness`), for a web whose elements are all below the floor, and
    for a web whose core ply cannot be raised as above (the message names the web and the stack).
    """
    floor = check_web_min_thickness(min_thickness)
    if floor is None:
        raise ValueError("floor_web_thickness: min_thickness is None; do not call it for 'no floor'")
    tables = json.loads(bytes(arrays["tables_json"]).decode())
    layups, materials = tables["layups"], tables["materials"]
    surfaces = np.array([str(s) for s in arrays["surfaces"]])
    layup_id = np.array(arrays["layup_id"], dtype=np.int64)
    areas = np.asarray(arrays["areas"], float)
    params = np.asarray(arrays["params"], float)
    eta_mid = np.nanmean(params[:, :, 0], axis=1)  # the gmsh rows are staggered by ~1e-5 in eta (N30): compare element centres, not row edges
    total = np.array([sum(l[1] for l in layups[i]) for i in layup_id])
    tol = 1e-12  # m: a floored element sums to ``floor`` within float rounding and must not count as below it again
    index = {json.dumps(l): i for i, l in enumerate(layups)}
    new_layups = list(layups)
    changed: Dict[int, int] = {}
    report: Dict[str, Any] = {"min_thickness_m": floor, "per_web": {}}
    added_mass = 0.0
    for web in sorted({s for s in surfaces if s not in ("skin", "tip_cap")}):
        ids = np.nonzero(surfaces == web)[0]
        ok = total[ids] >= floor - tol
        if not ok.any():
            raise ValueError(f"web_min_thickness {floor:g} m exceeds the thickest element of {web} ({total[ids].max():g} m)")
        thickest = ids[np.argmax(total[ids])]
        end = ids[(~ok) & (eta_mid[ids] > eta_mid[thickest])]
        ref = layups[layup_id[thickest]]
        core = int(np.argmax([l[1] for l in ref]))
        mats = [l[0] for l in ref]
        if len(ref) % 2 == 0 or core != len(ref) // 2 or mats != mats[::-1]:
            raise ValueError(f"{web}: web_min_thickness raises the core ply, which must be the centre ply of a symmetric stack "
                             f"(the shell mid-plane must not move); the thickest element's stack is {ref}")
        thinnest = end[np.argmin(total[end])] if len(end) else None
        before_ea_d = _ply_stack_stiffness(layups[layup_id[thinnest]], materials) if thinnest is not None else None
        rho_core = float(materials[ref[core][0]]["rho"])
        for k in end:
            layers = layups[layup_id[k]]
            if [l[0] for l in layers] != mats:
                raise ValueError(f"{web}: element {int(k)} has the stack {[l[0] for l in layers]}, not the web's {mats}; "
                                 "web_min_thickness will not guess which ply to raise")
            deficit = floor - total[k]
            raised = [[m, round(float(t + deficit) if i == core else float(t), 14), a] for i, (m, t, a) in enumerate(layers)]
            key = json.dumps(raised)
            if key not in index:
                index[key] = len(new_layups)
                new_layups.append(raised)
            changed[int(k)] = index[key]
            added_mass += rho_core * areas[k] * deficit
        entry: Dict[str, Any] = {"n_elements": int(len(ids)), "n_changed": int(len(end)), "core_ply": core, "core_material": ref[core][0]}
        if thinnest is not None:
            after = new_layups[changed[int(thinnest)]]
            ea1, d1 = _ply_stack_stiffness(after, materials)
            entry.update(thinnest_before_m=float(total[thinnest]), thinnest_EA_D_before=before_ea_d, thinnest_EA_D_after=(ea1, d1),
                         eta_centre_range_changed=[float(eta_mid[end].min()), float(eta_mid[end].max())])
        report["per_web"][web] = entry
    report["n_changed"] = len(changed)
    report["added_mass_kg"] = float(added_mass)
    for k, i in changed.items():
        layup_id[k] = i
    used = np.unique(layup_id)
    dense = {int(old): i for i, old in enumerate(used)}
    tables["layups"] = [new_layups[int(i)] for i in used]
    out = dict(arrays)
    out["layup_id"] = np.array([dense[int(i)] for i in layup_id], dtype=np.int64)
    out["tables_json"] = np.frombuffer(json.dumps(tables).encode(), dtype=np.uint8)
    out["web_floor"] = report
    return out


def add_tip_cap(arrays: Dict[str, Any], x: Optional[np.ndarray] = None,
                limits: Optional[Dict[str, float]] = None) -> Dict[str, Any]:
    """New arrays with shell elements (surface ``"tip_cap"``) that close the open tip ring; no node is added.

    ``x`` are the coordinates the model is built on (:func:`inset` of ``arrays`` for a mid-surface shell; default: the array
    nodes).  The cap is zipped, oriented and measured there, because the move to the mid-surface changes the ring: near a sharp
    trailing edge the two laminate mid-planes come closer than the laminate is thick and cross, and no element can close a ring
    that crosses itself.  The cap therefore keeps the longest run of consecutive zip elements (TE to nose) that pass the
    mesher's limits (``gmsh_skin.DEFAULT_LIMITS`` updated with ``limits``) and leaves the rest of the ring open;
    ``tip_cap_trim`` in the result holds the number of elements dropped at the TE end and at the nose end.

    The ring is the set of skin edges whose two nodes both sit at the maximum chart ``eta``; it must be one closed loop.  It is
    split at the trailing-edge node (the periodic seam, chart ``nd`` 0) and at the node farthest from it (the nose) into a suction
    chain (``nd`` increasing from the TE) and a pressure chain, and the two chains are zipped into quads and triangles by
    normalised arc length.  Every cap element points out of the blade.
    """
    from aeroelast.models.blade.numad.mesh_gen.gmsh_skin import DEFAULT_LIMITS, element_metrics

    nodes = np.asarray(arrays["nodes"] if x is None else x, float)
    if nodes.shape != np.asarray(arrays["nodes"]).shape:
        raise ValueError("tip cap: x must have the shape of the array nodes")
    elements, params = np.asarray(arrays["elements"]), np.asarray(arrays["params"], float)
    surfaces = np.array([str(s) for s in arrays["surfaces"]])
    skin = surfaces == "skin"
    eta_all = params[:, :, 0]
    eta_max = float(np.nanmax(eta_all))
    at_tip = np.isclose(eta_all, eta_max, rtol=0.0, atol=1e-12)
    for k in np.nonzero(~skin)[0]:
        if at_tip[k, : int((elements[k] >= 0).sum())].any():
            raise ValueError("tip cap: a web reaches the tip ring (element of surface "
                             f"{surfaces[k]!r} has a corner at eta max); a tip cap with a web at the tip is not supported")
    owner: Dict[Tuple[int, int], int] = {}
    for k in np.nonzero(skin)[0]:
        ids = [int(i) for i in elements[k] if i >= 0]
        for j, (a, b) in enumerate(zip(ids, ids[1:] + ids[:1], strict=True)):
            if at_tip[k, j] and at_tip[k, (j + 1) % len(ids)]:
                owner.setdefault((min(a, b), max(a, b)), int(k))
    if not owner:
        raise ValueError("tip cap: no skin edge lies at the maximum eta")
    adj: Dict[int, list] = {}
    for a, b in owner:
        adj.setdefault(a, []).append(b)
        adj.setdefault(b, []).append(a)
    bad = [n for n, v in adj.items() if len(v) != 2]
    if bad:
        raise ValueError(f"tip cap: the tip ring is not a closed loop (ring nodes with != 2 ring edges: {bad[:5]})")
    start = next(iter(adj))
    seen, stack = {start}, [start]
    while stack:
        for m in adj[stack.pop()]:
            if m not in seen:
                seen.add(m)
                stack.append(m)
    if len(seen) != len(adj):
        raise ValueError(f"tip cap: the tip ring is not a single closed loop ({len(adj)} ring nodes, {len(seen)} in the first loop)")

    def nd_of(node: int, k: int) -> float:
        el = [int(i) for i in elements[k] if i >= 0]
        return float(params[k, el.index(node), 1])

    te = [n for n in adj if any(nd_of(n, k) == 0.0 for k in {owner[(min(n, m), max(n, m))] for m in adj[n]})]
    if len(te) != 1:
        raise ValueError(f"tip cap: expected one trailing-edge node (chart nd 0) on the tip ring, found {len(te)}")
    te = te[0]
    nose = max(adj, key=lambda n: float(np.linalg.norm(nodes[n] - nodes[te])))
    chains = {}
    for first in adj[te]:
        side = "S" if nd_of(te, owner[(min(te, first), max(te, first))]) == 0.0 else "P"
        chain, prev = [te, first], te
        while chain[-1] != nose:
            nxt = [m for m in adj[chain[-1]] if m != prev][0]
            prev = chain[-1]
            chain.append(nxt)
        chains[side] = chain
    if set(chains) != {"S", "P"}:
        raise ValueError("tip cap: cannot split the tip ring into a suction and a pressure chain at the TE node")
    S, P = chains["S"], chains["P"]
    if len(S) + len(P) - 2 != len(adj):
        raise ValueError("tip cap: the two chains do not cover the tip ring once")

    def own(a: int, b: int) -> int:
        return owner[(min(a, b), max(a, b))]

    nd = {"S": {te: 0.0}, "P": {te: 1.0}}
    for side, ch in (("S", S), ("P", P)):
        for i in range(1, len(ch)):
            nd[side][ch[i]] = nd_of(ch[i], own(ch[i - 1], ch[i]))

    def param(ch):
        c = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(nodes[ch], axis=0), axis=1))])
        return c / c[-1]

    tS, tP = param(S), param(P)
    quads = []  # (move, i, j, S-edge owner or None, P-edge owner or None)
    i = j = 0
    tol = 0.35
    while i < len(S) - 1 or j < len(P) - 1:
        if i == len(S) - 1:
            move = "P"
        elif j == len(P) - 1:
            move = "S"
        elif i == len(S) - 2 and j == len(P) - 2:
            move = "B"
        elif i == len(S) - 2 and j < len(P) - 2:  # never reach the nose on one chain alone: it would leave a degenerate corner
            move = "P"
        elif j == len(P) - 2 and i < len(S) - 2:
            move = "S"
        else:
            ds, dp = tS[i + 1] - tS[i], tP[j + 1] - tP[j]
            both = (i == 0 and j == 0) or abs(tS[i + 1] - tP[j + 1]) <= tol * min(ds, dp)
            move = "B" if both else ("S" if tS[i + 1] < tP[j + 1] else "P")
        so = own(S[i], S[i + 1]) if move in "SB" else None
        po = own(P[j], P[j + 1]) if move in "PB" else None
        quads.append((move, i, j, so, po))
        i += move in "SB"
        j += move in "PB"

    new_el, new_par, new_layup = [], [], []
    ring = np.array(sorted(adj))
    below = {int(n) for k in set(owner.values()) for n in elements[k] if n >= 0} - set(adj)
    if not below:
        raise ValueError("tip cap: the tip-row skin elements have no node off the tip ring")
    outward = nodes[ring].mean(0) - nodes[sorted(below)].mean(0)
    for move, i, j, so, po in quads:
        if move == "B":
            corners = [("S", i), ("S", i + 1), ("P", j + 1), ("P", j)]
        elif move == "S":
            corners = [("S", i), ("S", i + 1), ("P", j)]
        else:
            corners = [("S", i), ("P", j + 1), ("P", j)]
        ids = [(S if t == "S" else P)[m] for t, m in corners]
        pr = [[eta_max, nd[t][(S if t == "S" else P)[m]]] for t, m in corners]
        out_ids, out_pr = [], []
        for n_id, pp in zip(ids, pr, strict=True):  # drop the repeated TE / nose corner (S tag kept for the TE)
            if n_id in out_ids:
                continue
            out_ids.append(n_id)
            out_pr.append(pp)
        p = nodes[out_ids]
        nrm = np.cross(p[2] - p[0], p[-1] - p[1]) if len(p) == 4 else np.cross(p[1] - p[0], p[2] - p[0])
        if nrm @ outward < 0:
            out_ids, out_pr = out_ids[::-1], out_pr[::-1]
        pad = 4 - len(out_ids)
        new_el.append(out_ids + [-1] * pad)
        new_par.append(out_pr + [[np.nan, np.nan]] * pad)
        new_layup.append(int(arrays["layup_id"][so if so is not None else po]))
    new_el = np.array(new_el, dtype=np.int64)
    cap_nrm = np.empty((len(new_el), 3))
    for k, el in enumerate(new_el):
        p = nodes[el[el >= 0]]
        v = np.cross(p[2] - p[0], p[-1] - p[1]) if len(p) == 4 else np.cross(p[1] - p[0], p[2] - p[0])
        cap_nrm[k] = v / np.maximum(np.linalg.norm(v), 1e-300)
    # keep the longest run of consecutive zip elements inside the mesher's limits (ties: the first, nearest the TE)
    lim = {**DEFAULT_LIMITS, **(limits or {})}
    m = element_metrics(nodes, new_el, cap_nrm)
    ok = ((m["jacobian"] > lim["min_jacobian"]) & (m["aspect"] <= lim["max_ar"]) & (m["min_angle"] >= lim["min_angle"])
          & ((m["max_angle"] <= lim["max_quad_angle"]) | m["triangle"]))
    best, start = (0, 0), None
    for k, good in enumerate([*ok, False]):
        if good and start is None:
            start = k
        elif not good and start is not None:
            if k - start > best[1] - best[0]:
                best = (start, k)
            start = None
    if best[1] == best[0]:
        raise ValueError("tip cap: no cap element passes the mesh quality limits; the tip ring cannot be closed")
    trim = np.array([best[0], len(new_el) - best[1]], dtype=np.int64)
    keep = slice(best[0], best[1])
    new_el, cap_nrm, new_par, new_layup = new_el[keep], cap_nrm[keep], new_par[keep], new_layup[keep]
    ncap = len(new_el)
    # topology check: no ring edge twice, internal edges twice, one open edge per trimmed end and nowhere else
    cnt: Dict[Tuple[int, int], int] = {}
    for el in new_el:
        ids = [int(v) for v in el if v >= 0]
        for a, b in zip(ids, ids[1:] + ids[:1], strict=True):
            cnt[(min(a, b), max(a, b))] = cnt.get((min(a, b), max(a, b)), 0) + 1
    open_edges = sum(1 for e, c in cnt.items() if e not in owner and c == 1)
    if (any(cnt.get(e, 0) > 1 for e in owner) or any(c > 2 for c in cnt.values()) or open_edges != int((trim > 0).sum())
            or (not trim.any() and any(cnt.get(e, 0) != 1 for e in owner))):
        raise ValueError("tip cap: the cap elements leave a gap or overlap (edge count check failed)")
    tables = json.loads(bytes(arrays["tables_json"]).decode())
    if "tip_cap" not in tables["surfaces"]:
        tables["surfaces"] = [*tables["surfaces"], "tip_cap"]
    out = dict(arrays)
    out.update(
        elements=np.vstack([elements, new_el]),
        surfaces=np.concatenate([np.asarray(arrays["surfaces"]).astype(str), np.array(["tip_cap"] * ncap)]),
        params=np.concatenate([params, np.array(new_par, float)]),
        layup_id=np.concatenate([np.asarray(arrays["layup_id"]), np.array(new_layup, dtype=np.int64)]),
        normals=np.vstack([np.asarray(arrays["normals"], float), cap_nrm]),
        offsets=np.concatenate([np.asarray(arrays["offsets"], float), np.zeros(ncap)]),
        tables_json=np.frombuffer(json.dumps(tables).encode(), dtype=np.uint8),
    )
    out["areas"] = np.concatenate([np.asarray(arrays["areas"], float), element_areas(nodes, new_el)])
    out["tip_cap_trim"] = trim
    return out


def drop_webs(arrays: Dict[str, Any]) -> Dict[str, Any]:
    """Arrays of the outer shell only (skin and tip cap): every web element, the nodes only they used and the layups only they used are removed.

    The kept elements and nodes keep their relative order (the skin mesh is the webbed one, not a re-mesh); node ids in
    ``elements`` and layup ids are renumbered densely.
    """
    keep = np.array([str(s) in ("skin", "tip_cap") for s in arrays["surfaces"]], bool)
    if keep.all():
        return arrays
    elements = np.asarray(arrays["elements"])[keep]
    used = np.zeros(len(arrays["nodes"]), bool)
    used[elements[elements >= 0]] = True
    new_id = np.cumsum(used) - 1
    remapped = np.where(elements >= 0, new_id[np.where(elements >= 0, elements, 0)], -1).astype(np.int64)
    layup_id = np.asarray(arrays["layup_id"])[keep]
    kept_layups = np.unique(layup_id)
    dense = {int(old): i for i, old in enumerate(kept_layups)}
    tables = json.loads(bytes(arrays["tables_json"]).decode())
    tables["layups"] = [tables["layups"][int(i)] for i in kept_layups]
    tables["surfaces"] = [s for s in tables["surfaces"] if s in ("skin", "tip_cap")]
    out = {k: np.asarray(v)[keep] for k, v in arrays.items() if k in ("surfaces", "params", "normals", "offsets", "areas")}
    out.update(
        nodes=np.asarray(arrays["nodes"])[used],
        elements=remapped,
        layup_id=np.array([dense[int(i)] for i in layup_id], dtype=np.int64),
        tables_json=np.frombuffer(json.dumps(tables).encode(), dtype=np.uint8),
    )
    return out


def final_quality_gate(arrays: Dict[str, Any], x: np.ndarray, limits: Optional[Dict[str, float]] = None,
                       raise_on_fail: bool = True) -> Dict[str, Any]:
    """The mesher's gate (``gmsh_skin.quality_gate``, same limits) on the mesh the solver receives.

    The mesher gates the skin on the outer mould line only.  The webs, the tip cap and the move of the nodes to the mid-surface
    (:func:`inset`) come after it, so this applies the same metrics to every element at the final coordinates ``x``, with the
    Jacobian sign measured against the stored element normal.  Rejects (``MeshQualityError``); repairs nothing.  The report
    carries the violation counts of the whole mesh and per surface.
    """
    from aeroelast.models.blade.numad.mesh_gen.gmsh_skin import MeshQualityError, element_metrics, quality_gate

    metrics = element_metrics(np.asarray(x, float), np.asarray(arrays["elements"]), np.asarray(arrays["normals"], float))
    report = quality_gate(metrics, limits, raise_on_fail=False)
    surfaces = np.array([str(s) for s in arrays["surfaces"]])
    report["per_surface"] = {
        s: quality_gate({k: v[surfaces == s] for k, v in metrics.items()}, limits, raise_on_fail=False)["violations"]
        for s in sorted({str(s) for s in surfaces})}
    if raise_on_fail and not report["passed"]:
        bad = {s: v for s, v in report["per_surface"].items() if any(v.values())}
        raise MeshQualityError(f"quality gate rejected the final mesh (per surface): {bad}", report)
    return report


def mesh_from_arrays(arrays: Dict[str, Any], skin_reference: str = "mid", renumber: Optional[str] = "rcm",
                     enforce_gate: bool = True):
    """``(MeshModel, rust_properties)`` from the arrays of :func:`raw_to_arrays`.

    ``enforce_gate`` (default True) runs :func:`final_quality_gate` on the coordinates the model is built on and raises
    ``MeshQualityError`` on any violation.
    """
    from aeroelast.core.mesh.entities import ElementSet, ElementType, MeshElement, Node, NodeSet
    from aeroelast.core.mesh.model import MeshModel
    from aeroelast.models.blade.model import build_rust_properties

    if skin_reference not in SKIN_REFERENCES:
        raise ValueError(f"skin_reference must be one of {SKIN_REFERENCES}, got {skin_reference!r}")
    tables = json.loads(bytes(arrays["tables_json"]).decode())
    x = inset(arrays) if skin_reference == "mid" else np.array(arrays["nodes"], float)
    if enforce_gate:
        final_quality_gate(arrays, x)
    mesh = MeshModel()
    for p in x:
        mesh.add_node(Node(p))
    nodes = list(mesh.nodes)
    surfaces = [str(s) for s in arrays["surfaces"]]
    elements = []
    for el in arrays["elements"]:
        ids = [int(i) for i in el if i >= 0]
        e = MeshElement([nodes[i] for i in ids], ElementType.quad if len(ids) == 4 else ElementType.triangle)
        mesh.add_element(e)
        elements.append(e)

    layup_names = [f"SEC{i}" for i in range(len(tables["layups"]))]
    by_layup: Dict[int, set] = {}
    by_surface: Dict[str, set] = {}
    for k, e in enumerate(elements):
        by_layup.setdefault(int(arrays["layup_id"][k]), set()).add(e)
        by_surface.setdefault(surfaces[k], set()).add(e)
    for i, es in sorted(by_layup.items()):
        mesh.add_element_set(ElementSet(name=layup_names[i], elements=es))
    skin_els = by_surface.get("skin", set())
    others = {s: v for s, v in by_surface.items() if s not in ("skin", "tip_cap")}
    web_els = set().union(*others.values()) if others else set()
    mesh.add_element_set(ElementSet(name="allOuterShellEls", elements=skin_els))
    if web_els:
        mesh.add_element_set(ElementSet(name="allWebEls", elements=web_els))
        for s, v in others.items():
            mesh.add_element_set(ElementSet(name=s, elements=v))
    if by_surface.get("tip_cap"):
        mesh.add_element_set(ElementSet(name="TipCapEls", elements=by_surface["tip_cap"]))

    eta = np.full(len(x), np.nan)
    for k, el in enumerate(arrays["elements"]):
        for j, i in enumerate(el[el >= 0]):
            eta[i] = arrays["params"][k, j, 0]
    lo, hi = np.nanmin(eta), np.nanmax(eta)
    mesh.add_node_set(NodeSet(name="RootNodes", nodes={nodes[i] for i in np.nonzero(eta == lo)[0]}))
    mesh.add_node_set(NodeSet(name="TipNodes", nodes={nodes[i] for i in np.nonzero(eta == hi)[0]}))
    mesh.add_node_set(NodeSet(name="allOuterShellNods", nodes={n for e in skin_els for n in e.nodes}))
    if web_els:
        mesh.add_node_set(NodeSet(name="allWebNods", nodes={n for e in web_els for n in e.nodes}))

    numad = numad_data(tables, layup_names)
    properties = build_rust_properties(numad)
    if renumber:
        mesh.renumber_mesh(algorithm=renumber)
    mesh.numad_mesh_data = numad
    return mesh, properties


_LOG = logging.getLogger(__name__)
#: the GmshBladeMesh sizing keys a YAML generator block may set, forwarded only when present (``gmsh_blade_from_config``)
_GMSH_SIZING_KEYS = ("chord_divisions", "span_aspect", "h_range", "min_band_elements", "min_band_fraction", "tip_cap", "web_min_thickness")


class GmshBladeMesh:
    """Blade shell mesh from a windIO 2.x YAML with the structured gmsh skin mesher.

    Parameters
    ----------
    yaml_file : str
        windIO 2.x turbine/blade YAML.
    element_size : float
        Target element size [m]; the mesher accepts ``h_range`` (default 0.05-0.25 m; the converged size is per blade:
        IEA-15 0.25, IEA-22 0.177, see odd/tasks/gmsh-validation-15-22.md).
    skin_reference : {"mid", "oml"}
        Surface the shell is built on (default ``"mid"``).
    chord_divisions : int, optional
        N elements per chord (>= 4).  When given, ``element_size`` and ``h_range`` are not used: the chordwise size is c(eta)/N,
        the spanwise size ``span_aspect`` * c(eta)/N and every material band gets at least ``min_band_elements`` elements across.
        None (default) keeps the uniform ``element_size`` path.
    eta_bounds : (float, float)
        Spanwise sub-range ``(lo, hi)`` of the blade to mesh (normalised grid, default the whole blade).
    min_band_fraction : float, optional
        With ``chord_divisions``: the ``min_band_elements`` floor applies only to a band at least this fraction of c/N wide
        (default 1.0, the S3 rule; narrower bands get their rounded count, >= 1).  None = the floor on every band.
    tip_cap : bool
        Close the open tip ring with shell elements (:func:`add_tip_cap`, element set ``TipCapEls``; default True).  The cap is built on the
        final coordinates and trimmed where the ring crosses itself near the trailing edge (see :func:`add_tip_cap`).  Applied only
        when ``eta_bounds[1] == 1.0``: a spanwise patch that does not reach the tip gets no cap.
    web_min_thickness : float, optional
        Floor [m] on the total laminate thickness of the web elements at the free outboard end of each web (:func:`floor_web_thickness`;
        default None = OFF: the mesh is then exactly the one without this option; a mesh built from a case file through
        :func:`gmsh_blade_from_config` gets 0.001 m unless the case says otherwise).  The windIO layup tapers the whole web laminate to
        zero, which leaves 0.3-0.5 mm cells at the free end whose rotation is a negative mode of ``K + K_G + K_SP``.  Realised by
        thickening the core (foam) ply of those elements only; the faces keep their windIO thickness.  Applied to the arrays before the
        tip cap and the mid-surface inset (neither depends on the web thickness).  Printed by :meth:`describe` only when set.  The value
        is not chosen here: see logs/l5_twoway/t15/README.md section 10 for the sweep.
    """

    def __init__(self, yaml_file: str, element_size: float = 0.25, skin_reference: str = "mid",
                 h_range: Tuple[float, float] = (0.05, 0.25), chord_divisions: Optional[float] = None,
                 span_aspect: float = 1.0, min_band_elements: int = 2,
                 min_band_fraction: Optional[float] = 1.0, eta_bounds: Tuple[float, float] = (0.0, 1.0),
                 tip_cap: bool = True, web_min_thickness: Optional[float] = None) -> None:
        if skin_reference not in SKIN_REFERENCES:
            raise ValueError(f"skin_reference must be one of {SKIN_REFERENCES}, got {skin_reference!r}")
        self.yaml_file = yaml_file
        self.element_size = float(element_size)
        self.skin_reference = skin_reference
        self.h_range = tuple(h_range)
        self.chord_divisions = None if chord_divisions is None else float(chord_divisions)
        self.span_aspect = float(span_aspect)
        self.min_band_elements = int(min_band_elements)
        self.min_band_fraction = None if min_band_fraction is None else float(min_band_fraction)
        self.eta_bounds = (float(eta_bounds[0]), float(eta_bounds[1]))
        if not 0.0 <= self.eta_bounds[0] < self.eta_bounds[1] <= 1.0:
            raise ValueError(f"eta_bounds must satisfy 0 <= lo < hi <= 1, got {tuple(eta_bounds)}")
        self.tip_cap = bool(tip_cap)
        self.web_min_thickness = check_web_min_thickness(web_min_thickness)
        self.web_floor: Optional[Dict[str, Any]] = None  # the report of floor_web_thickness of the last generate(), None when off
        self.mesh = None
        self.numad_mesh_data: Dict[str, Any] = {}
        self.numad_blade = None

    def _arrays(self) -> Dict[str, Any]:
        """Run the gmsh mesher (minutes) and return the arrays of :func:`raw_to_arrays`."""
        from aeroelast.models.blade.numad.mesh_gen.gmsh_skin import generate_mesh_gmsh
        from aeroelast.models.blade.numad.objects.blade import Blade

        blade = Blade()
        blade.read_yaml(str(self.yaml_file))
        self.numad_blade = blade
        chord = {} if self.chord_divisions is None else {
            "chord_divisions": self.chord_divisions, "span_aspect": self.span_aspect, "min_band_elements": self.min_band_elements}
        if chord:
            chord["min_band_fraction"] = self.min_band_fraction
        if self.eta_bounds != (0.0, 1.0):  # a spanwise patch of the blade (default: the full blade, call unchanged)
            chord["eta_bounds"] = self.eta_bounds
        raw = generate_mesh_gmsh(blade.windio2_topology, self.element_size, with_materials=True, h_range=self.h_range, **chord)
        return raw_to_arrays(raw)

    def generate(self, renumber: Optional[str] = None, verbose: bool = False, include_webs: bool = True):
        """Build the ``MeshModel``; ``renumber`` (None or ``"rcm"``) as in ``BladeMesh.generate``.

        ``include_webs=False`` meshes with the webs and then drops them (:func:`drop_webs`): the outer shell is identical to the
        webbed mesh, with no web element or node set and no orphan node.
        """
        arrays = self._arrays()
        self.web_floor = None
        if self.web_min_thickness is not None:
            try:
                arrays = floor_web_thickness(arrays, self.web_min_thickness)
            except ValueError as exc:
                raise ValueError(f"{exc}. To build this blade without the floor set web_min_thickness: null") from exc
            self.web_floor = arrays.pop("web_floor")
            _LOG.info("web_min_thickness %g m: %d web elements raised, +%.4g kg", self.web_min_thickness, self.web_floor["n_changed"],
                      self.web_floor["added_mass_kg"])
        if self.tip_cap and self.eta_bounds[1] == 1.0:
            arrays = add_tip_cap(arrays, inset(arrays) if self.skin_reference == "mid" else None)
        if not include_webs:
            arrays = drop_webs(arrays)
        mesh, _ = mesh_from_arrays(arrays, self.skin_reference, renumber=renumber)
        self.mesh = mesh
        self.numad_mesh_data = mesh.numad_mesh_data
        # AGENTS.md rule 9: every physical analysis states the mesh it actually built
        _LOG.info("%s -> nodes=%d elements=%d", self.describe(), mesh.node_count, mesh.elements_count)
        return mesh

    def describe(self) -> str:
        """One line naming the resolved mesh configuration (what ``generate`` builds), for logs and run records."""
        if self.chord_divisions is not None:
            mbf = "None" if self.min_band_fraction is None else f"{self.min_band_fraction:g}"
            sizing = (f"sizing=chord-scaled chord_divisions={self.chord_divisions:g} span_aspect={self.span_aspect:g} "
                      f"min_band_elements={self.min_band_elements} min_band_fraction={mbf}")
        else:
            sizing = f"sizing=uniform element_size={self.element_size:g} h_range={self.h_range}"
        floor = "" if self.web_min_thickness is None else f" web_min_thickness={self.web_min_thickness:g}"
        return (f"GmshBladeMesh yaml={Path(str(self.yaml_file)).name} {sizing} skin_reference={self.skin_reference} "
                f"eta_bounds={self.eta_bounds} tip_cap={self.tip_cap}{floor}")


def gmsh_blade_from_config(yaml_file, params: Dict[str, Any], default_skin: str) -> GmshBladeMesh:
    """``GmshBladeMesh`` for a YAML ``mesh.generator`` block: the sizing must be stated (AGENTS.md rule 9).

    The production entry points (``FSIRunner`` and the BEM-FSI participant CLI) used to inject ``element_size=0.25`` when
    the YAML gave no sizing, while ``BladeMesh`` with no sizing builds the chord-scaled N20 mesh: the same mesher, two
    silent defaults (odd/tasks/l3-v2-closure.md L38).  A mesh is a physical choice, so it is stated or the run stops.
    ``default_skin`` is the entry point's surface when the block does not name one.

    ``web_min_thickness`` defaults here to 0.001 m (``GmshBladeMeshParams``), unlike the class: without it the free end of a web
    can carry cells of a few tenths of a millimetre, which are unstable under rotation.  ``web_min_thickness: null`` builds the
    web exactly as the laminate of the blade file tapers.
    """
    # a key left blank in the YAML (``element_size:``) loads as None: that states no sizing either (review R3-001)
    params = {k: v for k, v in params.items() if not (k in ("element_size", "chord_divisions") and v is None)}
    if "element_size" not in params and "chord_divisions" not in params:
        raise ValueError("GmshBladeMesh: state the mesh sizing in the generator block (element_size or chord_divisions); "
                         "a physical analysis runs on a mesh demonstrated converged for what it reports (AGENTS.md rule 9)")
    kw = {k: params[k] for k in _GMSH_SIZING_KEYS if k in params}
    kw.setdefault("web_min_thickness", GmshBladeMeshParams.web_min_thickness)
    if "h_range" in kw:
        kw["h_range"] = tuple(kw["h_range"])
    if "eta_bounds" in params:
        kw["eta_bounds"] = tuple(params["eta_bounds"])
    # element_size is unused when chord_divisions is given (the class docstring); its constructor default stays for the API
    if "element_size" in params:
        kw["element_size"] = params["element_size"]
    return GmshBladeMesh(yaml_file=yaml_file, skin_reference=params.get("skin_reference", default_skin), **kw)
