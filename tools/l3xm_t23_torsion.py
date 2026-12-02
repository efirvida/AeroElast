"""T23 (odd/tasks/l3-cross-model-multiblade.md, S20): the IEA-3.4 tip-torque response on one chord-scaled mesh, with every reading that needs no station fit next to the S-7 one.

    scripts/aeroenv.sh python tools/l3xm_t23_torsion.py [--blade iea34 --chord-divisions 20] [--out-dir logs/l3xm/t23/N20]

The load, the solve and the production-ring twist are the S-7 test's own functions (``tests/validation/blade/v2/test_v2_iea15mw_s7_torsion.py``, called unchanged: 1000 N.m Saint-Venant wall
shear flow at the tip ring, clamped root).  Added on the same displacement field:

* **global, no fit**: the work of the load ``W = 1/2 f.u`` (rule 3 of AGENTS.md) and the work-conjugate tip rotation ``2 W / M``; the tip-ring rotation with skin and with equal weights.
* **dense ring profile**: the twist of EVERY physical ring that bounds a closed section (hundreds, 0.13 m apart at the root), not the 27 BEM strip rings the S-7 band mean reads, with the production
  estimator (skin wall-length weights), the equal-weight one, and the S-7 beam reference at the same z.
* **Bredt on the mesh's own walls**: per ring, the multi-cell thin-wall twist rate under the same torque (``multi_cell_shear_flow`` on the wall stiffnesses the ring's elements carry: A66 of the
  laminate), i.e. the CLT reference of the mesh itself; enclosed area, cell count and node count.  The edge walk is the one of ``ring_section`` but done once for all rings; on the production
  rings it is required to give the same rate to 1e-9 (``bredt_check_max_rel``).
* **per element**: centroid, unit normal, area, A (a11, a22, a12, a66), thickness, mid-surface membrane strain from the Rust recovery and the membrane strain energy ``1/2 eps.A.eps`` x area
  (``elements.npz``), so the analysis can say where in the section the energy sits.

Writes ``<out-dir>/result.json``, ``fields.npz`` (coords, u), ``elements.npz``.  Nothing runs at import; the solve is a SLURM job (``logs/l3xm/t23/jobs/torsion.sbatch``).
"""

from __future__ import annotations

import argparse
import functools
import json
import os
import time
from pathlib import Path

import l3xm_blade as B
import l3xm_t3_common as C
import numpy as np


def _corner_table(mesh):
    """``(n_el, 4)`` corner node indices (-1 pads a triangle)."""
    from aeroelast.core.mesh.entities import ElementType

    tri = (ElementType.triangle, ElementType.triangle6)
    idx = mesh.node_id_to_index
    out = np.full((len(mesh.elements), 4), -1, dtype=np.intp)
    for k, e in enumerate(mesh.elements):
        n = 3 if e.element_type in tri else 4
        out[k, :n] = [idx[i] for i in e.node_ids[:n]]
    return out


def _element_geometry(coords, corners):
    """Centroid, unit normal and area of every element (a quad as two triangles about the corner mean)."""
    n_el = len(corners)
    cen = np.zeros((n_el, 3))
    nrm = np.zeros((n_el, 3))
    area = np.zeros(n_el)
    for k in range(n_el):
        c = corners[k][corners[k] >= 0]
        p = coords[c]
        m = p.mean(axis=0)
        v = np.zeros(3)
        for a in range(len(c)):
            v += 0.5 * np.cross(p[a] - m, p[(a + 1) % len(c)] - m)
        area[k] = float(np.linalg.norm(v))
        nrm[k] = v / max(area[k], 1e-300)
        cen[k] = m
    return cen, nrm, area


def bredt_rings(mesh, props, coords, labels, rings, corners, prop_of_el):
    """Per ring (list of node-index arrays): ``(theta' [rad/m] under 1000 N.m, enclosed area, cells)`` or ``None``; one pass over the elements, the edge walk of ``ring_section``."""
    from aeroelast.solvers.bem.force_projection import (
        _membrane_shear_stiffness,
        multi_cell_shear_flow,
    )
    from aeroelast.solvers.bem.section_contour import cell_adjacency, section_cells

    by_ring: dict[int, dict] = {}
    inside: dict[int, set] = {}
    el_id = [int(e.id) for e in mesh.elements]
    for k in range(len(corners)):
        c = [int(v) for v in corners[k] if v >= 0]
        labs = {int(labels[v]) for v in c}
        if len(labs) == 1:
            lab = next(iter(labs))
            inside.setdefault(lab, set()).add(frozenset(c))
        for a, b in zip(c, c[1:] + c[:1], strict=True):
            if a == b or labels[a] != labels[b]:
                continue
            by_ring.setdefault(int(labels[a]), {}).setdefault((min(a, b), max(a, b)), k)
    out = []
    for ring in rings:
        lab = int(labels[ring[0]])
        owners = by_ring.get(lab)
        if not owners or len(ring) < 3:
            out.append(None)
            continue
        local = {int(g): i for i, g in enumerate(ring)}
        eo = {}
        for (a, b), k in owners.items():
            la, lb = local[a], local[b]
            eo.setdefault((min(la, lb), max(la, lb)), k)
        pts = coords[ring]
        normal = np.linalg.svd(pts - pts.mean(axis=0))[2][-1]
        if normal[2] < 0.0:
            normal = -normal
        try:
            cells = section_cells(pts, list(eo), normal)
            cells = [c for c in cells if frozenset(int(ring[i]) for i in c.boundary) not in inside.get(lab, set())]
            if not cells:
                out.append(None)
                continue
            adjacency = {key: tuple(o) for key, o in cell_adjacency(cells).items()}
            length = {key: float(np.linalg.norm(pts[key[0]] - pts[key[1]])) for key in eo}
            stiff = {}
            for key, k in eo.items():
                s = _membrane_shear_stiffness(prop_of_el.get(el_id[k]))
                stiff[key] = 1.0 if s is None else float(s)
            flows, rate = multi_cell_shear_flow(cells, adjacency, length, stiff, 1000.0)
            area = float(sum(abs(getattr(c, "area", 0.0)) for c in cells))
            out.append((float(rate), area, len(cells)))
        except Exception as exc:  # a ring that is not a section (fragment, crossing): reported as None, never filled
            print(f"ring z {coords[ring][:, 2].mean():.3f}: no section ({type(exc).__name__})", flush=True)
            out.append(None)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--no-elements", action="store_true", help="skip the per-element strain / energy block")
    a = ap.parse_args(argv)
    run = B.Run.from_args(a)
    blade = run.blade
    t0 = time.time()
    out = Path(a.out_dir) if a.out_dir else Path("logs/l3xm/t23") / f"N{run.n}"
    out.mkdir(parents=True, exist_ok=True)

    from run_s7_torsion import beam_twist_profile_deg
    from tests.support.production_rings import mesh_rings, production_stations, ring_labels, skin_wall_edges
    from tests.validation.blade.v2 import test_v2_iea15mw_s7_torsion as t7

    from aeroelast.solvers.bem.force_projection import _element_property_by_id, ring_section, section_torque_wall_forces
    from aeroelast.solvers.bem.section_contour import ring_section_rotation, ring_tributary_lengths

    mesh, props, ident = C.build_mesh(run)
    print(f"{blade.key} {ident}", flush=True)
    t7.beam_twist_profile_deg = functools.partial(beam_twist_profile_deg, blade_length=blade.blade_length_m, beamdyn_file=blade.bd_blade,
                                                  z_cut=float("inf") if blade.s7_z_cut_m is None else blade.s7_z_cut_m)
    coords = np.asarray(mesh.coords_array, float)
    n_nodes = len(coords)

    # ---- the S-7 solve, unchanged, and its load vector rebuilt by the same call
    u = np.asarray(t7.run_torsion_case_v2(mesh, props, t7.MOMENT_NM), dtype=np.float64)
    normal = t7._LAST_NORMAL["n"].copy()
    idx_of = mesh.node_id_to_index
    tip = np.asarray(sorted(idx_of[nid] for nid in mesh.get_node_set("TipNodes").nodes), dtype=np.intp)
    tip_nodes, f_tip = section_torque_wall_forces(mesh, tip, normal, props, t7.MOMENT_NM, coords=coords)
    u3 = u.reshape(n_nodes, -1)[:, :3]
    work = 0.5 * float(np.einsum("ij,ij->", f_tip, u3[tip_nodes]))
    phi_w = 2.0 * work / t7.MOMENT_NM
    print(f"W = {work:.6e} J, 2W/M = {np.rad2deg(phi_w):.6f} deg", flush=True)
    np.savez_compressed(out / "fields.npz", coords=coords, u=u.reshape(n_nodes, -1), tip_nodes=tip_nodes, f_tip=f_tip)

    # ---- the S-7 production reading (27 strip rings), for the same displacement field
    zs27, th27, tang27 = t7.ring_twists_deg(mesh, u)
    beam27 = t7.beam_twist_about_tangent_deg(zs27, tang27, normal)
    ratio27, n27, nan27 = t7._band_ratio(zs27, th27, beam27, blade.s7_band)
    print(f"S-7 ratio (27 production rings) {ratio27:.6f}, rings {n27}, NaN {nan27}", flush=True)

    # ---- dense: every physical ring that bounds a section
    labels = ring_labels(mesh)
    rings = mesh_rings(mesh, min_nodes=3)
    corners = _corner_table(mesh)
    prop_of_el = _element_property_by_id(mesh, props)
    bred = bredt_rings(mesh, props, coords, labels, rings, corners, prop_of_el)
    # equivalence on the production rings with ring_section itself (requirement of the docstring)
    _st, prod = production_stations(mesh)
    check = []
    from aeroelast.solvers.bem.force_projection import multi_cell_shear_flow

    for s in sorted(prod):
        r = np.asarray(prod[s])
        pts = coords[r]
        nrm = np.linalg.svd(pts - pts.mean(axis=0))[2][-1]
        nrm = -nrm if nrm[2] < 0 else nrm
        try:
            cells, adj, el, es = ring_section(mesh, r, nrm, props, coords)
            _fl, rate = multi_cell_shear_flow(cells, adj, el, es, 1000.0)
        except Exception:
            continue
        for k, rg in enumerate(rings):
            if len(rg) == len(r) and np.array_equal(np.sort(rg), np.sort(r)) and bred[k] is not None:
                check.append(abs(bred[k][0] - rate) / abs(rate))
    edges = skin_wall_edges(mesh)
    zc = np.array([coords[r][:, 2].mean() for r in rings])
    cen = np.array([coords[r].mean(axis=0) for r in rings])
    ok = np.array([b is not None for b in bred])
    z_ok, cen_ok = zc[ok], cen[ok]
    tang = np.column_stack([np.gradient(cen_ok[:, d], z_ok) for d in range(3)])
    tang[:, 2] = 1.0
    tang /= np.linalg.norm(tang, axis=1, keepdims=True)
    th_skin, th_eq = [], []
    for k, t_k in zip(np.nonzero(ok)[0], tang, strict=True):
        r = rings[k]
        w = ring_tributary_lengths(r, edges, coords)
        for store, ww in ((th_skin, w), (th_eq, None)):
            th = ring_section_rotation(coords[r], u3[r], t_k, weights=ww)
            store.append(np.nan if th is None else float(np.rad2deg(th)))
    th_skin, th_eq = np.array(th_skin), np.array(th_eq)
    beam_ok = t7.beam_twist_about_tangent_deg(z_ok, tang, normal)
    ring_tbl = {"z": z_ok.tolist(), "n_nodes": [int(len(rings[k])) for k in np.nonzero(ok)[0]], "theta_skin_deg": th_skin.tolist(), "theta_equal_deg": th_eq.tolist(),
                "theta_beam_deg": beam_ok.tolist(), "bredt_rate_rad_per_m": [bred[k][0] for k in np.nonzero(ok)[0]], "enclosed_area": [bred[k][1] for k in np.nonzero(ok)[0]],
                "n_cells": [bred[k][2] for k in np.nonzero(ok)[0]], "tangent": tang.tolist()}
    # tip ring readings (the TipNodes set, tangent of the last section)
    t_tip = tang[-1]
    w_tip = ring_tributary_lengths(tip, edges, coords)
    th_tip_skin = ring_section_rotation(coords[tip], u3[tip], t_tip, weights=w_tip)
    th_tip_eq = ring_section_rotation(coords[tip], u3[tip], t_tip, weights=None)
    print(f"physical rings {len(rings)}, section rings {int(ok.sum())}, bredt check max rel {max(check) if check else float('nan'):.2e} on {len(check)} rings", flush=True)

    res = {"blade": blade.key, "chord_divisions": run.n, "mesh": ident, "jobid": os.environ.get("SLURM_JOB_ID"), "moment_Nm": t7.MOMENT_NM,
           "W_J": work, "phi_W_deg": float(np.rad2deg(phi_w)), "tip_rot_skin_deg": None if th_tip_skin is None else float(np.rad2deg(th_tip_skin)),
           "tip_rot_equal_deg": None if th_tip_eq is None else float(np.rad2deg(th_tip_eq)), "s7_ratio_27_rings": ratio27, "s7_rings": n27, "s7_nan": nan27,
           "z27": zs27.tolist(), "theta27_deg": th27.tolist(), "beam27_deg": beam27.tolist(),
           "n_physical_rings": len(rings), "n_section_rings": int(ok.sum()), "bredt_check_max_rel": max(check) if check else None, "bredt_check_n": len(check),
           "rings": ring_tbl, "tip_normal": normal.tolist(), "tip_nodes": int(len(tip))}

    # ---- per element
    if not a.no_elements:
        from aeroelast.elements import ElementFamily
        from aeroelast.solvers.elasticity.static_linear import StaticLinearSolver

        cen_e, nrm_e, area_e = _element_geometry(coords, corners)
        cfg = {"solver": {}, "elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}}
        solver = StaticLinearSolver(mesh, cfg)
        _sig, eps_all = solver.domain._rust.compute_stress_field(np.ascontiguousarray(u), 0.0, 2)  # mid-surface (z_factor 0), Voigt [exx, eyy, ezz, gxy, gyz, gzx]
        eps_all = np.asarray(eps_all, float).reshape(len(corners), -1)
        eps = eps_all[:, [0, 1, 3]]
        a_el = np.zeros((len(corners), 4))
        h_el = np.zeros(len(corners))
        for k, e in enumerate(mesh.elements):
            p = prop_of_el.get(int(e.id))
            if p is None:
                continue
            am = np.asarray(p.a_matrix(), float)
            a_el[k] = (am[0, 0], am[1, 1], am[0, 1], am[2, 2])
            h_el[k] = float(p.total_thickness)
        a3 = np.zeros((len(corners), 3, 3))
        a3[:, 0, 0], a3[:, 1, 1], a3[:, 0, 1], a3[:, 1, 0], a3[:, 2, 2] = a_el[:, 0], a_el[:, 1], a_el[:, 2], a_el[:, 2], a_el[:, 3]
        w_m = 0.5 * np.einsum("ki,kij,kj->k", eps, a3, eps) * area_e
        q = np.einsum("kij,kj->ki", a3, eps)[:, 2]
        np.savez_compressed(out / "elements.npz", centroid=cen_e, normal=nrm_e, area=area_e, a=a_el, h=h_el, eps=eps, w_membrane=w_m, q_shear=q, corners=corners)
        res["membrane_energy_J"] = float(w_m.sum())
        res["membrane_share_of_W"] = float(w_m.sum() / work)
        print(f"membrane strain energy {w_m.sum():.6e} J = {w_m.sum() / work:.4f} of W", flush=True)
    res["elapsed_s"] = time.time() - t0
    (out / "result.json").write_text(json.dumps(res) + "\n")
    print("done", f"{res['elapsed_s']:.0f}s", flush=True)
    B.print_todos(blade)


if __name__ == "__main__":
    main()
