"""S38 refined step 2 (L99, T59): per-ring weight/position read of the wall-flow twist profile, and label determinism.

DIAGNOSTIC ONLY: nothing under ``src/`` or ``tests/`` is touched, no force is changed.  Two modes:

    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l7f_ring_read.py read   logs/l3v2/p7f/read.json
    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l7f_ring_read.py labels logs/l3v2/p7f/labels_<tag>.json

``read`` (questions a, b, d): the L93 configuration (``tools/l7d_run.build_shell(0.0)`` = ``l7a_run`` structure: gmsh N20 AR 1
skin=mid chord-scaled shell, K + K_G + K_SP at 7.56 rpm about +y through (0, 0, -3.97), gravity off, no precone in the structure;
coupling mesh = ``run_bem_fsi._build_mesh`` of ``cases/l5_oneway_rated/fluid/fluid.yaml``, 36-azimuth mean production load),
both realisations (min-norm = production default, wall-flow = the generator's property map handed to the projector).  Per strip
and per physical ring (every group of the projector, ``_strip_ring_groups``):

* ring z, node count, skip condition (``_strip_ring_failures``), whether it is the ring the production twist is read on;
* the tributary weight of the wall flow with the realisable rings (what the projector uses) and with every >= 3-node ring
  (what it would use if nothing were skipped);
* the share of the strip force (along ``F_strip``) and of the strip torsion (span component of ``M_strip``, about the strip
  centroid and about the ring's own centroid) the final nodal forces put on the ring nodes, for both realisations, and the
  wall-flow-only part;
* conservation per strip: sum of the nodal forces vs ``F_strip``, sum of ``d x f`` vs ``M_strip`` (both recomputed from the BEM
  results with the projector's own formulas), and the replication of the nodal forces from the pieces;
* the production twist (``BEMFSIParticipant._section_rotation``, equal nodal weights) of EVERY ring of the strip, both realisations;
* the graph topology of every skipped ring (degrees, components, cycle rank, cells, node coincidence, out-edges).

``labels`` (question c): builds only the coupling mesh and the wall-flow projector, prints the skip classification and
signatures of the node order, and replays the classification of every skipped ring under permutations of the ring's node order
and under permutations of its edge order (the ``section_cells`` call exactly as ``ring_section`` makes it).
"""

from __future__ import annotations

import hashlib
import json
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
os.environ["V2_BLADE_CHORD_DIVISIONS"] = "20"

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7a_common as c  # noqa: E402

bp = c.bp
REPO = c.REPO
T0 = time.time()


def stamp(msg):
    print(f"[{time.time() - T0:6.0f}s] {msg}", flush=True)


def sig(arr):
    return hashlib.sha1(np.ascontiguousarray(arr).tobytes()).hexdigest()[:12]


# ---------------------------------------------------------------------------------------------------------------
# topology of one ring
# ---------------------------------------------------------------------------------------------------------------
def label_of(points, edges, span_dir):
    """The projector's classification of a ring: ``ok`` / ``no_closed_cell`` / ``sliver_cell`` (``ring_section`` + the area gate)."""
    from aeroelast.solvers.bem.force_projection import _cells_have_usable_area
    from aeroelast.solvers.bem.section_contour import section_cells

    if len(edges) == 0:
        return "no_closed_cell", []
    cells = section_cells(points, [tuple(e) for e in edges], span_dir)
    if not cells:
        return "no_closed_cell", []
    ok = _cells_have_usable_area(cells, points, span_dir)
    return ("ok" if ok else "sliver_cell"), [float(cell.area) for cell in cells]


def ring_edges(all_edges, nodes):
    """Local ``(a, b)`` edges of the coupling-mesh corner edges whose two ends are both in ``nodes`` (what ``ring_section`` walks)."""
    local = {int(g): i for i, g in enumerate(nodes)}
    inside = np.zeros(int(max(all_edges.max(), np.max(nodes))) + 1, bool)
    inside[np.asarray(nodes)] = True
    both = inside[all_edges[:, 0]] & inside[all_edges[:, 1]]
    return [(local[int(a)], local[int(b)]) for a, b in all_edges[both]]


def topology(coords, span_dir, all_edges, nodes, label_prod):
    """Numbers describing why a ring bounds no usable cell."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial.distance import pdist

    from aeroelast.solvers.bem.section_contour import section_plane_axes

    nodes = np.asarray(nodes)
    pts = coords[nodes]
    n = len(nodes)
    edges = ring_edges(all_edges, nodes)
    u, v = section_plane_axes(span_dir)
    plane = np.column_stack((pts @ u, pts @ v))
    rel = pts - pts.mean(axis=0)
    in_plane = rel - np.outer(rel @ span_dir, span_dir)
    radius = float(np.sqrt(np.max(np.sum(in_plane**2, axis=1))))
    lab, areas = label_of(pts, edges, span_dir)
    out = {"n_nodes": n, "n_edges": len(edges), "label_replica": lab, "label_production": label_prod,
           "radius_m": radius, "area_floor_m2": 1e-12 * radius**2, "cell_areas_m2": sorted(areas),
           "z_min": float(pts[:, 2].min()), "z_max": float(pts[:, 2].max()), "z_spread_m": float(np.ptp(pts @ span_dir))}
    if edges:
        ea = np.array(edges)
        deg = np.bincount(ea.ravel(), minlength=n)
        g = coo_matrix((np.ones(len(ea)), (ea[:, 0], ea[:, 1])), shape=(n, n))
        ncomp, comp = connected_components(g, directed=False)
        sizes = np.bincount(comp)
        lengths = np.linalg.norm(pts[ea[:, 0]] - pts[ea[:, 1]], axis=1)
        dz = np.abs((pts[ea[:, 0]] - pts[ea[:, 1]]) @ span_dir)
        out.update({"deg_hist": {int(d): int((deg == d).sum()) for d in np.unique(deg)}, "n_components": int(ncomp),
                    "component_sizes": sorted(int(s) for s in sizes), "cycle_rank": int(len(edges) - n + ncomp),
                    "n_deg0": int((deg == 0).sum()), "n_deg1": int((deg == 1).sum()),
                    "in_edge_len_min_m": float(lengths.min()), "in_edge_len_max_m": float(lengths.max()),
                    "in_edge_spanwise_ratio_max": float((dz / np.where(lengths > 0, lengths, 1)).max())})
    dmin = float(pdist(plane).min()) if n > 1 else float("nan")
    out["min_inplane_node_distance_m"] = dmin
    out["min_inplane_distance_over_radius"] = dmin / radius if radius > 0 else float("nan")
    # edges leaving the ring: the other end belongs to another group
    inside = np.zeros(len(coords), bool)
    inside[nodes] = True
    one = inside[all_edges[:, 0]] ^ inside[all_edges[:, 1]]
    oe = all_edges[one]
    ln = np.linalg.norm(coords[oe[:, 0]] - coords[oe[:, 1]], axis=1)
    dzo = np.abs((coords[oe[:, 0]] - coords[oe[:, 1]]) @ span_dir)
    ratio = dzo / np.where(ln > 0, ln, 1)
    out["n_out_edges"] = int(len(oe))
    out["out_edge_spanwise_ratio_sorted_head"] = [round(float(x), 3) for x in np.sort(ratio)[:8]]
    out["n_out_edges_ratio_lt_0p6"] = int((ratio < 0.6).sum())
    out["n_out_edges_ratio_lt_0p3"] = int((ratio < 0.3).sum())
    return out


# ---------------------------------------------------------------------------------------------------------------
# shared builders
# ---------------------------------------------------------------------------------------------------------------
def build_coupling():
    cfg = bp.production_cfg()
    cfg["bem"]["cone_structure"] = False
    from aeroelast.cli.run_bem_fsi import _build_mesh

    cmesh, viz, ep = _build_mesh(cfg, bp.FLUID_YAML)
    return cfg, cmesh, viz, ep


def ring_catalogue(proj):
    """Per strip: list of ``{'g': group index, 'nodes': strip-local idx, 'cond': failure or None}`` in the projector's order."""
    cat = []
    for k, strip in enumerate(proj._strips):
        rows = []
        if len(strip.node_indices):
            for gi, (group, failure) in enumerate(zip(proj._strip_ring_groups[k], proj._strip_ring_failures[k], strict=True)):
                rows.append({"g": gi, "local": np.asarray(group), "cond": failure})
        cat.append(rows)
    return cat


def mesh_signatures(cmesh):
    ids = np.array(sorted(cmesh.node_id_to_index, key=cmesh.node_id_to_index.get))
    els = np.array([tuple(e.node_ids) + (-1,) * (4 - len(e.node_ids)) for e in cmesh.elements])
    return {"node_id_order_sha": sig(ids), "coords_sha": sig(np.asarray(cmesh.coords_array)), "element_nodes_sha": sig(els),
            "n_nodes": int(len(ids)), "n_elements": int(len(cmesh.elements))}


# ---------------------------------------------------------------------------------------------------------------
# labels mode (c)
# ---------------------------------------------------------------------------------------------------------------
def labels_mode(out_path):
    from aeroelast.solvers.bem.force_projection import mesh_corner_edges

    cfg, cmesh, viz, ep = build_coupling()
    stamp(f"coupling mesh {len(cmesh.nodes)} nodes, PYTHONHASHSEED={os.environ.get('PYTHONHASHSEED')}, "
          f"hash_randomization={sys.flags.hash_randomization}")
    prod = c.make_participant(cfg, cmesh, viz, ep)
    proj = prod._projector
    coords = np.asarray(cmesh.coords_array)
    span = np.asarray(proj._span_dir, float)
    span = span / np.linalg.norm(span)
    all_edges = mesh_corner_edges(cmesh)
    cat = ring_catalogue(proj)
    rng = np.random.default_rng(20261128)
    rows, mismatches = [], 0
    for k, rings in enumerate(cat):
        strip = proj._strips[k]
        for r in rings:
            if r["cond"] in (None, "fewer_than_3_nodes"):
                continue
            nodes = strip.node_indices[r["local"]]
            pts = coords[nodes]
            z = float(pts[:, 2].mean())
            edges = ring_edges(all_edges, nodes)
            lab, _ = label_of(pts, edges, span)
            mismatches += int(lab != r["cond"])
            n = len(nodes)
            node_perm, edge_perm = {}, {}
            orders = [np.arange(n), np.arange(n)[::-1]] + [rng.permutation(n) for _ in range(24)]
            for perm in orders:
                inv = np.empty(n, int)
                inv[perm] = np.arange(n)
                e2 = [(int(inv[a]), int(inv[b])) for a, b in edges]
                lb, _ = label_of(pts[perm], e2, span)
                node_perm[lb] = node_perm.get(lb, 0) + 1
            for _ in range(25):
                sel = rng.permutation(len(edges))
                flip = rng.random(len(edges)) < 0.5
                e2 = [(edges[j][1], edges[j][0]) if f else edges[j] for j, f in zip(sel, flip, strict=True)]
                lb, _ = label_of(pts, e2, span)
                edge_perm[lb] = edge_perm.get(lb, 0) + 1
            rows.append({"strip": k, "z": round(z, 3), "n_nodes": n, "label": r["cond"], "label_replica": lab,
                         "node_order_perm_labels": node_perm, "edge_order_perm_labels": edge_perm,
                         "first_node_ids_sample": [int(x) for x in nodes[:3]]})
    sigs = mesh_signatures(cmesh)
    doc = {"pythonhashseed": os.environ.get("PYTHONHASHSEED"), "hash_randomization": int(sys.flags.hash_randomization),
           "jobid": os.environ.get("SLURM_JOB_ID"), "signatures": sigs, "n_label_replica_mismatches": mismatches,
           "skipped": rows, "label_counts": {lb: sum(r["label"] == lb for r in rows) for lb in ("no_closed_cell", "sliver_cell")}}
    # the projector's own diagnostics through a real project() call
    c.mean_load(prod)
    d = proj.last_projection_diagnostics
    doc["projector_skipped_ring_details"] = [(r.strip, round(r.z, 3), r.condition) for r in d.skipped_ring_details]
    doc["projector_counts"] = d.as_dict()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(doc, indent=1) + "\n")
    stamp(f"signatures {sigs}")
    stamp(f"label counts {doc['label_counts']}; replica mismatches vs production: {mismatches}")
    stamp("LABELS " + ";".join(f"{a}@{b}:{cnd}" for a, b, cnd in doc["projector_skipped_ring_details"]))
    for r in rows:
        stamp(f"ring strip {r['strip']:2d} z={r['z']:8.3f} n={r['n_nodes']:3d} {r['label']:15s} node-order perms {r['node_order_perm_labels']} "
              f"edge-order perms {r['edge_order_perm_labels']}")
    stamp(f"written {out_path}")


# ---------------------------------------------------------------------------------------------------------------
# read mode (a, b, d)
# ---------------------------------------------------------------------------------------------------------------
def strip_resultants(proj, results):
    """Azimuth-mean ``F_strip`` / ``M_strip`` with ``ForceProjector.project``'s own formulas (read-only copy)."""
    n = len(proj._strips)
    F, M = np.zeros((n, 3)), np.zeros((n, 3))
    for res in results:
        dr = proj.strip_widths(res)
        for k in range(n):
            Fs = float(res.Np[k]) * dr[k] * proj._rotor_normal_dir + float(res.Tp[k]) * dr[k] * proj._rotor_tangential_dir
            Mac = (float(res.Mp[k]) * dr[k] * (-proj._strip_moment_axis_sign[k] * proj._span_dir)) if res.Mp is not None else np.zeros(3)
            F[k] += Fs / len(results)
            M[k] += (Mac - np.cross(proj._strip_ac_offsets[k], Fs)) / len(results)
    return F, M


def realisation_read(tag, prod, f_cpl, results, Uc, skipped_set, cmesh, coords, span, all_edges):
    from aeroelast.solvers.bem.force_projection import (
        ForceProjector,
        _accumulate_wall_flow_forces,
        _ring_section_is_realisable,
        _ring_tributary_weights,
        multi_cell_shear_flow,
    )

    proj = prod._projector
    span = np.asarray(proj._span_dir, float) / np.linalg.norm(proj._span_dir)
    F_mean, M_mean = strip_resultants(proj, results)
    cat = ring_catalogue(proj)
    strips_out = []
    for k, strip in enumerate(proj._strips):
        rec = {"strip": k, "r": float(proj._strips[k].r_center), "rings": []}
        n = len(strip.node_indices)
        if n == 0:
            strips_out.append(rec)
            continue
        f_fin = f_cpl[strip.node_indices]
        off = strip.offsets
        F, M = F_mean[k], M_mean[k]
        T = float(M @ span)
        Fn = float(np.linalg.norm(F))
        Fh = F / Fn if Fn > 0 else F
        M_nod = np.cross(off, f_fin).sum(axis=0)
        rec["F_strip_N"], rec["M_strip_Nm"], rec["T_strip_Nm"] = F.tolist(), M.tolist(), T
        rec["cons_F_rel"] = float(np.linalg.norm(f_fin.sum(0) - F) / max(Fn, 1e-30))
        rec["cons_M_rel"] = float(np.linalg.norm(M_nod - M) / max(np.linalg.norm(M), 1e-30))
        rec["cons_T_rel"] = float(abs(M_nod @ span - T) / max(abs(T), 1e-30))
        rings = cat[k]
        big = [r for r in rings if r["cond"] != "fewer_than_3_nodes"]
        sections = proj._strip_wall_flow_sections[k] if tag == "wall_flow" else None
        sec_of, fs_ring = {}, {}
        if sections is not None:
            sec_iter = iter(sections)
            for r in rings:
                if len(r["local"]) >= 3:
                    sec_of[r["g"]] = next(sec_iter)
            real = [r for r in big if sec_of.get(r["g"]) is not None and _ring_section_is_realisable(sec_of[r["g"]])]
            pos_of = lambda r: float((strip.centroid + off[r["local"]]).mean(0) @ span)  # noqa: E731
            w_act = _ring_tributary_weights(np.array([pos_of(r) for r in real])) if real else np.zeros(0)
            w_all = _ring_tributary_weights(np.array([pos_of(r) for r in big])) if big else np.zeros(0)
            wa = {r["g"]: float(w) for r, w in zip(real, w_act, strict=True)}
            wl = {r["g"]: float(w) for r, w in zip(big, w_all, strict=True)}
            f_sh = np.zeros((n, 3))
            for r in real:
                sec = sec_of[r["g"]]
                fr = np.zeros((n, 3))
                flows, _ = multi_cell_shear_flow(sec.cells, sec.adjacency, sec.edge_length, sec.edge_shear_stiffness, T * wa[r["g"]])
                _accumulate_wall_flow_forces(fr, off, sec.local_nodes, sec.cells, flows)
                fs_ring[r["g"]] = fr
                f_sh += fr
            if real:
                resid = ForceProjector._distribute(strip, F - f_sh.sum(0), M - np.cross(off, f_sh).sum(0))
                rec["replica_max_abs_diff_N"] = float(np.max(np.abs(f_sh + resid - f_fin)))
                rec["replica_max_abs_N"] = float(np.max(np.abs(f_fin)))
        shares_F = shares_T = 0.0
        stub_local = np.setdiff1d(np.arange(n), np.concatenate([r["local"] for r in big]) if big else np.zeros(0, int))
        for r in rings:
            loc = r["local"]
            pts = coords[strip.node_indices[loc]]
            ring_c = pts.mean(0)
            z = float((pts @ span).mean())
            fr_ = f_fin[loc]
            row = {"g": r["g"], "z": z, "n_nodes": int(len(loc)), "cond": r["cond"],
                   "skipped": r["cond"] not in (None, "fewer_than_3_nodes"),
                   "stub": r["cond"] == "fewer_than_3_nodes",
                   "is_read_ring": bool(np.array_equal(np.sort(strip.node_indices[loc]), np.sort(prod._strip_ring_indices[k]))),
                   "share_F": float(fr_.sum(0) @ Fh / Fn) if Fn > 0 else None,
                   "share_T_strip_centroid": float((np.cross(off[loc], fr_).sum(0) @ span) / T) if abs(T) > 0 else None,
                   "share_T_own_centroid": float((np.cross(pts - ring_c, fr_).sum(0) @ span) / T) if abs(T) > 0 else None,
                   "max_node_force_N": float(np.linalg.norm(fr_, axis=1).max())}
            if sections is not None:
                row["w_realisable"] = wa.get(r["g"], 0.0)
                row["w_all_rings"] = wl.get(r["g"], 0.0)
                if r["g"] in fs_ring:
                    fr2 = fs_ring[r["g"]][loc]
                    row["wallflow_part_share_T_strip_centroid"] = float((np.cross(off[loc], fr2).sum(0) @ span) / T) if abs(T) > 0 else None
                    row["wallflow_part_share_F"] = float(fr2.sum(0) @ Fh / Fn) if Fn > 0 else None
            th = prod._section_rotation(Uc, strip.node_indices[loc])
            row["twist_deg"] = None if th is None else float(np.rad2deg(th))
            shares_F += row["share_F"] or 0.0
            shares_T += row["share_T_strip_centroid"] or 0.0
            rec["rings"].append(row)
        # nodes in no >=3 ring (stubs are listed above as rings; groups are a partition so this is 0)
        rec["n_nodes_not_in_big_ring"] = int(len(stub_local))
        rec["sum_share_F"], rec["sum_share_T"] = shares_F, shares_T
        strips_out.append(rec)
    return strips_out


def profile_anomaly(z, th):
    """Deviation of each interior point from the chord of its two neighbours [same unit as th]."""
    a = np.full(len(th), np.nan)
    for k in range(1, len(th) - 1):
        if np.isnan(th[k - 1 : k + 2]).any():
            continue
        t = (z[k] - z[k - 1]) / (z[k + 1] - z[k - 1])
        a[k] = th[k] - ((1 - t) * th[k - 1] + t * th[k + 1])
    return a


def read_mode(out_path):
    import l7d_run as d7
    from run_s5_oneway import solve_static  # noqa: PLC0415

    from aeroelast.solvers.bem.force_projection import mesh_corner_edges
    from tests.support.v2_blade import mesh_identity

    mesh, props, asm, span_v, normal_v = d7.build_shell(0.0)
    ident = mesh_identity(mesh)
    cfg, cmesh, viz, ep_avail = build_coupling()
    ep = ep_avail or c.restrict_props(props, cmesh)
    stamp(f"shell mesh: {ident}")
    stamp(f"coupling mesh: {len(cmesh.nodes)} nodes, {len(cmesh.elements)} elements; mesh cfg "
          f"{json.dumps(cfg['mesh'].get('generator', {}), default=str)[:600]}")
    hub = float(bp.tp.HUB_RADIUS)
    omega = bp.OMEGA
    K, free = bp.rotating_keff(asm, mesh, omega, hub)
    stamp("K_eff assembled")
    coords = np.asarray(cmesh.coords_array)
    all_edges = mesh_corner_edges(cmesh)
    span = np.array([0.0, 0.0, 1.0])  # topology only; the projector's own span_dir is asserted below
    doc = {"config": {"shell_mesh": ident, "coupling_nodes": len(cmesh.nodes), "coupling_elements": len(cmesh.elements),
                      "chord_divisions": c.CHORD_DIVISIONS, "rpm": bp.RPM_RATED, "gravity": False, "structure_precone_deg": 0.0,
                      "mesh_generator_cfg": cfg["mesh"].get("generator", {}), "bem_cfg": {k: cfg["bem"].get(k) for k in
                      ("tilt", "precone", "cone_structure", "hub_radius", "wall_flow_realisation")},
                      "signatures": mesh_signatures(cmesh), "pythonhashseed": os.environ.get("PYTHONHASHSEED"),
                      "jobid": os.environ.get("SLURM_JOB_ID")},
           "realisations": {}}
    prods = {}
    for tag, props_in in (("min_norm", None), ("wall_flow", ep)):
        prod = c.make_participant(cfg, cmesh, viz, props_in)
        idx = c.coupling_index(prod, mesh)
        f_cpl, results = c.mean_load(prod)
        f3 = c.to_full(f_cpl, idx, mesh.node_count)
        f = np.zeros(asm.dofs_count)
        for d in range(3):
            f[d::asm.dofs_per_node] = f3[:, d]
        u = solve_static(asm, K, free, f)
        U = np.column_stack([u[d::6] for d in range(3)])
        Uc = U[idx]
        stamp(f"{tag}: solved, F = {f_cpl.sum(0).round(1).tolist()}")
        prods[tag] = prod
        strips = realisation_read(tag, prod, f_cpl, results, Uc, None, cmesh, coords, span, all_edges)
        th_read = c.production_twist(prod, Uc)
        doc["realisations"][tag] = {"strips": strips, "read_ring_twist_deg": np.rad2deg(th_read).tolist(),
                                    "read_ring_z": c.ring_z(prod).tolist(), "F_total_N": f_cpl.sum(0).tolist(),
                                    "diagnostics": prod._projector.last_projection_diagnostics.as_dict(),
                                    "skipped_ring_details": [(r.strip, round(r.z, 3), r.condition) for r in
                                                             prod._projector.last_projection_diagnostics.skipped_ring_details]}
        stamp(f"{tag}: tip read-ring twist {np.rad2deg(th_read[-1]):+.3f} deg")
    # topology of every skipped ring (wall-flow projector's own groups)
    proj = prods["wall_flow"]._projector
    topo = []
    for k, rings in enumerate(ring_catalogue(proj)):
        for r in rings:
            if r["cond"] in (None, "fewer_than_3_nodes"):
                continue
            nodes = proj._strips[k].node_indices[r["local"]]
            t = topology(coords, span, all_edges, nodes, r["cond"])
            t.update({"strip": k, "z": float(coords[nodes, 2].mean())})
            topo.append(t)
    doc["skipped_ring_topology"] = topo
    # derived: per strip comparison
    mn, wf = doc["realisations"]["min_norm"], doc["realisations"]["wall_flow"]
    z = np.array(wf["read_ring_z"])
    th_m, th_w = np.array(mn["read_ring_twist_deg"]), np.array(wf["read_ring_twist_deg"])
    sk_strips = sorted({s for s, _, _ in wf["skipped_ring_details"]})
    am, aw = profile_anomaly(z, th_m), profile_anomaly(z, th_w)
    doc["profile"] = {"z": z.tolist(), "theta_mn_deg": th_m.tolist(), "theta_wf_deg": th_w.tolist(),
                      "delta_wf_minus_mn_deg": (th_w - th_m).tolist(), "anomaly_mn_deg": am.tolist(), "anomaly_wf_deg": aw.tolist(),
                      "skipped_strips": sk_strips}
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(doc, indent=1, default=float) + "\n")
    summarize(doc)
    stamp(f"written {out_path}")


def summarize(doc):
    mn, wf = doc["realisations"]["min_norm"], doc["realisations"]["wall_flow"]
    sk = set(doc["profile"]["skipped_strips"])
    pr = doc["profile"]
    print("\n=== PROFILE (read ring per strip): strip z theta_MN theta_WF dWF-MN anomMN anomWF skipped ===")
    for k, z in enumerate(pr["z"]):
        if k < 36 and k % 4:
            continue
        print(f"{k:3d} {z:8.3f} {pr['theta_mn_deg'][k]:+8.3f} {pr['theta_wf_deg'][k]:+8.3f} {pr['delta_wf_minus_mn_deg'][k]:+8.3f} "
              f"{pr['anomaly_mn_deg'][k]:+8.3f} {pr['anomaly_wf_deg'][k]:+8.3f} {'SKIP' if k in sk else ''}")
    aw, am = np.array(pr["anomaly_wf_deg"]), np.array(pr["anomaly_mn_deg"])
    for name, a in (("MN", am), ("WF", aw)):
        s = [abs(a[k]) for k in range(len(a)) if k in sk and not np.isnan(a[k])]
        u = [abs(a[k]) for k in range(len(a)) if k not in sk and not np.isnan(a[k])]
        print(f"anomaly |a| {name}: skipped strips mean {np.mean(s):.4f} (n={len(s)}), unskipped mean {np.mean(u):.4f} (n={len(u)}); "
              f"top5 strips {[int(k) for k in np.argsort(-np.nan_to_num(np.abs(a)))[:5]]}")
    print("\n=== CONSERVATION per strip (WF): strip skipped nrings cons_F cons_M cons_T replicaDiff/|f| sumshareF sumshareT ===")
    for k, s in enumerate(wf["strips"]):
        if "cons_F_rel" not in s:
            continue
        if not (38 <= k <= 52 or k in (22, 28, 33, 36)):
            continue
        m = mn["strips"][k]
        print(f"{k:3d} {'SKIP' if k in sk else '    '} nr={len(s['rings']):2d} WF F {s['cons_F_rel']:.1e} M {s['cons_M_rel']:.1e} "
              f"T {s['cons_T_rel']:.1e} rep {s.get('replica_max_abs_diff_N', float('nan')) / max(s.get('replica_max_abs_N', 1), 1e-30):.1e} "
              f"sumF {s['sum_share_F']:.6f} sumT {s['sum_share_T']:.6f} | MN F {m['cons_F_rel']:.1e} M {m['cons_M_rel']:.1e} T {m['cons_T_rel']:.1e}")
    allw = [(k, s) for k, s in enumerate(wf["strips"]) if "cons_F_rel" in s]
    for grp, sel in (("skipped", lambda k: k in sk), ("clean", lambda k: k not in sk)):
        for key in ("cons_F_rel", "cons_M_rel", "cons_T_rel"):
            vals = [s[key] for k, s in allw if sel(k)]
            print(f"conservation WF {grp:8s} {key}: max {max(vals):.2e} over {len(vals)} strips")
    for key in ("cons_F_rel", "cons_M_rel", "cons_T_rel"):
        vals = [s[key] for s in mn["strips"] if key in s]
        print(f"conservation MN all {key}: max {max(vals):.2e} over {len(vals)} strips")
    print("\n=== RINGS: strip g z n cond | w_all w_act | shT_WF shT_MN | shF_WF shF_MN | thWF thMN d(WF-MN) read ===")
    show = set(range(38, 53)) | {24, 30, 36}
    for k in sorted(show):
        for rw, rm in zip(wf["strips"][k]["rings"], mn["strips"][k]["rings"], strict=True):
            tw, tm = rw["twist_deg"], rm["twist_deg"]
            print(f"{k:3d} {rw['g']:2d} {rw['z']:8.3f} n={rw['n_nodes']:3d} {str(rw['cond'] or '-'):15s}| "
                  f"{rw.get('w_all_rings', 0):.4f} {rw.get('w_realisable', 0):.4f} | {rw['share_T_strip_centroid']:+.4f} "
                  f"{rm['share_T_strip_centroid']:+.4f} | {rw['share_F']:+.4f} {rm['share_F']:+.4f} | "
                  f"{(tw if tw is not None else float('nan')):+8.3f} {(tm if tm is not None else float('nan')):+8.3f} "
                  f"{((tw - tm) if tw is not None and tm is not None else float('nan')):+7.3f} {'READ' if rw['is_read_ring'] else ''}")
    print("\n=== SKIPPED RING TOPOLOGY ===")
    for t in doc["skipped_ring_topology"]:
        print(f"strip {t['strip']:2d} z={t['z']:8.3f} prod={t['label_production']:15s} replica={t['label_replica']:15s} n={t['n_nodes']} E={t['n_edges']} "
              f"comp={t.get('n_components')} sizes={t.get('component_sizes')} cyc={t.get('cycle_rank')} deg1={t.get('n_deg1')} deg0={t.get('n_deg0')} "
              f"deg={t.get('deg_hist')} areas={['%.3e' % a for a in t['cell_areas_m2']][:4]} floor={t['area_floor_m2']:.2e} "
              f"dmin/R={t['min_inplane_distance_over_radius']:.2e} zspread={t['z_spread_m']:.4f} out={t['n_out_edges']} "
              f"out<0.6={t['n_out_edges_ratio_lt_0p6']} out<0.3={t['n_out_edges_ratio_lt_0p3']} outratio={t['out_edge_spanwise_ratio_sorted_head'][:4]}")


if __name__ == "__main__":
    mode, out = sys.argv[1], Path(sys.argv[2])
    import logging

    logging.getLogger().setLevel(logging.ERROR)
    {"read": read_mode, "labels": labels_mode}[mode](out)
