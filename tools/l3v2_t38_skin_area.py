"""L3 v2 closure T38 (T35-F1): rated one-way with the BEM -> shell load weighted by skin tributary area, webs unloaded.

The production projector spreads each strip's residual force by a minimum-norm, equal-weight-per-node solve over every
band node, webs included (``force_projection._distribute`` / ``realise_section_load``).  ``--load skin-area`` keeps each
strip's force and moment resultants (asserted) and redistributes them over the strip's skin nodes only, weighted by the
skin area each node carries (the T5b experiment of gmsh-chord-scaled-mesh.md L31-L32, whose hook lived in the retired
``diagnose_gc_twist_chord.py``; restored here unchanged in algorithm, as the ``load_transform`` of
``l3_torque_sensitivity.solve_rated``).  ``--load production`` re-runs the same script on the production load, to put the
section-distortion column next to the base_n*.json sequence of L44/L45.

Same case as ``tools/l3_w6_run.py base``: 10.59 m/s, 7.56 rpm, pitch 0, deformed radius, production wall flow, 50 strips,
gmsh chord-scaled mesh with N chord divisions.  Measures per N: BEM torque / thrust (rigid, deformed), tip flap, the
twist per strip (BEM sense, ``tw_def - tw_ref``, as ``l3_w6_run``), the twist of the four definitions of T30 (a production,
b chord line, c box, d skin arc) at r/R 0.5/0.7/0.85/0.95/tip, and the section distortion: rms over the ring nodes of
the residual of the in-plane affine fit of the ring displacement (what no rigid rotation + affine strain explains).

``--load skin-residual`` (L65) separates the two effects ``skin-area`` mixes: production keeps its Bredt multi-cell wall
flow for each ring's span moment (``realise_section_load``), and only the residual force and transverse moment that
``ForceProjector._distribute`` spreads uniformly over every band node is spread by skin area instead, webs unloaded.

    scripts/aeroenv.sh env PYTHONPATH=$PWD W6_N=20 python tools/l3v2_t38_skin_area.py \
        {skin-area,skin-residual,production} <out.json>
"""

import json
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l3_torque_sensitivity as l3  # noqa: E402

ETAS = (0.5, 0.7, 0.85, 0.95)


def skin_area_load(participant, mesh, forces):
    """Strip-by-strip pressure-equivalent redistribution of the production nodal load (resultants kept, webs unloaded).

    Weighted minimum norm ``min sum |f_j|^2 / w_j`` subject to the six resultants about the strip node mean, with ``w_j``
    the skin area carried by node j (element area split equally among its corners); ``f = W A^T (A W A^T)^-1 b``.
    """
    x = np.asarray(participant._ref_coords, float)
    w = np.zeros(len(x))
    for e in mesh.get_element_set("allOuterShellEls").elements:
        e = e if hasattr(e, "node_ids") else mesh.get_element(e)
        idx = [mesh.node_id_to_index[i] for i in e.node_ids]
        pts = x[idx]
        area = 0.5 * np.linalg.norm(np.cross(pts[1] - pts[0], pts[2] - pts[0]))
        if len(pts) == 4:
            area += 0.5 * np.linalg.norm(np.cross(pts[2] - pts[0], pts[3] - pts[0]))
        w[idx] += area / len(pts)
    out = np.zeros_like(forces)
    for idx in participant._strip_node_indices:
        idx = np.asarray(idx)
        if len(idx) == 0:
            continue
        f0 = forces[idx]
        d = x[idx] - x[idx].mean(axis=0)
        b = np.concatenate([f0.sum(0), np.cross(d, f0).sum(0)])
        keep = w[idx] > 0
        dk, wk = d[keep], w[idx][keep]
        a = np.zeros((6, 3 * len(dk)))
        for j, dj in enumerate(dk):
            a[:3, 3 * j : 3 * j + 3] = np.eye(3)
            a[3:, 3 * j : 3 * j + 3] = np.array(
                [[0, -dj[2], dj[1]], [dj[2], 0, -dj[0]], [-dj[1], dj[0], 0]]
            )
        wd = np.repeat(wk, 3)
        lam = np.linalg.solve((a * wd) @ a.T, b)
        sub = np.zeros_like(f0)
        sub[keep] = (wd * (a.T @ lam)).reshape(-1, 3)
        got = np.concatenate([sub.sum(0), np.cross(d, sub).sum(0)])
        assert np.allclose(got, b, rtol=1e-8, atol=1e-6 * max(1.0, np.abs(b).max()))
        out[idx] = sub
    return out


def skin_area_weights(mesh, x):
    """Skin area carried by each node (element area split equally among its corners); 0 on web-only nodes."""
    w = np.zeros(len(x))
    for e in mesh.get_element_set("allOuterShellEls").elements:
        e = e if hasattr(e, "node_ids") else mesh.get_element(e)
        idx = [mesh.node_id_to_index[i] for i in e.node_ids]
        pts = x[idx]
        area = 0.5 * np.linalg.norm(np.cross(pts[1] - pts[0], pts[2] - pts[0]))
        if len(pts) == 4:
            area += 0.5 * np.linalg.norm(np.cross(pts[2] - pts[0], pts[3] - pts[0]))
        w[idx] += area / len(pts)
    return w


def install_skin_residual():
    """Patch ``ForceProjector`` so the residual solve of ``realise_section_load`` is skin-area weighted.

    The wall-flow part is untouched; ``_distribute(strip, F, M)`` becomes ``f = W A^T (A W A^T)^-1 b`` over the
    strip's skin nodes about the strip centroid (``strip.offsets``), with the force and moment asserted.
    """
    from aeroelast.solvers.bem import force_projection as fp

    state = {}
    init0 = fp.ForceProjector.__init__

    def init(self, mesh, *args, **kwargs):
        state["w"] = skin_area_weights(mesh, np.asarray(mesh.coords_array, float))
        init0(self, mesh, *args, **kwargs)

    def distribute(strip, F_strip, M_strip):
        idx = np.asarray(strip.node_indices, int)
        w = state["w"][idx]
        keep = w > 0
        if keep.sum() < 2:
            raise RuntimeError(f"strip at r {strip.r_center:.3f} has {int(keep.sum())} skin nodes")
        dk, wk = np.asarray(strip.offsets, float)[keep], w[keep]
        a = np.zeros((6, 3 * len(dk)))
        for j, dj in enumerate(dk):
            a[:3, 3 * j : 3 * j + 3] = np.eye(3)
            a[3:, 3 * j : 3 * j + 3] = np.array([[0, -dj[2], dj[1]], [dj[2], 0, -dj[0]], [-dj[1], dj[0], 0]])
        b = np.concatenate([F_strip, M_strip])
        wd = np.repeat(wk, 3)
        lam = np.linalg.solve((a * wd) @ a.T, b)
        out = np.zeros((len(idx), 3))
        out[keep] = (wd * (a.T @ lam)).reshape(-1, 3)
        got = np.concatenate([out.sum(0), np.cross(np.asarray(strip.offsets, float), out).sum(0)])
        assert np.allclose(got, b, rtol=1e-8, atol=1e-6 * max(1.0, np.abs(b).max()))
        return out

    fp.ForceProjector.__init__ = init
    fp.ForceProjector._distribute = staticmethod(distribute)


def distortion_rms_mm(participant, disp, ring):
    """rms [mm] of the in-plane affine-fit residual of the ring displacement (None for a ring under 4 nodes)."""
    ring = np.asarray(ring, int)
    if len(ring) < 4:
        return None
    span = np.asarray(participant._span_dir, float)
    pts = np.asarray(participant._ref_coords, float)[ring]
    pp = pts - np.outer(pts @ span, span)
    dd = np.linalg.norm(pp[:, None, :] - pp[None, :, :], axis=2)
    i, j = np.unravel_index(int(np.argmax(dd)), dd.shape)
    e1 = (pp[j] - pp[i]) / np.linalg.norm(pp[j] - pp[i])
    e2 = np.cross(span, e1)
    up = disp[ring] - np.outer(disp[ring] @ span, span)
    p2 = np.column_stack([(pp - pp.mean(0)) @ e1, (pp - pp.mean(0)) @ e2])
    u2 = np.column_stack([up @ e1, up @ e2])
    g = np.column_stack([p2, np.ones(len(p2))])
    coef = np.linalg.lstsq(g, u2, rcond=None)[0]
    return float(1e3 * np.sqrt(((u2 - g @ coef) ** 2).sum(1).mean()))


def main():
    from aeroelast.postprocess.sectional import box_node_mask, rigid_rotation_fit
    from aeroelast.solvers.bem.force_projection import mesh_corner_edges
    from aeroelast.solvers.bem.section_contour import ring_section_rotation, ring_tributary_lengths

    load, out = sys.argv[1], Path(sys.argv[2])
    if load not in ("skin-area", "skin-residual", "production"):
        raise SystemExit("load must be skin-area, skin-residual or production")
    if load == "skin-residual":
        install_skin_residual()
    n_chord = int(os.environ.get("W6_N", "20"))
    p, disp = l3.solve_rated(
        0.25,
        "gmsh",
        wall_flow=True,
        chord_divisions=n_chord,
        load_transform=skin_area_load if load == "skin-area" else None,
    )
    mesh = p._mesh
    print(
        f"mesh identity: gmsh chord-scaled N={n_chord} (V2_BLADE_CHORD_DIVISIONS/W6_N), element_size 0.25 (es_range 0.05-0.25), "
        f"nodes {mesh.node_count}, elements {mesh.elements_count}, strips {len(p._strip_node_indices)}, load {load}",
        flush=True,
    )
    span = np.asarray(p._span_dir, float)
    xyz = np.asarray(p._ref_coords, float)
    u = np.asarray(disp, float)[:, :3]
    r_ref, tw_ref = p._ref_r, p._ref_twist
    r_def, tw_def = p._compute_deformed_geometry(disp)
    sense = p._twist_mesh_to_bem
    n = len(p._strip_ring_indices)
    tip = np.array([mesh.node_id_to_index[i] for i in mesh.get_node_set("TipNodes").node_ids])

    rots, _ = l3.ring_rotations(p, disp)
    box = box_node_mask(mesh)
    skin_edges = mesh_corner_edges(mesh, mesh.get_element_set("allOuterShellEls").elements)
    c = np.full(n, np.nan)
    d = np.full(n, np.nan)
    dist = np.full(n, np.nan)
    for k, ring in enumerate(p._strip_ring_indices):
        ring = np.asarray(ring, int)
        sel = ring[box[ring]]
        if len(sel) >= 3:
            c[k] = float(rigid_rotation_fit(xyz[sel], xyz[sel].mean(axis=0), u[sel]) @ span)
        om = ring_section_rotation(
            xyz[ring], u[ring], span, weights=ring_tributary_lengths(ring, skin_edges, xyz)
        )
        d[k] = np.nan if om is None else om
        dr = distortion_rms_mm(p, disp, ring)
        dist[k] = np.nan if dr is None else dr
    defs = {"a_production": rots["a"], "b_chord": rots["b"], "c_box": c, "d_skin_arc": d}
    picks = [int(np.argmin(np.abs(r_ref - f * r_ref.max()))) for f in ETAS] + [n - 1]
    pick_names = [f"{f}" for f in ETAS] + ["tip"]

    cases = {
        "rigid": l3.evaluate(p, r_ref, tw_ref),
        "deformed": l3.evaluate(p, r_def, tw_def),
    }
    res = {
        "load": load,
        "chord_divisions": n_chord,
        "n_nodes": int(mesh.node_count),
        "n_elements": int(mesh.elements_count),
        "cases": cases,
        "tip_x_edge_m": float(disp[tip, 0].mean()),
        "tip_y_flap_m": float(disp[tip, 1].mean()),
        "tip_z_m": float(disp[tip, 2].mean()),
        "tip_twist_deg": float(np.rad2deg((tw_def - tw_ref)[-1])),
        "twist_deg_strips": [float(v) for v in np.rad2deg(tw_def - tw_ref)],
        "r": [float(v) for v in r_ref],
        "pick_names": pick_names,
        "pick_strip": picks,
        "twist_deg_picks": {
            nm: float(np.rad2deg((tw_def - tw_ref)[i]))
            for nm, i in zip(pick_names, picks, strict=True)
        },
        "distortion_rms_mm_strips": [None if np.isnan(v) else float(v) for v in dist],
        "distortion_rms_mm_picks": {
            nm: float(dist[i]) for nm, i in zip(pick_names, picks, strict=True)
        },
        "distortion_rms_mm_max_to_0.95": float(np.nanmax(dist[: picks[3] + 1])),
        "defs": {},
    }
    base = None
    for name, om in defs.items():
        tw = tw_ref + sense * np.nan_to_num(om)
        loads = l3.evaluate(p, r_def, tw)
        base = base or loads
        res["defs"][name] = {
            "loads": loads,
            "vs_a_pct": {q: 100 * (loads[q] / base[q] - 1) for q in loads},
            "twist_deg_picks": {
                nm: float(np.rad2deg(sense * om[i]))
                for nm, i in zip(pick_names, picks, strict=True)
            },
            "n_nan": int(np.isnan(om).sum()),
        }
    out.write_text(json.dumps(res, indent=1))
    print(
        json.dumps(
            {
                k: v
                for k, v in res.items()
                if k not in ("twist_deg_strips", "r", "distortion_rms_mm_strips", "pick_strip")
            },
            indent=1,
        )
    )


if __name__ == "__main__":
    main()
