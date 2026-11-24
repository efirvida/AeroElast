"""L3 v2 closure T30 (odd/tasks/l3-v2-closure.md L37): the production twist definition question, measured on v2 N20.

The production BEM twist (``BEMFSIParticipant._section_rotation``) is an equal-weight affine fit over every node of the
ring, which L31 shows reads in-plane skin / TE distortion as rotation.  The recorded comparison of definitions (C5, T19)
was taken on the 2026-10 es 0.25 mesh and, by AGENTS.md rule 9, is not comparable with today's evidence; and the box
definition of ``l3_torque_sensitivity.ring_rotations`` uses a SPAR/_SW name rule that v2 meshes do not have.  This
measures, on the same rated one-way solve (10.59 m/s, 7.56 rpm, pitch 0, gmsh chord-scaled N, production wall flow):

  a  production: equal-weight affine fit over the whole ring (``_section_rotation``)
  b  chord line: LE-to-TE vector rotation (``ring_rotations`` definition b)
  c  box: rigid fit on the ring's cap and web nodes (``box_node_mask``, v2-aware)
  d  skin arc: ``ring_section_rotation`` weighted by skin wall length (the blade guards' weighting)

and the BEM torque, power and thrust with the deformed radius and each twist.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l3v2_t30_twist_definitions.py <out.json> [N]
"""

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l3_torque_sensitivity as l3  # noqa: E402


def main():
    from aeroelast.postprocess.sectional import box_node_mask, rigid_rotation_fit
    from aeroelast.solvers.bem.force_projection import mesh_corner_edges
    from aeroelast.solvers.bem.section_contour import ring_section_rotation, ring_tributary_lengths

    out = Path(sys.argv[1])
    n_chord = int(sys.argv[2]) if len(sys.argv) > 2 else 20
    p, disp = l3.solve_rated(0.25, "gmsh", wall_flow=True, chord_divisions=n_chord)
    mesh = p._mesh
    span = np.asarray(p._span_dir, float)
    xyz = np.asarray(p._ref_coords, float)
    u = np.asarray(disp, float)[:, :3]
    rots, _n_box_name_rule = l3.ring_rotations(p, disp)
    box = box_node_mask(mesh)
    skin_edges = mesh_corner_edges(mesh, mesh.get_element_set("allOuterShellEls").elements)
    n = len(p._strip_ring_indices)
    c = np.full(n, np.nan)
    d = np.full(n, np.nan)
    n_box = np.zeros(n, int)
    for k, ring in enumerate(p._strip_ring_indices):
        ring = np.asarray(ring, int)
        sel = ring[box[ring]]
        n_box[k] = len(sel)
        if len(sel) >= 3:
            c[k] = float(rigid_rotation_fit(xyz[sel], xyz[sel].mean(axis=0), u[sel]) @ span)
        w = ring_tributary_lengths(ring, skin_edges, xyz)
        om = ring_section_rotation(xyz[ring], u[ring], span, weights=w)
        d[k] = np.nan if om is None else om
    defs = {"a_production": rots["a"], "b_chord": rots["b"], "c_box": c, "d_skin_arc": d}
    r_ref, tw_ref = p._ref_r, p._ref_twist
    r_def, _tw_prod = p._compute_deformed_geometry(disp)
    sense = p._twist_mesh_to_bem
    res = {"chord_divisions": n_chord, "n_nodes": int(mesh.node_count), "r": [float(v) for v in r_ref],
           "n_box_nodes": n_box.tolist(), "rigid": l3.evaluate(p, r_ref, tw_ref), "defs": {}}
    base = None
    for name, om in defs.items():
        tw = tw_ref + sense * np.nan_to_num(om)
        loads = l3.evaluate(p, r_def, tw)
        if base is None:
            base = loads
        res["defs"][name] = {
            "loads": loads,
            "vs_production_pct": {k: 100 * (loads[k] / base[k] - 1) for k in loads},
            "twist_deg": [float(v) for v in np.rad2deg(om)],
            "n_nan": int(np.isnan(om).sum()),
        }
    out.write_text(json.dumps(res, indent=1))
    rr = np.asarray(r_ref)
    pick = [int(np.argmin(np.abs(rr - f * rr.max()))) for f in (0.5, 0.7, 0.85, 0.95)] + [n - 1]
    print(f"N={n_chord} nodes={mesh.node_count} strips={n} rigid {json.dumps(res['rigid'])}")
    for name, v in res["defs"].items():
        tw = np.array(v["twist_deg"])
        print(f"{name:13s} torque {v['loads']['torque']:.6e} ({v['vs_production_pct']['torque']:+.3f} %), thrust "
              f"{v['loads']['thrust']:.6e} ({v['vs_production_pct']['thrust']:+.3f} %); twist at r/R 0.5/0.7/0.85/0.95/tip "
              + " / ".join(f"{tw[i]:+.3f}" for i in pick) + f" deg; NaN {v['n_nan']}", flush=True)


if __name__ == "__main__":
    main()
