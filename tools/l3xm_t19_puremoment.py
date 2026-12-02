"""T19 (odd/tasks/l3-cross-model-multiblade.md, S15, question 1): the shell flap / edge EI under a PURE tip moment, against the tip-force S-1 extraction and the CLT of the mesh.

    scripts/aeroenv.sh python tools/l3xm_t19_puremoment.py [--blade iea34 --chord-divisions 20] --out-dir logs/l3xm/t19/puremoment

T16 (reading 8) found that in 0-0.2 L the FE section reads 0.72 / 0.83 of the CLT section of its own mesh ("FE response") and in 0.85-1 L the S-1 extraction of a perfect beam reads 0.84 of its
input ("extraction"), and left open a straight-section check.  Here the tip section carries a force couple (nodal axial forces proportional to the offset from the section centroid, resultant zero, moment
M about the global x axis for the flap case, about y for the edge case; the same tip ring ``ei_from_static_response`` loads) so that the bending moment is uniform along the span, there is no shear and
EI = M / kappa needs no moment arm.  The rigid section rotation, its local quadratic derivative (+-2 median station spacings) and the stations (``bay_centres_v2``) are those of
``SectionalExtractor._ei_tangent_frame`` (same mesh, same fit), so the only change against S-1 is the load.  Output per station: EI(pure moment), EI(S-1 tip force, recomputed here), the CLT of the
mesh at the same z (``l3xm_t19_sections.clt_section``), and the ratios.  Two extra reads on the same solves: ``section_distortion`` (departure of each station's displacement field from
plane-section kinematics) and an axial tip-force solve whose station-mean u_z gives the FE axial stiffness against the CLT EA (a check of the material axes and connectivity of the same
elements: if the FE carries the CLT axial stiffness and not the CLT bending stiffness, the difference is in the flexural kinematics, not in the laminate).  Nothing runs at import.
"""

from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import l3xm_blade as B
import numpy as np


def couple_forces(xy, mx, my):
    """Axial (z) nodal forces of a pure couple on the nodes at ``xy`` (n, 2): ``f = a dx + b dy`` (offsets from the centroid) with resultant force zero (by the centroid offsets) and the moment
    vector (Mx, My) = (sum dy f, -sum dx f) = (``mx``, ``my``) exactly: the 2x2 system solves the cross term, so a flap couple (my = 0) has no parasitic moment about y."""
    d = np.asarray(xy, float) - np.mean(xy, axis=0)
    s = d.T @ d
    a, b = np.linalg.solve(s, np.array([-my, mx]))
    return d @ np.array([a, b])


def section_distortion(xyz, u):
    """Departure of one station's displacement field from the plane-section kinematics: ``(planarity, in_plane)`` where ``planarity`` = RMS of the residual of ``u_z`` against the plane
    ``a + b x + c y`` over the RMS of ``u_z - mean(u_z)`` (warping / shear lag: 0 for a plane section), and ``in_plane`` = RMS of ``(u_x, u_y) - mean`` over the RMS of the planar part of ``u_z``
    (displacement units of the same size: ovalization of the ring; 0 for a section that only translates in its plane)."""
    xyz, u = np.asarray(xyz, float), np.asarray(u, float)
    a = np.column_stack([np.ones(len(xyz)), xyz[:, 0], xyz[:, 1]])
    coef, *_ = np.linalg.lstsq(a, u[:, 2], rcond=None)
    planar = a @ coef
    res = u[:, 2] - planar
    scale_total = float(np.sqrt(np.mean((u[:, 2] - u[:, 2].mean()) ** 2)))
    scale_planar = float(np.sqrt(np.mean((planar - planar.mean()) ** 2)))
    inpl = float(np.sqrt(np.mean((u[:, :2] - u[:, :2].mean(axis=0)) ** 2)))
    return float(np.sqrt(np.mean(res**2)) / max(scale_total, 1e-300)), inpl / max(scale_planar, 1e-300)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--moment", type=float, default=1.0e6, help="couple [N m]")
    a = ap.parse_args(argv)
    run = B.Run.from_args(a)
    blade = run.blade
    t0 = time.time()
    import l3xm_t3_common as C
    from l3xm_t19_sections import clt_section, mesh_arrays
    from tests.support.v2_sectional import V2SectionalExtractor, bay_centres_v2, ring_ids_for_v2_mesh

    from aeroelast.core.bc import DirichletCondition, NodalLoad
    from aeroelast.elements import ElementFamily
    from aeroelast.postprocess.sectional import _local_quadratic, select_stations, station_rigid_rotation
    from aeroelast.solvers.elasticity.static_linear import StaticLinearSolver

    mesh, props, ident = C.build_mesh(run)
    print(ident, flush=True)
    ring = ring_ids_for_v2_mesh(mesh)
    ext = V2SectionalExtractor(mesh, props, ring_ids=ring)
    stations = bay_centres_v2(blade.yaml)
    membership = ext.station_membership()
    sts = sorted(membership)
    zs_all = np.array([membership[s]["z"] for s in sts])
    tip_nodes = membership[sts[-1]]["nodes"]
    dpn = ext.dpn
    root = sorted(mesh.get_node_set("RootNodes").nodes.keys())
    idx = mesh.node_id_to_index
    rootd = sorted(idx[n] * dpn + d for n in root for d in range(dpn))
    model = {"solver": {}, "elements": {"element_family": ElementFamily.SHELL, "span_direction": tuple(float(v) for v in ext.span_direction), "properties": props}}
    xyz = np.asarray(ext.coords, float)

    sol = {}
    for name in ("flap", "edge"):  # flap: moment about global x (the tip force of S-1 is +Y), edge: about y (+X)
        f = couple_forces(xyz[tip_nodes][:, :2], a.moment if name == "flap" else 0.0, a.moment if name == "edge" else 0.0)
        s = StaticLinearSolver(mesh, model)
        s.add_dirichlet_conditions([DirichletCondition(rootd, 0.0)])
        s.add_nodal_loads([NodalLoad([int(n) * dpn + 2], [float(fi)]) for n, fi in zip(tip_nodes, f, strict=True)])
        sol[name] = s.solve()
        d = xyz[tip_nodes][:, :2] - xyz[tip_nodes][:, :2].mean(axis=0)
        print(f"{name}: solved, couple force {f.sum():.3e} N, Mx {float((d[:, 1] * f).sum()):.4e}, My {float(-(d[:, 0] * f).sum()):.4e} N m", flush=True)

    f_ax = 1.0e6 / len(tip_nodes)  # axial check: a tip force of 1e6 N shared equally by the tip nodes
    s = StaticLinearSolver(mesh, model)
    s.add_dirichlet_conditions([DirichletCondition(rootd, 0.0)])
    s.add_nodal_loads([NodalLoad([int(n) * dpn + 2], [float(f_ax)]) for n in tip_nodes])
    sol["axial"] = s.solve()
    print("axial: solved", flush=True)

    sel = select_stations(zs_all, stations)
    zs = zs_all[sel]
    nodes_sel = [membership[sts[i]]["nodes"] for i in sel]
    n_st = len(zs)
    cen = np.array([xyz[n].mean(axis=0) for n in nodes_sel])
    half = 2.0 * float(np.median(np.diff(zs)))
    slope_xy = np.column_stack([_local_quadratic(zs, cen[:, d], half, True) for d in (0, 1)])
    t = np.column_stack([slope_xy, np.ones(n_st)])
    t /= np.linalg.norm(t, axis=1, keepdims=True)
    edge_ax = np.array([1.0, 0.0, 0.0])[None, :] - (t @ np.array([1.0, 0.0, 0.0]))[:, None] * t
    edge_ax /= np.linalg.norm(edge_ax, axis=1, keepdims=True)
    flap_ax = np.cross(t, edge_ax)
    ei, dist = {}, {}
    for name, bend_axis, mom in (("flap", edge_ax, np.array([1.0, 0.0, 0.0])), ("edge", flap_ax, np.array([0.0, 1.0, 0.0]))):
        u = sol[name].reshape(-1, dpn)[:, :3]
        theta = np.array([station_rigid_rotation(xyz, n, u, "all", None) for n in nodes_sel])
        kappa = np.column_stack([_local_quadratic(zs, theta[:, k], half, True) for k in range(3)]) * t[:, 2:3]
        m_b = abs(a.moment) * np.abs(bend_axis @ mom)  # the couple is a free vector: its component on the bending axis
        k_b = np.abs(np.einsum("ij,ij->i", kappa, bend_axis))
        ei[name] = np.where(k_b > 1e-12, m_b / np.maximum(k_b, 1e-12), np.nan)
        dist[name] = [section_distortion(xyz[n], u[n]) for n in nodes_sel]

    uz = np.array([sol["axial"].reshape(-1, dpn)[n, 2].mean() for n in nodes_sel])
    eps = _local_quadratic(zs, uz, half, True)  # axial strain of the station-mean z displacement (the axis is straight in the root region; outboard the prebend contaminates it)
    ea_fe = np.where(np.abs(eps) > 1e-15, 1.0e6 / np.abs(eps), np.nan)

    old = json.loads((run.dir("ei_sonata") / "result.json").read_text())
    z_old = np.asarray(old["z_m"], float)
    assert z_old.shape == zs.shape and np.max(np.abs(z_old - zs)) < 1e-9, "station set differs from the stored S-1 / T13 one"
    polys, a11, rho = mesh_arrays(mesh)
    length = blade.blade_length_m
    z_end = 0.9995 * length
    clt = [clt_section(polys, a11, rho, float(min(z, z_end))) for z in zs]
    res = {"blade": blade.key, "chord_divisions": run.n, "mesh": ident, "jobid": os.environ.get("SLURM_JOB_ID"), "moment_Nm": a.moment, "z_m": zs.tolist(), "blade_length_m": length,
           "ei_pure_moment": {k: v.tolist() for k, v in ei.items()}, "ei_tip_force_s1": {k: old["ei"]["shell"][k] for k in ("flap", "edge")},
           "distortion_planarity_inplane": dict(dist),
           "clt": {"flap": [c["ei_flap"] for c in clt], "edge": [c["ei_edge"] for c in clt], "ea": [c["ea"] for c in clt]}, "ea_fe_axial_response": ea_fe.tolist(),
           "son_adh_principal_t13_linear21": {k: old["ei"]["adh"][k] for k in ("flap", "edge")}, "elapsed_s": time.time() - t0}
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "result.json").write_text(json.dumps(res, indent=1) + "\n")
    (out / "table.md").write_text(table_md(res))
    print((out / "table.md").read_text())


BANDS = ((0.0, 0.1), (0.1, 0.2), (0.2, 0.5), (0.5, 0.85), (0.85, 1.0))


def res_d(res, k, i):
    p, q = res["distortion_planarity_inplane"][k][i]
    return f"{p:.2f} / {q:.2f}"


def table_md(res):
    z = np.array(res["z_m"])
    frac = z / res["blade_length_m"]
    L = [f"# T19 (S15 q1) {res['blade']} N{res['chord_divisions']}: shell EI under a pure tip moment (M = {res['moment_Nm']:.1e} N m)", "", f"mesh: {res['mesh']}", ""]
    pm, tf, cl, sn = res["ei_pure_moment"], res["ei_tip_force_s1"], res["clt"], res["son_adh_principal_t13_linear21"]
    g = lambda r, m: float(np.exp(np.nanmean(np.log(r[m]))))  # noqa: E731
    L += ["geometric band means of the ratios (flap | edge)", "", "| band | n | pure moment / CLT | tip force (S-1) / CLT | pure moment / tip force | pure moment / SON-a (21 linear) |", "|---|---|---|---|---|---|"]
    for k, (lo, hi) in enumerate(BANDS):
        m = (frac >= lo) & ((frac < hi) if k < len(BANDS) - 1 else (frac <= hi))
        row = [" / ".join(f"{g(np.array(a_[q]) / np.array(b_[q]), m):.3f}" for q in ("flap", "edge")) for a_, b_ in ((pm, cl), (tf, cl), (pm, tf), (pm, sn))]
        L.append(f"| {lo:g}-{hi:g} | {int(m.sum())} | " + " | ".join(row) + " |")
    ea = np.array(res["ea_fe_axial_response"]) / np.array(res["clt"]["ea"])
    L += ["", "FE axial response EA (tip force 1e6 N, station-mean u_z, local quadratic strain) over the CLT EA of the mesh, geometric band mean [min-max] (outboard of ~10 m the pre-bend contaminates it: reference only):", "",
          "| band | n | EA FE / EA CLT |", "|---|---|---|"]
    for k, (lo, hi) in enumerate(BANDS):
        m = (frac >= lo) & ((frac < hi) if k < len(BANDS) - 1 else (frac <= hi)) & np.isfinite(ea) & (ea > 0)
        L.append(f"| {lo:g}-{hi:g} | {int(m.sum())} | " + (f"{float(np.exp(np.log(ea[m]).mean())):.3f} [{ea[m].min():.2f}-{ea[m].max():.2f}]" if m.any() else "-") + " |")
    L += ["", "## per station (dist = departure of the station displacement field from plane-section kinematics: warping residual / in-plane ovalization, both relative, `section_distortion`)", "",
          "| z m | EIf pure M | EIf tip F | EIf CLT | pM/CLT | pM/tipF | dist flap | EIe pure M | EIe tip F | EIe CLT | pM/CLT | pM/tipF | dist edge | EA FE / CLT |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for i in range(len(z)):
        a_f, a_e = pm["flap"][i], pm["edge"][i]
        L.append(f"| {z[i]:.2f} | {a_f:.3e} | {tf['flap'][i]:.3e} | {cl['flap'][i]:.3e} | {a_f / cl['flap'][i]:.3f} | {a_f / tf['flap'][i]:.3f} | {res_d(res, 'flap', i)} | {a_e:.3e} | {tf['edge'][i]:.3e} | {cl['edge'][i]:.3e} | {a_e / cl['edge'][i]:.3f} | {a_e / tf['edge'][i]:.3f} | {res_d(res, 'edge', i)} | {ea[i]:.3f} |")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    main()
