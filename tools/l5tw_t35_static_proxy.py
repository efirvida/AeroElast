"""L5 two-way T35 (S16 S5 S6 S15): the static proxy of the settled coupled mean field, on N20 / N30 / N40, and the facts of the mesh it runs on.

The coupled run is linear in the structure (constant ``K_eff = K + K_G + K_SP`` for fixed dt, key ``kg_use_deformed_coords`` false), so the revolution mean of its displacement is
``K_eff^-1 (mean f_aero + f_cf)`` up to the inertial / Coriolis / damping terms, which average to zero over a periodic motion and not over four snapshots.  This tool solves that
static problem with the PRODUCTION operator of the run's own case (``l5tw_t5f_cross.build_shell_from_run_case`` = the mesh the runner builds, coned about the hub; ``l5_oneway_bd_parity.rotating_keff``
= K + K_G + K_SP of the centrifugal static state with the clamped root eliminated, as ``l5tw_t5d_cross.rotating_system``; centrifugal load at the coned position; gravity off) and the
MUMPS static solve of ``run_s5_oneway.solve_static`` (all reused).  Everything is imported from the FROZEN T22 snapshot (``$SCRATCH/tmp/l5_t22/snap``, the code the runs used).

Stages (repo root; every package command goes through ``scripts/aeroenv.sh``; SLURM wrapper ``scripts/slurm/l5_t35_run.sbatch``)::

    facts --run <run dir with case/> --out <json>          the mesh the production participant of the case builds (the runner's mesh, built once): counts, the final quality gate report, the physical rings of the projector, the strip rings
    table --out logs/l5_twoway/t35/table.md               meshes, load resultants before / after, closure of the proxy (reads the jsons of the other stages and of the pair directories)
    solve --run <run dir with case/> --tag <n20|n30|n40> --strips-from <means.npz> [--like <means.npz>]
                                                           writes ``proxy_<tag>s.npz`` (loads = the strips of ``--strips-from`` through the production projector of THIS mesh) and, with ``--like``,
                                                           ``proxy_<tag>o.npz`` (loads = the stored nodal mean field of that run); N40 also writes ``structure_n40.npz`` (``l5tw_t33_twist_diag.build_structure``)

Each ``proxy_*.npz`` has the keys of a ``means.npz`` of the runs (``X``, ``U``, ``F``, ``strips``, ``strip_cols``, ``times``) in the node order of ``--like`` (the run's own order; the shell order for N40) plus
``prod_r`` / ``prod_twist`` / ``prod_prebend`` (what the production participant would feed the BEM for that displacement), so ``tools/l5tw_t33_twist_diag.py`` reads it as one more field.  ``strips`` /
``strip_cols`` / ``times`` are copied from the run that supplied the loads.  The json beside each npz carries the load resultants (force and moment about the hub, rotor frame) and the closure of the
projection and of the solve against the stored run field.
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t33_twist_diag as T33  # noqa: E402

T35 = T33.T35
HUB_CENTRE = np.array([0.0, 0.0, -T33.R_HUB])  # rotation centre of the shell (hub radius below the root)


def capture_gate() -> list[dict]:
    """Hook ``final_quality_gate`` of the mesher so the report of the gate that ``generate`` enforces is kept (the gate itself is unchanged and still raises on a violation)."""
    import aeroelast.core.mesh.gmsh_blade as GB

    reports: list[dict] = []
    original = GB.final_quality_gate

    def wrapped(*args, **kw):
        reports.append(original(*args, **kw))
        return reports[-1]

    GB.final_quality_gate = wrapped
    return reports


def ring_summary(labels: np.ndarray, z: np.ndarray) -> dict:
    """How many physical rings, how large, how far along the span the largest one and any one reaches (a ring that percolates along the span is the failure mode of the z-gap rule,
    odd/tasks/gmsh-chord-scaled-mesh.md L61).  ``labels`` / ``z``: ring label and span coordinate of the nodes that have one."""
    count = np.bincount(labels)
    ext = np.array([np.ptp(z[labels == k]) if count[k] else 0.0 for k in range(len(count))])
    big = int(np.argmax(count))
    return {"n_physical_rings": int(labels.max()) + 1, "n_rings_ge_3_nodes": int((count >= 3).sum()), "largest_ring_nodes": int(count[big]), "largest_ring_span_extent_m": float(ext[big]),
            "max_span_extent_m": float(ext.max()), "median_span_extent_m": float(np.median(ext[count >= 3])), "rings_with_span_extent_gt_1m": int((ext > 1.0).sum())}


def ring_facts(prod) -> dict:
    """The projector's physical rings of the coupling mesh (``ring_summary``) and the strip rings of the production participant."""
    from aeroelast.solvers.bem.force_projection import physical_ring_labels

    labels = physical_ring_labels(prod._working_mesh, prod._mesh_span, prod._projector._ring_gap_tolerance)
    sizes = [len(g) for g in prod._strip_ring_indices]
    return {**ring_summary(labels, np.asarray(prod._ref_coords) @ np.asarray(prod._span_dir)), "gap_tolerance_m": float(prod._projector._ring_gap_tolerance), "n_strip_rings": len(sizes),
            "strip_ring_nodes_min_max": [int(min(sizes)), int(max(sizes))],
            "every_strip_ring_is_one_label": bool(all(len(np.unique(labels[np.asarray(g, dtype=np.intp)])) == 1 for g in prod._strip_ring_indices))}


def cmd_facts(a) -> int:
    T33.use_snapshot(a.snap)
    import l5tw_t30_delta_split as T30

    gate = capture_gate()
    su = T30.Setup(a.run, a.snap)
    t0 = time.time()
    prod = su.participant()
    viz = prod._viz_mesh
    doc = {"run": str(a.run), "aeroelast": su.aeroelast_file, "participant_build_s": time.time() - t0, "coupling_nodes": int(len(prod._ref_coords)), "shell_nodes": int(viz.node_count),
           "elements": int(viz.elements_count), "element_sets": {k: len(v.elements) for k, v in viz.element_sets.items() if not k.startswith("SEC")},
           "quality_gate": [{"passed": g["passed"], "violations": g["violations"], "limits": g["limits"], "per_surface": g["per_surface"]} for g in gate],
           "rings": ring_facts(prod), "weights_mode": prod.section_weights_mode}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({k: doc[k] for k in ("coupling_nodes", "shell_nodes", "elements", "rings", "weights_mode")}, indent=1))
    print("quality gate passed:", [g["passed"] for g in gate])
    return 0


def resultants(X: np.ndarray, f3: np.ndarray) -> dict:
    """Total force and moment about the hub of the nodal forces ``f3`` at the reference positions ``X`` (rotor frame)."""
    force, moment = f3.sum(axis=0), np.cross(X - HUB_CENTRE, f3).sum(axis=0)
    return {"force_N": force.tolist(), "moment_Nm": moment.tolist(), "force_norm_N": float(np.linalg.norm(force)), "moment_norm_Nm": float(np.linalg.norm(moment))}


def rel(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.linalg.norm(a - b) / np.linalg.norm(b))


def build_case(a, stamp) -> SimpleNamespace:
    """Everything a static solve of one mesh needs, built from ``a.run`` (run dir with ``case/``), ``a.snap``, ``a.strips_from`` and ``a.like`` (``None`` for a mesh without a run): the production
    participant, the run's own coned shell mesh (``mesh``, ``asm``), the coupling index ``idx``, the node order of ``--like`` (``order``), and ``f_common`` = the mean strip loads of ``a.strips_from``
    through the production projector of this mesh (shell indexing)."""
    T33.use_snapshot(a.snap)
    import l5tw_t30_delta_split as T30
    from scipy.spatial import cKDTree

    su = T30.Setup(a.run, a.snap)
    gate = capture_gate()
    import l5tw_t5d_cross as X5
    import l5tw_t5f_cross as X5F
    import l7a_common as c

    prod = su.participant()
    mesh, asm, info = X5F.build_shell_from_run_case(a.run / "case/solid.yaml", X5F.CONE)
    stamp(f"{info['describe']} -> shell nodes {info['nodes']} elements {info['elements']}; coupling {len(prod._ref_coords)}; weights {prod.section_weights_mode}; gate {[g['passed'] for g in gate]}")
    Xc = np.asarray(mesh.coords_array, float)
    idx = c.coupling_index(prod, mesh)
    like = None
    if a.like is None:
        order = np.arange(mesh.node_count)
    else:
        like = np.load(a.like)
        dist, order = cKDTree(Xc).query(like["X"])
        if len(like["X"]) != mesh.node_count or dist.max() > 1e-6 or len(np.unique(order)) != mesh.node_count:
            raise RuntimeError(f"--like is not a permutation of the shell mesh: {len(like['X'])} vs {mesh.node_count} nodes, max distance {dist.max():.2e}")
        stamp(f"node order of {a.like}: identity {bool((order == np.arange(mesh.node_count)).all())}")

    src = np.load(a.strips_from)
    cols = list(src["strip_cols"])
    sc = {k: src["strips"][:, i] for i, k in enumerate(cols)}
    res0 = prod._bem_solver.compute(float(prod._bem_cfg["wind_speed"]), X5.OMEGA * 60.0 / (2 * np.pi), float(prod._bem_cfg.get("pitch", 0.0)), azimuth=0.0)
    f_common = np.zeros((mesh.node_count, 3))
    f_common[idx] = prod._projector.project(dataclasses.replace(res0, Np=sc["Np[N/m]"], Tp=sc["Tp[N/m]"], Mp=sc["Mp[N.m/m]"]))
    return SimpleNamespace(su=su, gate=gate, prod=prod, mesh=mesh, asm=asm, info=info, Xc=Xc, idx=idx, order=order, like=like, src=src, sc=sc, res0=res0, f_common=f_common)


def cmd_solve(a) -> int:
    import l5_oneway_bd_parity as bp
    import l5tw_t30_delta_split as T30
    import l5tw_t5d_cross as X5
    from run_s5_oneway import solve_static

    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    case = build_case(a, stamp)
    su, gate, prod, mesh, asm, info, Xc, order, like, src, sc, res0, f_common = (getattr(case, k) for k in ("su", "gate", "prod", "mesh", "asm", "info", "Xc", "order", "like", "src", "sc", "res0", "f_common"))
    loads = {"s": (f_common, src)}
    doc = {"tag": a.tag, "run": str(a.run), "aeroelast": su.aeroelast_file, "mesh": info, "quality_gate_passed": [g["passed"] for g in gate], "strips_from": str(a.strips_from),
           "strip_r_max_abs_diff_vs_ref_r_m": float(np.abs(sc["r[m]"] - np.asarray(res0.r, float)).max()), "resultants": {"strips_projected": resultants(Xc, f_common)}}
    if a.like is not None:
        f_own = np.zeros((mesh.node_count, 3))
        f_own[order] = like["F"]
        loads["o"] = (f_own, like)
        doc["resultants"]["stored_nodal_mean"] = resultants(Xc, f_own)
        doc["projected_vs_stored"] = {"rel_norm_force_field": rel(f_common, f_own), **{k: float(np.linalg.norm(np.array(doc["resultants"]["strips_projected"][k]) - np.array(doc["resultants"]["stored_nodal_mean"][k]))
                                                                                          / np.linalg.norm(doc["resultants"]["stored_nodal_mean"][k])) for k in ("force_N", "moment_Nm")}}
        stamp(f"projected strips vs stored nodal mean: {doc['projected_vs_stored']}")
    K, free, f_cf = X5.rotating_system(asm, mesh, bp)
    dpn = asm.dofs_per_node
    stamp(f"K_eff assembled: {asm.dofs_count} dofs, {len(free)} free")
    doc["dofs"], doc["free_dofs"] = int(asm.dofs_count), int(len(free))
    for suffix, (f3, source) in loads.items():
        f = np.zeros(asm.dofs_count)
        for d in range(3):
            f[d::dpn] = f3[:, d]
        u = solve_static(asm, K, free, f + f_cf)
        U = np.column_stack([u[d::dpn] for d in range(3)])
        out = a.out_dir / f"proxy_{a.tag}{suffix}.npz"
        out.parent.mkdir(parents=True, exist_ok=True)
        fields = {"X": Xc[order], "U": U[order], "F": f3[order], "strips": source["strips"], "strip_cols": source["strip_cols"], "times": source["times"]}
        np.savez(out, **fields)
        pb, r, tw, finfo, _ = T30.f1_field(su, out)
        np.savez(out, **fields, prod_r=r, prod_twist=tw, prod_prebend=pb)
        rec = {"W_J": float(0.5 * np.sum(f3 * U)), "max_abs_U_m": float(np.abs(U).max()), "f1_info": finfo}
        if suffix == "o":
            rec["vs_coupled_mean_field"] = {"rel_L2_U": rel(U[order], like["U"]), "max_abs_dU_m": float(np.abs(U[order] - like["U"]).max()), "max_abs_U_coupled_m": float(np.abs(like["U"]).max()),
                                            "W_coupled_J": float(0.5 * np.sum(like["F"] * like["U"]))}
        doc[f"solve_{suffix}"] = rec
        stamp(f"solved {out.name}: {rec}")
    doc["elapsed_s"] = time.time() - t0
    (a.out_dir / f"proxy_{a.tag}.json").write_text(json.dumps(doc, indent=1) + "\n")
    if a.tag == "n40":
        T33.build_structure(su, a.out_dir / "proxy_n40s.npz", a.out_dir / "structure_n40.npz")
        stamp("structure_n40.npz written")
    return 0


def mesh_row(tag: str) -> list:
    """Facts of one mesh for the table: N20 / N30 from the T33 structure files (their means files give the coordinates), N40 from ``facts_n40.json``."""
    gate = {t: json.loads((T35 / f"proxy_{t}.json").read_text())["quality_gate_passed"] for t in ("n20", "n30") if (T35 / f"proxy_{t}.json").exists()}
    if tag == "n40":
        f = json.loads((T35 / "facts_n40.json").read_text())
        r, nodes, coupling, elements, web = f["rings"], f["shell_nodes"], f["coupling_nodes"], f["elements"], f["element_sets"]["allWebEls"]
        gate_ok = [g["passed"] for g in f["quality_gate"]]
    else:
        meta = json.loads(T33.structure_path(tag).with_suffix(".json").read_text())
        st = np.load(T33.structure_path(tag))
        lab = st["ring_label"]
        z = np.load(T33.FIELDS[tag][1])["X"][lab >= 0] @ st["span_dir"]
        r = ring_summary(lab[lab >= 0], z)
        sizes = meta["ring_sizes"]
        r["strip_ring_nodes_min_max"] = [min(sizes), max(sizes)]
        nodes, coupling, web = meta["shell_nodes"], meta["coupling_nodes"], meta["element_sets"]["allWebEls"]
        elements = sum(meta["element_sets"][k] for k in ("allOuterShellEls", "allWebEls", "TipCapEls"))
        gate_ok = gate.get(tag, "not recorded")
    return [tag.upper(), nodes, coupling, elements, web, r["n_physical_rings"], f"{r['largest_ring_nodes']} / {r['largest_ring_span_extent_m']:.3f}", f"{r['max_span_extent_m']:.3f}", r["rings_with_span_extent_gt_1m"],
            f"{r['strip_ring_nodes_min_max'][0]}-{r['strip_ring_nodes_min_max'][1]}", gate_ok]


def vec(v) -> str:
    return " / ".join(f"{x:+.1f}" for x in v)


def cmd_table(a) -> int:
    out = ["# L5 T35: static proxy of the settled coupled mean field (tools/l5tw_t35_static_proxy.py table; S16 S5 S6 S15)", "",
           ("## 1. The meshes (merged gmsh chord-scaled, `tip_cap` True, `web_min_thickness` 0.001, `skin_reference` mid, `span_aspect` 1, `min_band_elements` 2, `min_band_fraction` 1, `h_range` 0.05-0.25; "
            "only `chord_divisions` differs; ring = the projector's physical ring)"), ""]
    tags = [t for t in ("n20", "n30", "n40") if t != "n40" or (T35 / "facts_n40.json").exists()]
    out += T33.md([mesh_row(t) for t in tags], ["mesh", "shell nodes", "coupling nodes", "elements", "web elements", "physical rings", "largest ring: nodes / span extent [m]", "max ring span extent [m]",
                                                 "rings > 1 m", "strip ring nodes", "quality gate passed"])
    if (T35 / "pair_n30s_n40s/profiles.json").exists():
        rings = {t: json.loads((T35 / f"pair_{pr}/profiles.json").read_text())["meshes"][t]["rings"] for t, pr in (("n20s", "n20s_n30s"), ("n30s", "n20s_n30s"), ("n40s", "n30s_n40s"))}
        out += ["Rows of the skin along the span: median spacing of the physical rings [m] (rings) and median skin nodes per ring, per 5 m bin of blade z:", ""]
        srow = []
        for lo in range(60, 115, 5):
            cells = []
            for r in rings.values():
                z, ns = np.array(r["z"]), np.array(r["n_skin"])
                sel = (z >= lo) & (z < lo + 5)
                cells.append(f"{np.median(np.diff(z[sel])):.3f} ({int(sel.sum())}) / {int(np.median(ns[sel]))}")
            srow.append([f"{lo}-{lo + 5}", *cells])
        out += T33.md(srow, ["z bin [m]", *[f"{t.upper()[:3]} spacing (rings) / nodes" for t in rings]])
    docs = {t: json.loads((T35 / f"proxy_{t}.json").read_text()) for t in ("n20", "n30", "n40") if (T35 / f"proxy_{t}.json").exists()}
    out += ["## 2. Loads: total force [N] and moment about the hub [N m] (rotor frame, x / y / z)", "",
            "`stored` = the nodal mean field of the coupled run (11780239 / 11781412); `strips` = the mean strip loads of the N30 run through the production projector of that mesh.", ""]
    r30 = docs["n30"]["resultants"]["strips_projected"]
    lrows = []
    for t, d in docs.items():
        rs = d["resultants"]
        if "stored_nodal_mean" in rs:
            lrows.append([t.upper(), "stored", vec(rs["stored_nodal_mean"]["force_N"]), vec(rs["stored_nodal_mean"]["moment_Nm"]), "", ""])
        lrows.append([t.upper(), "strips", vec(rs["strips_projected"]["force_N"]), vec(rs["strips_projected"]["moment_Nm"]),
                      f"{np.linalg.norm(np.array(rs['strips_projected']['force_N']) - np.array(r30['force_N'])) / np.linalg.norm(r30['force_N']):.2e}",
                      f"{np.linalg.norm(np.array(rs['strips_projected']['moment_Nm']) - np.array(r30['moment_Nm'])) / np.linalg.norm(r30['moment_Nm']):.2e}"])
    out += T33.md(lrows, ["mesh", "load set", "force [N]", "moment [N m]", "norm(force - N30 strips) / norm(N30 strips)", "norm(moment - N30 strips) / norm(N30 strips)"])
    out += ["Strips re-projected on the mesh of the run vs its stored nodal mean (relative norm of the nodal field, of the resultant force, of the resultant moment): " + "; ".join(
        f"{t.upper()} {d['projected_vs_stored']['rel_norm_force_field']:.2e} / {d['projected_vs_stored']['force_N']:.2e} / {d['projected_vs_stored']['moment_Nm']:.2e}" for t, d in docs.items() if "projected_vs_stored" in d) + ".", ""]
    out += ["## 3. Closure of the proxy under the run's own stored nodal loads (field `<mesh>o`) against the coupled mean field of the same mesh", ""]
    crow = []
    for t in ("n20", "n30"):
        d = docs[t]
        v = d["solve_o"]["vs_coupled_mean_field"]
        pr = json.loads((T35 / f"pair_{t}o_{t}/profiles.json").read_text())["compare"]["skin_arc"]["own_ring"]
        fd = json.loads((T35 / f"pair_{t}o_{t}/field.json").read_text())["material_points"]
        dc = json.loads((T35 / f"pair_{t}o_{t}/decomp.json").read_text())["meshes"]
        te = max(abs(x["regions"][g]["rms_mm"] - y["regions"][g]["rms_mm"]) for x, y in zip(dc[f"{t}o"]["strips"], dc[t]["strips"], strict=True) for g in x["regions"] if g in y["regions"])
        rot = max(float(np.max(np.abs(np.array(fd["rot_deg"][f"{t}o"][k]) - np.array(fd["rot_deg"][t][k])))) for k in fd["rot_deg"][t])
        bem = json.loads((T35 / f"pair_{t}o_{t}/bem.json").read_text())["closure_pp_of_rigid"]
        crow.append([t.upper(), f"{v['rel_L2_U']:.1e}", f"{v['max_abs_dU_m'] * 1e3:.3f} / {v['max_abs_U_coupled_m']:.3f}", f"{d['solve_o']['W_J'] / v['W_coupled_J']:.7f}", f"{max(abs(x) for x in np.array(pr['diff_deg'])[np.isfinite(pr['diff_deg'])]):.1e}",
                     f"{max(max(abs(np.array(u))[0]) for u in fd['dU_bd_m'].values()) * 1e3:.3f}", f"{rot:.1e}", f"{te:.4f}",
                     "; ".join(f"{k} {w['thrust']:+.4f} / {w['power']:+.4f}" for k, w in bem.items())])
    out += T33.md(crow, ["mesh", "rel. L2 of U", "max abs(dU) / max abs(U) coupled [mm / m]", "W proxy / W coupled", "production twist, max abs diff over strips [deg]", "flap of the six seams, max abs diff [mm]",
                         "segment rotations (webs, caps, chord), max abs diff [deg]", "TE-panel / nose / cap / web residual rms, max abs diff [mm]", "static BEM vs coupled means, thrust / power [pp of rigid] (proxy, coupled)"])
    out += ["The pair tables (`pair_*/table.md`) and the three-mesh trend (`trend.md`) are produced by `tools/l5tw_t33_twist_diag.py` (see README.md).", ""]
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text("\n".join(out) + "\n")
    print(f"written {a.out} ({len(out)} lines)")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("facts", help="SLURM stage: the mesh the case builds")
    f.add_argument("--out", type=Path, required=True)
    f.set_defaults(fn=cmd_facts)
    s = sub.add_parser("solve", help="SLURM stage: the static proxy of one mesh")
    s.add_argument("--tag", choices=("n20", "n30", "n40"), required=True)
    s.add_argument("--strips-from", type=Path, required=True)
    s.add_argument("--like", type=Path, default=None)
    s.add_argument("--out-dir", type=Path, default=T35, help="where the proxy files are written (default: logs/l5_twoway/t35)")
    s.set_defaults(fn=cmd_solve)
    t = sub.add_parser("table", help="table.md of the meshes, the loads and the closure (login node, numpy)")
    t.add_argument("--out", type=Path, required=True)
    t.set_defaults(fn=cmd_table)
    for q in (f, s):
        q.add_argument("--run", type=Path, required=True)
        q.add_argument("--snap", type=Path, default=T33.DEFAULT_SNAP)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
