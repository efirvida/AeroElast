"""L5 T128 (odd/tasks/l5-two-way.md, L281): the closing table on the corrected mesher (runs of T126), on top of the existing reading tools; no row definition, band, class or reference is defined here.

    # compute node, frozen snapshot of T126 (scripts/slurm/l5_t128_rigid.sbatch, STEP=rigid):
    PYTHONPATH=$SNAP/src scripts/aeroenv.sh python -u tools/l5tw_t128_read.py rigid --yaml RUN/case/fluid.yaml --src-root $SNAP/src --out logs/l5_twoway/t128/rigid_n20.json
    scripts/aeroenv.sh python tools/l5tw_t128_read.py twins          # login: corrected against pre-fix rigid twins -> twins.json
    scripts/aeroenv.sh python tools/l5tw_t128_read.py table          # login: RESULT table -> result.json, table.md (needs the products of STEP=read, STEP=nodal of the four runs)

``rigid``: the record of ``l5tw_t5_rigid.rigid_record`` (same keys, so that every existing reader takes it) and the nodal rigid values of ``l5tw_t64_ladder.rigid_ladder`` (24 azimuths, zero displacement), one participant build.
``table``: P / F / E / W rows from ``l5tw_t47_rebase`` (long read), D rows from ``l5tw_t65_nodal`` through ``l5tw_t68_inventory.build``, classes from ``l5tw_t107_read.reread`` (``l5tw_t92_pred.row_class``) against
``logs/l5_twoway/t92/closing_table.json``, mesh band from ``l5tw_t69_mesh``'s ``s6``.  R1 - R3: ``l5tw_t47_rebase.build_rows`` takes "ours" of the R rows from a constant stored in ``t44/dt_refs5.json``, not from the twin of the
run; here they are the CCBlade integral of the corrected-mesher twin (the same quantity).  Refuses (exit 6): a T126 health gate failed, a failed nodal gate, a pre-set whose hash moved, W rows that differ from T126's ``result.json``.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
BASE = REPO / "logs/l5_twoway/t128"
T126 = REPO / "logs/l5_twoway/t126"
CLOSING = REPO / "logs/l5_twoway/t92/closing_table.json"
PREFIX_TWIN = {20: REPO / "logs/l5_twoway/t23/rigid_cone_N20_t23.json", 30: REPO / "logs/l5_twoway/t69/rigid_cone_N30_t69.json"}
PREFIX_NODAL = {20: REPO / "logs/l5_twoway/t65/measure.json", 30: REPO / "logs/l5_twoway/t69/nodal/measure.json"}
CASES = ("cut_n20", "cut_n30", "ring_n20", "ring_n30")
RIGID_KEY = {"R1": "power_W", "R2": "torque_Nm", "R3": "thrust_N"}


def write(path: Path, doc) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(doc, indent=1, default=float) + "\n")


# ---------------------------------------------------------------------------------------------------------------- rigid twin
def cmd_rigid(a) -> int:
    import aeroelast
    from aeroelast.models.blade.numad.mesh_gen import gmsh_skin
    from aeroelast.solvers.bem import force_projection, fsi_participant

    mods = {m.__name__: m.__file__ for m in (aeroelast, gmsh_skin, force_projection, fsi_participant)}
    print("IMPORT PROOF", *mods.values(), flush=True)
    if not all(Path(f).resolve().is_relative_to(a.src_root.resolve()) for f in mods.values()):
        return 5
    import l5tw_t64_ladder as T64
    import l5tw_t65_nodal as T65
    import l5tw_t118_read as T118

    stamp = T65._stamper()
    part, _cfg, mesh = T118.build_participant(a.yaml)
    forces, res = part._compute_forces(np.zeros((len(part._ref_coords), 3)))
    rec = {"yaml": str(a.yaml), "nodes": len(mesh.nodes), "elements": len(mesh.elements), "section_weights_mode": str(part.section_weights_mode), "twist_mesh_to_bem": float(part._twist_mesh_to_bem),
           "thrust_N": float(res.thrust), "torque_Nm": float(res.torque), "power_W": float(res.power), "omega_rad_s": float(part._current_omega), "r_m": [float(x) for x in res.r],
           "twist_ref_deg": [float(x) for x in res.twist_deg], "force_sum_N": [float(x) for x in np.asarray(forces).sum(0)],
           "bem_cfg": {k: v for k, v in sorted(part._bem_cfg.items()) if isinstance(v, (int, float, bool, str))}}
    rig = T64.rigid_ladder(part, np.arange(0.0, 360.0, 15.0), stamp)
    nb = rig["nodal_mean_single_blade"]
    rec |= {"nodal_rotor": T65.rotor_values(nb["Q"], nb["T"], rec["omega_rad_s"]), "ladder": rig["ladder"], "imports": mods, "gmsh_skin_sha256": hashlib.sha256(Path(gmsh_skin.__file__).read_bytes()).hexdigest()}
    write(a.out, rec)
    print(json.dumps({k: rec[k] for k in ("nodes", "elements", "thrust_N", "torque_Nm", "power_W", "nodal_rotor", "gmsh_skin_sha256")}, indent=1))
    return 0


def twin_difference(new: dict, old: dict, old_nodal: dict) -> dict:
    """Everything the reading takes from a twin, corrected against pre-fix mesher."""
    mx = lambda k: float(np.abs(np.asarray(new[k], float) - np.asarray(old[k], float)).max())  # noqa: E731
    rel = lambda x, y: float(x) / float(y) - 1.0  # noqa: E731
    return {"nodes": [new["nodes"], old["nodes"]], "elements": [new["elements"], old["elements"]], "r_m_max_abs": mx("r_m"), "twist_ref_deg_max_abs": mx("twist_ref_deg"), "twist_mesh_to_bem_equal": new["twist_mesh_to_bem"] == old["twist_mesh_to_bem"],
            "ccblade_rel": {k: rel(new[k], old[k]) for k in ("thrust_N", "torque_Nm", "power_W")}, "nodal_rel": {k: rel(new["nodal_rotor"][k], old_nodal[k]) for k in ("thrust", "torque", "power")},
            "nodal_rel_as_pp_of_D": {k: 100.0 * rel(new["nodal_rotor"][k], old_nodal[k]) for k in ("thrust", "torque", "power")}}


def cmd_twins(a) -> int:
    out = {}
    for n in (20, 30):
        new, old = json.loads((BASE / f"rigid_n{n}.json").read_text()), json.loads(PREFIX_TWIN[n].read_text())
        out[f"N{n}"] = twin_difference(new, old, json.loads(PREFIX_NODAL[n].read_text())["rigid"]["nodal_rotor"]) | {"new": str(BASE / f"rigid_n{n}.json"), "old": str(PREFIX_TWIN[n]), "old_nodal": str(PREFIX_NODAL[n])}
    write(BASE / "twins.json", out)
    print(json.dumps(out, indent=1))
    return 0


# ---------------------------------------------------------------------------------------------------------------- table
def preset_ok() -> bool:
    want = (BASE / "preset_sha256.txt").read_text().split()[0]
    return want == hashlib.sha256((BASE / "README.md").read_bytes()).hexdigest()


def load_case(case: str, w126: dict) -> tuple[list[dict], dict]:
    """The rows of one run through the existing builders and the checks that the products are of that run, that mesh and the corrected-mesher twin."""
    import l5tw_t47_rebase as T47
    import l5tw_t68_inventory as INV

    n = int(case[-2:])
    gates = json.loads((T126 / case / "gates.json").read_text())
    if gates["failed"]:
        raise SystemExit(f"{case}: T126 gates failed {gates['failed']}")
    report = json.loads((BASE / case / "long/report.json").read_text())
    nodal = json.loads((BASE / case / "nodal/table.json").read_text())
    measure = json.loads((BASE / case / "nodal/measure.json").read_text())
    rigid_path = BASE / f"rigid_n{n}.json"
    rigid = json.loads(rigid_path.read_text())
    run = Path(gates["run"]).resolve()
    checks = {"long read is of the run": Path(report["base"]["runs"]["n20"]["run_dir"]).resolve() == run, "nodal table is of the run": Path(nodal["run"]).resolve() == run,
              "nodal measure used the corrected twin": (REPO / measure["config"]["stored_rigid"]).resolve() == rigid_path.resolve(), "mesh of the run = mesh of the twin": gates["coupling_mesh"] == [rigid["nodes"], rigid["elements"]],
              "nodal gates": not nodal["failed_gates"] and not measure["failed_gates"], "nodal rigid of measure = twin": abs(nodal["values"]["rigid"]["nodal"]["torque"] / rigid["nodal_rotor"]["torque"] - 1.0) <= 1e-12,
              "strip radii of the W read = twin": gates["strip_r_m"] == rigid["r_m"]}
    rebase = T47.build_rows(report, json.loads((REPO / "logs/l5_twoway/t44/dt_refs5.json").read_text()))
    rows = [r for r in INV.build(rebase, nodal) if r["id"] not in RIGID_KEY]
    est = "flat_cut" if case.startswith("cut") else "ring"
    checks["W rows = T126 result.json"] = all(abs(r["ours"] - w126[f"{est}/{r['id']}"]["values_deg"][case]) <= 1e-12 for r in rows if r["id"].startswith("W"))
    rows += [{"id": k, "definition": INV.DEF_CCB, "ours": rigid[v] * 1e-6, "unit": "MW" if k == "R1" else "MN m" if k == "R2" else "MN"} for k, v in RIGID_KEY.items()]
    return rows, checks


def cmd_table(a) -> int:
    import l5tw_t69_mesh as T69
    import l5tw_t92_pred as P92
    import l5tw_t107_read as T107

    if not preset_ok():
        print("README.md is not the hashed pre-set: not reading")
        return 3
    closing = json.loads(CLOSING.read_text())
    w126 = json.loads((T126 / "result.json").read_text())["rows"]
    cases, checks, units = {}, {}, {}
    for c in CASES:
        rows, checks[c] = load_case(c, w126)
        units |= {r["id"]: r["unit"] for r in rows}
        cases[c] = {(r["id"], r["diagnostic"]): r for r in T107.reread(rows, closing)}
    bad = [f"{c}: {k}" for c, d in checks.items() for k, ok in d.items() if not ok]
    out = []
    for r in closing["rows"]:
        key = (r["id"], bool(r["diagnostic"]))
        q0 = r["q0"]["style0R"]
        e = {"id": r["id"], "definition": r["definition"], "diagnostic": key[1], "unit": "pp" if r["id"].startswith("D") else units[r["id"]], "q0_0R": q0, "q0_uncertainty": r["unc"]["style0R"], "values": {}, "rel_pct": {}, "gap": {}, "class": {}, "mesh": {}, "prefix_L216": {}}
        for c in CASES:
            x = cases[c][key]
            z = x["reads"]["style0R"]
            e["values"][c], e["rel_pct"][c], e["gap"][c] = x["ours"], z["rel"], z["gap"]
            e["class"][c] = "NOT CLASSED (L274)" if r["id"] == "W3" else z["class"]
        for est in ("cut", "ring"):
            v20, v30 = e["values"][f"{est}_n20"], e["values"][f"{est}_n30"]
            ch, unit, inside = T69.s6(r["id"], v20, v30)
            m = {"d_mesh": abs(v30 - v20), "s6_change": ch, "s6_unit": unit, "s6_inside": inside}
            m |= {"fraction_of_0p2pp": abs(v30 - v20) / P92.D_RESOLUTION_PP} if r["id"].startswith("D") else {"fraction_of_5pct_band": abs(100.0 * (v30 - v20) / q0) / P92.BAND_PCT}
            e["mesh"][est] = m
        for n in (20, 30):
            old, z = r[f"ours_n{n}"], r["reads"]["style0R"][f"n{n}"]
            e["prefix_L216"][f"N{n}"] = {"ours": old, "rel_pct": z["rel"], "gap": z["gap"], "class": z["class"], "change_cut": e["values"][f"cut_n{n}"] - old, "change_ring": e["values"][f"ring_n{n}"] - old,
                                        "estimator_step_cut_minus_ring": e["values"][f"cut_n{n}"] - e["values"][f"ring_n{n}"], "class_changed": z["class"] != e["class"][f"cut_n{n}"]}
        out.append(e)
    doc = {"preset_sha256": hashlib.sha256((BASE / "README.md").read_bytes()).hexdigest(), "checks": checks, "failed_checks": bad, "runs": {c: json.loads((T126 / c / "gates.json").read_text())["run"] for c in CASES}, "rows": out}
    write(BASE / "result.json", doc)
    g = lambda x, s="+.5g": format(x, s)  # noqa: E731
    L = ["**CHECK FAILED: " + "; ".join(bad) + ". The numbers are not results.**", ""] if bad else []
    L += ["| row (unit) | 0R | cut N20 | cut N30 | rel % N20 / N30 | gap N20 / N30 | band | class N20 / N30 | d_mesh (share) | S6 | L216 N20 / N30 | L216 class | change N20 / N30 | ring N20 / N30 | ring class |", "|" + "---|" * 15]
    for e in out:
        d = e["id"].startswith("D")
        band = "0.2 pp resolution" if d else "none (not classed)" if e["id"] == "W3" else "5 %" if e["id"] in P92.BAND_ROWS else "5 % (diag)"
        v, m, p = e["values"], e["mesh"]["cut"], e["prefix_L216"]
        share = f"{m['fraction_of_0p2pp']:.2f} of 0.2 pp" if d else f"{100 * m['fraction_of_5pct_band']:.2g} % of band"
        L.append(f"| {e['id']}{' diag, CCBlade' if e['diagnostic'] else ' nodal' if d else ''} ({e['unit']}) | {g(e['q0_0R'])} | {g(v['cut_n20'])} | {g(v['cut_n30'])} | {e['rel_pct']['cut_n20']:+.2f} / {e['rel_pct']['cut_n30']:+.2f} | {g(e['gap']['cut_n20'], '+.4g')} / {g(e['gap']['cut_n30'], '+.4g')} | {band} | "
                 f"{e['class']['cut_n20']} / {e['class']['cut_n30']} | {m['d_mesh']:.2g} ({share}) | {'inside' if m['s6_inside'] else 'OUTSIDE'} | {g(p['N20']['ours'])} / {g(p['N30']['ours'])} | {p['N20']['class']} / {p['N30']['class']} | {g(p['N20']['change_cut'], '+.3g')} / {g(p['N30']['change_cut'], '+.3g')} | "
                 f"{g(v['ring_n20'])} / {g(v['ring_n30'])} | {e['class']['ring_n20']} / {e['class']['ring_n30']} |")
    (BASE / "table.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))
    return 6 if bad else 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("rigid")
    r.add_argument("--yaml", type=Path, required=True)
    r.add_argument("--src-root", type=Path, required=True)
    r.add_argument("--out", type=Path, required=True)
    r.set_defaults(fn=cmd_rigid)
    sub.add_parser("twins").set_defaults(fn=cmd_twins)
    sub.add_parser("table").set_defaults(fn=cmd_table)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
