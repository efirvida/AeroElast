"""L5 two-way T119 read stage (pre-set ``logs/l5_twoway/t119/README.md``): from the stored products of the jobs (``shell_<mesh>_<variant>_<op>.json``, ``load_<mesh>.json``, ``mesh/<mesh>.json``) to the gates, the level arrays, the
per-strip and per-radius convergence verdicts of the twist profile (ring and box_skin reads, K and K_eff), the controls, the rotation statistics and the web floor against its baseline.  Nothing here recomputes a solve; the rules
are ``tools/l5tw_t119.py``'s and the criterion is the pre-set's.

    scripts/aeroenv.sh python tools/l5tw_t119_read.py read --dir logs/l5_twoway/t119          # result.json, tables.md, tables/*.csv
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parent
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(REPO))
import l5tw_t119 as D  # noqa: E402

T112 = D.T112
OPS = ("K", "Keff")
TAGS = ("ring", "box")
FAMILIES = (("chord_S30", D.CHORD_FAMILY, "chord"), ("span_N20", D.SPAN_FAMILIES[20], "span"))
RANK = ["CONVERGED", "TWO LEVELS: NO ORDER", "WITHIN BAND, NON-MONOTONE", "WITHIN BAND, NOT CONTRACTING", "NOT CONVERGED", "NOT EVALUABLE"]  # best to worst
EXTRA_FRACS = (0.9, 0.95, 0.97)  # the web-floor table's radii


# ---------------------------------------------------------------------------------------------------------------- loading
def load_runs(directory: Path) -> dict:
    """``{(mesh, variant, op): json}`` of every ``shell_*.json`` of the directory."""
    out = {}
    for p in sorted(Path(directory).glob("shell_*.json")):
        d = json.loads(p.read_text())
        c = d["config"]
        out[(c["mesh"], c["variant"], c["op"])] = d
    return out


# ---------------------------------------------------------------------------------------------------------------- levels and verdicts
def levels_array(runs: dict, family, op: str, tag: str, variant: str = "base") -> np.ndarray:
    """The twist increment from eta 0.25 (deg) at every strip, one row per family member (coarse to fine); a mesh without a run is a row of NaN."""
    rows = []
    for m in family:
        d = runs.get((m, variant, op))
        rows.append(np.asarray(d["summary"][f"{tag}_increment_strip_deg"], float) if d else None)
    n = next((len(r) for r in rows if r is not None), 0)
    return np.array([r if r is not None else np.full(n, np.nan) for r in rows])


def levels_at(runs: dict, family, op: str, tag: str, frac: str, variant: str = "base") -> list[float]:
    return [float(runs[(m, variant, op)]["summary"][f"{tag}_increment_at"][frac]) if (m, variant, op) in runs else float("nan") for m in family]


def combined_label(labels) -> str:
    """The worst of the labels (``RANK``): CONVERGED only if every label is."""
    labels = list(labels)
    return "NOT EVALUABLE" if not labels else max(labels, key=RANK.index)


def is_converged(label: str) -> bool:
    return label == "CONVERGED"


def family_verdicts(runs: dict, family, kind: str, op: str, tag: str) -> dict:
    """The verdict of every strip and of 0.6 / 0.8 / 0.95 R along one family, with the summary of the profile (largest last difference, strips not converged)."""
    h = D.family_h(family, kind)
    lev = levels_array(runs, family, op, tag)
    strip = D.profile_verdicts(lev, h) if lev.size else []
    at = {f: D.verdict(levels_at(runs, family, op, tag, f), h) for f in ("0.6", "0.8", "0.95")}
    last = np.array([v["diffs_deg"][-1] if v["diffs_deg"] else np.nan for v in strip], float)
    finite = np.isfinite(last)
    k = int(np.nanargmax(np.abs(last))) if finite.any() else None
    return {"family": list(family), "kind": kind, "h": h, "levels_strip": lev.tolist(), "strip": strip, "at": at, "last_diff_strip_deg": last.tolist(),
            "max_last_diff_deg": float(np.abs(last[k])) if k is not None else float("nan"), "strip_of_max_last_diff": k, "n_strips_not_converged": int(sum(v["label"] != "CONVERGED" for v in strip)),
            "n_strips_outside_band": int(sum(v["label"] == "NOT CONVERGED" for v in strip)), "n_strips": len(strip),
            "rms_last_diff_deg": float(np.sqrt(np.nanmean(last**2))) if finite.any() else float("nan")}


def verdict_pct(q, h) -> dict:
    """The verdict of a control quantity (tip flap, tip edge; metres) in percent of its finest value, so that the band is 1 %: the values are scaled by ``100 / |finest|`` and judged by ``D.verdict`` (whose band
    is then ``max(1, 0.01)``)."""
    q = np.asarray(q, float)
    scale = 100.0 / abs(q[-1]) if np.isfinite(q[-1]) and q[-1] != 0.0 else float("nan")
    return D.verdict(q * scale, h)


# ---------------------------------------------------------------------------------------------------------------- gates
def store_gate(doc: dict) -> dict:
    """G-store-BE of one run: the normwise backward error of the stored solution of the system that was factored <= 1e-12 (inclusive); a run without it (a smoke run) fails."""
    be = doc["config"].get("backward_error")
    eta = None if be is None else be["eta"]
    return {"eta": eta, "pass": bool(eta is not None and not doc["config"].get("smoke") and eta <= D.BE_TOL), "k_norm": None if be is None else be.get("k_norm")}


def control_t115(mine: dict, t115: dict) -> dict:
    """The chain control: this unit's N30_S30 base read against T115's N30s read of the same load and mesh (ring and box strips): the NaN pattern equal and the largest difference <= 1e-9 deg."""
    out = {"pass": True, "max_abs_deg": 0.0, "tol_deg": D.CTL_T115_DEG}
    if not np.allclose(mine["ref_r"], t115["ref_r"], atol=1e-9):
        out["pass"], out["strips_differ"] = False, True
    for tag in ("ring", "box"):
        a, b = np.asarray(mine[f"{tag}_strip_deg"], float), np.asarray(t115[f"{tag}_strip_deg"], float)
        if not np.array_equal(np.isnan(a), np.isnan(b)):
            out["pass"], out[f"{tag}_nan_pattern_differs"] = False, True
            continue
        d = np.abs(a - b)[~np.isnan(a)]
        m = float(d.max()) if d.size else 0.0
        out[f"{tag}_max_abs_deg"] = m
        out["max_abs_deg"] = max(out["max_abs_deg"], m)
        out["pass"] = bool(out["pass"] and m <= D.CTL_T115_DEG)
    return out


def conserve_vs_own_reference(directory: Path) -> dict:
    """G-conserve of addendum 2: the force and moment resultants of every mesh's stored common-load field (``load_<mesh>.npz``) against the field of ``D.CTL_MESH`` of THIS unit, same tolerances as the pre-set."""
    ref = Path(directory) / f"load_{D.CTL_MESH}.npz"
    if not ref.exists():
        return {}
    a = np.load(ref)
    out = {}
    for m in D.MESHES:
        p = Path(directory) / f"load_{m}.npz"
        if p.exists():
            b = np.load(p)
            out[m] = D.conserve_gate(np.asarray(a["X"], float), np.asarray(a["F"], float), np.asarray(b["X"], float), np.asarray(b["F"], float))
    return out


def run_gates(doc: dict) -> dict:
    c = doc["config"]
    return {"G-store-BE": store_gate(doc), "G-strips": bool(c.get("strips_equal_t115")), "G-nodes": bool(c.get("nodes_equal_unfloored", True)), "G-conserve": bool(doc["load"]["conserve"]["pass"]) if "load" in doc else None}


def mesh_gate(mesh_doc: dict | None) -> dict:
    """G-mesh-build: the mesh was built (the mesher's gate and the final gate passed) and the participant's coupling mesh is a vertex subset of the shell mesh."""
    if not mesh_doc or not mesh_doc.get("build_ok"):
        return {"pass": False, "why": "not built" if not mesh_doc else mesh_doc.get("error", "")[:200]}
    p = mesh_doc.get("participant", {})
    return {"pass": bool(mesh_doc["quality_gate_final"]["passed"] and p.get("subset")), "final_gate": mesh_doc["quality_gate_final"]["passed"], "participant_subset": p.get("subset")}


def family_gate(runs: dict, meshes: dict, family, op: str) -> dict:
    """The gates on the path of a family's verdicts for one operator: every member built (G-mesh-build), run, and its run's G-store-BE, G-strips, G-nodes and G-conserve passed.  ``failed`` names, per member, what did not;
    a family with a failed member has no verdict of record (its labels are printed WITHHELD)."""
    failed: dict = {}
    for m in family:
        bad = []
        if not mesh_gate(meshes.get(m))["pass"]:
            bad.append("G-mesh-build")
        d = runs.get((m, "base", op))
        if d is None:
            bad.append("no run")
        else:
            g = run_gates(d)
            bad += [k for k in ("G-store-BE", "G-strips", "G-nodes", "G-conserve") if not (g[k]["pass"] if isinstance(g[k], dict) else g[k])]
        if bad:
            failed[m] = bad
    return {"pass": not failed, "failed": failed}


def global_gates(gates: dict) -> dict:
    """The gate that withholds EVERYTHING (addendum 2): G-ctl-T115, the control runs of N30_S30 under T35's stored field reproduce T115's N30s reads, both operators present and passing.  The node-by-node comparison of the
    common load with T35's field is information (the projector was corrected after T35)."""
    ctl = gates.get("ctl_t115", {})
    failed = []
    if not (set(ctl) == set(OPS) and all(c["pass"] for c in ctl.values())):
        failed.append("G-ctl-T115")
    return {"pass": not failed, "failed": failed}


PRODUCTION = ("N20_S20", "N30_S30")  # the meshes of the coupled runs
FINEST = "N40_S30"


def production_distance(runs: dict, op: str, tag: str) -> dict:
    """Where the meshes of the coupled runs sit against the finest chordwise level (``FINEST``, at the finest spanwise size the gate allows), per radius: the value, value minus finest, and for N20_S20 the two steps that
    lead there (spanwise S20 -> S30 at N20, chordwise N20 -> N40 at S30).  Sizing information, not a verdict."""
    out: dict = {"finest": FINEST, "at": {}}

    def q(m, f):
        return float(runs[(m, "base", op)]["summary"][f"{tag}_increment_at"][f]) if (m, "base", op) in runs else float("nan")

    for f in ("0.6", "0.8", "0.95"):
        row: dict = {"finest_deg": q(FINEST, f)}
        for m in PRODUCTION:
            row[m] = {"value_deg": q(m, f), "minus_finest_deg": q(m, f) - q(FINEST, f)}
        row["N20_S20"]["span_step_deg"] = q("N20_S30", f) - q("N20_S20", f)
        row["N20_S20"]["chord_step_deg"] = q(FINEST, f) - q("N20_S30", f)
        out["at"][f] = row
    return out


# ---------------------------------------------------------------------------------------------------------------- the web floor
def floor_report(base: dict, floored: dict) -> dict:
    """One floored run against its base (same mesh, same operator): the change of the strip increments, the neutrality away from the web end (ring and box), the rotation statistics and whether the web-end group is gone."""
    z = np.asarray(base["ring_z_blade_m"], float)
    out: dict = {"neutral": {}, "delta_strip_deg": {}}
    for tag in TAGS:
        b, f = np.asarray(base["summary"][f"{tag}_increment_strip_deg"], float), np.asarray(floored["summary"][f"{tag}_increment_strip_deg"], float)
        out["delta_strip_deg"][tag] = (f - b).tolist()
        out["neutral"][tag] = D.neutral_inboard(b, f, z)
    rb, rf = base["rotations"], floored["rotations"]
    out["rotations"] = {"max_rot_rad": {"base": rb["max_rot_rad"], "floor": rf["max_rot_rad"]}, "n_dofs_above": {"base": rb["n_dofs_above"], "floor": rf["n_dofs_above"], "change": rf["n_dofs_above"] - rb["n_dofs_above"]},
                        "web_end": {"base": rb["web_end"], "floor": rf["web_end"]}, "web_end_removed": bool(rf["web_end"]["n_nodes_above"] == 0)}
    out["at"] = {tag: {f"{fr}": (_at(floored, tag, fr), _at(base, tag, fr)) for fr in EXTRA_FRACS} for tag in TAGS}
    return out


def _at(doc: dict, tag: str, frac: float) -> float:
    """The increment from eta 0.25 of a stored read at ``frac`` R (linear between its two strips)."""
    ref_r, deg = np.asarray(doc["ref_r"], float), np.asarray(doc["summary"][f"{tag}_increment_strip_deg"], float)
    from l5tw_t53_core import station_value

    return float(station_value(ref_r, deg, frac * T112.R_ROTOR)[0])


# ---------------------------------------------------------------------------------------------------------------- the report
def build_result(directory: Path) -> dict:  # noqa: PLR0915
    directory = Path(directory)
    runs = load_runs(directory)
    meshes = {m: json.loads((directory / "mesh" / f"{m}.json").read_text()) for m in {**D.MESHES, **D.GATE_REJECTED} if (directory / "mesh" / f"{m}.json").exists()}
    loads = {m: json.loads((directory / f"load_{m}.json").read_text()) for m in D.MESHES if (directory / f"load_{m}.json").exists()}
    res: dict = {"runs": sorted("_".join(k) for k in runs), "gates": {"runs": {}, "meshes": {}, "loads": {}}}
    conserve = conserve_vs_own_reference(directory)
    for (m, variant, _op), d in runs.items():  # addendum 2: G-conserve against this unit's own N30_S30 common-load field (the stored json keeps the comparison with T35's field as information)
        if variant != D.CTL_VARIANT and "load" in d:
            d["load"]["conserve_vs_t35"] = d["load"]["conserve"]
            d["load"]["conserve"] = conserve.get(m, {"pass": False, "force_rel": float("nan"), "moment_rel": float("nan"), "why": "no load field of this mesh or of the reference mesh"})
    for m, c in conserve.items():
        if m in loads:
            loads[m]["conserve_vs_t35"], loads[m]["conserve"] = loads[m]["conserve"], c
    for k, d in runs.items():
        res["gates"]["runs"]["_".join(k)] = run_gates(d)
    for m in D.MESHES:
        res["gates"]["meshes"][m] = mesh_gate(meshes.get(m))
    for m, lr in loads.items():
        node = lr["node_by_node_vs_t35_n30s"]
        res["gates"]["loads"][m] = {"conserve": lr["conserve"], "node_by_node": node, "load_ctl_pass": (bool(node["matched"] and node["rel_l2"] <= D.LOAD_CTL) if m == "N30_S30" else None)}
    t115 = {op: json.loads(D.T115_REF[op].read_text()) for op in OPS}
    res["gates"]["ctl_t115"] = {op: control_t115(runs[(D.CTL_MESH, D.CTL_VARIANT, op)], t115[op]) for op in OPS if (D.CTL_MESH, D.CTL_VARIANT, op) in runs}
    res["families"] = {}
    for op in OPS:
        for tag in TAGS:
            for name, fam, kind in FAMILIES:
                res["families"][f"{name}|{op}|{tag}"] = family_verdicts(runs, fam, kind, op, tag)
    res["projector_effect"] = {f"{op}|{tag}": {fr: float(runs[(D.CTL_MESH, "base", op)]["summary"][f"{tag}_increment_at"][fr]) - float(runs[(D.CTL_MESH, D.CTL_VARIANT, op)]["summary"][f"{tag}_increment_at"][fr])
                                                 for fr in ("0.6", "0.8", "0.95")} for op in OPS for tag in TAGS if (D.CTL_MESH, "base", op) in runs and (D.CTL_MESH, D.CTL_VARIANT, op) in runs}
    res["family_gates"] = {f"{name}|{op}": family_gate(runs, meshes, fam, op) for op in OPS for name, fam, _k in FAMILIES}
    glob = global_gates(res["gates"])
    res["global_gates"] = glob
    if glob["failed"]:
        for fg in res["family_gates"].values():
            fg["pass"] = False
            fg["failed"] = {**fg["failed"], "*": glob["failed"]}
    res["production"] = {f"{op}|{tag}": production_distance(runs, op, tag) for op in OPS for tag in TAGS}
    res["combined"] = {}
    for op in OPS:
        for tag in TAGS:
            strips = []
            n = len(next(iter(res["families"].values()))["strip"])
            for k in range(n):
                labs = [res["families"][f"{name}|{op}|{tag}"]["strip"][k]["label"] for name, _f, _k in FAMILIES if res["families"][f"{name}|{op}|{tag}"]["strip"]]
                strips.append(combined_label(labs))
            at = {fr: combined_label([res["families"][f"{name}|{op}|{tag}"]["at"][fr]["label"] for name, _f, _k in FAMILIES]) for fr in ("0.6", "0.8", "0.95")}
            if not all(res["family_gates"][f"{name}|{op}"]["pass"] for name, _f, _k in FAMILIES):
                strips, at = ["WITHHELD"] * n, dict.fromkeys(at, "WITHHELD")
            res["combined"][f"{op}|{tag}"] = {"strip": strips, "at": at}
    res["controls"] = {}
    for op in OPS:
        for q, key in (("tip_flap", "tip_flap_m"), ("tip_edge", "tip_edge_m")):
            for name, fam, kind in FAMILIES:
                vals = [runs[(m, "base", op)][key] if (m, "base", op) in runs else float("nan") for m in fam]
                res["controls"][f"{q}|{op}|{name}"] = {"values_m": vals, "verdict": verdict_pct(vals, D.family_h(fam, kind))}
    res["rotations"] = {"_".join(k): d["rotations"] for k, d in runs.items()}
    res["floors"] = {}
    for m in D.FLOOR_MESHES:
        for fl in D.FLOORS:
            for op in OPS:
                if (m, "base", op) in runs and (m, fl, op) in runs:
                    res["floors"][f"{m}|{fl}|{op}"] = floor_report(runs[(m, "base", op)], runs[(m, fl, op)])
    res["at"] = {"_".join(k): {tag: {"increment": d["summary"][f"{tag}_increment_at"], "abs": d["summary"][f"{tag}_at"]} for tag in TAGS} for k, d in runs.items()}
    res["meshes"] = {m: {k: d.get(k) for k in ("build_ok", "n_nodes", "n_elements", "element_sets", "rings", "aspect_ratio", "quality_gate_final", "participant", "builder_s", "cache", "web_floor", "error")} for m, d in meshes.items()}
    return res


def _g(x, nd=4) -> str:
    return "n/a" if x is None or (isinstance(x, float) and not np.isfinite(x)) else f"{x:+.{nd}f}"


def render_tables(res: dict) -> str:  # noqa: PLR0915
    L: list[str] = []
    L.append("## Meshes as built\n")
    L.append("| mesh | N | S | aspect | nodes | elements | rings | ring spacing mean (m) | AR skin median / p95 / max | min angle (deg) | final gate | participant subset | builder (s) |")
    L.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for m, d in res["meshes"].items():
        if not d.get("build_ok"):
            L.append(f"| {m} | | | | NOT BUILT: {d.get('error')} | | | | | | | | |")
            continue
        ar = d["aspect_ratio"]["skin"]
        s = D.mesh_spec(m)
        L.append(f"| {m} | {s['n']} | {s['s']} | {s['aspect']:.3f} | {d['n_nodes']} | {d['n_elements']} | {d['rings']['n_rings']} | {d['rings']['spacing_m']['mean']:.4f} | {ar['median']:.2f} / {ar['p95']:.2f} / {ar['max']:.2f} | "
                 f"{ar['min_angle_deg_min']:.1f} | {d['quality_gate_final']['passed']} | {d['participant'].get('subset')} | {d['builder_s']:.0f} |")
    L.append("\n## Gates\n")
    L.append("| run | G-store-BE (eta) | G-strips | G-nodes | G-conserve |")
    L.append("|---|---|---|---|---|")
    for k, g in res["gates"]["runs"].items():
        L.append(f"| {k} | {'PASS' if g['G-store-BE']['pass'] else 'FAIL'} ({g['G-store-BE']['eta']}) | {g['G-strips']} | {g['G-nodes']} | {g['G-conserve']} |")
    L.append("\n| mesh | G-conserve vs this unit's N30_S30 field: force rel | moment rel | pass | node-by-node vs T35 N30s (rel L2) | |")
    L.append("|---|---|---|---|---|---|")
    for m, g in res["gates"]["loads"].items():
        n = g["node_by_node"]
        L.append(f"| {m} | {g['conserve']['force_rel']:.2e} | {g['conserve']['moment_rel']:.2e} | {g['conserve']['pass']} | {n.get('rel_l2', 'not matched')} | information |")
    L.append(f"\nControl against T115's N30s (strip reads, tolerance {D.CTL_T115_DEG:g} deg): " + "; ".join(f"{op}: {c['pass']} (max {c['max_abs_deg']:.2e})" for op, c in res["gates"]["ctl_t115"].items()))
    L.append("\nInformation (addendum 2): N30_S30 common load (current projector) minus the control under T35's stored field, twist increment at 0.6 / 0.8 / 0.95 R (deg): "
             + "; ".join(f"{k}: " + " / ".join(_g(v[fr]) for fr in ("0.6", "0.8", "0.95")) for k, v in res["projector_effect"].items()))
    L.append(f"\nGlobal gates (a failure withholds every verdict): {'PASS' if res['global_gates']['pass'] else 'FAILED ' + str(res['global_gates']['failed'])}")
    for op in OPS:
        L.append(f"\n## Twist increment from eta 0.25 at 0.6 / 0.8 / 0.95 R, {op} (deg; ring | box)\n")
        L.append("| run | 0.6 R | 0.8 R | 0.95 R |")
        L.append("|---|---|---|---|")
        for k, v in res["at"].items():
            if k.endswith(f"_{op}"):
                L.append(f"| {k[:-len(op) - 1]} | " + " | ".join(f"{_g(v['ring']['increment'][f])} / {_g(v['box']['increment'][f])}" for f in ("0.6", "0.8", "0.95")) + " |")
    L.append("\n## Per-radius verdicts (last difference deg / % of the finest value / label; ring | box)\n")
    for op in OPS:
        for name, _f, _k in FAMILIES:
            L.append(f"\n**{op}, {name}**\n")
            fg = res["family_gates"][f"{name}|{op}"]
            if not fg["pass"]:
                L.append(f"**WITHHELD: not a verdict of record; failed on the path: {fg['failed']}**\n")
            L.append("| radius | ring | box |")
            L.append("|---|---|---|")
            for fr in ("0.6", "0.8", "0.95"):
                cells = []
                for tag in TAGS:
                    v = res["families"][f"{name}|{op}|{tag}"]["at"][fr]
                    cells.append(f"{_g(v['diffs_deg'][-1] if v['diffs_deg'] else None, 4)} deg / {_g(v['last_diff_pct_of_finest'], 2)} % / {v['label']}" + ("" if v.get("order") is None else f" (p {v['order']:.2f})"))
                L.append(f"| {fr} R | " + " | ".join(cells) + " |")
            for tag in TAGS:
                fam = res["families"][f"{name}|{op}|{tag}"]
                L.append(f"\n{tag}: profile {fam['n_strips']} strips, {fam['n_strips_not_converged']} not CONVERGED, {fam['n_strips_outside_band']} outside the band, largest last difference {fam['max_last_diff_deg']:.4f} deg at strip {fam['strip_of_max_last_diff']}, rms {fam['rms_last_diff_deg']:.4f} deg")
    L.append("\n## Combined verdict (worst of the chordwise family and the spanwise family; WITHHELD when a family is)\n")
    L.append("| op | read | 0.6 R | 0.8 R | 0.95 R | strips CONVERGED |")
    L.append("|---|---|---|---|---|---|")
    for key, c in res["combined"].items():
        op, tag = key.split("|")
        L.append(f"| {op} | {tag} | {c['at']['0.6']} | {c['at']['0.8']} | {c['at']['0.95']} | {sum(s == 'CONVERGED' for s in c['strip'])} of {len(c['strip'])} |")
    L.append(f"\n## The meshes of the coupled runs against the finest chordwise level {FINEST} (deg; sizing, not a verdict)\n")
    L.append("| op | read | radius | finest | N20_S20 | minus finest | span step S20 -> S30 | chord step N20 -> N40 | N30_S30 | minus finest |")
    L.append("|---|---|---|---|---|---|---|---|---|---|")
    for key, p in res["production"].items():
        op, tag = key.split("|")
        for fr, r in p["at"].items():
            a, b = r["N20_S20"], r["N30_S30"]
            L.append(f"| {op} | {tag} | {fr} R | {_g(r['finest_deg'])} | {_g(a['value_deg'])} | {_g(a['minus_finest_deg'])} | {_g(a['span_step_deg'])} | {_g(a['chord_step_deg'])} | {_g(b['value_deg'])} | {_g(b['minus_finest_deg'])} |")
    L.append("\n## Rotation dofs (rad)\n")
    L.append("| run | max | z of max (m) | at coupling node | dofs > 0.5 rad | web-end group nodes / above / max |")
    L.append("|---|---|---|---|---|---|")
    for k, r in res["rotations"].items():
        w = r["web_end"]
        L.append(f"| {k} | {r['max_rot_rad']:.3f} | {r['z_of_max_m']:.2f} | {r['max_at_coupling_node']} | {r['n_dofs_above']} | {w['n_nodes']} / {w['n_nodes_above']} / {w['max_rot_rad']:.3f} |")
    L.append("\n## Web floor against its baseline\n")
    for key, f in res["floors"].items():
        L.append(f"\n**{key}**: neutral inboard (z <= {D.NEUTRAL_Z_MAX_M} m, tol {D.NEUTRAL_TOL_DEG} deg): ring {f['neutral']['ring']['pass']} (max {f['neutral']['ring']['max_abs_deg']:.2e}), box {f['neutral']['box']['pass']} (max {f['neutral']['box']['max_abs_deg']:.2e}); "
                 f"web-end group removed: {f['rotations']['web_end_removed']}; dofs > 0.5 rad {f['rotations']['n_dofs_above']}; max rotation {f['rotations']['max_rot_rad']}")
        L.append("| radius | ring floor / base | box floor / base |")
        L.append("|---|---|---|")
        for fr in EXTRA_FRACS:
            r, b = f["at"]["ring"][str(fr)], f["at"]["box"][str(fr)]
            L.append(f"| {fr} R | {_g(r[0])} / {_g(r[1])} | {_g(b[0])} / {_g(b[1])} |")
    return "\n".join(L) + "\n"


def write_csv(res: dict, directory: Path) -> list[str]:
    """One csv per (family, operator, read): the increment of every strip at each level, the successive differences and the label."""
    out = []
    d = Path(directory) / "tables"
    d.mkdir(parents=True, exist_ok=True)
    for key, fam in res["families"].items():
        lev = np.asarray(fam["levels_strip"], float)
        name = key.replace("|", "_")
        head = ["strip"] + [f"inc_{m}" for m in fam["family"]] + [f"d{i}" for i in range(1, len(fam["family"]))] + ["last_diff_pct_of_finest", "label"]
        rows = [",".join(head)]
        for k, v in enumerate(fam["strip"]):
            rows.append(",".join([str(k)] + [f"{x:.6f}" for x in lev[:, k]] + [f"{x:.6f}" for x in v["diffs_deg"]] + [f"{v['last_diff_pct_of_finest']:.3f}", v["label"]]))
        (d / f"{name}.csv").write_text("\n".join(rows) + "\n")
        out.append(f"tables/{name}.csv")
    return out


def cmd_read(a) -> int:
    res = build_result(a.dir)
    (a.dir / "result.json").write_text(json.dumps(res) + "\n")
    (a.dir / "tables.md").write_text(render_tables(res))
    files = write_csv(res, a.dir)
    print(f"read: {len(res['runs'])} runs, {len(files)} csv; tables.md {len((a.dir / 'tables.md').read_text())} bytes")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("read")
    s.add_argument("--dir", type=Path, default=D.T119)
    s.set_defaults(fn=cmd_read)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
