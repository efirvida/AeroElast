"""L5 T130 (odd/tasks/l5-two-way.md T130, S21, L285; README ``logs/l5_twoway/t130/README.md``): the term study of T93 repeated on the T126 fields (corrected mesher f7f18809, ``flat_cut``, N20 and N30).

The rule is ``logs/l5_twoway/t93/RULE.md`` UNCHANGED (sha256 checked at every start).  This module IMPORTS the existing tools and edits none of them: ``l5tw_t80_reverse_swap`` (fed field, replay, rebuild),
``l5tw_t93_swap`` (variant fields, decks, D3 terms, ``classify`` = RULE 5, Reading D and Reading S), ``l5tw_t84_bd`` / ``l5tw_t68_bd`` / ``l5tw_t53_bd`` (BeamDyn standalone).  Their output paths are redirected to
``logs/l5_twoway/t130/<tag>/`` and ``$SCRATCH/l5_twoway/t130/<tag>/``.

    shell   --tag n20|n30   (job)    participant of the run's own case from the snapshot with flat_cut / box_skin / ring on ONE mesh build: fed field, profiles, static replay (dead / follower)
    bd      --tag n20|n30   (job)    BeamDyn standalone linear / nonlinear on the 0R blade under the mean nodal loads of that field
    decks   --tag n20|n30   (login)  the nine T93b twins of that mesh
    of      --tag .. CASE.. (job)    one OpenFAST fixed-geometry run per case
    analyze --tag n20|n30   (login)  gates, controls, effects of the twins
    table                   (login)  terms, sums, classes under RULE 5 -> result.json, tables.md

Every number is: mesh N20 or N30 of the corrected mesher, estimator ``flat_cut`` (run), D rows in the NODAL definition, reference OpenFAST style 0R.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))

SCRATCH = Path(os.environ.get("SCRATCH", ""))
L5 = REPO / "logs/l5_twoway"
OUT = L5 / "t130"
RUNDIR = SCRATCH / "l5_twoway/t130"
RULE = L5 / "t93/RULE.md"
RULE_SHA256 = "93411299107422d187b2c6364cd79a4d0f62fd201d73315aedcdd4e99f0449ae"  # logs/l5_twoway/t93/rule.sha256
T93_NUMBERS = L5 / "t93/terms_numbers.json"
T128_RESULT = L5 / "t128/result.json"
BLADE_0R = L5 / "t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat"
TAGS = ("n20", "n30")
RUN = {"n20": SCRATCH / "l5_twoway/t126/cut_n20-11800099", "n30": SCRATCH / "l5_twoway/t126/cut_n30-11800097"}
MEANS = {t: L5 / f"t128/cut_{t}/long/means.npz" for t in TAGS}
RIGID = {t: L5 / f"t128/rigid_{t}.json" for t in TAGS}
NODAL = {t: L5 / f"t128/cut_{t}/nodal/table.json" for t in TAGS}
ESTIMATORS = ("flat_cut", "box_skin", "ring")
STATION = {"W1": 0.6, "W2": 0.8, "W3": 0.95}
TWIST_KEY = {"W1": "twist_0.6", "W2": "twist_0.8", "W3": "twist_0.95"}
TWINS = ("none", "flap", "edge", "twist", "axial", "all", "Va", "Vb", "Vab")  # T93b's variants without all_s0 (style 0 is not a column of T128)
EPS_D = 0.2  # pp, L185 (1), RULE 2
CLOSURE_SHOWN_DEG = 1e-3  # RULE 4.2: a row-definition closure is shown if it exceeds 1e-3 deg
NOT_CLASSED = {"W3": "NOT CLASSED (L274)"}


# ---- pure functions (tested in tools/tests is where the sibling tests live; this module's test: tests/tools/test_l5tw_t130_terms.py) ----
def rule_sha256(path: Path = RULE) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def require_rule(path: Path = RULE, expected: str = RULE_SHA256) -> str:
    """Stop (exit 4) unless RULE.md is the hashed pre-set of T93."""
    got = rule_sha256(path)
    if got != expected:
        raise SystemExit(f"RULE.md sha256 {got} differs from the pre-set {expected}: stopping (exit 4)")
    return got


def eps_w(f: float, s: float, u: float) -> float:
    """RULE 2: ``sqrt(f^2 + s^2 + u^2)``; f = T82 floor of the reference, s = |N20 - N30| of the production row, u = uncertainty of the reference column."""
    return math.sqrt(f * f + s * s + u * u)


def station_read(r_m, profile, rr: float, R: float = 120.97) -> float:
    """The W row definition (``l5tw_t5_core.at_rR``): linear interpolation of a strip profile at ``r = rr R`` on the rigid twin's ``r_m``."""
    r = np.asarray(r_m, float)
    if not np.all(np.diff(r) > 0):
        raise ValueError("strip radii must be strictly increasing")
    x = rr * R
    if not (r[0] <= x <= r[-1]):
        raise ValueError(f"r/R {rr} outside the strips")
    return float(np.interp(x, r, np.asarray(profile, float)))


def w_values(prod: float, box: float, bdlin: float, bdnl: float, q0: float) -> list[tuple[str, str, float]]:
    """RULE 4.2: ``g = (production read - box_skin read) [I-read] + (box_skin - BDlin) [U-lin] + (BDlin - BDnl) [F-nl] + (BDnl - q0) [U-clo]`` as ``(name, kind, value)``; the sum is ``prod - q0`` exactly."""
    return [("I-read: production read - box_skin read", "I", prod - box), ("U-lin: box_skin read - BDlin", "U", box - bdlin), ("F-nl: BDlin - BDnl", "F", bdlin - bdnl), ("U-clo: BDnl - q0", "U", bdnl - q0)]


def d_values(rid: str, g: float, dead: float, follow: float, aerodyn: float, q0: float, lever: float | None) -> list[tuple[str, str, float]]:
    """RULE 4.1, order O1, exactly as ``t93_terms.py`` builds it: ``g = I-hand + I-dir + [follower - AeroDyn] + U-def``; for D1 / D2 the follower remainder is F-ax (the nodal lever) plus an unattributed U,
    for D3 it is F-aero (thrust has no lever).  ``lever=None``: F-ax NOT available, the whole follower remainder is U (the row is classed with the term missing)."""
    out = [("I-hand: coupled run - replay of its own mean field", "I", g - (dead - q0)), ("I-dir: ours dead - ours follower (same field)", "I", dead - follow)]
    rem = follow - aerodyn
    if rid in ("D1", "D2"):
        if lever is None:
            out.append(("U: ours follower - AeroDyn (F-ax not separated)", "U", rem))
        else:
            out.append(("F-ax: nodal lever (linear-shell node positions lack the 2nd-order shortening)", "F", lever))
            out.append(("U: ours follower - AeroDyn, minus F-ax", "U", rem - lever))
    else:
        out.append(("F-aero: ours follower - AeroDyn (thrust has no lever, no moment)", "F", rem))
    out.append(("U-def: AeroDyn on OUR field - q0 (deformation seen by AeroDyn)", "U", aerodyn - q0))
    return out


def as_terms(SW, values) -> list:
    """``(name, kind, value)`` -> ``l5tw_t93_swap.Term`` of tier M (every term here is measured by a job on the row's own mesh)."""
    return [SW.Term(n, k, "M", v) for n, k, v in values]


def classify_both(SW, g: float, eps: float, terms, split: bool, f_candidates=()) -> dict:
    """RULE 5 under Reading D (the driver as written) and Reading S (RULE 3 literally: members of cancelling pairs are not counted), both as L213 / L216 carry them."""
    out = {}
    for key, strict in (("D", False), ("S", True)):
        cls, det = SW.classify(g, eps, terms, all_pieces_M_split=split, f_candidates=f_candidates, strict=strict)
        out[key] = {"class": cls, "detail": det}
    big = [t for t in terms if abs(t.value) > eps]
    out["cancelling_pairs"] = [[a.name.split(":")[0], b.name.split(":")[0]] for i, a in enumerate(big) for b in big[i + 1:] if a.value * b.value < 0]
    return out


def t128_row(rows: list, rid: str, tag: str) -> dict:
    """The classed row ``rid`` of ``t128/result.json`` (the NODAL definition for D rows, never the CCBlade diagnostic) for the cut run of ``tag``."""
    hit = [r for r in rows if r["id"] == rid and not r["diagnostic"]]
    if len(hit) != 1:
        raise KeyError(f"{rid}: {len(hit)} non-diagnostic rows in the T128 result")
    r = hit[0]
    if rid.startswith("D") and "nodal" not in r["definition"]:
        raise KeyError(f"{rid}: the non-diagnostic row is not the nodal definition ({r['definition']!r})")
    other = "n30" if tag == "n20" else "n20"
    return {"ours": r["values"][f"cut_{tag}"], "other_mesh": r["values"][f"cut_{other}"], "q0": r["q0_0R"], "u": r["q0_uncertainty"], "g": r["values"][f"cut_{tag}"] - r["q0_0R"], "definition": r["definition"],
            "class_T128": r["class"][f"cut_{tag}"]}


# ---- paths --------------------------------------------------------------------------------------------------------------
def _p(tag: str) -> dict:
    o = OUT / tag
    return {"out": o, "field": o / "field.json", "replay": o / "replay.json", "bd": o / "bd_R.json", "decks": o / "decks.json", "fields": o / "fields.json", "twins": o / "twins.json", "rundir": RUNDIR / tag}


def _j(p) -> dict:
    return json.loads(Path(p).read_text())


def _w(p: Path, doc) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(doc, indent=1, default=float) + "\n")


# ---- step shell (job, snapshot participant) -----------------------------------------------------------------------------
def cmd_shell(a) -> int:
    import l5tw_t68_span as SP

    proof = {m: SP.import_proof(m, a.snap_src) for m in ("aeroelast", "_aeroelast", "aeroelast.solvers.bem.force_projection")}  # FIRST
    import copy

    import yaml
    from aeroelast.cli import run_bem_fsi as cli
    from aeroelast.solvers.bem.fsi_participant import build_from_config

    import l5tw_t58_axial as T58
    import l5tw_t80_reverse_swap as K80

    stamp = K80._stamper()
    p = _p(a.tag)
    run = RUN[a.tag]
    cfg_path = run / "case" / "fluid.yaml"
    cfg = yaml.safe_load(cfg_path.read_text())
    for key in ("config_file", "blade_file"):  # as l5tw_t58_axial.build_participant
        if key in cfg and not Path(cfg[key]).is_absolute():
            cfg[key] = str((cfg_path.parent / cfg[key]).resolve())
    if cfg["bem"].get("twist_estimator") != "flat_cut":
        raise SystemExit(f"the case of {run} does not read flat_cut")
    print("mesh params the code builds:", cfg["mesh"]["generator"]["params"], "env overrides:", {k: v for k, v in os.environ.items() if k.startswith(("V2_BLADE", "GMSH", "MESH"))}, flush=True)
    mesh, viz, ep = cli._build_mesh(cfg, cfg_path)
    stamp(f"mesh built: {len(mesh.nodes)} nodes")
    parts = {}
    for est in (("flat_cut",) if a.replay_only else ESTIMATORS):
        c = copy.deepcopy(cfg)
        c["bem"]["twist_estimator"] = est
        parts[est] = build_from_config(mesh, c, viz_mesh=viz, element_properties=cli._effective_element_properties(c, ep))
        stamp(f"participant {est}: effective {getattr(parts[est], 'twist_estimator_effective', '?')} ({getattr(parts[est], 'twist_estimator_reason', '?')})")
    part = parts["flat_cut"]
    xp = np.asarray(part._ref_coords, float)
    mz = np.load(MEANS[a.tag])
    up0 = mz["U"][T58.match_nodes(xp, mz["X"])]
    sense = float(part._twist_mesh_to_bem)
    if a.replay_only:  # the field of an earlier complete `shell` pass is kept; this pass must feed the same flat_cut field
        stored = _j(p["field"])["strips"]
        fed0 = K80.fed_channels(part, up0)
        worst = max(float(np.abs(np.asarray(fed0[k], float) - np.asarray(stored[k], float)).max()) for k in stored)
        stamp(f"replay-only: fed flat_cut field against the stored field.json, max abs difference {worst:.3e}")
        if worst > 1e-9:
            raise SystemExit("the fed field differs from the stored field.json")
        return _replay(a, K80, T58, part, cfg, run, p, stamp)
    fed = {est: K80.fed_channels(parts[est], up0) for est in ESTIMATORS}
    for est in ("box_skin", "ring"):  # only the twist may differ between the estimators
        for k in ("z", "axial", "flap", "edge"):
            if not np.allclose(fed[est][k], fed["flat_cut"][k], atol=1e-12):
                raise SystemExit(f"channel {k} differs between flat_cut and {est}: not a read-only difference")
    r_ref = np.asarray(part._ref_r, float)
    prof = {est: (np.asarray(fed[est]["tw_ad"], float) / sense).tolist() for est in ESTIMATORS}  # mesh sense, deg
    doc = {"config": {"run": str(run), "means": str(MEANS[a.tag]), "src": proof, "sense_mesh_to_bem": sense, "n_strips": int(len(r_ref)), "nodes_mesh": int(len(mesh.nodes)), "estimator_of_the_field": "flat_cut",
                      "estimators_effective": {e: [str(getattr(parts[e], "twist_estimator_effective", None)), str(getattr(parts[e], "twist_estimator_reason", None))] for e in ESTIMATORS},
                      "note": "increments over the reference of what the participant hands the BEM for the mean field (K80.fed_channels), strips"},
           "strips": {k: np.asarray(v, float).tolist() for k, v in fed["flat_cut"].items()}, "ref_r": r_ref.tolist(), "profiles_mesh_sense_deg": prof,
           "tw_ad_box_skin": np.asarray(fed["box_skin"]["tw_ad"], float).tolist()}
    _w(p["field"], doc)
    stamp(f"wrote {p['field']}")
    if a.no_replay:
        return 0
    return _replay(a, K80, T58, part, cfg, run, p, stamp)


def _replay(a, K80, T58, part, cfg, run, p, stamp) -> int:
    # the static replay of T80b on this field: dead / follower, Mp as produced (the no-Mp cells of T80b are not a term of T93)
    T58.build_participant = lambda _run: (part, cfg)  # the participant already built (same case, same snapshot): no second mesh build
    K80.MPS = ("mp",)
    rep = K80.run_replay(argparse.Namespace(run=run, means=MEANS[a.tag], snap_src=a.snap_src), stamp)
    rep["D"] = {m: K80.d_pp(rep["values"][m]["mp"]["flex"], rep["values"][m]["mp"]["rigid"]) for m in K80.MODES}
    _w(p["replay"], rep)
    stamp(f"wrote {p['replay']}: {rep['D']}")
    return 0


# ---- step bd (job) ------------------------------------------------------------------------------------------------------
def cmd_bd(a) -> int:
    import l5tw_t68_bd as T68
    import l5tw_t84_bd as T84

    p = _p(a.tag)
    T68.FIELD_T64 = MEANS[a.tag]  # the label "t64" of the unchanged tools = the T126 field of this mesh
    rc = T84.cmd_run(argparse.Namespace(blade=BLADE_0R, work=p["rundir"] / "bd_R", out=p["bd"]))
    if rc:
        return rc
    doc = _j(p["bd"])
    doc["t130"] = {"field_labelled_t64": str(MEANS[a.tag]), "blade": str(BLADE_0R), "blade_sha256": hashlib.sha256(BLADE_0R.read_bytes()).hexdigest(), "values": T84.bd_values(doc)}
    _w(p["bd"], doc)
    print(json.dumps(doc["t130"]["values"], indent=1))
    return 0 if doc["gate_A3_load_identity"]["t64"]["pass"] else 6


# ---- step decks (login) -------------------------------------------------------------------------------------------------
def cmd_decks(a) -> int:
    import l5tw_t80_reverse_swap as K80
    import l5tw_t93_swap as SW

    p = _p(a.tag)
    fj = _j(p["field"])
    sense = float(fj["config"]["sense_mesh_to_bem"])
    base = SW.base_field(p["field"])
    strips = {k: np.asarray(v, float) for k, v in fj["strips"].items()}
    prof = fj["profiles_mesh_sense_deg"]
    tw_strips = SW.twist_with_read(strips["tw_ad"], prof["flat_cut"], prof["box_skin"], sense)  # V-a: the production read replaced by the box_skin read
    if not np.allclose(tw_strips, fj["tw_ad_box_skin"], atol=1e-9):
        raise SystemExit("V-a twist differs from what the box_skin participant feeds")
    tw_a = np.asarray(K80.strips_to_ad_field(base["z"], {**strips, "tw_ad": tw_strips})["tw_ad"], float)
    inc = SW.nl_increment(_j(p["bd"]), base["z"], sense, axial=False)  # addendum 3 of T93b
    ref = SW.reference_field(SW.REF_FLEX["A"], SW.style2_twist_residual())
    fields = SW.variant_fields(base, ref, ref, tw_a, inc)  # the all_s0 slot is not built into a deck
    rep = {}
    for name in TWINS:
        info = SW.build_deck(p["rundir"] / name, fields[name])
        rep[name] = {"tip": info, "blade_sha256": SW._sha(p["rundir"] / name / "IEA-15-240-RWT_AeroDyn15_blade.dat"), "field_tip": {k: float(fields[name][k][-1]) for k in SW.CHANNELS}}
        print(a.tag, name, rep[name]["field_tip"])
    _w(p["decks"], rep)
    _w(p["fields"], {k: {c: np.asarray(fields[k][c]).tolist() for c in ("z",) + SW.CHANNELS} for k in TWINS})
    return 0


def cmd_of(a) -> int:
    import l5tw_t80_reverse_swap as K80

    T31 = K80._t31()
    for case in a.cases:
        d = _p(a.tag)["rundir"] / case
        if not (d / "run.fst").exists():
            print(a.tag, case, "no deck")
            return 2
        subprocess.run(["bash", "-c", f"ulimit -t 3600; nice {T31.OPENFAST} run.fst > run.log 2>&1"], cwd=d, check=False)
        tail = (d / "run.log").read_text().strip().splitlines()[-3:] if (d / "run.log").exists() else ["no log"]
        print(a.tag, case, " | ".join(t.strip() for t in tail), flush=True)
    return 0


# ---- step analyze (login) -----------------------------------------------------------------------------------------------
def cmd_analyze(a) -> int:
    import l5tw_t80_reverse_swap as K80
    import l5tw_t93_swap as SW

    p = _p(a.tag)
    rigid = K80.case_data("rigid", SW.T80_RIGID.parent)  # T80's stored rigid twin: the reference geometry, no shell mesh in it
    fields = _j(p["fields"])
    doc = {"tag": a.tag, "runs": {}, "rigid": {"channel": rigid["channel"], "source": str(SW.T80_RIGID)}}
    d1, d3 = {}, {}
    for name in TWINS:
        if not (p["rundir"] / name / "run.out").exists():
            doc["runs"][name] = {"missing": True}
            continue
        flex = K80.case_data(name, p["rundir"])
        rb = K80.build_rebuild(flex, rigid)
        imp = K80.field_imposed_check(flex["orientation_deg"]["Theta"], rigid["orientation_deg"]["Theta"], np.asarray(fields[name]["tw_ad"], float))
        lag = SW.lag_gate(flex)
        gates = {"G-B4'": rb["gate_rebuild"]["pass"], "G-field": bool(imp["max_abs_deg"] <= 0.005), "lag_net": lag["pass"], "window": bool(flex["n_window"] >= 700)}  # the four gates of T93b's analyze
        d1[name], d3[name] = rb["D_channel"]["D1"], rb["D_channel"]["D3"]
        doc["runs"][name] = {"D": rb["D_channel"], "D_rebuilt_force_only": rb["D_rebuilt_force_only_nodal"], "gate_rebuild": rb["gate_rebuild"], "field_imposed": imp, "lag": lag, "gates": gates, "gates_pass": bool(all(gates.values())),
                             "n_window": flex["n_window"], "t_end": flex["t_end"]}
    doc["complete"] = bool(set(TWINS) <= set(d3))
    if doc["complete"]:
        carrier = SW._carrier_d3("A")
        rows = _j(T128_RESULT)["rows"]
        q0 = {r: t128_row(rows, r, a.tag)["q0"] for r in ("D1", "D3")}
        doc["carrier_D_0R"], doc["q0"] = carrier, q0
        doc["control_C1"] = {r: {"delta_twin": d["all"] - carrier[r], "delta_q0": d["all"] - q0[r], "limit": EPS_D, "pass": bool(abs(d["all"] - carrier[r]) <= EPS_D and abs(d["all"] - q0[r]) <= EPS_D) if r == "D3" else None} for r, d in (("D1", d1), ("D3", d3))}
        doc["effects_D3"], doc["effects_D1"] = SW.effects(d3), SW.effects(d1)
        doc["all_gates_pass"] = bool(all(r.get("gates_pass") for r in doc["runs"].values()))
    _w(p["twins"], doc)
    print(json.dumps({k: doc.get(k) for k in ("complete", "all_gates_pass", "control_C1", "effects_D3", "effects_D1")}, indent=1, default=float))
    return 0


# ---- step table (login) -------------------------------------------------------------------------------------------------
def build_tag(tag: str, SW) -> dict:
    """Every term, sum and class of one mesh from that mesh's own products."""
    p = _p(tag)
    rows = _j(T128_RESULT)["rows"]
    t93 = _j(T93_NUMBERS)
    fj, bd, rep, tw, nod = _j(p["field"]), _j(p["bd"]), _j(p["replay"]), _j(p["twins"]), _j(NODAL[tag])
    r_m = _j(RIGID[tag])["r_m"]
    bdv = bd["t130"]["values"]
    out = {"tag": tag, "run": str(RUN[tag]), "W": {}, "D": {}}
    for w, rr in STATION.items():
        row = t128_row(rows, w, tag)
        reads = {e: station_read(r_m, fj["profiles_mesh_sense_deg"][e], rr) for e in ESTIMATORS}
        f = t93["eps"][w]["f"]
        s = abs(row["ours"] - row["other_mesh"])
        eps = eps_w(f, s, row["u"])
        vals = w_values(row["ours"], reads["box_skin"], bdv[TWIST_KEY[w]]["BDlin"], bdv[TWIST_KEY[w]]["BDnl"], row["q0"])
        terms = as_terms(SW, vals)
        resid = sum(t.value for t in terms) - row["g"]
        closure = reads["flat_cut"] - row["ours"]
        rec = {"g": row["g"], "ours": row["ours"], "q0": row["q0"], "eps": {"f": f, "f_variant": t93["eps"][w]["who"], "s": s, "u": row["u"], "eps": eps}, "terms": [t.as_dict() for t in terms], "sum_residual": resid,
               "station_reads_on_mean_field": reads, "row_definition_closure_deg": closure, "closure_shown": bool(abs(closure) > CLOSURE_SHOWN_DEG), "BDlin": bdv[TWIST_KEY[w]]["BDlin"], "BDnl": bdv[TWIST_KEY[w]]["BDnl"],
               "class_T128": row["class_T128"]}
        cl = classify_both(SW, row["g"], eps, terms, split=True, f_candidates=[])
        if w in NOT_CLASSED:
            rec["class"] = NOT_CLASSED[w]
            rec["rule5_if_it_were_classed"] = cl
        else:
            rec["class"] = cl
        # beside: the box_skin read AS the row (not the row definition): eps with the box read's own mesh step is filled by the caller (needs both meshes)
        rec["box_row"] = {"g": reads["box_skin"] - row["q0"], "terms": [t.as_dict() for t in terms if t.kind != "I"]}
        out["W"][w] = rec
    ad = tw["runs"]["none"]["D"]
    lev = nod["lever"]["effect_on_D1_D2"]["effect_pp"]
    guard = {"strip_identity_max_rel": nod["lever"]["flex_snapshot_means"]["gate_strip_torque_max_rel"], "pass_recorded_1e-6": nod["lever"]["flex_snapshot_means"]["gate_strip_torque_pass"],
             "pass_preset_1e-9": nod["lever"]["flex_snapshot_means"]["gate_strip_torque_preset_pass"]}
    for rid in ("D1", "D2", "D3"):
        row = t128_row(rows, rid, tag)
        dead, foll = rep["D"]["dead"][rid], rep["D"]["follow"][rid]
        a_ = ad[rid]
        rec = {"g": row["g"], "ours": row["ours"], "q0": row["q0"], "replay_dead": dead, "replay_follow": foll, "AeroDyn_same_field": a_, "eps": EPS_D, "class_T128": row["class_T128"]}
        variants = {"as_recorded": lev if rid != "D3" else None}
        if rid != "D3":
            rec["F_ax_guard_T128"] = guard
            variants["F_ax_missing"] = None
        rec["by_reading"] = {}
        for key, lv in variants.items():
            if rid == "D3" and key != "as_recorded":
                continue
            terms = as_terms(SW, d_values(rid, row["g"], dead, foll, a_, row["q0"], lv))
            rec["by_reading"][key] = {"terms": [t.as_dict() for t in terms], "sum_residual": sum(t.value for t in terms) - row["g"],
                                      "class": classify_both(SW, row["g"], EPS_D, terms, split=False, f_candidates=["F-nl and F-ax channel effects (not separated by reading)"])}
        out["D"][rid] = rec
    # D3 with the measured split of the twins (T93b's d3_terms / reading), and the same construction for D1 (T93b did not class D1: shown, labelled)
    for rid, eff_key in (("D3", "effects_D3"), ("D1", "effects_D1")):
        rec = out["D"][rid]
        d = {k: tw["runs"][k]["D"][rid] for k in TWINS}
        base = {t["name"].split(":")[0]: t["value"] for t in rec["by_reading"]["as_recorded"]["terms"]}
        if rid == "D3":
            stored = {"g": rec["g"], "i_hand": base["I-hand"], "i_dir": base["I-dir"], "f_aero": base["F-aero"], "q0": rec["q0"]}
            rd = SW.reading(d, stored, EPS_D)
            rec["measured_split"] = {"reading": rd, "sum_residual": sum(t["value"] for t in rd["terms_list"]) - rec["g"]}
        else:
            rec["measured_split"] = {"note": "T93b did not class D1 with the twin split (L213 (k)); the twin effects on D1 are listed, no class is issued from them",
                                     "t_read": d["none"] - d["Va"], "t_Fnl": d["none"] - d["Vb"], "U_inst": d["all"] - rec["q0"], "U_rest": (d["none"] - d["all"]) - (d["none"] - d["Va"]) - (d["none"] - d["Vb"])}
        rec["twin_effects_pp"] = tw[eff_key]
    out["controls"] = {"C1": tw["control_C1"], "twin_gates_pass": tw["all_gates_pass"], "twin_gates": {k: v["gates"] for k, v in tw["runs"].items()}, "bd_gate_A3": bd["gate_A3_load_identity"]["t64"]["pass"],
                       "estimators_effective": fj["config"]["estimators_effective"]}
    return out


def _f(x, nd=4):
    return "n/a" if x is None else f"{x:+.{nd}f}"


def render(doc: dict) -> str:
    L = ["# L5 T130 tables (generated by `tools/l5tw_t130_terms.py table`; RULE of T93 unchanged, sha256 " + doc["rule_sha256"][:16] + "...)", "",
         "Every number: corrected mesher (f7f18809), run read with `flat_cut`, reference OpenFAST style 0R; D rows NODAL (torque / thrust at X + U); N20 = cut_n20-11800099, N30 = cut_n30-11800097. Each column uses only its own mesh's products.", ""]
    for w in STATION:
        L += [f"## {w} (deg, mesh sense, r/R {STATION[w]})", "", "| item | N20 | N30 |", "|---|---|---|"]
        a, b = doc["n20"]["W"][w], doc["n30"]["W"][w]
        L.append(f"| g = ours - q0 | {_f(a['g'])} | {_f(b['g'])} |")
        for i, t in enumerate(a["terms"]):
            L.append(f"| {t['name']} [{t['kind']}, M] | {_f(t['value'])} ({100 * t['value'] / a['g']:+.0f} %) | {_f(b['terms'][i]['value'])} ({100 * b['terms'][i]['value'] / b['g']:+.0f} %) |")
        L.append(f"| sum - g | {a['sum_residual']:+.1e} | {b['sum_residual']:+.1e} |")
        L.append(f"| eps (f {a['eps']['f']:.4f} [{a['eps']['f_variant']}], s, u) | {a['eps']['eps']:.4f} (s {a['eps']['s']:.4f}) | {b['eps']['eps']:.4f} (s {b['eps']['s']:.4f}) |")
        L.append(f"| row-definition closure: flat_cut on the mean field - T128 row | {a['row_definition_closure_deg']:+.5f} | {b['row_definition_closure_deg']:+.5f} |")
        L.append(f"| reads on the mean field: flat_cut / box_skin / ring | {_f(a['station_reads_on_mean_field']['flat_cut'])} / {_f(a['station_reads_on_mean_field']['box_skin'])} / {_f(a['station_reads_on_mean_field']['ring'])} | "
                 f"{_f(b['station_reads_on_mean_field']['flat_cut'])} / {_f(b['station_reads_on_mean_field']['box_skin'])} / {_f(b['station_reads_on_mean_field']['ring'])} |")
        L.append(f"| BDlin / BDnl (0R blade, that mesh's loads) | {_f(a['BDlin'])} / {_f(a['BDnl'])} | {_f(b['BDlin'])} / {_f(b['BDnl'])} |")
        if w in NOT_CLASSED:
            L.append(f"| class | {a['class']} | {b['class']} |")
            L.append(f"| (what RULE 5 would return, Reading D / S; NOT a class) | {a['rule5_if_it_were_classed']['D']['class']} / {a['rule5_if_it_were_classed']['S']['class']} | {b['rule5_if_it_were_classed']['D']['class']} / {b['rule5_if_it_were_classed']['S']['class']} |")
        else:
            for key in ("D", "S"):
                L.append(f"| class, Reading {key} | **{a['class'][key]['class']}** (c_same {_f(a['class'][key]['detail'].get('c_same'))}, share {100 * a['class'][key]['detail'].get('share', float('nan')):.0f} %) | "
                         f"**{b['class'][key]['class']}** (c_same {_f(b['class'][key]['detail'].get('c_same'))}, share {100 * b['class'][key]['detail'].get('share', float('nan')):.0f} %) |")
            L.append(f"| cancelling pairs (each member > eps) | {a['class']['cancelling_pairs']} | {b['class']['cancelling_pairs']} |")
        L.append(f"| beside, box_skin read AS the row: g; eps; RULE 5 D / S | {_f(a['box_row']['g'])}; {a['box_row']['eps']:.4f}; {a['box_row']['class']['D']['class']} / {a['box_row']['class']['S']['class']} | "
                 f"{_f(b['box_row']['g'])}; {b['box_row']['eps']:.4f}; {b['box_row']['class']['D']['class']} / {b['box_row']['class']['S']['class']} |")
        L.append("")
    for rid in ("D1", "D2", "D3"):
        a, b = doc["n20"]["D"][rid], doc["n30"]["D"][rid]
        L += [f"## {rid} nodal (pp of rigid), by reading (RULE 4.1, order O1)", "", "| item | N20 | N30 |", "|---|---|---|", f"| g = ours - q0 | {_f(a['g'])} | {_f(b['g'])} |",
              (f"| ours (run) / replay dead / replay follower / AeroDyn on our field / q0 | {_f(a['ours'])} / {_f(a['replay_dead'])} / {_f(a['replay_follow'])} / {_f(a['AeroDyn_same_field'])} / {_f(a['q0'])} | "
               f"{_f(b['ours'])} / {_f(b['replay_dead'])} / {_f(b['replay_follow'])} / {_f(b['AeroDyn_same_field'])} / {_f(b['q0'])} |")]
        for key in a["by_reading"]:
            ta, tb = a["by_reading"][key], b["by_reading"][key]
            L.append(f"| *variant: F-ax {key}* | | |")
            for i, t in enumerate(ta["terms"]):
                L.append(f"| {t['name']} [{t['kind']}, M] | {_f(t['value'])} | {_f(tb['terms'][i]['value'])} |")
            L.append(f"| sum - g | {ta['sum_residual']:+.1e} | {tb['sum_residual']:+.1e} |")
            for k in ("D", "S"):
                L.append(f"| class, Reading {k} | **{ta['class'][k]['class']}** | **{tb['class'][k]['class']}** |")
            L.append(f"| cancelling pairs (each member > 0.2 pp) | {ta['class']['cancelling_pairs']} | {tb['class']['cancelling_pairs']} |")
        if rid != "D3":
            L.append(f"| F-ax guard of T128 (strip identity, recorded limit 1e-6) | {a['F_ax_guard_T128']['strip_identity_max_rel']:.3e} pass {a['F_ax_guard_T128']['pass_recorded_1e-6']} | {b['F_ax_guard_T128']['strip_identity_max_rel']:.3e} pass {b['F_ax_guard_T128']['pass_recorded_1e-6']} |")
        L.append("")
        if "twin_effects_pp" in a:
            L += [f"### {rid}: AeroDyn twins on our field with one channel replaced (variant minus none, pp of rigid, AeroDyn's channels)", "", "| variant | N20 | N30 |", "|---|---|---|"]
            for k in a["twin_effects_pp"]:
                L.append(f"| {k} | {_f(a['twin_effects_pp'][k])} | {_f(b['twin_effects_pp'][k])} |")
            L.append("")
            if rid == "D3":
                L += ["### D3 with the measured split (T93b's term table)", "", "| term | N20 | N30 |", "|---|---|---|"]
                ra, rb = a["measured_split"]["reading"], b["measured_split"]["reading"]
                for i, t in enumerate(ra["terms_list"]):
                    L.append(f"| {t['name']} [{t['kind']}, M] | {_f(t['value'])} | {_f(rb['terms_list'][i]['value'])} |")
                L.append(f"| pair net (I-read + F-nl) | {_f(ra['pair_net'])} | {_f(rb['pair_net'])} |")
                L.append(f"| sum - g | {a['measured_split']['sum_residual']:+.1e} | {b['measured_split']['sum_residual']:+.1e} |")
                for k in ("D", "S"):
                    L.append(f"| class, Reading {k} | **{ra[k]['class']}** (c_same {_f(ra[k]['detail'].get('c_same'))}) | **{rb[k]['class']}** (c_same {_f(rb[k]['detail'].get('c_same'))}) |")
            else:
                ma, mb = a["measured_split"], b["measured_split"]
                L += ["### D1: the same construction (NOT classed from it: T93b did not class D1)", "", "| term | N20 | N30 |", "|---|---|---|"]
                for k in ("t_read", "t_Fnl", "U_inst", "U_rest"):
                    L.append(f"| {k} | {_f(ma[k])} | {_f(mb[k])} |")
            L.append("")
    L += ["## Controls and gates", "", "| item | N20 | N30 |", "|---|---|---|"]
    a, b = doc["n20"]["controls"], doc["n30"]["controls"]
    L.append(f"| C1 (T93b's control, D3): `all` - carrier / `all` - q0 (limit 0.2 pp each) | {_f(a['C1']['D3']['delta_twin'])} / {_f(a['C1']['D3']['delta_q0'])} pass {a['C1']['D3']['pass']} | {_f(b['C1']['D3']['delta_twin'])} / {_f(b['C1']['D3']['delta_q0'])} pass {b['C1']['D3']['pass']} |")
    L.append(f"| the same two differences for D1 (informative: T93b did not gate D1) | {_f(a['C1']['D1']['delta_twin'])} / {_f(a['C1']['D1']['delta_q0'])} | {_f(b['C1']['D1']['delta_twin'])} / {_f(b['C1']['D1']['delta_q0'])} |")
    L.append(f"| the four gates of every twin | {a['twin_gates_pass']} | {b['twin_gates_pass']} |")
    L.append(f"| BeamDyn load identity G-A3 | {a['bd_gate_A3']} | {b['bd_gate_A3']} |")
    L.append("| `twist_estimator_effective` of the three participants | not an attribute of the snapshot 137b3dff (added by T127); the fallbacks are the WARNING lines of `<tag>/shell.log` | same |")
    return "\n".join(L) + "\n"


def cmd_table(a) -> int:
    import l5tw_t93_swap as SW

    sha = require_rule()
    doc = {"rule_sha256": sha, "task": "T130", "reference": "OpenFAST BeamDyn style 0R", "estimator": "flat_cut", "mesher": "gmsh chord-scaled, corrected trailing-edge fill f7f18809", "definition_D": "nodal at X + U"}
    for tag in TAGS:
        doc[tag] = build_tag(tag, SW)
    # beside: the box_skin read as the row; its eps uses the box read's own N20 - N30 step (as T93's W_BOXROW)
    for w in STATION:
        s_box = abs(doc["n20"]["W"][w]["station_reads_on_mean_field"]["box_skin"] - doc["n30"]["W"][w]["station_reads_on_mean_field"]["box_skin"])
        for tag in TAGS:
            rec = doc[tag]["W"][w]
            eps = eps_w(rec["eps"]["f"], s_box, rec["eps"]["u"])
            terms = [SW.Term(t["name"], t["kind"], t["tier"], t["value"]) for t in rec["box_row"]["terms"]]
            rec["box_row"].update(eps=eps, s=s_box, **{"class": classify_both(SW, rec["box_row"]["g"], eps, terms, split=True, f_candidates=[])})
    _w(OUT / "result.json", doc)
    (OUT / "tables.md").write_text(render(doc))
    print((OUT / "tables.md").read_text())
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sh = sub.add_parser("shell")
    sh.add_argument("--tag", choices=TAGS, required=True)
    sh.add_argument("--snap-src", required=True)
    sh.add_argument("--no-replay", action="store_true")
    sh.add_argument("--replay-only", action="store_true", help="flat_cut participant and replay only; field.json of an earlier pass is checked, not rewritten")
    for name in ("bd", "decks", "analyze"):
        s = sub.add_parser(name)
        s.add_argument("--tag", choices=TAGS, required=True)
    of = sub.add_parser("of")
    of.add_argument("--tag", choices=TAGS, required=True)
    of.add_argument("cases", nargs="+", choices=TWINS)
    sub.add_parser("table")
    a = ap.parse_args(argv)
    require_rule()
    return {"shell": cmd_shell, "bd": cmd_bd, "decks": cmd_decks, "of": cmd_of, "analyze": cmd_analyze, "table": cmd_table}[a.cmd](a)


if __name__ == "__main__":
    raise SystemExit(main())
