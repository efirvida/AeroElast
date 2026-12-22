"""L5 T93b (odd/tasks/l5-two-way.md T93; pre-set ``logs/l5_twoway/t93/b/README.md`` + ``README_addendum1.md``): the T80-type AeroDyn run on OUR field with one channel of the deformation replaced.

AeroDyn (OpenFAST v5.0.0 fixed-geometry twin, ModCoupling 1, DT 0.01, the T80 recipe: this module IMPORTS ``l5tw_t80_reverse_swap`` / ``l5tw_t31_openfast_twin`` / ``l5tw_t5d_defs`` and edits none of them) on

    none   our field (the T80 flexible twin)                           flap / edge / twist / axial   that channel = the reference's (OpenFAST's own flexible run)
    all    all four channels = the reference                           all_s0   the same with the style-0 reference
    Va     twist = ours + sense x (box_skin read - ring read)          Vb       ours + (BDnl - BDlin) on the four channels (ring-read twist)
    Vab    box_skin-read twist + the (BDnl - BDlin) increment

    scripts/aeroenv.sh python tools/l5tw_t93_swap.py decks            # $SCRATCH/l5_twoway/t93b/<id>/ + logs/l5_twoway/t93/b/{decks,fields}.json   (login node, seconds, no OpenFAST)
    sbatch scripts/slurm/l5_t93_run.sbatch                            # one OpenFAST run per id
    scripts/aeroenv.sh python tools/l5tw_t93_swap.py analyze          # gates, controls, effects, D3 terms, the class under Reading D and Reading S -> logs/l5_twoway/t93/b/result.json

RULE 5 of ``logs/l5_twoway/t93/RULE.md`` is ``classify`` (``strict`` = Reading S of the addendum: members of cancelling pairs are not counted).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t4_shape as S  # noqa: E402
import l5tw_t44_steady_twin as T44  # noqa: E402
import l5tw_t80_reverse_swap as K80  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
SCRATCH = Path(os.environ.get("SCRATCH", ""))
OFD = SCRATCH / "l5_twoway"
RUNDIR = OFD / "t93b"
OUT = REPO / "logs/l5_twoway/t93/b"
T80_FIELD = REPO / "logs/l5_twoway/t80/field.json"
T80_REBUILD = REPO / "logs/l5_twoway/t80/rebuild.json"
T80_RIGID = OFD / "t80/rigid"
T83_READS = REPO / "logs/l5_twoway/t83/reads_n20.json"
BD_R = REPO / "logs/l5_twoway/t92/bd_R.json"
NUMBERS = REPO / "logs/l5_twoway/t93/terms_numbers.json"
CLOSING = REPO / "logs/l5_twoway/t92/closing_table.json"
REF_FLEX = {"A": OFD / "t92/runs/flex_dt00125/flex/run.out", "B": OFD / "t84/style0/ref_dt00125/flex/run.out"}
REF_RIGID = {"A": OFD / "t92/runs/rig_dt00125/rigid/run.out", "B": OFD / "t44/ref_dt00125/rigid/run.out"}

CHANNELS = ("flap", "edge", "axial", "tw_ad")
VARIANTS = ("none", "flap", "edge", "twist", "axial", "all", "Va", "Vb", "Vab", "all_s0")
CHANNEL_RUNS = {"flap": ("flap",), "edge": ("edge",), "twist": ("tw_ad",), "axial": ("axial",)}
EPS_D = 0.2  # pp, L185 (1)
LAMBDA_NET_LIMIT = K80.LAMBDA_VANISHES
BAND = 0.5  # the +-50 % window of the pre-set: tier G


# ---- fields on the AeroDyn nodes -------------------------------------------------------------------------------------
def _pin_root(f: dict, names) -> None:
    root = np.isclose(f["z"], 0.0)
    for k in names:
        f[k] = np.array(f[k], float)
        f[k][root] = 0.0


def _copy(f: dict) -> dict:
    return {"z": np.array(f["z"], float), **{k: np.array(f[k], float) for k in CHANNELS}}


def replace_channels(base: dict, ref: dict, names) -> dict:
    """``base`` with the channels ``names`` (subset of CHANNELS) taken from ``ref``; a copy; the root node of a replaced channel is pinned to 0 (BeamDyn refuses a first key point that is not 0, T80)."""
    bad = [n for n in names if n not in CHANNELS]
    if bad:
        raise ValueError(f"unknown channel(s) {bad}; known {CHANNELS}")
    if not np.allclose(base["z"], ref["z"], atol=1e-9):
        raise ValueError("the reference nodes differ from the base nodes")
    out = _copy(base)
    for n in names:
        out[n] = np.array(ref[n], float)
    _pin_root(out, names)
    return out


def twist_from_rdzr(z, zq, rdzr_deg, flap, resid=None) -> np.ndarray:
    """BEM-sense twist of a reference run that has no ``Theta`` output (addendum 2): ``-RDzr`` of the BeamDyn nodes (T31 ``tw_rd``) divided by cos(atan(d flap / dz)) (the ring-plane factor of T41 / T68), plus ``resid`` (the measured
    residual ``(Theta - BlTwist) - that`` of the style-2 reference, ``style2_twist_residual``; 0 if None)."""
    z = np.asarray(z, float)
    tw = -np.asarray(S.shape_at(np.asarray(zq, float), rdzr_deg, z), float) / np.cos(np.arctan(np.gradient(np.asarray(flap, float), z)))
    return tw + (0.0 if resid is None else np.asarray(resid, float))


def style2_twist_residual() -> np.ndarray:
    """``(Theta - BlTwist) - (-RDzr / cos(flap slope))`` on the AeroDyn nodes for the stored style-2 OpenFAST run that DOES carry ``Theta`` (T31 ``field()``)."""
    T31 = K80._t31()
    f = T31.field()
    return np.asarray(f["tw_ad"], float) - twist_from_rdzr(f["z"], f["zq"], f["of"]["bd"]["rdzr_deg"], f["flap"])


def reference_field_from_means(of: dict, tw_resid=None) -> dict:
    """The reference field from ``means_minimal`` / ``l5tw_t5d_defs.of_means`` (T31 ``field()``): flap, edge from the BeamDyn node means on ``z_qp`` -> AeroDyn nodes by ``shape_at``; axial = ``inextensible_axial``;
    ``tw_ad = Theta - BlTwist`` when the run has ``Theta``, else ``twist_from_rdzr`` (addendum 2); root 0."""
    z = np.asarray(of["ad"]["BlSpn"], float)
    zq = np.asarray(of["z_qp"], float)
    flap = S.shape_at(zq, of["bd"]["flap"], z)
    edge = S.shape_at(zq, of["bd"]["edge"], z)
    ax = S.inextensible_axial(z, np.asarray(of["ad"]["BlCrvAC"], float), flap, edge)
    if "Theta" in of["ad"]:
        tw = np.asarray(of["ad"]["Theta"], float) - np.asarray(of["ad"]["BlTwist"], float)
    else:
        tw = twist_from_rdzr(z, zq, of["bd"]["rdzr_deg"], flap, tw_resid)
    f = {"z": z, "flap": flap, "edge": edge, "axial": np.asarray(ax, float), "tw_ad": tw}
    _pin_root(f, CHANNELS)
    return f


def means_minimal(run_out: Path) -> dict:
    """``l5tw_t5d_defs.of_means`` without the AeroDyn node channels (the q0 / T92 / T84 runs do not carry ``Mm`` / ``Theta`` / ...): window means of the BeamDyn node flap / edge / RDzr and the static AeroDyn blade columns."""
    import l5tw_t5d_defs as D

    names, d = S.read_fast_out(Path(run_out))
    ix = {k: i for i, k in enumerate(names)}
    m = D.C5.rev_mask(d[:, 0], 60.0, D.T_REV, 0)
    mean = lambda n: float(d[m, ix[n]].mean())  # noqa: E731
    kp, _, _ = D.T4.kp_rows(D.BD_MAIN.read_text())
    z_qp = S.arc_to_z(kp[:, 0], kp[:, 2], D.T4.qp_arcs())
    bl = np.array([[float(v) for v in ln.split()[:6]] for ln in D.AD_BLADE.read_text().splitlines()[6:56]])
    return {"z_qp": z_qp.tolist(), "n_samples": int(m.sum()),
            "bd": {"flap": [mean(f"B1N{k:03d}_TDxr") for k in range(1, 52)], "edge": [mean(f"B1N{k:03d}_TDyr") for k in range(1, 52)], "rdzr_deg": [float(D.C5.wm_angle_deg(mean(f"B1N{k:03d}_RDzr"))) for k in range(1, 52)]},
            "ad": {"BlSpn": bl[:, 0].tolist(), "BlCrvAC": bl[:, 1].tolist(), "BlSwpAC": bl[:, 2].tolist(), "BlTwist": bl[:, 4].tolist()}}


def reference_field(run_out: Path, tw_resid=None) -> dict:
    return reference_field_from_means(means_minimal(run_out), tw_resid)


def twist_with_read(tw_ad, single, box, sense: float) -> np.ndarray:
    """Ours' BEM-sense twist with the ring read replaced by the box_skin read of the same field: ``tw_ad + sense x (box - single)`` (``sense`` = mesh -> BEM, -1)."""
    tw_ad, single, box = (np.asarray(x, float) for x in (tw_ad, single, box))
    if not (tw_ad.shape == single.shape == box.shape):
        raise ValueError("twist, ring read and box read must have the same shape")
    return tw_ad + sense * (box - single)


def nl_increment(doc: dict, z_ad, sense: float, axial: bool = True) -> dict:
    """(BDnl - BDlin) of ``bd_R.json`` on the AeroDyn nodes: flap, edge, axial as they are, the twist ``rdzr`` increment in the BEM sense (``sense`` x); root 0.  ``axial=False`` sets the axial increment to 0 (addendum 3: our field
    already carries the second-order shortening, the participant's ``r_def``)."""
    zb = np.asarray(doc["z"], float)
    nl, lin = doc["cases"]["t64_all_nl"]["profile"], doc["cases"]["t64_all_lin"]["profile"]
    z_ad = np.asarray(z_ad, float)
    out = {"z": z_ad}
    for key, src, mult in (("flap", "flap", 1.0), ("edge", "edge", 1.0), ("axial", "axial", 1.0), ("tw_ad", "rdzr", sense)):
        d = np.asarray(nl[src], float) - np.asarray(lin[src], float)
        out[key] = mult * np.asarray(S.shape_at(zb, d, z_ad), float)
    if not axial:
        out["axial"] = np.zeros_like(z_ad)
    _pin_root(out, CHANNELS)
    return out


def variant_fields(base: dict, ref: dict, ref_s0: dict, tw_a, inc: dict) -> dict:
    """The ten fields (addendum 1 section 1).  ``tw_a`` = twist with the read swapped (nodes); ``inc`` = the beam increment (nodes)."""
    v = {"none": _copy(base)}
    for name, chs in CHANNEL_RUNS.items():
        v[name] = replace_channels(base, ref, chs)
    v["all"] = replace_channels(base, ref, CHANNELS)
    va = _copy(base)
    va["tw_ad"] = np.array(tw_a, float)
    _pin_root(va, ("tw_ad",))
    v["Va"] = va
    for name, tw in (("Vb", base["tw_ad"]), ("Vab", np.asarray(tw_a, float))):
        f = _copy(base)
        f["tw_ad"] = np.array(tw, float)
        for k in CHANNELS:
            f[k] = f[k] + np.asarray(inc[k], float)
        _pin_root(f, CHANNELS)
        v[name] = f
    v["all_s0"] = replace_channels(base, ref_s0, CHANNELS)
    return {k: v[k] for k in VARIANTS}


def base_field(field_json: Path = T80_FIELD) -> dict:
    """Our field on the AeroDyn nodes, exactly as T80's ``decks`` builds it."""
    T31 = K80._t31()
    nodes = K80.ad_blade_nodes((T31.COMMON / "IEA-15-240-RWT_AeroDyn15_blade.dat").read_text())
    strips = {k: np.asarray(v, float) for k, v in json.load(open(field_json))["strips"].items()}
    return {"z": nodes["z"], **{k: v for k, v in K80.strips_to_ad_field(nodes["z"], strips).items() if k != "z"}}


def build_deck(d: Path, field: dict) -> dict:
    """The T80 deck of one flexible twin written to ``d`` (the body of T80's ``cmd_decks`` for the case ``flex``, with ``field``)."""
    T31 = K80._t31()
    d.mkdir(parents=True, exist_ok=True)
    blade_src = (T31.COMMON / "IEA-15-240-RWT_AeroDyn15_blade.dat").read_text()
    f = {k: np.asarray(v, float) for k, v in field.items()}
    txt, info = T31.ad_blade_text(blade_src, f, 1, 1, "ad", 1)
    (d / "IEA-15-240-RWT_AeroDyn15_blade.dat").write_text(txt)
    (d / "BeamDyn.dat").write_text(T31.bd_main_text((T31.RIGID / "BeamDyn.dat").read_text(), f, 1, 1, 1))
    for fn, src in (("IEA-15-240-RWT_BeamDyn_blade.dat", T31.RIGID), ("ElastoDyn.dat", T31.RIGID), ("AeroDyn15.dat", None), ("run.fst", T31.RIGID)):
        t = (T31.AD_FLEX_DECK if src is None else src / fn).read_text().replace("../common/", f"{T31.COMMON}/")
        if fn == "AeroDyn15.dat":
            t = t.replace(f"{T31.COMMON}/IEA-15-240-RWT_AeroDyn15_blade.dat", "IEA-15-240-RWT_AeroDyn15_blade.dat")
            t = K80.add_node_outputs(t, K80.NODE_CHANNELS)
        if fn == "run.fst":
            t = re.sub(r'"ES10\.3E2"(\s+OutFmt)', r'"ES14.6E3"\1', t)
            for key, val in (("ModCoupling", "1"), ("TStart", f"{K80.T_START_OUT}")):
                t = T44.set_switch(t, key, val)
        (d / fn).write_text(t)
    return {k: float(v) for k, v in info.items()}


# ---- numbers: effects, controls, gates -------------------------------------------------------------------------------
def effects(d3: dict) -> dict:
    """Variant minus none (pp), the channel-sum minus ``all`` (additivity) and V-ab minus (V-a + V-b)."""
    e = {k: d3[k] - d3["none"] for k in d3 if k != "none"}
    e["additivity"] = (e["flap"] + e["edge"] + e["twist"] + e["axial"]) - e["all"]
    e["additivity_ab"] = e["Vab"] - (e["Va"] + e["Vb"])
    return e


def controls(d3: dict, none_t80: float, q0: dict, carrier: dict, tol_pp: float = EPS_D, c0_tol: float = 1e-3) -> dict:
    """C0: ``none`` reproduces T80's stored D3; C1 / C1': ``all`` / ``all_s0`` against the own carrier run (``delta_twin``) and against q0 (``delta_q0``), both within ``tol_pp``."""
    c0 = {"diff": d3["none"] - none_t80, "limit": c0_tol}
    c0["pass"] = bool(abs(c0["diff"]) <= c0_tol)
    out = {"C0": c0}
    for key, col, run in (("C1", "A", "all"), ("C1p", "B", "all_s0")):
        dt, dq = d3[run] - carrier[col], d3[run] - q0[col]
        out[key] = {"delta_twin": dt, "delta_q0": dq, "carrier": carrier[col], "q0": q0[col], "limit": tol_pp, "diff": dq, "pass": bool(round(abs(dt), 9) <= tol_pp and round(abs(dq), 9) <= tol_pp)}
    return out


def lag_gate(case: dict) -> dict:
    """Addendum / README 4: the NET lag statistic of T80 section 5.2 (``|lambda_net| < 0.05``), not the raw ratio, is the gate."""
    k = case["lag_posthoc_kinematic"]
    return {"lambda_net": k["lambda_net"], "lambda_raw": k["lambda_raw"], "pass": bool(abs(k["lambda_net"]) < LAMBDA_NET_LIMIT)}


# ---- RULE 5 ------------------------------------------------------------------------------------------------------------
class Term:
    def __init__(self, name, kind, tier, value):
        self.name, self.kind, self.tier, self.value = name, kind, tier, float(value)

    def as_dict(self):
        return {"name": self.name, "kind": self.kind, "tier": self.tier, "value": self.value}


def classify(g: float, eps: float, terms, all_pieces_M_split: bool = True, f_candidates=(), strict: bool = False):
    """RULE.md section 5 (``t93_terms.classify``).  ``strict`` = Reading S of the addendum: tier-M terms that belong to a cancelling pair (opposite signs, both above eps) are not counted in c nor in i*."""
    d = {}
    if abs(g) <= eps:
        return "BELOW RESOLUTION", d
    big = [t for t in terms if t.tier == "M" and abs(t.value) > eps]
    members = {id(a) for i, a in enumerate(big) for b in big[i + 1:] if a.value * b.value < 0} | {id(b) for i, a in enumerate(big) for b in big[i + 1:] if a.value * b.value < 0}
    use = [t for t in terms if not (strict and id(t) in members)]
    c = sum(t.value for t in use if t.kind == "F" and t.tier == "M")
    c_same = c if c * g > 0 else 0.0
    istar = max([abs(t.value) for t in use if t.kind == "I" and t.tier == "M" and t.value * g > 0 and abs(t.value) > eps] or [0.0])
    hidden = [t for t in use if t.kind != "F" and t.tier == "M" and abs(t.value) > eps]
    big_f = [t for t in use if t.kind == "F" and t.tier == "M" and abs(t.value) > eps]
    cancel_f = any(a.value * b.value < 0 for i, a in enumerate(big_f) for b in big_f[i + 1:])
    d.update(c=c, c_same=c_same, istar=istar, hidden=[t.name for t in hidden], cancelling_F=cancel_f, remainder=g - c_same, excluded=[t.name for t in terms if strict and id(t) in members],
             share=(c_same / g if g else float("nan")))
    if c * g > 0 and abs(g - c) <= eps and not hidden and not cancel_f:
        return "FORMULATION LIMIT", d
    if istar > 0 and istar >= abs(c_same):
        return "OPEN DEFECT (implementation)", d
    if abs(c_same) > eps:
        return "PARTLY", d
    if not any(t.kind == "F" for t in use) and all_pieces_M_split and not f_candidates and abs(g - c_same) > eps:
        return "OPEN DEFECT (remainder)", d
    if (not all_pieces_M_split) or f_candidates:
        return "NOT DECIDABLE FROM STORED DATA", d
    return "UNCLASSED (no clause of RULE section 5 fits as written)", d


def d3_terms(d: dict, stored: dict) -> list:
    """The D3 term table of column A with the measured split (README 6, addendum 5): t_read = D3(none) - D3(Va); t_Fnl = D3(none) - D3(Vb); U-inst = D3(all) - q0; U-rest = [D3(none) - D3(all)] - t_read - t_Fnl."""
    t_read, t_fnl = d["none"] - d["Va"], d["none"] - d["Vb"]
    return [Term("I-hand: coupled run - replay of its own mean field", "I", "M", stored["i_hand"]),
            Term("I-dir: ours dead - ours follower (same field)", "I", "M", stored["i_dir"]),
            Term("F-aero: ours follower - AeroDyn (thrust)", "F", "M", stored["f_aero"]),
            Term("F-nl: the nonlinearity the shell lacks, in AeroDyn's frame (V-b)", "F", "M", t_fnl),
            Term("I-read: ring read of the panel, in AeroDyn's frame (V-a)", "I", "M", t_read),
            Term("U-inst: D3(all) - q0 (instrument + field construction + DT)", "U", "M", d["all"] - stored["q0"]),
            Term("U-rest: the part of the deformation term neither member explains", "U", "M", (d["none"] - d["all"]) - t_read - t_fnl)]


def reading(d: dict, stored: dict, eps: float = EPS_D) -> dict:
    """The class of D3 under Reading D (the driver as written) and Reading S (RULE 3 literally), README 7 / addendum 4."""
    terms = d3_terms(d, stored)
    byname = {t.name.split(":")[0]: t.value for t in terms}
    split = bool(abs(byname["U-rest"]) <= eps and abs(byname["U-inst"]) <= eps)
    out = {"pair_net": byname["I-read"] + byname["F-nl"], "terms_list": [t.as_dict() for t in terms]}
    for key, strict in (("D", False), ("S", True)):
        cls, det = classify(stored["g"], eps, terms, all_pieces_M_split=split, f_candidates=(), strict=strict)
        out[key] = {"class": cls, "detail": det, "terms": byname}
    return out


def predictions(numbers: dict) -> dict:
    """README section 5 from ``terms_numbers.json``: -kappa x (our chain's contribution of the channel), kappa = AeroDyn-seen / our-chain deformation term (style 2, per D row); band = +-50 % (tier G)."""
    chain = numbers["chain"]["A"]
    k = {"D1": numbers["O2"]["D1"]["ad_def_O1"] / numbers["O2"]["D1"]["structure"], "D3": numbers["O2"]["D3"]["ad_def_O1"] / numbers["O2"]["D3"]["structure"]}
    rows = {"flap": ("F1",), "edge": ("E1",), "twist": ("W1", "W2", "W3"), "axial": ("axial",)}
    p = {}
    for name, rr in rows.items():
        p[name] = {dd: -k[dd] * sum(x[dd] for x in chain if x["row"] in rr) for dd in ("D1", "D3")}
    p["all"] = {dd: -k[dd] * sum(x[dd] for x in chain) for dd in ("D1", "D3")}
    sums = numbers["chain_sums"]
    p["Va"] = {"D1": -k["D1"] * sums["I_D1"], "D3": -k["D3"] * sums["I_D3"]}
    p["Vb"] = {"D1": -k["D1"] * sums["F_D1"], "D3": -k["D3"] * sums["F_D3"]}
    p["Vab"] = {dd: p["Va"][dd] + p["Vb"][dd] for dd in ("D1", "D3")}
    for name in ("flap", "twist", "Va", "Vb"):
        v = p[name]["D3"]
        p[name]["band_D3"] = sorted([v * (1 - BAND), v * (1 + BAND)])
    p["kappa"] = k
    return p


# ---- commands ---------------------------------------------------------------------------------------------------------
def _sha(p: Path) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def cmd_decks(a) -> int:
    base = base_field()
    fj = json.load(open(T80_FIELD))
    sense = float(fj["config"]["sense_mesh_to_bem"])
    strips = {k: np.asarray(v, float) for k, v in fj["strips"].items()}
    t83 = json.load(open(T83_READS))
    if not np.allclose(np.asarray(t83["ref_r"], float) - K80.HUB, strips["z"], atol=1e-6):
        raise SystemExit("T83 strips differ from the T80 field strips")
    prof = t83["profiles"]["stored"]
    tw_strips = twist_with_read(strips["tw_ad"], prof["single"], prof["box_skin"], sense)
    tw_a = np.asarray(K80.strips_to_ad_field(base["z"], {**strips, "tw_ad": tw_strips})["tw_ad"], float)
    inc = nl_increment(json.load(open(BD_R)), base["z"], sense, axial=False)  # addendum 3
    resid = style2_twist_residual()
    ref = {c: reference_field(REF_FLEX[c], resid) for c in ("A", "B")}
    fields = variant_fields(base, ref["A"], ref["B"], tw_a, inc)
    OUT.mkdir(parents=True, exist_ok=True)
    rep = {}
    for name, f in fields.items():
        info = build_deck(RUNDIR / name, f)
        rep[name] = {"tip": info, "blade_sha256": _sha(RUNDIR / name / "IEA-15-240-RWT_AeroDyn15_blade.dat"), "field_tip": {k: float(f[k][-1]) for k in CHANNELS}}
        print(name, rep[name]["field_tip"])
    rep["_t80_flex_blade_sha256"] = _sha(OFD / "t80/flex/IEA-15-240-RWT_AeroDyn15_blade.dat")
    rep["_none_equals_t80"] = rep["none"]["blade_sha256"] == rep["_t80_flex_blade_sha256"]
    (OUT / "decks.json").write_text(json.dumps(rep, indent=1) + "\n")
    (OUT / "fields.json").write_text(json.dumps({k: {c: np.asarray(v[c]).tolist() for c in ("z",) + CHANNELS} for k, v in fields.items()}, indent=1) + "\n")
    print("none deck blade == T80 flex blade:", rep["_none_equals_t80"])
    return 0 if rep["_none_equals_t80"] else 3


def cmd_run(a) -> int:
    T31 = K80._t31()
    for case in a.cases:
        d = RUNDIR / case
        subprocess.run(["bash", "-c", f"ulimit -t 3600; nice {T31.OPENFAST} run.fst > run.log 2>&1"], cwd=d, check=False)
        tail = (d / "run.log").read_text().strip().splitlines()[-3:] if (d / "run.log").exists() else ["no log"]
        print(case, " | ".join(t.strip() for t in tail))
    return 0


def _carrier_d3(col: str) -> dict:
    flex, rigid = K80.reference_channels(REF_FLEX[col]), K80.reference_channels(REF_RIGID[col])
    return K80.d_pp(flex, rigid)


def cmd_analyze(a) -> int:
    rigid = K80.case_data("rigid", T80_RIGID.parent)
    fields = json.load(open(OUT / "fields.json"))
    doc = {"runs": {}, "rigid": {"channel": rigid["channel"]}}
    d1, d3 = {}, {}
    for name in VARIANTS:
        if not (RUNDIR / name / "run.out").exists():
            doc["runs"][name] = {"missing": True}
            continue
        flex = K80.case_data(name, RUNDIR)
        rb = K80.build_rebuild(flex, rigid)
        tw = np.asarray(fields[name]["tw_ad"], float)
        imp = K80.field_imposed_check(flex["orientation_deg"]["Theta"], rigid["orientation_deg"]["Theta"], tw)
        lag = lag_gate(flex)
        gates = {"G-B4'": rb["gate_rebuild"]["pass"], "G-field": bool(imp["max_abs_deg"] <= 0.005), "lag_net": lag["pass"], "window": bool(flex["n_window"] >= 700)}
        d1[name], d3[name] = rb["D_channel"]["D1"], rb["D_channel"]["D3"]
        doc["runs"][name] = {"D": rb["D_channel"], "D_rebuilt_force_only": rb["D_rebuilt_force_only_nodal"], "values": rb["values"]["channel"]["flex"], "gate_rebuild": rb["gate_rebuild"], "field_imposed": imp, "lag": lag, "gates": gates,
                             "gates_pass": bool(all(gates.values())), "steady": flex["steady"], "n_window": flex["n_window"], "t_end": flex["t_end"]}
    close = json.load(open(CLOSING))["rows"]
    q0 = {}
    for r in close:
        if r["id"] == "D3" and r["definition"].startswith("nodal"):
            q0 = {"A": r["q0"]["style0R"], "B": r["q0"]["style0"]}
        if r["id"] == "D1" and r["definition"].startswith("nodal"):
            q01 = {"A": r["q0"]["style0R"], "B": r["q0"]["style0"]}
    carrier = {c: _carrier_d3(c) for c in ("A", "B")}
    doc["carrier_D"] = carrier
    doc["q0"] = {"D3": q0, "D1": q01}
    if set(VARIANTS) <= set(d3):
        none_t80 = json.load(open(T80_REBUILD))["D_channel"]["D3"]
        doc["controls"] = controls(d3, none_t80, q0, {c: carrier[c]["D3"] for c in carrier})
        doc["controls_D1"] = {"none_vs_t80": d1["none"] - json.load(open(T80_REBUILD))["D_channel"]["D1"], "all_vs_q0": d1["all"] - q01["A"], "all_vs_carrier": d1["all"] - carrier["A"]["D1"]}
        doc["effects_D3"], doc["effects_D1"] = effects(d3), effects(d1)
        n = json.load(open(NUMBERS))
        doc["predictions"] = predictions(n)
        terms = {t["name"].split(":")[0]: t["value"] for t in n["D"]["D3-A"]["terms"]}
        stored = {"g": n["D"]["D3-A"]["g"], "i_hand": terms["I-hand"], "i_dir": terms["I-dir"], "f_aero": terms["F-aero"], "q0": q0["A"]}
        doc["reading"] = reading(d3, stored)
        doc["g_identity_residual"] = sum(t["value"] for t in doc["reading"]["terms_list"]) - stored["g"]
        doc["all_gates_pass"] = bool(all(r.get("gates_pass") for r in doc["runs"].values()))
    (OUT / "result.json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    print(json.dumps({k: doc.get(k) for k in ("controls", "effects_D3", "reading", "g_identity_residual", "all_gates_pass")}, indent=1, default=float)[:6000])
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("decks")
    rn = sub.add_parser("run")
    rn.add_argument("cases", nargs="+", choices=VARIANTS)
    sub.add_parser("analyze")
    a = ap.parse_args(argv)
    return {"decks": cmd_decks, "run": cmd_run, "analyze": cmd_analyze}[a.cmd](a)


if __name__ == "__main__":
    raise SystemExit(main())
