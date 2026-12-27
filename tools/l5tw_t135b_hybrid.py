"""L5 T135b (odd/tasks/l5-two-way.md T135, S27, L309, L310; pre-set ``logs/l5_twoway/t135/t135b/README.md``): FIXED-FIELD ESTIMATE of how much D3 moves if the BEM is fed the box rotation on one side of a switch radius.

No hybrid estimator exists in the code. Here a hybrid TWIST PROFILE (``flat_cut`` on one side of a switch radius, ``box_skin`` on the other, linear blend) is imposed on the fixed flap / edge / axial mean
field of the T126 ``cut`` runs in a fixed-geometry OpenFAST / AeroDyn twin (the T132 ``none`` twin with only ``BlTwist`` changed). No structural feedback.

    predict               (login)  the written predictions from STORED products only (T132's linear kernel on the profile differences) -> predictions.json, before the pre-set is hashed
    profiles              (login)  the two reads and their difference along the span, thrust-weighted means inboard / outboard of 0.7 R -> profiles.json (no job)
    decks   --tag n20|n30 CASE...  (login)  the twin decks
    of      --tag .. CASE (job)    one OpenFAST twin
    analyze --tag ..      (login)  gates, D rows and channel values of the twins, the stored ``none`` (flat_cut) and ``Va`` (box_skin) twins re-read
    compact --tag ..      (login)  gzip the analysed ``run.out`` of this task's twins (scratch quota)
    table                 (login)  shifts, implied gaps, additivity, predictions HIT / MISS -> result.json, tables.md

Every number: corrected mesher f7f18809, runs cut_n20-11800099 / cut_n30-11800097 (mean fields ``logs/l5_twoway/t128/cut_n*/long/means.npz`` through the stored T130 products), snapshot 137b3dff,
reference OpenFAST BeamDyn style 0R; twin D rows in AeroDyn's channels (D3 like-for-like with the nodal gap, D1 not: L301). Imports the T132 / T93 / T80 tools and edits none.
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import shutil
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
SCRATCH = Path(os.environ.get("SCRATCH", ""))
L5 = REPO / "logs/l5_twoway"
OUT = L5 / "t135/t135b"
RUNDIR = SCRATCH / "l5_twoway/t135b"  # NOT $SCRATCH/l5_twoway/t135 (the parent's coupled runs)
TAGS = ("n20", "n30")
EPS_D = 0.2  # pp, L185 (1): the resolution of the D rows; no tolerance of this task
HUB = 3.97
R_ROTOR = 120.97
SPLIT = 0.70
HALF = 0.05
#: accepted nodal D3 gap to OpenFAST 0R (T128; pp), each mesh its own
GAP_D3 = {"n20": 1.636, "n30": 1.673}
#: name -> switch radius (r/R), half width of the linear blend, read used INBOARD of the switch
CASES = {
    "H06": {"switch": 0.60, "half": HALF, "inboard": "cut"},
    "H07": {"switch": 0.70, "half": HALF, "inboard": "cut"},
    "H08": {"switch": 0.80, "half": HALF, "inboard": "cut"},
    "I07": {"switch": 0.70, "half": HALF, "inboard": "box"},
    "H07s": {"switch": 0.70, "half": 0.0, "inboard": "cut"},
    "I07s": {"switch": 0.70, "half": 0.0, "inboard": "box"},
}
PRIMARY = ("H06", "H07", "H08", "I07")
STORED = {"cut": "none", "box": "Va"}  # the stored T130 twins that carry the pure reads


# ---- pure arithmetic ----------------------------------------------------------------------------------------------------
def span_fraction(z) -> np.ndarray:
    """r/R of AeroDyn blade nodes given their span coordinate from the blade root."""
    return (np.asarray(z, float) + HUB) / R_ROTOR


def cut_weight(x, switch: float, half: float = HALF) -> np.ndarray:
    """Weight of the read used inboard: 1 for x <= switch - half, 0 for x >= switch + half, linear between; ``half = 0`` is the step with the switch radius itself inboard."""
    if half < 0.0:
        raise ValueError("the half width of the blend is negative")
    x = np.asarray(x, float)
    if half == 0.0:
        return np.where(x <= switch, 1.0, 0.0)
    return np.clip((switch + half - x) / (2.0 * half), 0.0, 1.0)


def hybrid(cut, box, x, switch: float, half: float = HALF, inboard: str = "cut") -> np.ndarray:
    """The hybrid twist profile: ``inboard`` read inside the switch radius, the other read outside, blended by ``cut_weight``."""
    cut, box, x = (np.asarray(v, float) for v in (cut, box, x))
    if not cut.shape == box.shape == x.shape:
        raise ValueError("cut, box and x differ in shape")
    if inboard not in ("cut", "box"):
        raise ValueError(f"unknown inboard read {inboard!r}")
    inner, outer = (cut, box) if inboard == "cut" else (box, cut)
    w = cut_weight(x, switch, half)
    return np.where(w == 1.0, inner, np.where(w == 0.0, outer, outer + w * (inner - outer)))


def shifts(d: dict, base: str = "none") -> dict:
    """D of every twin minus D of the ``flat_cut`` twin, pp."""
    return {k: v - d[base] for k, v in d.items() if k != base}


def implied_gap(gap: float, shift: float) -> float:
    """The gap to OpenFAST 0R the shift would give if added to the accepted nodal gap."""
    return gap + shift


def additivity(shift_outboard: float, shift_inboard: float, shift_full: float) -> dict:
    """shift(box outboard only) + shift(box inboard only) against the whole-span box shift; the residual is the non-additive part."""
    s = shift_outboard + shift_inboard
    return {
        "sum": s,
        "full": shift_full,
        "residual": s - shift_full,
        "within_resolution": bool(abs(s - shift_full) <= EPS_D),
    }


def judge(predicted: float, measured: float, eps: float = EPS_D) -> dict:
    miss = measured - predicted
    return {
        "predicted": predicted,
        "measured": measured,
        "miss": miss,
        "verdict": "HIT" if abs(miss) <= eps else "MISS",
    }


def weighted_means(z, d, f, x, split: float = SPLIT) -> dict:
    """Mean of ``d`` weighted by (trapezoid span weight) x (thrust per unit span ``f``): over the nodes with x <= split, over the others, and over all."""
    z, d, f, x = (np.asarray(v, float) for v in (z, d, f, x))
    w = np.zeros_like(z)
    w[1:] += 0.5 * np.diff(z)
    w[:-1] += 0.5 * np.diff(z)
    w = w * f
    inb = x <= split
    return {
        "inboard": float(np.sum(w[inb] * d[inb]) / np.sum(w[inb])),
        "outboard": float(np.sum(w[~inb] * d[~inb]) / np.sum(w[~inb])),
        "all": float(np.sum(w * d) / np.sum(w)),
        "weight_share_outboard": float(np.sum(w[~inb]) / np.sum(w)),
        "weighted_integral_inboard": float(np.sum(w[inb] * d[inb])),
        "weighted_integral_outboard": float(np.sum(w[~inb] * d[~inb])),
    }


# ---- stored products (T130 / T132; nothing is re-run) -------------------------------------------------------------------
def _j(p):
    return json.loads(Path(p).read_text())


def _w(p: Path, doc) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(doc, indent=1, default=float) + "\n")


def case_profiles(st: dict) -> dict:
    """The hybrid twist profiles on the AeroDyn nodes (BEM sense, deg) from the two stored reads of one mesh; ``st`` = ``l5tw_t132_d3.stored(tag)``."""
    x = span_fraction(st["z"])
    cut, box = st["tw"][STORED["cut"]], st["tw"][STORED["box"]]
    return {n: hybrid(cut, box, x, c["switch"], c["half"], c["inboard"]) for n, c in CASES.items()}


def kernels(st: dict) -> dict:
    """T132's linear kernel (``predict_tag``: least squares on the stored Va and Vc twins against ``none``), per D row."""
    import l5tw_t132_d3 as K

    z, base = st["z"], st["tw"]["none"]
    return {
        row: K.fit_linear_kernel(
            z,
            [st["tw"][k] - base for k in ("Va", "Vc")],
            [st["D"][row][k] - st["D"][row]["none"] for k in ("Va", "Vc")],
        )
        for row in ("D3", "D1")
    }


def predict_tag(tag: str) -> dict:
    import l5tw_t132_d3 as K

    st = K.stored(tag)
    z, cut = st["z"], st["tw"]["none"]
    P, kern = case_profiles(st), kernels(st)
    t132 = _j(K.OUT / "predictions.json")[tag]["M1"]
    out = {
        "kernel": {r: kern[r].tolist() for r in kern},
        "kernel_equals_t132_predictions_json": {
            r: float(np.abs(kern[r] - np.asarray(t132[r]["linear_kernel"])).max()) for r in kern
        },
        "kernel_miss_on_stored_twist_twin_pp": {
            r: t132[r]["linear_kernel_miss_on_twist_twin"] for r in kern
        },
        "stored_full_box_minus_cut": {
            r: st["D"][r]["Va"] - st["D"][r]["none"] for r in ("D3", "D1")
        },
        "cases": {},
    }
    for n, prof in P.items():
        dp = prof - cut
        out["cases"][n] = {
            **CASES[n],
            "max_abs_dtwist_deg": float(np.abs(dp).max()),
            "shift_pred": {r: K.apply_linear_kernel(z, kern[r], dp) for r in kern},
        }
    for h, i in (("H07", "I07"), ("H07s", "I07s")):
        out[f"additivity_pred_{h}_{i}"] = {
            r: additivity(
                out["cases"][h]["shift_pred"][r],
                out["cases"][i]["shift_pred"][r],
                out["stored_full_box_minus_cut"][r],
            )
            for r in kern
        }
    return out


def cmd_predict(a) -> int:
    doc = {t: predict_tag(t) for t in TAGS}
    _w(OUT / "predictions.json", doc)
    for t in TAGS:
        d = doc[t]
        print(
            t,
            "kernel D3",
            np.round(d["kernel"]["D3"], 5).tolist(),
            "= T132's to",
            d["kernel_equals_t132_predictions_json"]["D3"],
            "full box - cut D3 / D1",
            {r: round(v, 3) for r, v in d["stored_full_box_minus_cut"].items()},
        )
        for n, c in d["cases"].items():
            print(
                "  ",
                n,
                {r: round(v, 3) for r, v in c["shift_pred"].items()},
                "implied D3 gap",
                round(implied_gap(GAP_D3[t], c["shift_pred"]["D3"]), 3),
            )
        print("   additivity (kernel)", round(d["additivity_pred_H07_I07"]["D3"]["residual"], 6))
    return 0


# ---- profiles (login; stored mean-field reads and the stored rigid twin only) -------------------------------------------
STATIONS = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95, 1.0)


def rigid_thrust_per_span(z) -> np.ndarray:
    """Thrust per unit span of the stored rigid twin on its AeroDyn nodes (N/m): node channel ``Fxp`` (x of the rotor-plane system = the shaft), mean over the last whole revolution and the three blades."""
    import l5tw_t4_shape as S
    import l5tw_t80_reverse_swap as K80
    import l5tw_t93_swap as SW

    d = SW.T80_RIGID
    nodes = K80.ad_blade_nodes((d / "IEA-15-240-RWT_AeroDyn15_blade.dat").read_text())
    if np.abs(np.asarray(nodes["z"], float) - np.asarray(z, float)).max() > 1e-9:
        raise SystemExit("the rigid twin's AeroDyn nodes are not the nodes of the stored fields")
    names, data = S.read_fast_out(d / "run.out")
    win = K80.last_rev_mask(data[:, names.index("Time")])
    fx = K80.node_channel(names, data, "Fxp", K80.BLADES, len(nodes["z"]))
    return fx[win].mean(axis=(0, 1))


def profiles_tag(tag: str, fx) -> dict:
    import l5tw_t132_d3 as K

    st = K.stored(tag)
    z, sense = st["z"], st["sense"]
    x = span_fraction(z)
    zs = st["ref_r"] - HUB  # strip centres, span coordinate
    cut_s, box_s = st["strip"]["flat_cut"], st["strip"]["box_skin"]
    rows = []
    for rr in STATIONS:
        c, b = K.station(zs, cut_s, rr), K.station(zs, box_s, rr)
        rows.append({"r_over_R": rr, "flat_cut": c, "box_skin": b, "box_minus_cut": b - c})
    d_ad = sense * (st["tw"][STORED["box"]] - st["tw"][STORED["cut"]])  # mesh sense, AeroDyn nodes
    return {
        "sense_mesh_to_bem": sense,
        "stations_strip_profiles_mesh_sense_deg": rows,
        "ad_nodes": {
            "r_over_R": x.tolist(),
            "box_minus_cut_mesh_sense_deg": d_ad.tolist(),
            "rigid_thrust_per_span_N_per_m": np.asarray(fx).tolist(),
        },
        "thrust_weighted_mean_box_minus_cut_mesh_sense_deg": weighted_means(z, d_ad, fx, x, SPLIT),
        "plain_span_mean_box_minus_cut_mesh_sense_deg": weighted_means(
            z, d_ad, np.ones_like(z), x, SPLIT
        ),
        "nodes_inboard": int((x <= SPLIT).sum()),
        "nodes_outboard": int((x > SPLIT).sum()),
    }


def cmd_profiles(a) -> int:
    import l5tw_t132_d3 as K

    fx = rigid_thrust_per_span(K.stored("n20")["z"])
    doc = {t: profiles_tag(t, fx) for t in TAGS}
    _w(OUT / "profiles.json", doc)
    for t in TAGS:
        d = doc[t]
        print(t, "r/R: flat_cut  box_skin  box - cut (deg, mesh sense, strip profiles)")
        for r in d["stations_strip_profiles_mesh_sense_deg"]:
            print(
                f"   {r['r_over_R']:.2f}  {r['flat_cut']:+.4f}  {r['box_skin']:+.4f}  {r['box_minus_cut']:+.4f}"
            )
        m = d["thrust_weighted_mean_box_minus_cut_mesh_sense_deg"]
        print(
            f"   thrust-weighted mean of box - cut: inboard {m['inboard']:+.4f}, outboard {m['outboard']:+.4f}, all {m['all']:+.4f} deg; outboard weight share {m['weight_share_outboard']:.3f}"
        )
    return 0


# ---- twins: decks (login), runs (job), analysis (login); appended after the pre-set hash (README section 9) -------------
DECK_FILES = (
    "BeamDyn.dat",
    "ElastoDyn.dat",
    "AeroDyn15.dat",
    "run.fst",
    "IEA-15-240-RWT_BeamDyn_blade.dat",
)


def _p(tag: str) -> dict:
    o = OUT / tag
    return {
        "out": o,
        "fields": o / "fields.json",
        "decks": o / "decks.json",
        "twins": o / "twins.json",
        "rundir": RUNDIR / tag,
    }


def cmd_decks(a) -> int:
    import l5tw_t93_swap as SW
    import l5tw_t132_d3 as K

    p, st = _p(a.tag), K.stored(a.tag)
    z, x = st["z"], span_fraction(st["z"])
    cut, box = st["tw"][STORED["cut"]], st["tw"][STORED["box"]]
    P = case_profiles(st)
    old_f = _j(p["fields"]) if p["fields"].exists() else {}
    old_d = _j(p["decks"]) if p["decks"].exists() else {}
    none_dir = SCRATCH / "l5_twoway/t130" / a.tag / "none"
    for name in a.cases:
        c = CASES[name]
        f = SW._copy(st["base"])
        f["tw_ad"] = np.array(P[name], float)
        f["tw_ad"][np.isclose(z, 0.0)] = 0.0
        inner, outer = (cut, box) if c["inboard"] == "cut" else (box, cut)
        lo, hi = x <= c["switch"] - c["half"], x >= c["switch"] + c["half"]
        if c["half"] == 0.0:
            hi = x > c["switch"]
        chk = {
            "inboard_read_max_abs_deg": float(np.abs(f["tw_ad"][lo] - inner[lo]).max()),
            "outboard_read_max_abs_deg": float(np.abs(f["tw_ad"][hi] - outer[hi]).max()),
            "nodes_in_blend": int((~lo & ~hi).sum()),
        }
        info = SW.build_deck(p["rundir"] / name, f)
        same = {
            fn: bool((p["rundir"] / name / fn).read_bytes() == (none_dir / fn).read_bytes())
            for fn in DECK_FILES
        }
        old_d[name] = {
            **c,
            "tip": info,
            "blade_sha256": SW._sha(p["rundir"] / name / "IEA-15-240-RWT_AeroDyn15_blade.dat"),
            "other_files_byte_equal_to_stored_none": same,
            "profile_check": chk,
        }
        old_f[name] = {
            k: np.asarray(f[k]).tolist() for k in ("z", "flap", "edge", "axial", "tw_ad")
        }
        print(a.tag, name, "other files equal to `none`:", all(same.values()), chk)
    _w(p["fields"], old_f)
    _w(p["decks"], old_d)
    return 0


def cmd_of(a) -> int:
    import l5tw_t132_d3 as K

    K.RUNDIR = (
        RUNDIR  # T132's run step on this task's run directory (its `_p` reads the module global)
    )
    return K.cmd_of(a)


def _run_out(d: Path, tmp: Path) -> Path:
    """The directory to read a twin from: ``d`` itself, or a temporary copy with ``run.out`` gunzipped when only ``run.out.gz`` is left."""
    if (d / "run.out").exists():
        return d
    t = tmp / d.parent.name / d.name
    t.mkdir(parents=True, exist_ok=True)
    for fn in ("IEA-15-240-RWT_AeroDyn15_blade.dat", "ElastoDyn.dat"):
        shutil.copy(d / fn, t / fn)
    with gzip.open(d / "run.out.gz", "rb") as src, open(t / "run.out", "wb") as dst:
        shutil.copyfileobj(src, dst)
    return t


def _twin(name: str, rundir: Path, rigid, tw_field, tmp: Path) -> dict:
    """As ``l5tw_t132_d3._twin`` (the four gates of T130's analysis, unchanged), plus the twin's channel values."""
    import l5tw_t80_reverse_swap as K80
    import l5tw_t93_swap as SW

    d = _run_out(rundir / name, tmp)
    flex = K80.case_data(d.name, d.parent)
    rb = K80.build_rebuild(flex, rigid)
    imp = K80.field_imposed_check(
        flex["orientation_deg"]["Theta"],
        rigid["orientation_deg"]["Theta"],
        np.asarray(tw_field, float),
    )
    lag = SW.lag_gate(flex)
    gates = {
        "G-B4'": rb["gate_rebuild"]["pass"],
        "G-field": bool(imp["max_abs_deg"] <= 0.005),
        "lag_net": lag["pass"],
        "window": bool(flex["n_window"] >= 700),
    }
    return {
        "D": rb["D_channel"],
        "channel": flex["channel"],
        "imposed_max_abs_deg": imp["max_abs_deg"],
        "lag_net": lag["lambda_net"],
        "gates": gates,
        "gates_pass": bool(all(gates.values())),
        "n_window": flex["n_window"],
    }


def cmd_analyze(a) -> int:
    import l5tw_t80_reverse_swap as K80
    import l5tw_t93_swap as SW
    import l5tw_t132_d3 as K

    p = _p(a.tag)
    tmp = Path(os.environ.get("TMPDIR", SCRATCH / "tmp/l5_t135b")) / "reread"
    rigid = K80.case_data("rigid", SW.T80_RIGID.parent)
    fields = _j(p["fields"])
    old = _j(p["twins"]) if p["twins"].exists() else {"runs": {}}
    doc = {
        "tag": a.tag,
        "rigid_source": str(SW.T80_RIGID),
        "rigid_channel": rigid["channel"],
        "runs": {},
    }
    for name in fields:
        d = p["rundir"] / name
        if (d / "run.out").exists() or (d / "run.out.gz").exists():
            if (
                not (d / "run.out").exists()
                and name in old["runs"]
                and "D" in old["runs"][name]
                and not a.reread
            ):
                doc["runs"][name] = old["runs"][name]  # analysed before it was gzipped
            else:
                doc["runs"][name] = _twin(name, p["rundir"], rigid, fields[name]["tw_ad"], tmp)
        else:
            doc["runs"][name] = {"missing": True}
    st_fields, st_twins = _j(K.T130 / a.tag / "fields.json"), _j(K.T130 / a.tag / "twins.json")
    doc["stored"] = {}
    for name in STORED.values():
        r = _twin(name, SCRATCH / "l5_twoway/t130" / a.tag, rigid, st_fields[name]["tw_ad"], tmp)
        r["reread_minus_stored_D"] = {
            k: r["D"][k] - st_twins["runs"][name]["D"][k] for k in ("D1", "D3")
        }
        doc["stored"][name] = r
    shutil.rmtree(tmp, ignore_errors=True)
    _w(p["twins"], doc)
    for grp in ("stored", "runs"):
        for n, r in doc[grp].items():
            print(
                a.tag,
                n,
                {k: round(v, 4) for k, v in r["D"].items() if k != "D2"} if "D" in r else "missing",
                "gates",
                r.get("gates_pass"),
                r.get("reread_minus_stored_D", ""),
            )
    return 0


def cmd_compact(a) -> int:
    """gzip the ``run.out`` of this task's twins that are already analysed with all gates read (never the stored T130 / T132 runs)."""
    p = _p(a.tag)
    runs = _j(p["twins"])["runs"]
    for name, r in runs.items():
        f = p["rundir"] / name / "run.out"
        if "D" not in r or not f.exists():
            continue
        with (
            open(f, "rb") as src,
            gzip.open(f.with_suffix(".out.gz"), "wb", compresslevel=6) as dst,
        ):
            shutil.copyfileobj(src, dst)
        size = f.stat().st_size
        f.unlink()
        print(
            a.tag,
            name,
            f"run.out {size / 1e6:.0f} MB -> gz {f.with_suffix('.out.gz').stat().st_size / 1e6:.0f} MB",
        )
    return 0


# ---- table (login) ------------------------------------------------------------------------------------------------------
def build_tag(tag: str, pred: dict) -> dict:
    tw = _j(_p(tag)["twins"])
    runs = {STORED["cut"]: tw["stored"][STORED["cut"]], STORED["box"]: tw["stored"][STORED["box"]]}
    listed_failed = []
    for n, r in tw["runs"].items():
        if "D" not in r:
            continue
        if r["gates_pass"]:
            runs[n] = r
        else:
            listed_failed.append({"twin": n, "gates": r["gates"]})
    rig = tw["rigid_channel"]
    base = runs["none"]
    rows = {}
    for n, r in runs.items():
        row = {
            "D3": r["D"]["D3"],
            "D1": r["D"]["D1"],
            "thrust_MN": r["channel"]["thrust"] / 1e6,
            "power_MW": r["channel"]["power"] / 1e6,
        }
        row["shift_D3"] = row["D3"] - base["D"]["D3"]
        row["shift_D1"] = row["D1"] - base["D"]["D1"]
        row["shift_thrust_pct_of_cut"] = 100.0 * (
            r["channel"]["thrust"] / base["channel"]["thrust"] - 1.0
        )
        row["shift_power_pct_of_cut"] = 100.0 * (
            r["channel"]["power"] / base["channel"]["power"] - 1.0
        )
        row["implied_gap_D3"] = implied_gap(GAP_D3[tag], row["shift_D3"])
        if n in CASES:
            row["prediction_D3"] = judge(pred["cases"][n]["shift_pred"]["D3"], row["shift_D3"])
            row["prediction_D1_information"] = pred["cases"][n]["shift_pred"]["D1"]
        rows[n] = row
    out = {
        "rows": rows,
        "accepted_nodal_gap_D3": GAP_D3[tag],
        "rigid_channel": {"thrust_MN": rig["thrust"] / 1e6, "power_MW": rig["power"] / 1e6},
        "control_reread_minus_stored_D": {
            n: tw["stored"][n]["reread_minus_stored_D"] for n in STORED.values()
        },
        "twins_failing_a_gate": listed_failed,
        "additivity": {},
        "blend_sensitivity": {},
    }
    for h, i in (("H07", "I07"), ("H07s", "I07s")):
        if h in rows and i in rows:
            out["additivity"][f"{h}+{i}"] = {
                r: additivity(
                    rows[h][f"shift_{r}"], rows[i][f"shift_{r}"], rows["Va"][f"shift_{r}"]
                )
                for r in ("D3", "D1")
            }
    for b, s in (("H07", "H07s"), ("I07", "I07s")):
        if b in rows and s in rows:
            out["blend_sensitivity"][f"{s}-{b}"] = {
                "D3": rows[s]["D3"] - rows[b]["D3"],
                "predicted_D3": pred["cases"][s]["shift_pred"]["D3"]
                - pred["cases"][b]["shift_pred"]["D3"],
            }
    if "H07" in rows and "I07" in rows:
        out["statement"] = {
            "outboard_of_0.7R_pp": rows["H07"]["shift_D3"],
            "inboard_of_0.7R_pp": rows["I07"]["shift_D3"],
            "whole_span_pp": rows["Va"]["shift_D3"],
            "residual_pp": out["additivity"]["H07+I07"]["D3"]["residual"],
        }
    return out


def _f(v, nd=3) -> str:
    return f"{v:+.{nd}f}"


def render(doc: dict) -> str:
    names = [STORED["cut"], *CASES, STORED["box"]]
    label = {"none": "`none` = all `flat_cut` (stored)", "Va": "`Va` = all `box_skin` (stored)"}
    L = [
        "# T135b tables: FIXED-FIELD ESTIMATE (fixed-geometry AeroDyn twins; no structural feedback)",
        "",
        "N20 / N30; D3, D1 = AeroDyn channel, pp of the stored rigid twin (D3 like-for-like with the nodal gap, D1 not: L301);",
        "shift = twin - `flat_cut` twin; implied gap = accepted nodal D3 gap (+1.636 / +1.673 pp, T128, against OpenFAST 0R) + shift.",
        "",
        "| twin | D3 | D3 shift | implied D3 gap | predicted shift | miss | verdict | D1 | D1 shift | thrust, MN (shift, %) | power, MW (shift, %) |",
        "|---|---|---|---|---|---|---|---|---|---|---|",
    ]

    def pair(n, fn, sep=" / "):
        return sep.join(fn(doc[t]["rows"][n]) if n in doc[t]["rows"] else "not run" for t in TAGS)

    for n in names:
        if not any(n in doc[t]["rows"] for t in TAGS):
            L.append(f"| {n} | not run | | | | | | | | | |")
            continue
        pj = "prediction_D3"
        L.append(
            f"| {label.get(n, n)} | {pair(n, lambda r: _f(r['D3'], 4))} | {pair(n, lambda r: _f(r['shift_D3']))} | {pair(n, lambda r: _f(r['implied_gap_D3']))} | "
            + (
                f"{pair(n, lambda r: _f(r[pj]['predicted']))} | {pair(n, lambda r: _f(r[pj]['miss']))} | {pair(n, lambda r: r[pj]['verdict'])}"
                if n in CASES
                else "- | - | -"
            )
            + f" | {pair(n, lambda r: _f(r['D1'], 4))} | {pair(n, lambda r: _f(r['shift_D1']))} | "
            f"{pair(n, lambda r: f'{r["thrust_MN"]:.4f} ({_f(r["shift_thrust_pct_of_cut"])})')} | {pair(n, lambda r: f'{r["power_MW"]:.4f} ({_f(r["shift_power_pct_of_cut"])})')} |"
        )
    L += [
        "",
        "| additivity (pp) | row | sum of the two shifts | whole-span box - cut | residual | within 0.2 pp |",
        "|---|---|---|---|---|---|",
    ]
    for k in ("H07+I07", "H07s+I07s"):
        for r in ("D3", "D1"):
            if all(k in doc[t]["additivity"] for t in TAGS):
                a = [doc[t]["additivity"][k][r] for t in TAGS]
                L.append(
                    f"| {k} | {r} | {' / '.join(_f(x['sum']) for x in a)} | {' / '.join(_f(x['full']) for x in a)} | {' / '.join(_f(x['residual'], 4) for x in a)} | {' / '.join(str(x['within_resolution']) for x in a)} |"
                )
    for k in ("H07s-H07", "I07s-I07"):
        if all(k in doc[t]["blend_sensitivity"] for t in TAGS):
            b = [doc[t]["blend_sensitivity"][k] for t in TAGS]
            L.append("")
            L.append(
                f"Blend sensitivity {k}, D3: {' / '.join(_f(x['D3'], 4) for x in b)} pp (kernel: {' / '.join(_f(x['predicted_D3'], 4) for x in b)})."
            )
    L.append("")
    for t in TAGS:
        d = doc[t]
        L.append(
            f"{t}: rigid twin thrust {d['rigid_channel']['thrust_MN']:.4f} MN, power {d['rigid_channel']['power_MW']:.4f} MW; control (stored twins re-read minus stored D) {json.dumps(d['control_reread_minus_stored_D'])}; twins failing a gate: {d['twins_failing_a_gate'] or 'none'}."
        )
    return "\n".join(L) + "\n"


def cmd_table(a) -> int:
    pred = _j(OUT / "predictions.json")
    doc = {t: build_tag(t, pred[t]) for t in TAGS}
    _w(OUT / "result.json", doc)
    (OUT / "tables.md").write_text(render(doc))
    print(render(doc))
    return 0


CMDS = {
    "predict": cmd_predict,
    "profiles": cmd_profiles,
    "decks": cmd_decks,
    "of": cmd_of,
    "analyze": cmd_analyze,
    "compact": cmd_compact,
    "table": cmd_table,
}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name, fn in CMDS.items():
        s = sub.add_parser(name)
        s.set_defaults(fn=fn)
        if name not in ("predict", "profiles", "table"):
            s.add_argument("--tag", choices=TAGS, required=True)
        if name == "decks":
            s.add_argument("cases", nargs="+", choices=tuple(CASES))
        if name == "of":
            s.add_argument("case", choices=tuple(CASES))
        if name == "analyze":
            s.add_argument("--reread", action="store_true")
    return (a := ap.parse_args(argv)).fn(a)


if __name__ == "__main__":
    sys.exit(main())
