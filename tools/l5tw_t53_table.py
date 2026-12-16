"""L5 two-way T53 (S5 S15 S16, S8 constraint): the W3 (0.95 R twist) table from the products of ``tools/l5tw_t53_reads.py`` and ``tools/l5tw_t53_bd.py`` and the stored references.

Applies the criteria of ``logs/l5_twoway/t53/README.md`` Part A (written before any number): H-W3a (TE-excluded reads against BeamDyn F2, +/-0.04 deg), H-W3b (nl - lin, the user's reading and M1-M4), the closed gap
table and the S5 verdicts under each candidate row definition.  Nothing is decided here: the row definition is the user's (S8).  Items marked POST HOC were added after the first numbers were seen and are
not part of the pre-set readings.

    scripts/aeroenv.sh python -u tools/l5tw_t53_table.py table --dir logs/l5_twoway/t53
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t41_twist_table as T41  # noqa: E402
import l5tw_t53_core as C  # noqa: E402

FIELDS = ("t51", "o20", "o30")
READ_ORDER = (
    "skin_arc",
    "box",
    "skin_noTE_arc",
    "skin_noTE_equal",
    "full_noTE_arc",
    "skin_between_arc",
    "skin_web",
    "equal",
)
VERDICT_READS = (
    "box",
    "skin_noTE_arc",
    "skin_noTE_equal",
)  # README A.3 items 2-4: the reads of the pre-set reading and the box
STATION = "0.95"
F3_AD = REPO / "logs/l5_twoway/t24/tight60_false_cross.json"
REBASE = REPO / "logs/l5_twoway/t51/rebase/table.json"
T41_TABLE = REPO / "logs/l5_twoway/t41/table.json"


# ---------------------------------------------------------------------------------------------------------------
# builders (tested on synthetic inputs)
# ---------------------------------------------------------------------------------------------------------------
def hw3a(reads: dict, f2: dict, tol: float = C.TOL_F2_DEG) -> dict:
    """``reads[field][read]`` against ``f2[field]``: per read the verdict in every field and ``confirmed`` (INSIDE in all of them, README A.3)."""
    names = sorted({r for f in reads.values() for r in f})
    out = {}
    for r in names:
        per = {
            f: {
                "value": reads[f].get(r, float("nan")),
                "F2": f2[f],
                **C.inside_f2(reads[f].get(r, float("nan")), f2[f], tol),
            }
            for f in reads
        }
        out[r] = {**per, "confirmed": C.h3a_confirmed(v["inside"] for v in per.values())}
    return out


def chain_with_phase(
    production_s5: float,
    production_reread: float,
    read: float,
    f2: float,
    f3: float,
    f3_ad: float,
    q0: float,
) -> dict:
    """The chain of README A.5: ``T41.chain`` on the re-read production plus the ``phase`` term (S5 production, a mean of per-window values, minus its re-read on the mean field) so that the terms close to the S5 gap."""
    ch = T41.chain(production_reread, read, f2, f3, f3_ad, q0)
    terms = {"phase": production_s5 - production_reread, **ch["terms"]}
    gap = production_s5 - q0
    return {
        "gap_s5": gap,
        "pct_gap_of_ref": 100.0 * gap / abs(q0),
        "terms": terms,
        "pct_of_ref": {k: 100.0 * v / abs(q0) for k, v in terms.items()},
        "sum_check": sum(terms.values()) - gap,
    }


def s5_rows(candidates: dict, refs: dict) -> dict:
    """Error (table sign convention, %) and S5 verdict of every candidate value against every reference."""
    return {
        n: {
            r: {"err_pct": (e := C.s5_error_pct(v, ref)), "verdict": C.s5_verdict(e)}
            for r, ref in refs.items()
        }
        for n, v in candidates.items()
    }


def _st(cases: dict, label: str, key: str) -> float:
    return cases[label]["stations"][STATION][key]


def nl_block(cases: dict, field: str) -> dict:
    """nl - lin at 0.95 R in the two definitions, the user's reading (RDzr), M1 and the context offset ``RDzr - tangent`` of the nl state."""
    d_r = _st(cases, f"{field}_all_nl", "rdzr") - _st(cases, f"{field}_all_lin", "rdzr")
    d_t = _st(cases, f"{field}_all_nl", "tangent") - _st(cases, f"{field}_all_lin", "tangent")
    s = C.definition_share(d_t, d_r)
    return {
        "nl_rdzr": _st(cases, f"{field}_all_nl", "rdzr"),
        "lin_rdzr": _st(cases, f"{field}_all_lin", "rdzr"),
        "nl_tangent": _st(cases, f"{field}_all_nl", "tangent"),
        "lin_tangent": _st(cases, f"{field}_all_lin", "tangent"),
        "D_rdzr": d_r,
        "D_tangent": d_t,
        "share": s,
        "share_class": C.share_class(s),
        "reading": C.nl_reading(d_r),
        "context_rdzr_minus_tangent_nl": _st(cases, f"{field}_all_nl", "rdzr")
        - _st(cases, f"{field}_all_nl", "tangent"),
        "context_rdzr_minus_tangent_lin": _st(cases, f"{field}_all_lin", "rdzr")
        - _st(cases, f"{field}_all_lin", "tangent"),
    }


def sweep_block(cases: dict, field: str, scales=(1.0, 0.75, 0.5, 0.25)) -> dict:
    """M2: D(scale) = nl(scale) - lin in both definitions and the exponent / class of the RDzr one."""
    lab = lambda s: f"{field}_all_nl" if s == 1.0 else f"{field}_all_nl_s{s:g}"  # noqa: E731
    out = {"scales": list(scales)}
    for k in ("rdzr", "tangent"):
        lin = _st(cases, f"{field}_all_lin", k)
        d = {s: _st(cases, lab(s), k) - lin for s in scales}
        n = C.order_exponent(list(d), list(d.values()))
        out[f"D_{k}"], out[f"exponent_{k}"], out[f"class_{k}"] = d, n, C.order_class(n)
    return out


def group_block(cases: dict, field: str, d_all: float) -> dict:
    """M3: nl - lin of the flap / edge / rest groups (RDzr) and the split against ``d_all``."""
    d = {
        g: _st(cases, f"{field}_{g}_nl", "rdzr") - _st(cases, f"{field}_{g}_lin", "rdzr")
        for g in C.GROUPS
    }
    return {"D": d, "split": C.group_split(d_all, d)}


def component_block(cases: dict, field: str, d_all: float, names: dict) -> dict:
    """POST HOC: the six load components alone and in pairs (nl - lin, RDzr), the pair interactions, and what is left of ``d_all``."""
    single = {
        names[i]: _st(cases, f"{field}_c{i}_nl", "rdzr") - _st(cases, f"{field}_c{i}_lin", "rdzr")
        for i in names
    }
    pair = {}
    for i, j in itertools.combinations(sorted(names), 2):
        d = _st(cases, f"{field}_c{i}{j}_nl", "rdzr") - _st(cases, f"{field}_c{i}{j}_lin", "rdzr")
        pair[f"{names[i]}+{names[j]}"] = {
            "D": d,
            "interaction": C.interaction(d, single[names[i]], single[names[j]]),
        }
    s1 = float(sum(single.values()))
    s2 = float(sum(p["interaction"] for p in pair.values()))
    top = max(pair, key=lambda k: abs(pair[k]["interaction"])) if pair else None
    return {
        "single": single,
        "pair": pair,
        "sum_singles": s1,
        "sum_pair_interactions": s2,
        "remainder": d_all - s1 - s2,
        "largest_interaction": top,
    }


def build_block(z, prof_nl: dict, prof_lin: dict, z_station: float) -> dict:
    """M4: where the nl - lin difference of each definition builds up (z of 50 / 90 % of its value at the station)."""
    return {
        k: C.build_height(z, np.asarray(prof_nl[k]) - np.asarray(prof_lin[k]), z_station)
        for k in ("rdzr", "tangent")
    }


# ---------------------------------------------------------------------------------------------------------------
# the table
# ---------------------------------------------------------------------------------------------------------------
def g(x, nd: int = 4) -> str:
    return "n/a" if x is None or (isinstance(x, float) and not math.isfinite(x)) else f"{x:+.{nd}f}"


def md(rows, head) -> list[str]:
    return ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)] + [
        "| " + " | ".join(str(c) for c in r) + " |" for r in rows
    ]


def cmd_table(a) -> int:
    d = a.dir
    rd = {f: json.loads((d / f"reads_{f}.json").read_text()) for f in FIELDS}
    bd = json.loads((d / "bd.json").read_text())
    cases = bd["cases"]
    t41 = json.loads(T41_TABLE.read_text())
    cross = json.loads(F3_AD.read_text())["bd"]
    w3 = next(r for r in json.loads(REBASE.read_text())["rows"] if r["id"] == "W3")
    q0, stored, loose, prod_s5 = w3["q0"], w3["stored"], w3["loose"], w3["ours"]
    f3_ad = cross["up4_ad_nl"]["twist_0.95"]
    st = {f: {r: rd[f]["station"][r]["value"] for r in READ_ORDER} for f in FIELDS}
    f2 = {f: _st(cases, f"{f}_all_lin", "rdzr") for f in FIELDS}
    f3 = {f: _st(cases, f"{f}_all_nl", "rdzr") for f in FIELDS}

    gates = {
        "G1 re-read production vs the run's own per-window csv (station, deg; gate 0.003)": {
            f: rd[f]["closure"]["reread_minus_csv_station"] for f in FIELDS
        },
        "G1b max over strips r/R >= 0.5 (deg)": {
            f: rd[f]["closure"]["max_abs_reread_minus_csv_strips_ge_0.5R"] for f in FIELDS
        },
        "G2 O20 / O30 production re-read minus stored T41 (deg; gate 0.002)": {
            f: st[f]["skin_arc"]
            - t41["reads"][{"o20": "n20", "o30": "n30"}[f]]["skin_arc"][STATION]
            for f in ("o20", "o30")
        },
        "G2b O20 / O30 box re-read minus stored T41 (deg; gate 0.002)": {
            f: st[f]["box"] - t41["reads"][{"o20": "n20", "o30": "n30"}[f]]["box"][STATION]
            for f in ("o20", "o30")
        },
        "G3 BeamDyn O20 F2 / F3 minus stored T24 cross (deg; gate 1e-4)": {
            "F2": f2["o20"] - cross["up4_ours_lin"]["twist_0.95"],
            "F3": f3["o20"] - cross["up4_ours_nl"]["twist_0.95"],
        },
        "G4 BeamDyn base (no load) minus stored (deg; gate 1e-4)": {
            "0.95": bd["base"]["0.95"]["rdzr"] - cross["up4_noload"]["twist_0.95"]
        },
    }
    o20_chain = chain_with_phase(
        st["o20"]["skin_arc"],
        st["o20"]["skin_arc"],
        st["o20"]["box"],
        f2["o20"],
        f3["o20"],
        cross["up4_ad_nl"]["twist_0.95"],
        t41["reference"]["OF_RDzr"][STATION],
    )
    gates["G5 O20 chain (box) minus the T41 chain (L123), per term (deg; gate 5e-4)"] = {
        k: o20_chain["terms"][k] - t41["chain"][STATION]["terms"][k]
        for k in ("read", "structure_linear", "nonlinearity", "load", "closure")
    }
    limits = {
        "G1": 0.003,
        "G1b": 0.003,
        "G2": 0.002,
        "G2b": 0.002,
        "G3": 1e-4,
        "G4": 1e-4,
        "G5": 5e-4,
    }
    gate_ok = {
        k: all(abs(v) <= limits[k.split(" ")[0]] for v in vals.values())
        for k, vals in gates.items()
    }

    # H-W3a
    a_out = hw3a({f: st[f] for f in FIELDS}, f2)
    prod_re = st["t51"]["skin_arc"]
    gap_re = prod_re - q0
    # H-W3b
    nlb = {f: nl_block(cases, f) for f in FIELDS}
    sw, gr, co = (
        sweep_block(cases, "t51"),
        group_block(cases, "t51", nlb["t51"]["D_rdzr"]),
        component_block(cases, "t51", nlb["t51"]["D_rdzr"], C.COMPONENT_NAMES),
    )
    z = np.array(bd["z"])
    prof = lambda lab: {k: np.array(cases[lab]["profile"][k]) for k in ("rdzr", "tangent")}  # noqa: E731
    zst = 0.95 * 120.97 - 3.97
    bl = build_block(z, prof("t51_all_nl"), prof("t51_all_lin"), zst)
    # chains and S5
    cand = {
        "box": st["t51"]["box"],
        "skin_noTE_arc": st["t51"]["skin_noTE_arc"],
        "skin_noTE_equal": st["t51"]["skin_noTE_equal"],
        "full_noTE_arc": st["t51"]["full_noTE_arc"],
        "skin_between_arc (post hoc)": st["t51"]["skin_between_arc"],
    }
    chains = {
        n: chain_with_phase(prod_s5, prod_re, v, f2["t51"], f3["t51"], f3_ad, q0)
        for n, v in cand.items()
    }
    s5c = {
        "production (S5 row as is, per-window mean)": prod_s5,
        "production re-read (mean field)": prod_re,
        **cand,
        "skin_web": st["t51"]["skin_web"],
        "equal (S16: out of the verdicts)": st["t51"]["equal"],
    }
    s5 = s5_rows(s5c, {"q0": q0, "stored": stored, "loose": loose})
    doc = {
        "inputs": {
            "q0": q0,
            "stored_dt001": stored,
            "loose": loose,
            "production_s5_t51": prod_s5,
            "F3_ad": f3_ad,
            "r_station_m": rd["t51"]["r_station_m"],
        },
        "gates": gates,
        "gate_ok": gate_ok,
        "reads": st,
        "F2": f2,
        "F3": f3,
        "bracketing_strips": {
            f: {
                "r_over_R": [
                    rd[f]["ref_r"][rd[f]["station"]["skin_arc"][k]] / 120.97
                    for k in ("strip_lo", "strip_hi")
                ],
                "values": {
                    r: [
                        rd[f]["strips"][r][rd[f]["station"]["skin_arc"][k]]
                        for k in ("strip_lo", "strip_hi")
                    ]
                    for r in READ_ORDER
                },
                "book": [
                    rd[f]["book"][rd[f]["station"]["skin_arc"][k]] for k in ("strip_lo", "strip_hi")
                ],
            }
            for f in FIELDS
        },
        "hw3a": a_out,
        "mesh_band_o20_o30": {
            r: {
                "d": st["o20"][r] - st["o30"][r],
                "inside_1pct_q0": C.mesh_band_inside(st["o20"][r], st["o30"][r], q0),
            }
            for r in READ_ORDER
        }
        | {
            "F2": {
                "d": f2["o20"] - f2["o30"],
                "inside_1pct_q0": C.mesh_band_inside(f2["o20"], f2["o30"], q0),
            }
        },
        "hw3b": {
            "fields": nlb,
            "sweep": sw,
            "groups": gr,
            "components": co,
            "build": bl,
            "stations_0.6_0.8": {
                f: {
                    x: {
                        k: cases[f"{f}_all_nl"]["stations"][x][k]
                        - cases[f"{f}_all_lin"]["stations"][x][k]
                        for k in ("rdzr", "tangent")
                    }
                    for x in ("0.6", "0.8")
                }
                for f in FIELDS
            },
        },
        "chains": chains,
        "o20_chain_reproduction": o20_chain,
        "s5": s5,
        "gap_reread_t51": gap_re,
    }
    (d / "table.json").write_text(json.dumps(doc, indent=1, default=float) + "\n")
    (d / "table.md").write_text("\n".join(render(doc)) + "\n")
    print("\n".join(render(doc)[:60]))
    return 0 if all(gate_ok.values()) else 3


def render(o: dict) -> list[str]:
    L = [
        "# T53 table (tools/l5tw_t53_table.py; criteria: README.md Part A; mesh sense, deg, nose-down negative; r/R 0.95)",
        "",
    ]
    i = o["inputs"]
    L += [
        f"q0 {g(i['q0'], 5)} (stored DT 0.01 {g(i['stored_dt001'], 5)}, loose {g(i['loose'], 5)}); S5 production T51 {g(i['production_s5_t51'], 5)}; F3 under AeroDyn loads (stored) {g(i['F3_ad'], 5)}",
        "",
    ]
    L += (
        ["## Gates", ""]
        + md(
            [
                [
                    k,
                    json.dumps({a: float(f"{b:.3g}") for a, b in v.items()}),
                    "OK" if o["gate_ok"][k] else "FAIL",
                ]
                for k, v in o["gates"].items()
            ],
            ["gate", "values", "status"],
        )
        + [""]
    )
    L += [
        "## 1. Reads at 0.95 R (own-ring strip interpolation) and BeamDyn F2 / F3 under each field's loads",
        "",
    ]
    for f in FIELDS:
        bs = o["bracketing_strips"][f]
        L += [
            f"- {f}: strips r/R {bs['r_over_R'][0]:.4f} / {bs['r_over_R'][1]:.4f}; TE-panel skin nodes removed at the two strips: {[b['n_skin_removed'] for b in bs['book']]} of {[b['n_skin'] for b in bs['book']]}"
        ]
    rows = [
        [
            r,
            *[g(o["reads"][f][r]) for f in FIELDS],
            *[
                g(o["reads"]["o20"][r] - o["reads"]["o30"][r])
                + (" in" if o["mesh_band_o20_o30"][r]["inside_1pct_q0"] else " OUT")
            ],
        ]
        for r in READ_ORDER
    ]
    rows += [
        [
            "BeamDyn F2 (lin)",
            *[g(o["F2"][f]) for f in FIELDS],
            g(o["F2"]["o20"] - o["F2"]["o30"])
            + (" in" if o["mesh_band_o20_o30"]["F2"]["inside_1pct_q0"] else " OUT"),
        ],
        ["BeamDyn F3 (nl)", *[g(o["F3"][f]) for f in FIELDS], g(o["F3"]["o20"] - o["F3"]["o30"])],
    ]
    L += (
        [""]
        + md(rows, ["read", "T51 N20", "O20 N20", "O30 N30", "O20 - O30 (S6 1 % of q0 = 0.0367)"])
        + [""]
    )
    L += [
        "Strip-level values (the 0.95 R value is a mix of the two strips; the second is beyond r/R 0.96, where T33 declared the rings defective):",
        "",
    ]
    L += md(
        [
            [f, r, *[g(v) for v in o["bracketing_strips"][f]["values"][r]]]
            for f in FIELDS
            for r in ("skin_arc", "skin_noTE_arc", "box")
        ],
        ["field", "read", "strip lo", "strip hi"],
    ) + [""]
    L += [
        "## 2. H-W3a: INSIDE F2 (|read - F2| <= 0.04 deg) per field; confirmed = inside in all three",
        "",
    ]
    L += md(
        [
            [
                r,
                *[
                    f"{g(o['hw3a'][r][f]['D'])} {'IN' if o['hw3a'][r][f]['inside'] else 'out'}"
                    for f in FIELDS
                ],
                "CONFIRMED" if o["hw3a"][r]["confirmed"] else "not confirmed",
            ]
            for r in READ_ORDER
            if r in o["hw3a"]
        ],
        ["read", "T51 D", "O20 D", "O30 D", "H-W3a"],
    ) + [""]
    L += ["## 3. H-W3b: nl - lin at 0.95 R", ""]
    L += md(
        [
            [
                f,
                g(b["lin_rdzr"]),
                g(b["nl_rdzr"]),
                g(b["D_rdzr"]),
                g(b["lin_tangent"]),
                g(b["nl_tangent"]),
                g(b["D_tangent"]),
                f"{b['share']:.3f} {b['share_class']}",
                b["reading"]["status"],
            ]
            for f, b in o["hw3b"]["fields"].items()
        ],
        [
            "field",
            "lin RDzr",
            "nl RDzr",
            "D RDzr",
            "lin tangent",
            "nl tangent",
            "D tangent",
            "M1 share",
            "user reading (RDzr)",
        ],
    ) + [""]
    b = o["hw3b"]
    L += [
        f"- RDzr - tangent (T51): nl {g(b['fields']['t51']['context_rdzr_minus_tangent_nl'])}, lin {g(b['fields']['t51']['context_rdzr_minus_tangent_lin'])} (context: the L123 RDzr -> Theta offset is 0.176 deg, opposite definition direction not tested)"
    ]
    L += [
        f"- M2 exponent (T51): RDzr {b['sweep']['exponent_rdzr']:.3f} -> {b['sweep']['class_rdzr']}; tangent {b['sweep']['exponent_tangent']:.3f} -> {b['sweep']['class_tangent']}; D(scale): {json.dumps({str(k): round(v, 4) for k, v in b['sweep']['D_rdzr'].items()})}"
    ]
    L += [
        f"- M3 groups (T51, nl - lin RDzr): {json.dumps({k: round(v, 4) for k, v in b['groups']['D'].items()})}; cross {g(b['groups']['split']['cross'])}; named {b['groups']['split']['named']}; interaction {b['groups']['split']['interaction']}"
    ]
    L += [
        f"- M4 build height z [m] (50 % / 90 %; station z = 110.92): RDzr {b['build']['rdzr']}, tangent {b['build']['tangent']}"
    ]
    L += [
        f"- POST HOC components (T51): singles {json.dumps({k: round(v, 4) for k, v in b['components']['single'].items()})}; sum singles {g(b['components']['sum_singles'])}, sum pair interactions {g(b['components']['sum_pair_interactions'])}, remainder {g(b['components']['remainder'])}; largest interaction {b['components']['largest_interaction']}"
    ]
    top = sorted(b["components"]["pair"].items(), key=lambda kv: -abs(kv[1]["interaction"]))[:6]
    L += (
        [""]
        + md(
            [[k, g(v["D"]), g(v["interaction"])] for k, v in top],
            ["pair", "D (nl - lin)", "interaction"],
        )
        + [""]
    )
    L += ["## 4. Closed gap table on T51 (deg and % of |q0|); terms in the order of README A.5", ""]
    heads = list(o["chains"])
    L += md(
        [
            [
                k,
                *[
                    f"{g(o['chains'][h]['terms'][k])} ({o['chains'][h]['pct_of_ref'][k]:+.2f} %)"
                    for h in heads
                ],
            ]
            for k in ("phase", "read", "structure_linear", "nonlinearity", "load", "closure")
        ]
        + [
            [
                "gap = S5 production - q0",
                *[
                    f"{g(o['chains'][h]['gap_s5'])} ({o['chains'][h]['pct_gap_of_ref']:+.2f} %)"
                    for h in heads
                ],
            ],
            ["sum - gap (identity)", *[f"{o['chains'][h]['sum_check']:.1e}" for h in heads]],
        ],
        ["term", *heads],
    ) + [""]
    L += [
        "## 5. S5 verdict under each candidate row definition (T51 N20; error = (value - ref) / ref, PASS iff |error| <= 5 %)",
        "",
    ]
    L += md(
        [
            [
                n,
                g(v["q0"]["err_pct"], 2),
                v["q0"]["verdict"],
                g(v["stored"]["err_pct"], 2),
                v["stored"]["verdict"],
            ]
            for n, v in o["s5"].items()
        ],
        ["definition", "err vs q0 %", "verdict q0", "err vs stored %", "verdict stored"],
    ) + [""]
    return L


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("stage", choices=["table"])
    ap.add_argument("--dir", type=Path, default=REPO / "logs/l5_twoway/t53")
    a = ap.parse_args(argv)
    return cmd_table(a)


if __name__ == "__main__":
    sys.exit(main())
