"""sonata-style0-adoption T3: the L5 S5 rows against the OpenFAST reference of the adopted style-0 blade, BESIDE the old table.

Pre-set rules, runs and gates: ``logs/sonata_style0/t3/README.md`` (written and hashed before any job).  Login node, ``scripts/aeroenv.sh python tools/sonata_style0_t3.py <command>``.
The OpenFAST runs are made by ``scripts/slurm/sonata_style0_t3_of.sbatch``; every run directory lives under ``$SCRATCH/tmp/sonata_style0/t3/runs``; nothing stored is written.

    decks [--out DIR]        the run directories (each = a stored deck with ONLY the blade file replaced) and their gates; nothing is run (``decks.json``)
    runs GROUP               the run directories of one SLURM job (A: short runs, B: the two long rigid ladder rungs), one path per line, relative to the runs root
    gate-readers             the reader on the STORED old t3 runs reproduces the stored C03 reference values of ``coupled.json`` (``gate_readers.json``)
    read                     every run read with the machinery of T44 / T84 (``ref_reads``, ``richardson_pairs``): ``reads.json``, the controls, the new q0 table (``q0_style0.json``)
    table                    the S5 closing table beside the old one, the blade-difference reading, the stored-reference side table, the T74 budget recomputed (D11)
    manifest OUT | compare-manifest A B    sha256 of every stored product the unit reads (before / after the jobs)

The reads, the Richardson, the 5 % band and the deck copy are those of ``l5tw_t84_of`` / ``l5tw_t5_core``, imported and never edited.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5_twoway_openfast_deck as D  # noqa: E402
import l5tw_t3_run as T3RUN  # noqa: E402
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t74_budget as B74  # noqa: E402
import l5tw_t84_of as OF  # noqa: E402

SCRATCH = OF.SCRATCH
Q0_RUNS = OF.Q0_RUNS  # $SCRATCH/l5_twoway/t44
T84_RUNS = SCRATCH / "l5_twoway/t84/style0"
T3_STORED = SCRATCH / "l5_twoway/t3"
ROOT = SCRATCH / "tmp/sonata_style0/t3"
RUNS = ROOT / "runs"
OUT = REPO / "logs/sonata_style0/t3"
BLADE = OF.BLADE
ADOPTED = REPO / "logs/sonata_style0/t2/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_t2.dat"
T84_BLADE = REPO / "logs/l5_twoway/t84/IEA-15-240-RWT_BeamDyn_blade_sonata_style0.dat"
OLD_BLADE = REPO / "logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat"
RIGID_SCALE = 1.0e3
VARIANTS = OF.VARIANTS
ROW_KEY = {**OF.ROW_KEY, "R1": "power_MW/rigid", "R2": "torque_MNm/rigid", "R3": "thrust_MN/rigid"}
D_IDS = ("D1", "D2", "D3")
GATE_REL = 1e-9  # a control run, a reader on stored files, a stored q0 reproduced
GATE_STORED_REL = 1e-6  # the reader against the stored C03 values of coupled.json (printed with 6-9 digits there)
READ_KEY = {"power_MW/flex": "power_MW", "torque_MNm/flex": "torque_MNm", "thrust_MN/flex": "thrust_MN", "tip_flap_m/flex": "tip_flap_m", "tip_edge_m/flex": "tip_edge_m",
            "twist_0.6/flex": "twist_deg/0.6", "twist_0.8/flex": "twist_deg/0.8", "twist_0.95/flex": "twist_deg/0.95"}


# ------------------------------------------------------------------------------------------------------------
# files
# ------------------------------------------------------------------------------------------------------------
def write_new(path: Path, text: str, overwrite: bool = False) -> None:
    """Write ``text``; an existing file is refused unless ``overwrite`` (only the derived products of this unit are ever rewritten, never a stored one)."""
    path = Path(path)
    if path.exists() and not overwrite:
        raise FileExistsError(str(path))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


# ------------------------------------------------------------------------------------------------------------
# decks
# ------------------------------------------------------------------------------------------------------------
def case_plan(root: Path) -> list[dict]:
    """Every OpenFAST run of the unit.  ``group`` A = short runs (recorded <= 5:12) for ``sequana_cpu_dev``, B = the two rigid rungs recorded at 10:08 and 21:41.  ``blade``: ``rigid_adopted`` =
    the adopted blade with the stiffness x1e3 (the construction of the t3 rigid decks), ``adopted`` = the adopted blade, ``t84`` = T84's style-0 blade, ``own`` = the stored deck's own blade (a control)."""
    plan = []
    for dt, name in OF.DT_DIRS.items():
        tag = name[len("ref_"):]
        plan.append({"id": f"rig_{tag}", "kind": "ladder", "flavour": "rigid", "dt": dt, "src": Q0_RUNS / name / "rigid", "blade": "rigid_adopted", "group": "B" if dt <= 0.0025 else "A", "dst": root / f"rig_{tag}" / "rigid"})
    plan += [
        {"id": "x1_flex_dt010", "kind": "blade_effect", "flavour": "flex", "dt": 0.01, "src": Q0_RUNS / "ref_dt010/flex", "blade": "adopted", "group": "A", "dst": root / "x1_flex_dt010" / "flex"},
        {"id": "k0_rigid_dt010", "kind": "control", "flavour": "rigid", "dt": 0.01, "src": Q0_RUNS / "ref_dt010/rigid", "blade": "own", "group": "A", "dst": root / "k0_rigid_dt010" / "rigid"},
        {"id": "k1_flex_dt010", "kind": "control", "flavour": "flex", "dt": 0.01, "src": Q0_RUNS / "ref_dt010/flex", "blade": "t84", "group": "A", "dst": root / "k1_flex_dt010" / "flex"},
        {"id": "t3_flex", "kind": "t3", "flavour": "flex", "dt": 0.01, "src": T3_STORED / "flex", "blade": "adopted", "group": "A", "dst": root / "t3" / "flex"},
        {"id": "t3_rigid", "kind": "t3", "flavour": "rigid", "dt": 0.01, "src": T3_STORED / "rigid", "blade": "rigid_adopted", "group": "A", "dst": root / "t3" / "rigid"},
    ]
    return plan


def build_case(src: Path, dst: Path, blade: Path) -> dict:
    """``dst`` = the five input files of ``src`` with the blade file replaced by ``blade`` (outputs never copied; an existing ``dst`` is refused) and ``../common`` linked as in ``src``."""
    OF.copy_deck(src, dst, blade)
    link = Path(dst).parent / "common"
    if not link.exists():
        link.symlink_to((Path(src).parent / "common").resolve())
    return {"dst": str(dst), "differing": OF.file_diff(src, dst)}


def rigid_blade_text(blade: Path) -> str:
    """The rigid twin's blade file: every 6x6 stiffness x1e3, mass and damping unchanged (the construction of ``l5tw_t3_run.decks``)."""
    return D.scale_bd_stiffness(Path(blade).read_text(), RIGID_SCALE)


def rigid_blade_gate(old_blade: Path, stored_rigid: Path) -> dict:
    """The construction applied to the OLD blade reproduces the stored rigid blade file of the t3 / t44 decks byte for byte."""
    text, stored = rigid_blade_text(old_blade), Path(stored_rigid).read_text()
    return {"ok": text == stored, "sha256_built": hashlib.sha256(text.encode()).hexdigest(), "sha256_stored": D.sha256(stored_rigid), "stored": str(stored_rigid)}


def _tree_sha(root: Path) -> dict:
    root = Path(root)
    return {str(p.relative_to(root)): D.sha256(p) for p in sorted(root.rglob("*")) if p.is_file()}


# ------------------------------------------------------------------------------------------------------------
# reads
# ------------------------------------------------------------------------------------------------------------
def flat_reads(reads: dict, prefix: str = "") -> dict:
    """The numeric entries of a ``ref_reads`` dict as ``{"twist_deg/0.6": value}``; the sample count is a count, not a read."""
    out = {}
    for k, v in reads.items():
        if k == "n_samples":
            continue
        if isinstance(v, dict):
            out.update(flat_reads(v, f"{prefix}{k}/"))
        elif isinstance(v, (int, float)) and not isinstance(v, bool):
            out[f"{prefix}{k}"] = float(v)
    return out


def max_rel_diff(a: dict, b: dict) -> dict:
    """Largest ``|a - b| / |b|`` over the numeric reads (``|a - b|`` where ``b`` is 0); reads with different keys are refused."""
    fa, fb = flat_reads(a), flat_reads(b)
    if fa.keys() != fb.keys():
        raise ValueError(f"the reads carry different keys: {sorted(set(fa) ^ set(fb))}")
    worst, where = 0.0, ""
    for k in fa:
        d = abs(fa[k] - fb[k]) / (abs(fb[k]) if fb[k] != 0.0 else 1.0)
        if d > worst:
            worst, where = d, k
    return {"max_rel": worst, "where": where, "n": len(fa)}


def blade_effect(other: dict, base: dict) -> dict:
    """Per numeric read: ``other - base`` and its percent of ``base``."""
    fa, fb = flat_reads(other), flat_reads(base)
    if fa.keys() != fb.keys():
        raise ValueError(f"the reads carry different keys: {sorted(set(fa) ^ set(fb))}")
    return {k: {"base": fb[k], "other": fa[k], "abs": fa[k] - fb[k], "rel_pct": (100.0 * (fa[k] / fb[k] - 1.0) if fb[k] != 0.0 else None)} for k in fa}


def single_dt_values(flex: dict, rigid: dict) -> dict:
    """The row values of ONE DT (the keys of ``dt_refs5.json``) from a flexible and a rigid ``ref_reads``."""
    v = {k: g(flex, rigid) for k, g in OF._getters().items()}  # noqa: SLF001 (the getters of the q0 table, imported)
    for q, k in (("power_MW", "delta_power"), ("thrust_MN", "delta_thrust"), ("torque_MNm", "delta_torque")):
        v[k] = C5.pct(flex[q], rigid[q])
    return v


def ref_summary(table: dict) -> dict:
    """``{row key: {"q0": Richardson q0_last, "unc": its uncertainty}}`` of a ``q0_table`` / ``dt_refs5.json`` table."""
    return {k: {"q0": float(v["richardson"]["q0_last"]), "unc": float(v["richardson"]["uncertainty"])} for k, v in table.items()}


# ------------------------------------------------------------------------------------------------------------
# the closing table
# ------------------------------------------------------------------------------------------------------------
def d_rule(gap_pp: float) -> str:
    """S5 (L185 (1)): a flexible-minus-rigid gap to the reference of 0.2 pp or less is declared not resolved."""
    return "not resolved" if abs(gap_pp) <= B74.RESOLUTION_PP else "resolved"


def delta_split(q0_old: float, q0_flex_new: float, q0_both_new: float) -> dict:
    """The change of a flexible-minus-rigid reference in pp, sequentially: first the flexible run changes (T84's blade, old rigid), then the rigid one (adopted blade's mass); exactly additive."""
    return {"flex": q0_flex_new - q0_old, "rigid": q0_both_new - q0_flex_new, "total": q0_both_new - q0_old}


def closing_rows(coupled: dict, old: dict, new: dict) -> dict:
    """Per configuration, every stored S5 row (``coupled.json``: ours as STORED) judged by the unchanged 5 % band against the old and the new reference.  The stored q0 and verdict of every row must be
    reproduced from ``old`` before anything is said about ``new`` (else ``ValueError``)."""
    out = {}
    for v in VARIANTS:
        rows = []
        for s in coupled["rows"][v]:
            if s["id"] not in ROW_KEY:
                continue
            key = ROW_KEY[s["id"]]
            if not math.isclose(s["q0"], old[key]["q0"], rel_tol=1e-9, abs_tol=0.0):
                raise ValueError(f"{s['id']} {s['definition']}: the stored q0 {s['q0']!r} is not the old reference {old[key]['q0']!r} of {key}")
            rel_old = C5.pct(s["ours"], old[key]["q0"])
            if abs(rel_old - s["rel_q0"]) > 1e-9 or C5.verdict(rel_old) != s["verdict_q0"]:
                raise ValueError(f"{s['id']} {s['definition']} ({v}): the stored relative difference / verdict is not reproduced from the old reference")
            rel_new = C5.pct(s["ours"], new[key]["q0"])
            row = {"id": s["id"], "name": s["name"], "unit": s["unit"], "definition": s["definition"], "key": key, "ours": s["ours"],
                   "q0_old": old[key]["q0"], "q0_new": new[key]["q0"], "unc_old": old[key]["unc"], "unc_new": new[key]["unc"],
                   "rel_old": rel_old, "rel_new": rel_new, "verdict_old": C5.verdict(rel_old), "verdict_new": C5.verdict(rel_new),
                   "gap_old": s["ours"] - old[key]["q0"], "gap_new": s["ours"] - new[key]["q0"], "q0_shift_pct": 100.0 * (new[key]["q0"] / old[key]["q0"] - 1.0)}
            row["moved"] = row["verdict_old"] != row["verdict_new"]
            if s["id"] in D_IDS:
                row["d_rule_old"], row["d_rule_new"] = d_rule(row["gap_old"]), d_rule(row["gap_new"])
            rows.append(row)
        out[v] = rows
    return out


def adjust_row(row: dict, q0_new: float, effect_rel_pct: float | None = None, effect_abs: float | None = None) -> dict:
    """The row's reading if the reference moved by the blade difference measured at DT 0.01 (relative for a quantity, in pp for a delta).  An ESTIMATE: it assumes the effect at q0 equals the one at DT 0.01."""
    if (effect_rel_pct is None) == (effect_abs is None):
        raise ValueError("exactly one of effect_rel_pct / effect_abs")
    q_adj = q0_new * (1.0 + effect_rel_pct / 100.0) if effect_rel_pct is not None else q0_new + effect_abs
    rel = C5.pct(row["ours"], q_adj)
    return {"q0_adj": q_adj, "rel_adj": rel, "verdict_adj": C5.verdict(rel), "changes_verdict": C5.verdict(rel) != row["verdict_new"], "margin_pp": C5.BAND_PCT - abs(rel)}


# ------------------------------------------------------------------------------------------------------------
# D11: the T74 budget on the new reference
# ------------------------------------------------------------------------------------------------------------
def budget_new(budget: dict, old: dict, new: dict) -> dict:
    """The T74 resolution of every row against the new reference: the row's own error bar ``u_row`` (a property of our run) is kept, the gap to the reference and the reference's uncertainty are the new
    ones.  The stored q0 of every row must be the old reference (else ``ValueError``)."""
    out = {}
    for lab, rows in budget["rows"].items():
        res = []
        for r in rows:
            key = ROW_KEY.get(r["id"])
            if key is None:
                continue
            if not math.isclose(r["q0"], old[key]["q0"], rel_tol=1e-9, abs_tol=0.0):
                raise ValueError(f"{lab} {r['id']}: the budget's q0 is not the old reference of {key}")
            u_row = float(r["u_row"] or 0.0)
            gap_new = r["stored"] - new[key]["q0"]
            comb_new = math.hypot(u_row, new[key]["unc"])
            ratio_new = gap_new / comb_new
            d = {"id": r["id"], "definition": r["definition"], "unit": r["unit"], "ours": r["stored"], "u_row": r["u_row"], "gap_old": r["gap_q0"], "gap_new": gap_new,
                 "u_ref_old": r["u_ref"], "u_ref_new": new[key]["unc"], "ratio_old": r["resolution_with_ref"]["ratio"], "ratio_new": ratio_new,
                 "resolved_old": r["resolution_with_ref"]["resolved"], "resolved_new": abs(ratio_new) >= B74.COVERAGE}
            if u_row > 0.0:
                d["ratio_row_new"] = gap_new / u_row
            if r["id"] in D_IDS:
                d["d_rule_old"], d["d_rule_new"] = d_rule(r["gap_q0"]), d_rule(gap_new)
            res.append(d)
        out[lab] = res
    return out


# ------------------------------------------------------------------------------------------------------------
# rendering
# ------------------------------------------------------------------------------------------------------------
def caption() -> str:
    return ("Style-0 reference = the OpenFAST q0 (Richardson of DT 0.01 .. 0.00125) of the adopted style-0 blade; old reference = the stored q0 (`dt_refs5.json`); ours = the stored production N20 values "
            "(run 11790528, `coupled.json`), not re-read; verdicts by the unchanged bands of the Specs (S5: 5 % on the relative difference; D1-D3 also by the S5 text rule, 0.2 pp). "
            "Declared uncertainty of the reference blade (T2): EI_edge is not mesh-converged at eta 0.45-0.50 (about +2 % from SONATA mesh 400 to 500); the eta 0.1 section scatters run to run (K 1.26e-5); "
            "the net mesh excess in the mass is within 0.5 % at 22 of 26 stations (eta 0.10 +1.65 %, 0.20 +1.21 %). EVERYTHING IS ONE MESH: the N20 shell field and SONATA mesh 400; nothing here is mesh-converged.")


def f1_note(result_numbers: Path) -> str:
    f = json.loads(Path(result_numbers).read_text())["flap"]
    return (f"F1 (T84, T84's blade, BeamDyn standalone on the stored N20 loads; NOT re-run on the adopted blade): shell - q0_corrected = {f['gap_new_m']:+.4f} m = linear {f['lin_m']:+.3f} m + nonlinear "
            f"{f['nl_m']:+.3f} m + closure {f['clo_new_m']:+.3f} m. The total closes by cancellation of a linear and a nonlinear term, not through a vanished linear term.")


def e1_note(result_numbers: Path) -> str:
    f = json.loads(Path(result_numbers).read_text())["edge"]
    return (f"E1 (T84, T84's blade, same chain): shell - q0_corrected = {f['gap_new_m']:+.4f} m = linear {f['lin_m']:+.3f} m + nonlinear {f['nl_m']:+.3f} m + closure {f['clo_new_m']:+.3f} m "
            "(no large linear term to cancel: the nonlinear term is the largest).")


def _fmt(x, nd=5):
    return "n/a" if x is None else f"{x:+.{nd}g}"


def render_closing(rows: dict, origin: dict, splits: dict, note: str, cap: str) -> str:
    L = ["# sonata-style0-adoption T3: the S5 closing table with the style-0 reference BESIDE the old one", "", cap, "",
         "## 1 Production configuration (N20), one line per row and definition", "",
         "| id | row (unit) | old ref q0 | style-0 ref q0 (+- unc) | new ref from | ours | rel old | rel new | verdict old | verdict new | q0 shift |", "|" + "---|" * 11]
    for r in rows["production"]:
        diag = "diagnostic" in r["definition"]
        L.append(f"| {r['id']}{' (diag)' if diag else ''} | {r['name']} ({r['unit']}; {r['definition']}) | {_fmt(r['q0_old'], 6)} | {_fmt(r['q0_new'], 6)} (+- {r['unc_new']:.2g}) | {origin[r['id']]} | "
                 f"{_fmt(r['ours'], 6)} | {r['rel_old']:+.2f} % | {r['rel_new']:+.2f} % | {r['verdict_old']} | {r['verdict_new']}{' **MOVED**' if r['moved'] else ''} | {r['q0_shift_pct']:+.3f} % |")
    L += ["", "## 2 D1-D3: where the reference moved (pp of the delta) and the S5 text rule (gap to the reference, 0.2 pp)", "",
          "| id | q0 old | q0 flex-only (T84) | q0 new | change from the flexible run | change from the rigid mass | gap old (pp) | gap new (pp) | rule old | rule new |", "|" + "---|" * 10]
    for r in rows["production"]:
        if r["id"] in D_IDS and "nodal" in r["definition"]:
            s = splits[r["id"]]
            L.append(f"| {r['id']} | {_fmt(r['q0_old'], 6)} | {_fmt(s['q0_flex_new'], 6)} | {_fmt(r['q0_new'], 6)} | {s['flex']:+.5f} | {s['rigid']:+.5f} | {r['gap_old']:+.4f} | {r['gap_new']:+.4f} | {r['d_rule_old']} | {r['d_rule_new']} |")
    L += ["", "## 3 The other three configurations (verdict old -> new, rel new)", "", "| id | box_skin | follower | both |", "|---|---|---|---|"]
    for i, r in enumerate(rows["production"]):
        cells = []
        for v in ("box", "follow", "both"):
            x = rows[v][i]
            cells.append(f"{x['verdict_old']} -> {x['verdict_new']} ({x['rel_new']:+.2f} %)")
        L.append(f"| {r['id']}{' (diag)' if 'diagnostic' in r['definition'] else ''} | " + " | ".join(cells) + " |")
    L += ["", note, ""]
    return "\n".join(L)


# ------------------------------------------------------------------------------------------------------------
# commands
# ------------------------------------------------------------------------------------------------------------
def _blade_of(kind: str, own: Path) -> Path:
    return {"rigid_adopted": RUNS.parent / "blades/rigid_adopted.dat", "adopted": ADOPTED, "t84": T84_BLADE, "own": own / BLADE}[kind]


def cmd_decks(a) -> int:
    rep: dict = {"gates": {}, "cases": {}}
    ok = True
    g = rigid_blade_gate(OLD_BLADE, T3_STORED / "rigid" / BLADE)
    rep["gates"]["G-R0 rigid construction on the OLD blade = stored rigid blade file"] = g
    ok &= g["ok"]
    write_new(RUNS.parent / "blades/rigid_adopted.dat", rigid_blade_text(ADOPTED))
    t84_deck = T84_RUNS / "ref_dt010/flex"
    rep["gates"]["T84 style-0 deck carries T84's blade"] = {"ok": D.sha256(t84_deck / BLADE) == D.sha256(T84_BLADE)}
    ok &= rep["gates"]["T84 style-0 deck carries T84's blade"]["ok"]
    for c in case_plan(RUNS):
        if c["kind"] == "t3":
            continue
        r = build_case(c["src"], c["dst"], _blade_of(c["blade"], c["src"]))
        want = [] if c["blade"] == "own" else [BLADE]
        r["expected"], r["ok"] = want, r["differing"] == want
        r["blade_sha256"] = D.sha256(c["dst"] / BLADE)
        if c["id"] in ("x1_flex_dt010", "k1_flex_dt010"):
            vs84 = OF.file_diff(t84_deck, c["dst"])
            r["differing_from_T84_deck"], r["ok_vs_T84"] = vs84, vs84 == ([BLADE] if c["id"] == "x1_flex_dt010" else [])
            r["ok"] &= r["ok_vs_T84"]
        rep["cases"][c["id"]] = r
        ok &= r["ok"]
    t3 = RUNS / "t3"
    if t3.exists():
        raise FileExistsError(str(t3))
    T3RUN.decks(t3, ADOPTED, RIGID_SCALE)
    for fl in ("flex", "rigid"):
        diff = OF.file_diff(T3_STORED / fl, t3 / fl)
        rep["cases"][f"t3_{fl}"] = {"dst": str(t3 / fl), "differing": diff, "expected": [BLADE], "ok": diff == [BLADE], "blade_sha256": D.sha256(t3 / fl / BLADE)}
        ok &= diff == [BLADE]
    old3 = ROOT / "gates/t3_oldblade"
    if old3.exists():
        raise FileExistsError(str(old3))
    T3RUN.decks(old3, OLD_BLADE, RIGID_SCALE)
    same = {fl: OF.file_diff(T3_STORED / fl, old3 / fl) for fl in ("flex", "rigid")}
    common_same = _tree_sha(T3_STORED / "common") == _tree_sha(old3 / "common")
    rep["gates"]["G-T0 `l5tw_t3_run.decks` with the OLD blade reproduces the stored t3 inputs"] = {"differing": same, "common_identical": common_same, "ok": all(not v for v in same.values()) and common_same}
    ok &= rep["gates"]["G-T0 `l5tw_t3_run.decks` with the OLD blade reproduces the stored t3 inputs"]["ok"]
    rep["ok"] = bool(ok)
    write_new(Path(a.out) / "decks.json", json.dumps(rep, indent=1) + "\n", a.overwrite)
    print(json.dumps({k: (v["ok"] if isinstance(v, dict) and "ok" in v else None) for k, v in {**rep["gates"], **rep["cases"]}.items()}, indent=1))
    return 0 if ok else 1


def cmd_runs(a) -> int:
    for c in case_plan(RUNS):
        if c["group"] == a.group:
            print(c["dst"].relative_to(RUNS))
    return 0


def _read_dirs(flex: dict, rigid: dict):
    return OF.read_runs({dt: Path(d) for dt, d in flex.items()}, {dt: Path(d) for dt, d in rigid.items()})


def cmd_gate_readers(a) -> int:
    """The reader on the stored OLD t3 runs reproduces the stored C03 reference values of ``coupled.json`` (production rows, definition of the T64 table / nodal)."""
    fr, rr = _read_dirs({0.01: T3_STORED / "flex"}, {0.01: T3_STORED / "rigid"})
    vals = single_dt_values(fr[0.01], rr[0.01])
    coupled = json.loads((REPO / "logs/l5_twoway/t68/coupled.json").read_text())
    res, ok = {}, True
    for s in coupled["rows"]["production"]:
        if s["id"] not in ROW_KEY or "diagnostic" in s["definition"]:
            continue
        rel = abs(vals[ROW_KEY[s["id"]]] / s["stored"] - 1.0)
        res[s["id"]] = {"read": vals[ROW_KEY[s["id"]]], "stored": s["stored"], "rel": rel, "ok": rel <= GATE_STORED_REL}
        ok &= rel <= GATE_STORED_REL
    out = {"limit": GATE_STORED_REL, "ok": bool(ok), "rows": res}
    write_new(Path(a.out) / "gate_readers.json", json.dumps(out, indent=1) + "\n", a.overwrite)
    print("gate readers:", {k: v["rel"] for k, v in res.items()}, "ok", ok)
    return 0 if ok else 1


def _terminated(d: Path) -> bool:
    log = Path(d) / "run.log"
    return log.exists() and "OpenFAST terminated normally" in log.read_text()


def cmd_read(a) -> int:
    ladder = {dt: RUNS / f"rig_{n[len('ref_'):]}" / "rigid" for dt, n in OF.DT_DIRS.items()}
    flex84 = {dt: T84_RUNS / n / "flex" for dt, n in OF.DT_DIRS.items()}
    health = {str(d): _terminated(d) for d in [*ladder.values(), RUNS / "x1_flex_dt010/flex", RUNS / "k0_rigid_dt010/rigid", RUNS / "k1_flex_dt010/flex", RUNS / "t3/flex", RUNS / "t3/rigid"]}
    if not all(health.values()):
        print("runs that did not terminate normally:", [k for k, v in health.items() if not v])
        return 2
    fr, rr = _read_dirs(flex84, ladder)
    tab = OF.q0_table(fr, rr)
    t84 = json.loads((REPO / "logs/l5_twoway/t84/of_style0/q0_table.json").read_text())["table"]
    gates = {"flex rows of the new table = T84's stored q0 (same machinery)": {k: abs(tab[k]["richardson"]["q0_last"] - t84[k]["richardson"]["q0_last"]) for k in tab if k.endswith("/flex")}}
    gates["flex rows of the new table = T84's stored q0 (same machinery)"]["ok"] = all(v <= GATE_REL for k, v in gates["flex rows of the new table = T84's stored q0 (same machinery)"].items())
    one_flex = {"x1": RUNS / "x1_flex_dt010/flex", "k1": RUNS / "k1_flex_dt010/flex", "t3_new_flex": RUNS / "t3/flex", "t84_dt010_flex": T84_RUNS / "ref_dt010/flex", "t3_old_flex": T3_STORED / "flex"}
    one_rigid = {"k0": RUNS / "k0_rigid_dt010/rigid", "t3_new_rigid": RUNS / "t3/rigid", "q0_dt010_rigid": Q0_RUNS / "ref_dt010/rigid", "t3_old_rigid": T3_STORED / "rigid"}
    flex1 = {k: _read_dirs({0.01: d}, {})[0][0.01] for k, d in one_flex.items()}
    rigid1 = {k: _read_dirs({}, {0.01: d})[1][0.01] for k, d in one_rigid.items()}
    g_k0, g_k1 = max_rel_diff(rigid1["k0"], rigid1["q0_dt010_rigid"]), max_rel_diff(flex1["k1"], flex1["t84_dt010_flex"])
    gates["G-K0 rigid control, OLD rigid blade, DT 0.01 vs the stored run"] = {**g_k0, "limit": GATE_REL, "ok": g_k0["max_rel"] <= GATE_REL}
    gates["G-K1 flexible control, T84's blade, DT 0.01 vs T84's stored run"] = {**g_k1, "limit": GATE_REL, "ok": g_k1["max_rel"] <= GATE_REL}
    doc = {"health": health, "q0_style0": tab, "ladder_flex_T84": {str(k): v for k, v in fr.items()}, "ladder_rigid_new": {str(k): v for k, v in rr.items()}, "one_dt_flex": flex1, "one_dt_rigid": rigid1,
           "blade_effect_x1_vs_T84_dt010": blade_effect(flex1["x1"], flex1["t84_dt010_flex"]), "gates": gates}
    write_new(Path(a.out) / "reads.json", json.dumps(doc, indent=1) + "\n", a.overwrite)
    print({k: (v.get("ok") if isinstance(v, dict) else v) for k, v in gates.items()})
    print("G-K0", g_k0, "G-K1", g_k1)
    return 0


def cmd_table(a) -> int:
    reads = json.loads((Path(a.out) / "reads.json").read_text())
    coupled = json.loads((REPO / "logs/l5_twoway/t68/coupled.json").read_text())
    old = ref_summary(json.loads((REPO / "logs/l5_twoway/t44/dt_refs5.json").read_text())["table"])
    new = ref_summary(reads["q0_style0"])
    t84_q0 = json.loads((REPO / "logs/l5_twoway/t84/of_style0/q0_table.json").read_text())["table"]
    rows = closing_rows(coupled, old, new)
    origin = {i: ("T84 (flex ladder on T84's blade)" if i[0] in "PFEW" else "new (rigid ladder, adopted blade's mass)" if i[0] == "R" else "T84 flex + new rigid") for i in ROW_KEY}
    splits = {}
    for r in rows["production"]:
        if r["id"] in D_IDS and "nodal" in r["definition"]:
            q84 = t84_q0[r["key"]]["richardson"]["q0_last"]
            splits[r["id"]] = {"q0_flex_new": q84, **delta_split(r["q0_old"], q84, r["q0_new"])}
    note = f1_note(REPO / "logs/l5_twoway/t84/result_numbers.json") + "\n\n" + e1_note(REPO / "logs/l5_twoway/t84/result_numbers.json")
    md = render_closing(rows, origin, splits, note, caption())
    # blade difference: X1 (adopted) against T84's blade at DT 0.01 (7-digit decks), applied to the reference as an estimate
    be = reads["blade_effect_x1_vs_T84_dt010"]
    flex1, rig_dt010 = reads["one_dt_flex"], reads["ladder_rigid_new"]["0.01"]
    d_x1 = single_dt_values(flex1["x1"], rig_dt010)
    d_84 = single_dt_values(flex1["t84_dt010_flex"], rig_dt010)
    adj = []
    for r in rows["production"] + rows["box"] + rows["follow"] + rows["both"]:
        if r["id"][0] == "R":
            continue
        if r["id"] in D_IDS:
            k = r["key"]
            adj.append({"id": r["id"], "definition": r["definition"], "effect_pp": d_x1[k] - d_84[k], **adjust_row(r, r["q0_new"], effect_abs=d_x1[k] - d_84[k]), "verdict_new": r["verdict_new"]})
        else:
            e = be[READ_KEY[r["key"]]]["rel_pct"]
            adj.append({"id": r["id"], "definition": r["definition"], "effect_rel_pct": e, **adjust_row(r, r["q0_new"], effect_rel_pct=e), "verdict_new": r["verdict_new"]})
    L = ["", "## 4 The adopted blade against T84's blade: DT 0.01 flexible run (X1) minus T84's, applied to q0 as an ESTIMATE (assumes the effect at q0 equals the one at DT 0.01)", "",
         "| id (config-independent) | effect on the reference | production: rel new -> rel adjusted | smallest margin to the 5 % band over the four configurations (pp; negative = the row is already beyond the band) | any verdict changed |", "|---|---|---|---|---|"]
    byid: dict = {}
    for x in adj:
        byid.setdefault((x["id"], "diagnostic" in x["definition"]), []).append(x)
    for (i, diag), xs in byid.items():
        eff = f"{xs[0]['effect_pp']:+.3e} pp" if "effect_pp" in xs[0] else f"{xs[0]['effect_rel_pct']:+.3e} %"
        prod = next(r for r in rows["production"] if r["id"] == i and ("diagnostic" in r["definition"]) == diag)
        L.append(f"| {i}{' (diag)' if diag else ''} | {eff} | {prod['rel_new']:+.4f} -> {xs[0]['rel_adj']:+.4f} | {min(x['margin_pp'] for x in xs):+.3f} | {'YES' if any(x['changes_verdict'] for x in xs) else 'no'} |")
    md = md + "\n".join(L) + "\n"
    # the stored reference (C03, DT 0.01, 4-digit decks) beside the old stored one
    f_old, r_old, f_new, r_new = reads["one_dt_flex"]["t3_old_flex"], reads["one_dt_rigid"]["t3_old_rigid"], reads["one_dt_flex"]["t3_new_flex"], reads["one_dt_rigid"]["t3_new_rigid"]
    v_old, v_new = single_dt_values(f_old, r_old), single_dt_values(f_new, r_new)
    S = ["", "## 5 The stored reference (DT 0.01, t3 decks, 4-digit output: resolution about 0.03 %) on the adopted blade, beside the old stored one (production)", "",
         "| id | old stored ref | style-0 stored ref | ours | rel old | rel new | verdict old | verdict new |", "|---|---|---|---|---|---|---|---|"]
    stored_rows = []
    for s in coupled["rows"]["production"]:
        if s["id"] not in ROW_KEY or "diagnostic" in s["definition"]:
            continue
        k = ROW_KEY[s["id"]]
        ro, rn = C5.pct(s["ours"], v_old[k]), C5.pct(s["ours"], v_new[k])
        stored_rows.append({"id": s["id"], "old": v_old[k], "new": v_new[k], "ours": s["ours"], "rel_old": ro, "rel_new": rn, "verdict_old": C5.verdict(ro), "verdict_new": C5.verdict(rn), "verdict_stored_in_coupled": s["verdict_stored"]})
        S.append(f"| {s['id']} | {_fmt(v_old[k], 6)} | {_fmt(v_new[k], 6)} | {_fmt(s['ours'], 6)} | {ro:+.2f} % | {rn:+.2f} % | {C5.verdict(ro)} | {C5.verdict(rn)}{' **MOVED**' if C5.verdict(ro) != C5.verdict(rn) else ''} |")
    md += "\n".join(S) + "\n"
    # D11
    bud = budget_new(json.loads((REPO / "logs/l5_twoway/t74/budget.json").read_text()), old, new)
    B = ["", "## 6 D11: the T74 non-mesh budget on the new reference (production; u_row is a property of our run and is kept; gap and reference uncertainty are the new ones)", "",
         "| id | gap old | gap new | u_row | u_ref old | u_ref new | gap/sqrt(u_row^2+u_ref^2) old | new | resolved old -> new | D rule (0.2 pp) old -> new |", "|" + "---|" * 10]
    for d in bud["production"]:
        rule = f"{d['d_rule_old']} -> {d['d_rule_new']}" if "d_rule_old" in d else "n/a"
        B.append(f"| {d['id']}{' (diag)' if 'diagnostic' in d['definition'] else ''} | {_fmt(d['gap_old'])} | {_fmt(d['gap_new'])} | {d['u_row']:.3g} | {d['u_ref_old']:.3g} | {d['u_ref_new']:.3g} | {d['ratio_old']:+.1f} | {d['ratio_new']:+.1f} | {d['resolved_old']} -> {d['resolved_new']} | {rule} |")
    md += "\n".join(B) + "\n"
    write_new(Path(a.out) / "closing_table.md", md, a.overwrite)
    write_new(Path(a.out) / "closing_table.json", json.dumps({"rows": rows, "d_split": splits, "blade_adjusted": adj, "stored_reference": stored_rows, "budget": bud}, indent=1) + "\n", a.overwrite)
    print(md)
    return 0


def stored_paths() -> list[Path]:
    """What the unit reads and must leave byte-identical."""
    p = [REPO / s for s in ("logs/l5_twoway/t3", "logs/l5_twoway/t44/dt_refs5.json", "logs/l5_twoway/t47", "logs/l5_twoway/t68/coupled.json", "logs/l5_twoway/t74/budget.json", "logs/l5_twoway/t84",
                            "logs/sonata_style0/t2/products", "logs/sonata_style0/t2/decks", "tools/l5tw_t84_of.py", "tools/l5tw_t3_run.py", "tools/l5tw_t5_core.py", "tools/l5tw_t74_budget.py", "tools/l5tw_t44_steady_twin.py")]
    p += [SCRATCH / "l5_twoway/t3/flex", SCRATCH / "l5_twoway/t3/rigid", SCRATCH / "l5_twoway/t3/common", SCRATCH / "l5_twoway/openfast"]
    p += [Q0_RUNS / n / fl for n in OF.DT_DIRS.values() for fl in ("flex", "rigid")]
    p += [T84_RUNS / n / "flex" for n in OF.DT_DIRS.values()]
    return p


def cmd_manifest(a) -> int:
    import sonata_style0_t2 as T2

    m = T2.manifest(stored_paths())
    write_new(Path(a.out), json.dumps(m, indent=0, sort_keys=True) + "\n")
    print(len(m), "files; sha256 of the manifest file:", D.sha256(Path(a.out)))
    return 0


def cmd_compare_manifest(a) -> int:
    import sonata_style0_t2 as T2

    c = T2.compare_manifests(json.loads(Path(a.a).read_text()), json.loads(Path(a.b).read_text()))
    print({k: (v if k == "identical" else len(v)) for k, v in c.items()})
    for k in ("added", "removed", "changed"):
        print(k, c[k][:10])
    return 0 if c["identical"] else 1


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for n in ("decks", "gate-readers", "read", "table"):
        p = sub.add_parser(n)
        p.add_argument("--out", type=Path, default=OUT)
        p.add_argument("--overwrite", action="store_true", help="rewrite a derived product of this unit (never a stored one)")
    r = sub.add_parser("runs")
    r.add_argument("group", choices=("A", "B"))
    m = sub.add_parser("manifest")
    m.add_argument("out")
    c = sub.add_parser("compare-manifest")
    c.add_argument("a")
    c.add_argument("b")
    a = ap.parse_args(argv)
    return {"decks": cmd_decks, "runs": cmd_runs, "gate-readers": cmd_gate_readers, "read": cmd_read, "table": cmd_table, "manifest": cmd_manifest, "compare-manifest": cmd_compare_manifest}[a.cmd](a)


if __name__ == "__main__":
    raise SystemExit(main())
