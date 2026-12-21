"""sonata-style0-adoption T7 (S1, S3; pre-set ``logs/sonata_style0/t7/README.md``): the Zhou-configuration chain (Z5 / Z6 attribution) on the style-0 SONATA blade.

Helpers only: decks as COPIES of the stored OpenFAST decks with the blade file replaced (never ``l5tw_t38_fluid_term.py decks``, which rewrites the stored directories), the old-blade reproduction
gate on the printed rows, the means of the new runs, the style-0 carrier of the T73 recipe, and the tables that put the new numbers beside the stored ones.  The band-swap replays are the T73 / T86
tools, unchanged.  Everything is written under ``logs/sonata_style0/t7/``; run directories under ``$SCRATCH/tmp/sonata_style0/t7/``.

    scripts/aeroenv.sh python tools/sonata_style0_t7.py decks                  # 8 decks + gates G-C2, G-K, G-S -> decks.json, deck_sha_<case>.txt
    scripts/aeroenv.sh python tools/sonata_style0_t7.py gate-prefix            # G-C1: old-blade decks against the stored run.out rows -> gate_prefix.json
    scripts/aeroenv.sh python tools/sonata_style0_t7.py means --cases flex_bem_lc rigid_bem_lc [flex_w8 flex_w8z]   # -> means_style0.json (merged by case)
    scripts/aeroenv.sh python tools/sonata_style0_t7.py of-sets                # C06 carrier from T84's style-0 runs -> c06/of_sets_style0.json, c06/rebase_style0.json, G-B0c'
    scripts/aeroenv.sh python tools/sonata_style0_t7.py read --stage z|fc|c07|c06   # tables beside the stored numbers -> table_<stage>.{md,json}
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
SCRATCH = Path(os.environ.get("SCRATCH", "/scratch/leahk/eduardo.donestevez"))
T38_RUNS = SCRATCH / "l5_twoway/t38"
WORK = SCRATCH / "tmp/sonata_style0/t7"
OUT = REPO / "logs/sonata_style0/t7"
BLADE = "IEA-15-240-RWT_BeamDyn_blade.dat"
T2_BLADE = REPO / "logs/sonata_style0/t2/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_t2.dat"
T2_BLADE_SHA = "1891864880f08d07755d31fa745dc6231545d9ff6ae8a227c1cef2edafee853b"
STORED_RIGID_BLADE_SHA = "fc143a7dc32c11556b0c"  # prefix, T38 rigid_bem_lc
RIGID_SCALE = 1.0e3
GATE_PREFIX_TMAX = 4.0
LIMIT_PART_PP, LIMIT_EFFECT_PP = 0.2, 0.05  # README 5.3: S5 L185 (1) resolution; the additivity limit of T73 / T86
GATE_B0C_PP = 0.05  # README 6, G-B0c'
TMAX_COMPLETE_MARGIN = 0.2  # T38 ``is_complete``

# case -> (stored deck, blade: "t2" | "rigid" | None = the stored blade, TMax rewrite or None)
CASES = {
    "flex_w8": ("flex_w8", "t2", None),
    "flex_w8z": ("flex_w8z", "t2", None),
    "flex_bem_lc": ("flex_bem_lc", "t2", None),
    "rigid_bem_lc": ("rigid_bem_lc", "rigid", None),
    "pre_flex_w8": ("flex_w8", None, GATE_PREFIX_TMAX),
    "pre_flex_w8z": ("flex_w8z", None, GATE_PREFIX_TMAX),
    "old_flex_bem_lc": ("flex_bem_lc", None, None),
    "old_rigid_bem_lc": ("rigid_bem_lc", None, None),
}


def sha256(p: Path) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


# ------------------------------------------------------------------------------------------------------------
# decks
# ------------------------------------------------------------------------------------------------------------
def input_files(d: Path) -> list[str]:
    """The input files of a deck directory: every ``*.dat`` and ``run.fst`` (outputs and checkpoints are not inputs)."""
    return sorted([p.name for p in Path(d).glob("*.dat")] + (["run.fst"] if (Path(d) / "run.fst").exists() else []))


def deck_diff(a: Path, b: Path) -> list[str]:
    """Names of the input files whose bytes differ between two deck directories, or that exist on one side only."""
    names = sorted(set(input_files(a)) | set(input_files(b)))
    return [n for n in names if not ((Path(a) / n).exists() and (Path(b) / n).exists() and sha256(Path(a) / n) == sha256(Path(b) / n))]


def _set_key_value(text: str, key: str, value: str) -> str:
    out = []
    for ln in text.split("\n"):
        parts = ln.split(None, 1)
        out.append(f"{value} {parts[1]}" if len(parts) == 2 and parts[1].split()[:1] == [key] else ln)
    return "\n".join(out)


def build_deck(src: Path, dst: Path, blade: Path | None = None, tmax: float | None = None) -> dict:
    """Copy the input files of the stored deck ``src`` into the NEW directory ``dst`` (an existing one is refused), with the blade file replaced by ``blade`` and, for a prefix, ``TMax`` and ``ChkptTime``
    (99999) rewritten; nothing else changes.  Returns the sha256 of every input of the new deck."""
    src, dst = Path(src), Path(dst)
    dst.mkdir(parents=True, exist_ok=False)
    for name in input_files(src):
        shutil.copy2(Path(blade) if (blade is not None and name == BLADE) else src / name, dst / name)
    if tmax is not None:
        fst = (dst / "run.fst").read_text()
        fst = _set_key_value(_set_key_value(fst, "TMax", f"{tmax}"), "ChkptTime", "99999.0")
        (dst / "run.fst").write_text(fst)
    return {"sha256": {n: sha256(dst / n) for n in input_files(dst)}}


def _is_matrix_line(line: str) -> bool:
    toks = line.split()
    if len(toks) != 6:
        return False
    try:
        [float(t) for t in toks]
    except ValueError:
        return False
    return True


def blade_matrix_only(old: str, new: str) -> dict:
    """G-S: the two blade files have the same number of lines and differ in 6-number matrix lines only."""
    a, b = old.split("\n"), new.split("\n")
    if len(a) != len(b):
        return {"pass": False, "n_diff": None, "n_nonmatrix": None, "reason": f"{len(a)} lines against {len(b)}"}
    diff = [i for i, (x, y) in enumerate(zip(a, b, strict=True)) if x != y]
    non = [i for i in diff if not (_is_matrix_line(a[i]) and _is_matrix_line(b[i]))]
    return {"pass": not non, "n_diff": len(diff), "n_nonmatrix": len(non), "first_nonmatrix": non[:3]}


def rigid_blade(text: str, scale: float = RIGID_SCALE) -> str:
    """The stored construction of the rigid blade (``tools/l5tw_t3_run.py decks``): stiffness x ``scale``, mass unchanged."""
    import l5_twoway_openfast_deck as D

    return D.scale_bd_stiffness(text, scale)


# ------------------------------------------------------------------------------------------------------------
# G-C1: the old-blade deck reproduces the stored rows as text
# ------------------------------------------------------------------------------------------------------------
def _data_start(fh) -> tuple[str, int, list[str]]:
    """Read lines up to and including the ``Time`` header and the units line; returns (names line, number of lines read, [names, units])."""
    n = 0
    for ln in fh:
        n += 1
        if ln.startswith("Time"):
            return ln, n, [ln.strip(), next(fh).strip()]
    raise ValueError("no Time header")


def compare_runs(stored_out: Path, new_out: Path) -> dict:
    """The rows of ``new_out`` against the first rows of ``stored_out`` field by field as TEXT (the preamble with the dates is not compared; the channel names and units are).  PASS = same channels, no
    more rows than the stored run, every field equal; otherwise the number of differing rows and the largest relative difference of the numeric fields are reported.  The stored file is read only as far as needed."""
    with open(new_out) as fn:
        _, _, head_new = _data_start(fn)
        rows_new = [ln.split() for ln in fn if ln.strip()]
    with open(stored_out) as fs:
        _, _, head_st = _data_start(fs)
        rows_st = []
        for ln in fs:
            if len(rows_st) >= len(rows_new):
                break
            if ln.strip():
                rows_st.append(ln.split())
    n_diff, max_rel = 0, 0.0
    for a, b in zip(rows_st, rows_new, strict=False):
        if a == b:
            continue
        n_diff += 1
        if len(a) == len(b):
            for x, y in zip(a, b, strict=True):
                if x != y:
                    try:
                        fx, fy = float(x), float(y)
                        max_rel = max(max_rel, abs(fy - fx) / max(abs(fx), 1e-300))
                    except ValueError:
                        max_rel = float("inf")
        else:
            max_rel = float("inf")
    header_equal = head_st == head_new
    longer = len(rows_new) > len(rows_st)
    return {"pass": bool(header_equal and not longer and n_diff == 0 and len(rows_new) > 0), "n_rows": len(rows_new), "n_stored_rows_read": len(rows_st), "n_diff_rows": n_diff, "max_rel": max_rel, "header_equal": header_equal,
            "new_longer_than_stored": longer}


# ------------------------------------------------------------------------------------------------------------
# README 5.3: classes
# ------------------------------------------------------------------------------------------------------------
def classify_move(old: float, new: float, limit: float) -> str:
    """unchanged = |new - old| <= limit and the same sign; moved = larger, same sign; sign changed = the signs differ and both |.| > limit; otherwise (signs differ, one side inside +-limit) 'crosses the resolution'."""
    same_sign = (old >= 0) == (new >= 0)
    if same_sign:
        return "unchanged" if abs(new - old) <= limit + 1e-12 else "moved"
    return "sign changed" if (abs(old) > limit and abs(new) > limit) else "crosses the resolution"


# ------------------------------------------------------------------------------------------------------------
# Z5 / Z6 parts and the 8 D rows
# ------------------------------------------------------------------------------------------------------------
def z_parts(ours: dict, zhou: dict, flex: dict, rigid: dict) -> dict:
    """OpenFAST's D (pp of rigid) of ``flex`` / ``rigid`` (``last`` records), part A = ours minus OpenFAST, part B = OpenFAST minus Zhou; ``ours`` / ``zhou`` = {"D3": thrust, "D1": power} in pp."""
    of = {"D3": 100 * (flex["thrust_MN"] / rigid["thrust_MN"] - 1), "D1": 100 * (flex["power_MW"] / rigid["power_MW"] - 1)}
    return {name: {"of": of[k], "ours": ours[k], "zhou": zhou[k], "part_a": ours[k] - of[k], "part_b": of[k] - zhou[k]} for name, k in (("thrust", "D3"), ("power", "D1"))}


FC_ROWS = ("delta_thrust", "delta_power", "flex_power", "tip_flap", "tip_edge", "tip_twist")


def fc_rows(last: dict, complete: set) -> dict:
    """T38 README 14.4 on the runs ``last`` (``last`` records by case name) that are in ``complete``: the coupled BEM -> OLAF term of every row in both sets and the pre-set verdict (imported, no allowance)."""
    import l5tw_t38_fluid_term as T38

    gaps = T38.coupled_gaps()
    out = {}
    for row in FC_ROWS:
        terms: dict[str, float | None] = {}
        for w in ("w8", "w8z"):
            f, r = f"flex_{w}", f"rigid_ed_{w}"
            if not {f, r, "flex_bem_lc", "rigid_bem_lc"} <= set(complete):
                terms[w] = None
            elif row.startswith("delta"):
                key = "thrust_MN" if row.endswith("thrust") else "power_MW"
                d = lambda a, b, key=key: 100 * (last[a][key] / last[b][key] - 1)  # noqa: E731
                terms[w] = T38.coupled_term("delta", d("flex_bem_lc", "rigid_bem_lc"), d(f, r))
            elif row == "flex_power":
                terms[w] = T38.coupled_term("flex_power", last["flex_bem_lc"]["power_MW"], last[f]["power_MW"])
            else:
                key = {"tip_flap": "tip_flap_m", "tip_edge": "tip_edge_m", "tip_twist": "tip_twist_deg"}[row]
                terms[w] = T38.coupled_term(row, last["flex_bem_lc"][key], last[f][key])
        out[row] = T38.coupled_verdict(gaps[row], terms) | {"terms": terms, "gap": gaps[row]}
    return out


def rebase_rows(q0_table: dict) -> dict:
    """The table the T73 ``report`` reads for its q0 references (``rows`` with ``id`` D1-D3 and ``q0``), from T84's corrected q0 ladder."""
    t = q0_table["table"]
    return {"rows": [{"id": i, "q0": t[k]["richardson"]["q0_last"]} for i, k in (("D1", "delta_power"), ("D2", "delta_torque"), ("D3", "delta_thrust"))]}


# ------------------------------------------------------------------------------------------------------------
# commands
# ------------------------------------------------------------------------------------------------------------
def _write(path: Path, doc) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(doc, indent=1, sort_keys=True, default=float))


def cmd_decks(a) -> int:
    WORK.mkdir(parents=True, exist_ok=True)
    if not (WORK / "common").exists():
        (WORK / "common").symlink_to(SCRATCH / "l5_twoway/t3/common")
    old_flex_blade = (T38_RUNS / "flex_bem_lc" / BLADE).read_text()
    gates = {"G-K": {"rule": "scale_bd_stiffness(old flex blade, 1e3) reproduces the stored rigid blade byte for byte"}}
    scaled_old = rigid_blade(old_flex_blade)
    stored_rigid = (T38_RUNS / "rigid_bem_lc" / BLADE).read_text()
    gates["G-K"]["pass"] = scaled_old == stored_rigid and hashlib.sha256(stored_rigid.encode()).hexdigest().startswith(STORED_RIGID_BLADE_SHA)
    t2_text = T2_BLADE.read_text()
    gates["G-T2-sha"] = {"pass": sha256(T2_BLADE) == T2_BLADE_SHA, "sha256": sha256(T2_BLADE)}
    gates["G-S"] = blade_matrix_only(old_flex_blade, t2_text) | {"vs": "stored flex blade"}
    gates["G-S-rigid"] = blade_matrix_only(stored_rigid, rigid_blade(t2_text)) | {"vs": "stored rigid blade"}
    recs = {}
    for case, (stored, which, tmax) in CASES.items():
        blade = None
        if which == "t2":
            blade = T2_BLADE
        elif which == "rigid":
            blade = WORK / "rigid_blade_style0.dat"
            if not blade.exists():
                blade.write_text(rigid_blade(t2_text))
        rec = build_deck(T38_RUNS / stored, WORK / case, blade=blade, tmax=tmax)
        diff = deck_diff(T38_RUNS / stored, WORK / case)
        want = [BLADE] if which else (["run.fst"] if tmax is not None else [])
        rec["diff_vs_stored"], rec["expected_diff"], rec["G-C2"] = diff, want, diff == want
        if which == "t2":
            rec["G-C2"] = rec["G-C2"] and rec["sha256"][BLADE] == T2_BLADE_SHA
        if which == "rigid":
            rec["G-C2"] = rec["G-C2"] and rec["sha256"][BLADE] == hashlib.sha256(rigid_blade(t2_text).encode()).hexdigest()
        recs[case] = rec
        (OUT / f"deck_sha_{case}.txt").write_text("".join(f"{h}  {n}\n" for n, h in sorted(rec["sha256"].items())))
    doc = {"gates": gates, "decks": recs, "work": str(WORK), "pass": all(g["pass"] for g in gates.values()) and all(r["G-C2"] for r in recs.values())}
    _write(OUT / "decks.json", doc)
    print(json.dumps({"pass": doc["pass"], "gates": {k: g["pass"] for k, g in gates.items()}, "G-C2": {k: r["G-C2"] for k, r in recs.items()}}, indent=1))
    return 0 if doc["pass"] else 3


def cmd_gate_prefix(a) -> int:
    res = {}
    for case, (stored, which, _tmax) in CASES.items():
        if which is not None:
            continue
        res[case] = compare_runs(T38_RUNS / stored / "run.out", WORK / case / "run.out") if (WORK / case / "run.out").exists() else {"pass": False, "reason": "no run.out"}
    doc = {"pass": all(r["pass"] for r in res.values()) and len(res) == 4, "cases": res, "rule": "README 2, G-C1: every printed row equal as text"}
    _write(OUT / "gate_prefix.json", doc)
    print(json.dumps({k: (v["pass"], v.get("n_rows"), v.get("n_diff_rows"), v.get("max_rel")) for k, v in res.items()}), "PASS" if doc["pass"] else "FAIL")
    return 0 if doc["pass"] else 3


def _tmax_of(deck: Path) -> float:
    for ln in (deck / "run.fst").read_text().split("\n"):
        parts = ln.split()
        if len(parts) >= 2 and parts[1] == "TMax":
            return float(parts[0])
    raise ValueError("no TMax")


def cmd_means(a) -> int:
    import l5tw_t38_fluid_term as T38

    path = OUT / "means_style0.json"
    doc = json.loads(path.read_text()) if path.exists() else {}
    for case in a.cases:
        d = WORK / case
        rec = T38.run_means(d / "run.out")
        log = (d / "run.log").read_text(errors="replace") if (d / "run.log").exists() else ""
        rec["tmax"] = _tmax_of(d)
        rec["terminated_normally"] = "OpenFAST terminated normally" in log.replace("\r", "\n")
        rec["complete"] = bool(rec["terminated_normally"] and rec["t_end"] >= rec["tmax"] - TMAX_COMPLETE_MARGIN)
        rec["run_out_sha256"] = sha256(d / "run.out")
        doc[case] = rec
        r = rec["last"]
        print(f"{case:14s} complete {rec['complete']} t_end {rec['t_end']:.2f}/{rec['tmax']} thrust {r['thrust_MN']:.6f} MN power {r['power_MW']:.5f} MW flap {r.get('tip_flap_m', float('nan')):.4f} edge {r.get('tip_edge_m', float('nan')):.4f}")
    _write(path, doc)
    return 0


def cmd_of_sets(a) -> int:
    import l5tw_t68_span as SP

    old = json.loads((REPO / "logs/l5_twoway/t68/of_sets.json").read_text())
    r84 = SCRATCH / "l5_twoway/t84/style0"
    r44 = SCRATCH / "l5_twoway/t44"
    paths = ((r84 / "ref_dt0025/flex/run.out", r44 / "ref_dt0025/rigid/run.out"), (r84 / "ref_dt00125/flex/run.out", r44 / "ref_dt00125/rigid/run.out"))
    flex, rigid = SP._read_pair(paths)
    geo = SP.read_of_run(paths[1][0])
    flex["kp"], flex["z_qp"], rigid["kp"], rigid["z_qp"] = geo["kp"], geo["z_qp"], geo["kp"], geo["z_qp"]
    d = SP.rotor_deltas(flex["rotor"], rigid["rotor"])
    q0 = json.loads((REPO / "logs/l5_twoway/t84/of_style0/q0_table.json").read_text())
    ref = {r["id"]: r["q0"] for r in rebase_rows(q0)["rows"]}
    gate = {k: d[k] - ref[k] for k in ("D1", "D2", "D3")}
    gate_pass = max(abs(v) for v in gate.values()) <= GATE_B0C_PP
    doc = {"sets": {"stored": old["sets"]["stored"], "carrier_fo": {"flex": flex, "rigid": rigid, "D": d}},
           "provenance": {"flex": [str(p[0]) for p in paths], "rigid": [str(p[1]) for p in paths], "note": "carrier_fo of T68 with the flexible runs of T84 style 0; rigid = the stored q0 rigid runs; stored set = T68's"}}
    _write(OUT / "c06/of_sets_style0.json", doc)
    _write(OUT / "c06/rebase_style0.json", rebase_rows(q0))
    _write(OUT / "c06/gate_b0c.json", {"D": d, "q0_corrected": ref, "diff_pp": gate, "limit_pp": GATE_B0C_PP, "pass": bool(gate_pass)})
    print(f"carrier_fo style 0: D1-D3 {d}; minus corrected q0 {gate}; limit {GATE_B0C_PP}: {'PASS' if gate_pass else 'FAIL'}")
    return 0 if gate_pass else 3


def _old_means() -> dict:
    return json.loads((REPO / "logs/l5_twoway/t38/means.json").read_text())


def _ours_zhou() -> tuple[dict, dict]:
    z = {r["q"]: r for r in json.loads((REPO / "logs/l5_twoway/t71/zhou.json").read_text())["rows"]}
    t, p = "flex-minus-rigid thrust % of rigid", "flex-minus-rigid power % of rigid"
    return {"D3": z[t]["ours"], "D1": z[p]["ours"]}, {"D3": z[t]["zhou"], "D1": z[p]["zhou"]}


def _fmt(x, nd=4) -> str:
    return "n/a" if x is None else f"{x:+.{nd}f}"


def cmd_read(a) -> int:
    stage = a.stage
    new = json.loads((OUT / "means_style0.json").read_text()) if (OUT / "means_style0.json").exists() else {}
    old = _old_means()
    lines, rec = [], {}
    if stage == "z":
        ours, zhou = _ours_zhou()
        need = ("flex_bem_lc", "rigid_bem_lc")
        if not all(n in new and new[n]["complete"] for n in need):
            print("flex_bem_lc / rigid_bem_lc of style 0 not COMPLETE: no Z table")
            return 4
        z_old = z_parts(ours, zhou, old["flex_bem_lc"]["last"], old["rigid_bem_lc"]["last"])
        z_new = z_parts(ours, zhou, new["flex_bem_lc"]["last"], new["rigid_bem_lc"]["last"])
        z_mix = z_parts(ours, zhou, new["flex_bem_lc"]["last"], old["rigid_bem_lc"]["last"])  # style-0 flexible against the STORED rigid: what the rigid twin changes
        lines = ["| row | part | style 2 (stored) | style 0 | change | class (0.2 pp) |", "|---|---|---|---|---|---|"]
        for row in ("thrust", "power"):
            for part, nm in (("of", "OpenFAST D"), ("part_a", "A = ours - OpenFAST"), ("part_b", "B = OpenFAST - Zhou")):
                o, n = z_old[row][part], z_new[row][part]
                cls = "-" if part == "of" else classify_move(o, n, LIMIT_PART_PP)
                lines.append(f"| Z{5 if row == 'thrust' else 6} {row} | {nm} | {_fmt(o)} | {_fmt(n)} | {_fmt(n - o)} | {cls} |")
        lines += ["", "Rigid twin (style 0 `rigid_bem_lc` against the stored one): " + ", ".join(f"{k} {new['rigid_bem_lc']['last'][k]:.6f} vs {old['rigid_bem_lc']['last'][k]:.6f} ({100 * (new['rigid_bem_lc']['last'][k] / old['rigid_bem_lc']['last'][k] - 1):+.5f} %)" for k in ("thrust_MN", "power_MW", "torque_MNm")),
                  f"Thrust / power D with the STORED rigid twin instead: {z_mix['thrust']['of']:+.4f} / {z_mix['power']['of']:+.4f} pp (with the style-0 twin {z_new['thrust']['of']:+.4f} / {z_new['power']['of']:+.4f})", "",
                  "OpenFAST tips and rotor (last whole revolution): " + "; ".join(f"{k}: {old['flex_bem_lc']['last'][k]:+.5f} -> {new['flex_bem_lc']['last'][k]:+.5f}" for k in ("thrust_MN", "power_MW", "tip_flap_m", "tip_edge_m", "tip_twist_deg")),
                  "Drift of the last revolution (style 0, % per rev, thrust / power): " + f"{100 * (new['flex_bem_lc']['last']['thrust_MN'] / new['flex_bem_lc']['prev']['thrust_MN'] - 1):+.5f} / {100 * (new['flex_bem_lc']['last']['power_MW'] / new['flex_bem_lc']['prev']['power_MW'] - 1):+.5f}"]
        rec = {"old": z_old, "new": z_new, "new_with_stored_rigid": z_mix}
    elif stage == "fc":
        rl, complete = {n: old[n]["last"] for n in ("rigid_ed_w8", "rigid_ed_w8z")}, {"rigid_ed_w8", "rigid_ed_w8z"}
        for n in ("flex_bem_lc", "rigid_bem_lc", "flex_w8", "flex_w8z"):
            if n in new:
                rl[n] = new[n]["last"]
                if new[n]["complete"]:
                    complete.add(n)
        rows_new = fc_rows(rl, complete)
        rows_old = json.loads((REPO / "logs/l5_twoway/t38/coupled.json").read_text())["rows"]
        lines = ["| row | gap | term w8 (style 2 -> 0) | term w8z (style 2 -> 0) | verdict style 2 | verdict style 0 | change (pp rows, 0.2) |", "|---|---|---|---|---|---|---|"]
        for row in FC_ROWS:
            o, n = rows_old[row], rows_new[row]
            ch = " / ".join("n/a" if n["terms"][w] is None else classify_move(o["terms"][w], n["terms"][w], LIMIT_PART_PP) for w in ("w8", "w8z")) if row.startswith("delta") else "-"
            chg = "" if n["verdict"] in ("INCOMPLETE", o["verdict"]) else " CHANGED"
            lines.append(f"| {row} | {_fmt(n['gap'])} | {_fmt(o['terms']['w8'])} -> {_fmt(n['terms']['w8'])} | {_fmt(o['terms']['w8z'])} -> {_fmt(n['terms']['w8z'])} | {o['verdict']} | {n['verdict']}{chg} | {ch} |")
        rec = {"old": rows_old, "new": rows_new, "complete": sorted(complete)}
    elif stage == "c07":
        t_old = json.loads((REPO / "logs/l5_twoway/t86/table.json").read_text())
        t_new = json.loads((OUT / "c07/table.json").read_text())
        lines = ["| row | channel | style 2 (T86) | style 0 | change | class (0.05 pp) |", "|---|---|---|---|---|---|"]
        by_old = {r["id"]: r for r in t_old["rows"]}
        for r in t_new["rows"]:
            for k in ("D3", "D1"):
                o, n = by_old[r["id"]]["effect"][k], r["effect"][k]
                lines.append(f"| {r['id']} | {k} | {_fmt(o)} | {_fmt(n)} | {_fmt(n - o)} | {classify_move(o, n, LIMIT_EFFECT_PP)} |")
        sa = t_new["split"]["ours_minus_of"]
        lines += ["", f"Part A (ours - OpenFAST) with this table's own means: D3 {sa['D3']:+.4f}, D1 {sa['D1']:+.4f}; share of part A closed by flap + edge + whole twist (D3): {t_new['reading']['share_of_thrust_part_flap_edge_twist']['D3']:.3f} (style 2: {t_old['reading']['share_of_thrust_part_flap_edge_twist']['D3']:.3f})",
                  "The T86 `class` and the quoted-split gate in this table guard the OLD numbers and are not read (README 6)."]
        rec = {"old": t_old["rows"], "new": t_new["rows"], "gates_new": t_new["gates"]}
    elif stage == "c06":
        t_old = json.loads((REPO / "logs/l5_twoway/t73/table.json").read_text())
        t_new = json.loads((OUT / "c06/table.json").read_text())
        lines = ["| row | definition | channel | style 2 (T73) | style 0 | change | class (0.05 pp) |", "|---|---|---|---|---|---|---|"]
        by_old = {r["id"]: r for r in t_old["rows"]}
        for r in t_new["rows"]:
            for d in ("nodal", "ccb"):
                for k in ("D3", "D1"):
                    o, n = by_old[r["id"]]["effect"][d][k], r["effect"][d][k]
                    lines.append(f"| {r['id']} | {d} | {k} | {_fmt(o)} | {_fmt(n)} | {_fmt(n - o)} | {classify_move(o, n, LIMIT_EFFECT_PP)} |")
        lines += ["", "The T73 reproduction gate (L178 f) and the share columns guard / refer to the OLD carrier; the reproduction gate fails by construction and is not applied (README 6)."]
        rec = {"old": t_old["rows"], "new": t_new["rows"], "gates_new": t_new["gates"]}
    else:
        raise SystemExit(f"unknown stage {stage}")
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"table_{stage}.md").write_text("\n".join(lines) + "\n")
    _write(OUT / f"table_{stage}.json", rec)
    print("\n".join(lines))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("decks").set_defaults(fn=cmd_decks)
    sub.add_parser("gate-prefix").set_defaults(fn=cmd_gate_prefix)
    p = sub.add_parser("means")
    p.add_argument("--cases", nargs="+", required=True, choices=[c for c, v in CASES.items() if v[1] is not None])
    p.set_defaults(fn=cmd_means)
    sub.add_parser("of-sets").set_defaults(fn=cmd_of_sets)
    p = sub.add_parser("read")
    p.add_argument("--stage", required=True, choices=["z", "fc", "c07", "c06"])
    p.set_defaults(fn=cmd_read)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    raise SystemExit(main())
