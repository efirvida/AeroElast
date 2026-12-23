"""L5 two-way T110 (S14 S17; item (d) of L230): a scheme- and gravity-matched OpenFAST reference with the deck blade for the Zhou rows Z5, Z6, Z8, Z9b, Z9c.

Pre-set (never edited after its sha256 was taken): ``logs/l5_twoway/t110/README.md``; this tool implements its sections 3, 6 and 7 and nothing else.  BEM cases only
(AeroDyn BEM_Mod 1), loose coupling (ModCoupling 1), the T38 ``lc`` family: the T3 decks with tilt / cone 0, ``OutFmt`` ES16.8E3, gravity 9.80665 on the flexible cases, DT 0.01 s
(and 0.015 / 0.020 s for the glue-step bracket of the deck pair).  The decks are the ones ``tools/l5tw_t38_fluid_term.py`` ``write_deck`` writes; only the blade table (style 2,
style 0, style 0R) and the glue step are edited afterwards.  Nothing of ours is re-measured here.

Commands (repo root, through ``scripts/aeroenv.sh``; the OpenFAST runs are a SLURM job, ``scripts/slurm/l5_t110_run.sbatch``)::

    scripts/aeroenv.sh python tools/l5tw_t110_matched.py decks     # write the nine decks under $SCRATCH/l5_twoway/t110/<case>, manifest.json (sha256, sources, deck diff against the stored deck)
    scripts/aeroenv.sh python tools/l5tw_t110_matched.py means     # last-revolution means of every finished run -> logs/l5_twoway/t110/means.json
    scripts/aeroenv.sh python tools/l5tw_t110_matched.py report    # means.json + the stored T38 means -> report.json / report.md (rows, placement, lag, gates G1-G5)
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
from itertools import zip_longest
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t38_fluid_term as T38  # noqa: E402

SCRATCH = Path(os.environ.get("SCRATCH", "/scratch/leahk/eduardo.donestevez"))
RUNS = SCRATCH / "l5_twoway/t110"
OUT = REPO / "logs/l5_twoway/t110"
BLADE = "IEA-15-240-RWT_BeamDyn_blade.dat"

# README section 5: the SONATA tables (the deck blade is read from ``<OFD>/openfast/<structure>``, as the stored ``deck_flex_bem_g``).
TABLES = {
    "s2": REPO / "logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat",
    "s0": REPO / "logs/sonata_style0/t2/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_t2.dat",
    "s0r": REPO / "logs/l5_twoway/t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat",
}

# README section 1: ours (T94 ZHOU_ROWS.md:136-142, N20, run 11792251), Zhou (Table 6 rounded entries p11, Table 4 "Present" p10), resolution rho (T94, unchanged).
ROWS = {
    "Z5": {"quantity": "D thrust [pp of rigid]", "ours": -11.5427, "zhou": -13.0435, "rho": 0.2},
    "Z6": {"quantity": "D power [pp of rigid]", "ours": -6.8471, "zhou": -8.3799, "rho": 0.2},
    "Z7": {"quantity": "tip flap [m]", "ours": 13.7782, "zhou": 13.86, "rho": 0.24, "info_only": True},
    "Z8": {"quantity": "tip edge [m]", "ours": -1.3919, "zhou": -1.22, "rho": 0.05},
    "Z9b": {"quantity": "tip torsion, slab z 117 [deg]", "ours": -3.3320, "zhou": -3.60, "rho": 0.17},
    "Z9c": {"quantity": "tip torsion, last slab [deg]", "ours": -3.3156, "zhou": -3.60, "rho": 0.17},
}
CLASSED = [k for k, v in ROWS.items() if not v.get("info_only")]
T104_CLASS = {"Z5": "NOT EXPLAINED", "Z6": "NOT EXPLAINED", "Z8": "PARTLY", "Z9b": "NOT EXPLAINED", "Z9c": "NOT EXPLAINED"}  # L228, carried unchanged (README section 3)
TIP = {"Z7": "tip_flap_m", "Z8": "tip_edge_m", "Z9b": "tip_twist_deg", "Z9c": "tip_twist_deg"}


# ---------------------------------------------------------------------------------------------------------------
# arithmetic and the rules of README section 6
# ---------------------------------------------------------------------------------------------------------------
def delta_pct(flex: float, rigid: float) -> float:
    """Flexible minus rigid, % of rigid: 100 (flex / rigid - 1) (the definition of Z5 / Z6 and of ``means`` D1-D3)."""
    return 100.0 * (flex / rigid - 1.0)


def split(ours: float, zhou: float, m: float) -> dict[str, float]:
    """G = ours - Zhou = A + B with A = ours - M (ours against the OpenFAST carrier) and B = M - Zhou (the carrier against Zhou)."""
    return {"G": ours - zhou, "A": ours - m, "B": m - zhou}


def placement(ours: float, zhou: float, m: float, rho: float) -> str:
    """README section 6: where the gap sits against one carrier.  A description, never an attribution."""
    s = split(ours, zhou, m)
    if abs(s["G"]) <= rho:
        raise ValueError(f"gap {s['G']:+.4f} is inside the resolution {rho}: nothing to place")
    a_in, b_in = abs(s["A"]) <= rho, abs(s["B"]) <= rho
    if a_in and b_in:
        return "UNRESOLVED"
    if b_in:
        return "PLACED-OURS"
    if a_in:
        return "PLACED-BETWEEN"
    return "SPLIT" if s["A"] * s["B"] > 0 else "OPPOSED"


def row_values(flex_case: dict, rigid_last: dict) -> dict[str, float]:
    """Row values of one flexible case (``run_means`` record) and its rigid twin's ``last`` record; Z9b and Z9c read the one BeamDyn tip-node rotation (README section 4)."""
    last = flex_case["last"]
    out = {"Z5": delta_pct(last["thrust_MN"], rigid_last["thrust_MN"]), "Z6": delta_pct(last["power_MW"], rigid_last["power_MW"])}
    out.update({row: last[key] for row, key in TIP.items()})
    return out


def predict(stored: dict) -> dict[str, float]:
    """README section 3: the stored tight deck carrier plus the stored scheme offset (loose minus tight) of style 2, gravity on; ``stored`` = T38 ``means.json``."""
    def vals(flex: str, rigid: str) -> dict[str, float]:
        return row_values(stored[flex], stored[rigid]["last"])

    loose, tight, deck = vals("flex_bem_g_lc", "rigid_bem_lc"), vals("flex_bem_g", "rigid_bem"), vals("deck_flex_bem_g", "deck_rigid_bem")
    return {row: deck[row] + loose[row] - tight[row] for row in deck}


def lag_reading(d_ref: float, points: list[tuple[float, float | None]], rho: float) -> str:
    """README section 6 (item L): the delta at each larger glue step against the one at DT 0.010; a failed run (None) is not a point."""
    sensitive = any(abs(d - d_ref) > rho for _, d in points if d is not None)
    return "SCHEME-SENSITIVE" if sensitive else "SCHEME-INSENSITIVE"


def gate_reproduce(new: dict, stored: dict, rel: float, keys: tuple[str, ...]) -> dict:
    """Largest relative difference of ``keys`` between a new ``last`` record and the stored one."""
    worst = max(abs(new[k] / stored[k] - 1.0) for k in keys)
    return {"ok": worst <= rel, "max_rel": worst, "rel_limit": rel}


def diff_decks(a: Path, b: Path, names: list[str] | None = None) -> dict[str, list]:
    """File by file, the differing lines of two deck directories as ``(line number, a, b)`` (decks edited by value keep their line layout); a file present in only one is listed as such.
    ``names`` restricts the comparison (the run outputs of a stored directory are not deck inputs)."""
    out: dict[str, list] = {}
    listing = names if names is not None else sorted({p.name for p in a.iterdir() if p.is_file()} | {p.name for p in b.iterdir() if p.is_file()})
    for name in listing:
        fa, fb = a / name, b / name
        if not (fa.exists() and fb.exists()):
            out[name] = [("only in " + (a.name if fa.exists() else b.name),)]
            continue
        rows = [(i + 1, x or "", y or "") for i, (x, y) in enumerate(zip_longest(fa.read_text().splitlines(), fb.read_text().splitlines())) if x != y]
        if rows:
            out[name] = rows
    return out


# ---------------------------------------------------------------------------------------------------------------
# the cases (README section 7) and their decks
# ---------------------------------------------------------------------------------------------------------------
def case_table() -> dict[str, dict]:
    """name -> {structure, table, gravity, dt}: BEM, loose (ModCoupling 1); flexible cases gravity on, rigid twins gravity off (a x1e3 blade does not deflect)."""
    t: dict[str, dict] = {
        "s2_g_lc": {"structure": "flex", "table": "s2", "gravity": True, "dt": 0.01},
        "deck_g_lc": {"structure": "flex", "table": "deck", "gravity": True, "dt": 0.01},
        "deck_r_lc": {"structure": "rigid", "table": "deck", "gravity": False, "dt": 0.01},
        "s0_g_lc": {"structure": "flex", "table": "s0", "gravity": True, "dt": 0.01},
        "s0r_g_lc": {"structure": "flex", "table": "s0r", "gravity": True, "dt": 0.01},
    }
    for tag, dt in (("d015", 0.015), ("d020", 0.02)):
        t[f"deck_g_lc_{tag}"] = {"structure": "flex", "table": "deck", "gravity": True, "dt": dt}
        t[f"deck_r_lc_{tag}"] = {"structure": "rigid", "table": "deck", "gravity": False, "dt": dt}
    return t


def partner(name: str) -> str:
    """The rigid twin a flexible case is read against: the same-DT deck twin for the deck pairs, the stored ``rigid_bem_lc`` (blade-table independent, G2) for the SONATA tables."""
    if name.startswith("deck_g_lc"):
        return name.replace("deck_g_lc", "deck_r_lc")
    return "rigid_bem_lc"


def write_case(name: str, spec: dict) -> dict:
    """``T38.write_deck`` of the ``lc`` family (BEM) with the deck blade or the SONATA table, then the glue step; returns the manifest record."""
    table = spec["table"]
    if table != "deck" and not TABLES[table].exists():
        raise FileNotFoundError(f"table {table}: {TABLES[table]} not found")
    spec38 = {"structure": spec["structure"], "wake": "bem", "gravity": spec["gravity"], "family": "lc"}
    if table == "deck":
        spec38["deck_blade"] = True
    saved = T38.RUNS
    T38.RUNS = RUNS
    try:
        info = T38.write_deck(name, spec38)
    finally:
        T38.RUNS = saved
    d = RUNS / name
    if abs(spec["dt"] - T38.DT) > 1e-12:
        (d / "run.fst").write_text(T38.D.set_key((d / "run.fst").read_text(), "DT", f"{spec['dt']:.6f}"))
    source = T38.OFD / "openfast" / spec["structure"] / BLADE if table == "deck" else TABLES[table]
    if table != "deck":
        shutil.copy2(source, d / BLADE)
    info.update({"table": table, "dt": spec["dt"], "blade_source": str(source), "blade_sha256": T38.D.sha256(source)})
    info["sha256"] = {f.name: T38.D.sha256(f) for f in sorted(d.glob("*.dat")) + [d / "run.fst"]}
    return info


def cmd_decks(a) -> int:
    table = case_table()
    names = a.only or list(table)
    man = {n: write_case(n, table[n]) for n in names}
    # G3: the generated deck of the main case differs from the stored tight deck only in the coupling line of run.fst
    stored = T38.OFD / "t38" / "deck_flex_bem_g"
    if "deck_g_lc" in man and stored.exists():
        diff = diff_decks(RUNS / "deck_g_lc", stored, [f.name for f in sorted((RUNS / "deck_g_lc").glob("*.dat"))] + ["run.fst"])
        man["deck_g_lc"]["G3_diff_vs_stored_deck_flex_bem_g"] = dict(diff)
        man["deck_g_lc"]["G3_ok"] = list(diff) == ["run.fst"] and len(diff["run.fst"]) == 1 and "ModCoupling" in diff["run.fst"][0][1]
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / "manifest.json"
    old = json.loads(path.read_text()) if a.only and path.exists() else {}
    path.write_text(json.dumps(old | man, indent=1, sort_keys=True))
    print(f"{len(names)} decks under {RUNS}; manifest {path}")
    for n in names:
        print(f"  {n:16s} table {man[n]['table']:4s} dt {man[n]['dt']:.3f} blade sha256 {man[n]['blade_sha256'][:16]}")
    if "G3_ok" in man.get("deck_g_lc", {}):
        print("G3 (deck_g_lc vs stored deck_flex_bem_g differ only in ModCoupling):", man["deck_g_lc"]["G3_ok"])
    return 0


# ---------------------------------------------------------------------------------------------------------------
# means and report
# ---------------------------------------------------------------------------------------------------------------
def terminated_normally(run_log: Path) -> bool:
    return run_log.exists() and "OpenFAST terminated normally" in run_log.read_text(errors="replace")


def cmd_means(a) -> int:
    out = {}
    for name in case_table():
        run_out = RUNS / name / "run.out"
        if run_out.exists():
            rec = T38.run_means(run_out)
            rec["terminated_normally"] = terminated_normally(RUNS / name / "run.log")
            out[name] = rec
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "means.json").write_text(json.dumps(out))
    for name, r in out.items():
        print(f"{name:16s} t_end {r['t_end']:7.2f} normal {r['terminated_normally']} thrust {r['last']['thrust_MN']:.5f} MN power {r['last']['power_MW']:.4f} MW "
              f"flap {r['last'].get('tip_flap_m', float('nan')):.4f} edge {r['last'].get('tip_edge_m', float('nan')):.4f} twist {r['last'].get('tip_twist_deg', float('nan')):.4f}")
    return 0


def _drift(rec: dict) -> dict[str, float]:
    return {q: 100.0 * abs(rec["last"][k] / rec["prev"][k] - 1.0) for q, k in (("thrust", "thrust_MN"), ("power", "power_MW"))}


def _complete(rec: dict) -> bool:
    return bool(rec.get("terminated_normally", True)) and rec["t_end"] >= 59.99


def build_report(new: dict, stored: dict) -> dict:
    """Everything README sections 3 and 6 asks for, from the new ``means`` and the stored T38 ``means`` (dicts of ``run_means`` records)."""
    rep: dict = {"cases": {}, "gates": {}, "rows": {}, "lag": {}, "incomplete": [], "prediction": predict(stored)}
    for name, spec in case_table().items():
        if spec["structure"] != "flex" or name not in new:
            continue
        rigid = new.get(partner(name), stored.get(partner(name)))
        if rigid is None:
            continue
        if not _complete(new[name]) or not _complete(rigid):  # a run that stopped early is a transient, never a value (T38 `is_complete`); G4 lists it
            rep["incomplete"].append(name)
            continue
        rep["cases"][name] = {"table": spec["table"], "dt": spec["dt"], "values": row_values(new[name], rigid["last"]), "rigid_partner": partner(name)}
    for rec in rep["cases"].values():
        rec["rows"] = {}
        for row in ROWS:
            m = rec["values"][row]
            e = {"M": m, **split(ROWS[row]["ours"], ROWS[row]["zhou"], m)}
            if row in CLASSED:
                e["placement"] = placement(ROWS[row]["ours"], ROWS[row]["zhou"], m, ROWS[row]["rho"]) if abs(e["G"]) > ROWS[row]["rho"] else "NO RESOLVED GAP"
                e["T104_class_unchanged"] = T104_CLASS[row]
            rec["rows"][row] = e
    # lag bracket of the deck pair
    if "deck_g_lc" in rep["cases"]:
        for row in ("Z5", "Z6"):
            ref = rep["cases"]["deck_g_lc"]["values"][row]
            pts = [(rep["cases"][n]["dt"], rep["cases"][n]["values"][row]) for n in ("deck_g_lc_d015", "deck_g_lc_d020") if n in rep["cases"]]
            failed = [n for n in ("deck_g_lc_d015", "deck_g_lc_d020") if n not in rep["cases"]]
            rep["lag"][row] = {"D_0.010": ref, "points": pts, "not_available": failed, "reading": lag_reading(ref, pts, ROWS[row]["rho"]) if pts else "NO POINT"}
    # gates
    g = rep["gates"]
    if "s2_g_lc" in new:
        g["G1"] = gate_reproduce(new["s2_g_lc"]["last"], stored["flex_bem_g_lc"]["last"], 1e-5, ("thrust_MN", "power_MW", "tip_flap_m", "tip_twist_deg"))
        g["G1"]["edge_abs_diff_m"] = abs(new["s2_g_lc"]["last"]["tip_edge_m"] - stored["flex_bem_g_lc"]["last"]["tip_edge_m"])
    if "deck_r_lc" in new:
        g["G2"] = gate_reproduce(new["deck_r_lc"]["last"], stored["rigid_bem_lc"]["last"], 1e-4, ("thrust_MN", "power_MW"))
    g["G4"] = {n: {"terminated_normally": r.get("terminated_normally"), "t_end": r["t_end"], "drift_pct": _drift(r), "ok": bool(r.get("terminated_normally")) and r["t_end"] >= 59.99 and max(_drift(r).values()) <= 0.02}
               for n, r in new.items()}
    if "deck_g_lc" in rep["cases"] and "s2_g_lc" in rep["cases"]:  # G5: additivity of the scheme offset between the two blades (printed, no class)
        t_deck = row_values(stored["deck_flex_bem_g"], stored["deck_rigid_bem"]["last"])
        t_s2 = row_values(stored["flex_bem_g"], stored["rigid_bem"]["last"])
        d_deck, d_s2 = rep["cases"]["deck_g_lc"]["values"], rep["cases"]["s2_g_lc"]["values"]
        g["G5"] = {row: {"deck_loose_minus_tight": d_deck[row] - t_deck[row], "s2_loose_minus_tight": d_s2[row] - t_s2[row],
                         "difference": (d_deck[row] - t_deck[row]) - (d_s2[row] - t_s2[row])} for row in ROWS}
    for row in ROWS:
        rep["rows"][row] = {"ours": ROWS[row]["ours"], "zhou": ROWS[row]["zhou"], "rho": ROWS[row]["rho"], "predicted_M": rep["prediction"][row]}
    return rep


def render_report(rep: dict) -> str:
    L = ["# T110 report (machine-written by `tools/l5tw_t110_matched.py report`; numbers are the run means, no judgement)", ""]
    L += ["## Rows: M = OpenFAST value, A = ours - M, B = M - Zhou, placement by the README section 6 rule", ""]
    L += ["| case | row | M | predicted M | A | B | placement | T104 class |", "|---|---|---|---|---|---|---|---|"]
    for name, rec in rep["cases"].items():
        for row, e in rec["rows"].items():
            L.append(f"| {name} | {row} | {e['M']:+.4f} | {rep['prediction'][row]:+.4f} | {e['A']:+.4f} | {e['B']:+.4f} | {e.get('placement', 'info only')} | {e.get('T104_class_unchanged', '')} |")
    L += ["", "## Glue-step bracket (item L)", ""]
    for row, e in rep["lag"].items():
        L.append(f"* {row}: D at DT 0.010 = {e['D_0.010']:+.4f}; points {[(dt, round(d, 4)) for dt, d in e['points']]}; not available {e['not_available']}; reading: **{e['reading']}**")
    L += ["", "## Gates", ""]
    for k, v in rep["gates"].items():
        L.append(f"* {k}: {json.dumps(v)}")
    return "\n".join(L) + "\n"


def cmd_report(a) -> int:
    new = json.loads((OUT / "means.json").read_text())
    stored = json.loads((T38.OUT / "means.json").read_text())
    rep = build_report(new, stored)
    (OUT / "report.json").write_text(json.dumps(rep, indent=1))
    (OUT / "report.md").write_text(render_report(rep))
    print((OUT / "report.md").read_text())
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("decks")
    d.add_argument("--only", nargs="*")
    d.set_defaults(fn=cmd_decks)
    sub.add_parser("means").set_defaults(fn=cmd_means)
    sub.add_parser("report").set_defaults(fn=cmd_report)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    sys.exit(main())
