"""L5 T92 (logs/l5_twoway/t92/README.md): the chain of sonata-style0-adoption T1-T3 on the resampled-master yaml ("style 0R"), the control, and the closing table with three reference columns.

Login node, ``scripts/aeroenv.sh python tools/l5tw_t92_chain.py <command>``.  The SONATA stations are built by ``scripts/slurm/l5_t92_tables.sbatch`` (``tools/l7n_sonata.py``, unchanged), the OpenFAST runs
by ``scripts/slurm/l5_t92_of.sbatch`` and the BeamDyn standalone by ``scripts/slurm/l5_t92_bd.sbatch`` (``tools/l5tw_t84_bd.py``, unchanged).  Reused, never copied: ``sonata_style0_t2`` (station
directories, the two-class rule, the read-back, the manifest), ``sonata_style0_t3`` (deck cases, the rigid construction, reads, row keys), ``l5tw_t84_of`` / ``l5tw_t84_gate`` / ``l5tw_t84_bd`` /
``l5tw_t3_blade`` (tables, blade file, q0 ladder, terms), ``l5tw_t92_pred`` (the reading rule).

    products                      table + BeamDyn blade file of the station directories ``sonata/R`` (resampled masters) and ``sonata/C`` (the control, the official yaml); read-back gate first
    control                       the table-level control: C against T84's stored style-0 station files and T2's replicate 1 (two-class rule), R against T90b's four stations
    decks                         the nine OpenFAST run directories (two ladders, one control), each a stored deck with ONLY the blade file replaced; nothing is run
    runs GROUP                    the run directories of one SLURM job (A: seven short runs, B: the two DT 0.00125 runs), relative to the runs root
    read                          the runs read with the machinery of T44 / T84, the 0R q0 table, the controls
    tables                        the table level: measured B / A of the 0R table against the prediction, band means and reports against style 0 / style 2 / deck / integral, mass gate, EB drivers
    terms                         BeamDyn linear / nonlinear terms of the 0R blade against each reference (reads ``bd_R.json``)
    table                         the closing table: style 2 / style 0 / style 0R references at N20 and N30, predicted against measured
    manifest OUT | compare-manifest A B    sha256 of every stored product read, before / after the jobs
"""

from __future__ import annotations

import argparse
import copy
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5_twoway_openfast_deck as D  # noqa: E402
import l5tw_t3_blade as T3B  # noqa: E402
import l5tw_t84_bd as BD  # noqa: E402
import l5tw_t84_gate as G  # noqa: E402
import l5tw_t84_of as OF  # noqa: E402
import l5tw_t92_pred as P  # noqa: E402
import sonata_style0_t2 as T2  # noqa: E402
import sonata_style0_t3 as S3  # noqa: E402
import twist_p1 as tp  # noqa: E402

SCRATCH = OF.SCRATCH
OUT = REPO / "logs/l5_twoway/t92"
RUNS = SCRATCH / "l5_twoway/t92/runs"
BLADES = SCRATCH / "l5_twoway/t92/blades"
BASE_ETAS = T2.BASE_ETAS
BLADE = OF.BLADE
YAML_A, YAML_R = P.YAML_A, P.YAML_B
T84_RUNS = S3.T84_RUNS
RUN_LIMIT = 1e-4  # control run: every read of the DT 0.01 flexible run on the control blade within 1e-4 (relative) of T84's stored run (README section 2)


def blade_name(tag: str) -> str:
    return f"IEA-15-240-RWT_BeamDyn_blade_sonata_style0_{tag}.dat"


# --------------------------------------------------------------------------------------------- products of a station directory
def symmetrise_table(eta, K, tol: float = T3B.SYM_TOL) -> tuple:
    """``(K', report)``: every station whose scaled asymmetry (the metric of ``l5tw_t3_blade.check_matrices``) exceeds ``tol`` -- the builder's own guard, which is NOT weakened -- is replaced by ``(K + K^T) / 2``; every
    other station is returned bit for bit.  A section stiffness is symmetric by construction, so the asymmetry is solver noise (parent's ruling, README addendum 1).  The report holds, per station, the asymmetry before and
    after and, for a symmetrised one, every off-diagonal pair that changed with its values before and after."""
    import numpy as np

    K = np.asarray(K, float)
    out, rep = K.copy(), {"tol": tol, "stations": {}, "symmetrised": []}
    for i_st, (e, k) in enumerate(zip(eta, K, strict=True)):
        s = T3B._scaled(k)  # noqa: SLF001
        before = float(np.max(np.abs(s - s.T)))
        key = f"{e:.6f}"
        rec = {"asymmetry_before": before, "asymmetry_after": before}
        if before > tol:
            out[i_st] = 0.5 * (k + k.T)
            rec["asymmetry_after"] = float(np.max(np.abs(T3B._scaled(out[i_st]) - T3B._scaled(out[i_st]).T)))  # noqa: SLF001
            rec["entries_changed"] = [{"i": i, "j": j, "K_ij_before": float(k[i, j]), "K_ji_before": float(k[j, i]), "K_after": float(out[i_st][i, j]), "rel_change": float(abs(k[i, j] - k[j, i]) / max(abs(k[i, j]), abs(k[j, i])))}
                                      for i in range(6) for j in range(i + 1, 6) if k[i, j] != k[j, i]]
            rep["symmetrised"].append(key)
        rep["stations"][key] = rec
    return out, rep


def build_products(station_dir, out_dir, tag: str, deck: Path = G.DECK) -> dict:
    """Raw table (``sonata_style0_<tag>.json``, as SONATA wrote it), the table after the symmetrisation rule (``_sym``), its report, and the BeamDyn blade file of the symmetrised table, for the 26 deck
    stations under ``station_dir``, by the builders that made T2's products (``G.build_table``, ``T3B.write_blade``); nothing is written unless every deck station is present, and nothing is overwritten."""
    out = Path(out_dir)
    paths = {"table": out / f"sonata_style0_{tag}.json", "table_sym": out / f"sonata_style0_{tag}_sym.json", "report": out / f"symmetrise_{tag}.json", "blade": out / blade_name(tag)}
    eta_deck, _, _ = tp.parse_blade(deck)
    T2.load_station_dir(station_dir, eta_deck.tolist())  # FileNotFoundError before anything is written
    for p in paths.values():
        if p.exists():
            raise FileExistsError(f"{p} exists; products are never overwritten")
    out.mkdir(parents=True, exist_ok=True)
    d = G.build_table(Path(station_dir), paths["table"], label=f"sonata_style0_{tag}", deck=deck)
    paths["table"].write_text(json.dumps(d))
    eta, K, M, _ = T3B.load_sonata(paths["table"])
    Ks, rep = symmetrise_table(eta, K)
    paths["report"].write_text(json.dumps(rep, indent=1) + "\n")
    ds = dict(d, K=Ks.tolist(), notes=[*d["notes"], f"K symmetrised by rule at the stations {rep['symmetrised']} (scaled asymmetry above {T3B.SYM_TOL}): (K + K^T) / 2; raw table: {paths['table'].name}"])
    paths["table_sym"].write_text(json.dumps(ds))
    T3B.write_blade(paths["blade"], eta, Ks, M)
    return paths


# --------------------------------------------------------------------------------------------- the control
def control_summary(cmp: dict) -> dict:
    """The control reading of ``sonata_style0_t2.compare_*`` (``{eta: {K, M, class}}``): MET iff no station is a ``finding`` (> 1e-3 of the two-class rule); stations beyond 1e-9 are listed."""
    counts = {c: sum(r["class"] == c for r in cmp.values()) for c in ("reproducible", "scattered-accepted", "finding")}
    findings = [k for k, r in cmp.items() if r["class"] == "finding"]
    worst = max(max(r["K"], r["M"]) for r in cmp.values())
    return {"counts": counts, "findings": findings, "scattered": [k for k, r in cmp.items() if r["class"] == "scattered-accepted"], "worst": worst, "verdict": "VOID" if findings else "met", "stations": len(cmp)}


# --------------------------------------------------------------------------------------------- table-level reading
TABLE_TOL_PP = {"EI_flap": 3.0, "GJ": 3.0, "EI_edge": 1.0, "EA": 0.5, "mass": 0.7}  # pre-set (README section 3): T90b's tolerances of B / A, in pp


def table_hits(etas, pred: dict, meas: dict, band, fit_etas) -> dict:
    """Per quantity and band station the predicted against the measured ratio ``B / A`` (difference in pp, hit within the pre-set tolerance, ``in`` / ``out`` of the sample the exponent was fitted on), the counts
    and the band mean."""
    import numpy as np

    etas = [float(e) for e in etas]
    out = {}
    for q in pred:
        if q not in TABLE_TOL_PP:
            raise ValueError(f"no pre-set tolerance for quantity {q!r}")
        if len(pred[q]) != len(meas[q]) or len(pred[q]) != len(etas):
            raise ValueError("the stations, the predicted and the measured ratios must have the same length")
        tol = TABLE_TOL_PP[q]
        st = {}
        for e, p, m in zip(etas, pred[q], meas[q], strict=True):
            if not (band[0] - 1e-9 <= e <= band[1] + 1e-9):
                continue
            d = 100.0 * (m - p)
            st[f"{e:.3f}"] = {"pred": p, "meas": m, "diff_pp": d, "hit": bool(abs(d) <= tol + 1e-9), "sample": "in" if any(abs(e - f) < 1e-9 for f in fit_etas) else "out"}
        ins, outs = [v for v in st.values() if v["sample"] == "in"], [v for v in st.values() if v["sample"] == "out"]
        pm, mm = float(np.mean([v["pred"] for v in st.values()])), float(np.mean([v["meas"] for v in st.values()]))
        out[q] = {"tol_pp": tol, "stations": st, "n_in": len(ins), "n_hit_in": sum(v["hit"] for v in ins), "n_out": len(outs), "n_hit_out": sum(v["hit"] for v in outs),
                  "band_mean_pred": pm, "band_mean_meas": mm, "band_mean_diff_pp": 100.0 * (mm - pm), "band_mean_hit": bool(abs(100.0 * (mm - pm)) <= tol + 1e-9)}
    return out


def control_reads(a: dict, b: dict) -> dict:
    """``max |a - b| / |b|`` over all numeric reads of two runs (``S3.max_rel_diff``, the metric of the pre-set control) and over its two parts: the row-value reads (means: power, thrust, torque, tips, twists)
    and the window diagnostics (``drift_pct`` / ``rel_std_pct``: differences or spreads of the window, small numbers whose relative difference is not a row value)."""
    fa, fb = S3.flat_reads(a), S3.flat_reads(b)

    def part(is_diag: bool) -> dict:
        keep = [k for k in fa if k.startswith(("drift_pct/", "rel_std_pct/")) == is_diag]
        return S3.max_rel_diff({k: fa[k] for k in keep}, {k: fb[k] for k in keep})

    return {"all": S3.max_rel_diff(a, b), "row_values": part(False), "window_diagnostics": part(True)}


# --------------------------------------------------------------------------------------------- run plan and decks
def case_plan(root: Path, q0_root: Path = OF.Q0_RUNS) -> list[dict]:
    """The nine OpenFAST runs: the flexible and the rigid ladder (DT 0.01 .. 0.00125) on the 0R blade and the flexible DT 0.01 control on the control blade.  Group A = the seven runs that fit a
    ``sequana_cpu_dev`` job (longest recorded 10:08), group B = the two DT 0.00125 runs (recorded 16:09 / 21:41)."""
    plan = []
    for flavour, tag_pre, blade in (("flex", "flex", "R"), ("rigid", "rig", "rigidR")):
        for dt, name in OF.DT_DIRS.items():
            tag = name[len("ref_"):]
            plan.append({"id": f"{tag_pre}_{tag}", "kind": "ladder", "flavour": flavour, "dt": dt, "src": Path(q0_root) / name / flavour, "blade": blade, "group": "B" if dt < 0.0025 else "A",
                         "dst": Path(root) / f"{tag_pre}_{tag}" / flavour})
    plan.append({"id": "ctl_flex_dt010", "kind": "control", "flavour": "flex", "dt": 0.01, "src": Path(q0_root) / "ref_dt010/flex", "blade": "C", "group": "A", "dst": Path(root) / "ctl_flex_dt010" / "flex"})
    return plan


def build_decks(plan: list[dict], blades: dict) -> dict:
    """Every case of ``plan`` = its stored source deck with ONLY the blade file replaced by ``blades[case['blade']]``; ``common`` linked as in the source; an existing deck is refused."""
    cases = {}
    for c in plan:
        r = S3.build_case(c["src"], c["dst"], Path(blades[c["blade"]]))
        r["ok"] = r["differing"] == [BLADE] and D.sha256(c["dst"] / BLADE) == D.sha256(blades[c["blade"]])
        r["blade_sha256"] = D.sha256(c["dst"] / BLADE)
        cases[c["id"]] = r
    return {"cases": cases, "ok": all(r["ok"] for r in cases.values())}


def group_runs(plan: list[dict], group: str, root: Path) -> list[str]:
    return [str(c["dst"].relative_to(root)) for c in plan if c["group"] == group]


# --------------------------------------------------------------------------------------------- BeamDyn terms against a chosen reference
def old_q0_for_terms() -> dict:
    """The OpenFAST values that T84's ``terms`` takes as q0 from the stored ``bd_read.json`` (the OLD blade's), keyed by the row names of ``l5tw_t84_bd``."""
    rows = json.loads((BD.T68_DIR / "bd_read.json").read_text())["rows"]
    return {k: rows[row]["values"]["OpenFAST"] for k, row in BD.ROW_OF.items()}


def terms_for(bd_doc: dict, q0: dict) -> dict:
    """``l5tw_t84_bd.terms`` with the reference of each row replaced by ``q0[key]`` (the shell and BeamDyn values are the stored / given ones)."""
    rows = copy.deepcopy(json.loads((BD.T68_DIR / "bd_read.json").read_text())["rows"])
    for k, row in BD.ROW_OF.items():
        rows[row]["values"]["OpenFAST"] = q0[k]
    return BD.terms(BD.bd_values(bd_doc), rows)


def q0_for_terms(table: dict) -> dict:
    """The ``terms_for`` keys from a ``q0_table`` / ``dt_refs5.json`` table."""
    keys = {"flap": "tip_flap_m/flex", "edge": "tip_edge_m/flex", "twist_0.6": "twist_0.6/flex", "twist_0.8": "twist_0.8/flex", "twist_0.95": "twist_0.95/flex"}
    return {k: table[v]["richardson"]["q0_last"] for k, v in keys.items()}


# --------------------------------------------------------------------------------------------- closing table
def closing(rows: list[dict], refs: dict) -> list[dict]:
    """Every row of ``P.ours_rows`` read against every reference of ``refs`` (``{name: {key: {q0, unc}}}``, names ``style2`` / ``style0`` / ``style0R``) at N20 and N30 by one rule (``P.row_class``)."""
    out = []
    for r in rows:
        key = S3.ROW_KEY[r["id"]]
        reads = {n: P.row_reading(r, refs[n][key]["q0"]) for n in refs}
        res = {"id": r["id"], "definition": r["definition"], "diagnostic": r["diagnostic"], "key": key, "ours_n20": r["ours_n20"], "ours_n30": r["ours_n30"], "s6_inside": r["s6_inside"],
               "s6_change": r["s6_change"], "s6_unit": r["s6_unit"], "q0": {n: refs[n][key]["q0"] for n in refs}, "unc": {n: refs[n][key]["unc"] for n in refs}, "reads": reads,
               "labels": {n: P.reading_label(reads[n], r["s6_inside"]) for n in refs}}
        res["moved_0_to_0R"] = reads["style0"]["n20"]["class"] != reads["style0R"]["n20"]["class"]
        res["moved_2_to_0"] = reads["style2"]["n20"]["class"] != reads["style0"]["n20"]["class"]
        out.append(res)
    return out


def score(rows: list[dict], pred: dict) -> list[dict]:
    """Predicted against measured, per row: the class at N20 and the change of the reference from style 0 to 0R (hit rule of ``P.hit``)."""
    by = {(r["id"], r["definition"]): r for r in pred["rows"]}
    out = []
    for r in rows:
        p = by[(r["id"], r["definition"])]
        rp = pred["refs"][r["key"]]
        unit = rp["unit"]
        q0, q0r = r["q0"]["style0"], r["q0"]["style0R"]
        meas = 100.0 * (q0r / q0 - 1.0) if unit == "%" else q0r - q0
        cp, cm = p["read_pred"]["n20"]["class"], r["reads"]["style0R"]["n20"]["class"]
        out.append({"id": r["id"], "definition": r["definition"], "key": r["key"], "unit": unit, "class_pred": cp, "class_meas": cm, "class_hit": cp == cm, "change_pred": rp["pred_change"], "change_meas": meas,
                    "change_hit": P.hit(rp["pred_change"], meas, rp["resolution"]), "resolution": rp["resolution"], "rel_pred_n20": p["read_pred"]["n20"]["rel"], "rel_meas_n20": r["reads"]["style0R"]["n20"]["rel"]})
    return out


def _f(x, nd=5):
    return f"{x:+.{nd}g}"


def render_closing(rows: list[dict], scores: list[dict]) -> str:
    sc = {(s["id"], s["definition"]): s for s in scores}
    L = ["# L5 T92: the S5 closing table with three reference columns (production configuration)", "",
         ("References: style 2 = stored q0 (`dt_refs5.json`); style 0 = OpenFAST q0 of the style-0 blade (T84 flexible ladder, T3 rigid ladder; `logs/sonata_style0/t3/reads.json`); style 0R = OpenFAST q0 of the resampled-master "
          "style-0 blade of this task. Ours = the stored production values of run 11790528 (N20) and run 11791945 (N30), NOT re-run. Reading rule: README section 4 (5 % band for P, R, F1, E1, W3; "
          "D by attribution, 0.2 pp; W1 / W2 diagnostic colours; S6 band as stored). **Everything is one mesh pair: the shell N20 / N30 fields as stored and SONATA mesh 400, one build per station; nothing here is mesh-converged.**"), "",
         "| id | row | ours N20 / N30 | q0 style 2 | q0 style 0 | q0 style 0R (+- Richardson) | rel N20 / N30 style 2 | rel N20 / N30 style 0 | rel N20 / N30 style 0R | class style 2 | class style 0 | class style 0R | 0R moved vs style 0 | gap N20 (0R) |", "|" + "---|" * 14]
    for r in rows:
        diag = " (CCBlade diag)" if r["diagnostic"] else ""
        rel = lambda n: f"{r['reads'][n]['n20']['rel']:+.2f} / {r['reads'][n]['n30']['rel']:+.2f}"  # noqa: E731
        L.append(f"| {r['id']}{diag} | {r['key']} | {_f(r['ours_n20'], 6)} / {_f(r['ours_n30'], 6)} | {_f(r['q0']['style2'], 6)} | {_f(r['q0']['style0'], 6)} | {_f(r['q0']['style0R'], 6)} (+- {r['unc']['style0R']:.2g}) | "
                 f"{rel('style2')} | {rel('style0')} | {rel('style0R')} | {r['labels']['style2']} | {r['labels']['style0']} | {r['labels']['style0R']} | {'**MOVED**' if r['moved_0_to_0R'] else 'no'} | {_f(r['reads']['style0R']['n20']['gap'])} |")
    L += ["", "## Predicted against measured (README section 3 and 4)", "", "| id | class predicted | class measured | class hit | change style 0 -> 0R predicted | measured | unit | hit (resolution) | rel N20 predicted | measured |", "|" + "---|" * 10]
    for r in rows:
        s = sc[(r["id"], r["definition"])]
        L.append(f"| {r['id']}{' (diag)' if r['diagnostic'] else ''} | {s['class_pred']} | {s['class_meas']} | {'yes' if s['class_hit'] else '**MISS**'} | {_f(s['change_pred'], 4)} | {_f(s['change_meas'], 4)} | {s['unit']} | "
                 f"{'yes' if s['change_hit'] else '**MISS**'} ({s['resolution']:.2g}) | {s['rel_pred_n20']:+.2f} | {s['rel_meas_n20']:+.2f} |")
    return "\n".join(L) + "\n"


# --------------------------------------------------------------------------------------------- commands
def _write(path: Path, text: str, overwrite: bool = False) -> None:
    S3.write_new(Path(path), text, overwrite)


def _sha(p) -> str:
    return T2._sha256(Path(p))  # noqa: SLF001


def cmd_products(a) -> int:
    ok, rep = True, {}
    for tag, yml in (("R", YAML_R), ("C", YAML_A)):
        d = OUT / "sonata" / tag
        r = T2.readback(d, style=0, variant="base", mesh=400, yaml_sha=_sha(yml), etas=BASE_ETAS)
        rep[tag] = {"readback": r}
        if not r["ok"]:
            print(tag, "read-back failed, nothing written:", r["problems"][:3])
            ok = False
            continue
        paths = build_products(d, OUT / "products", tag)
        rep[tag]["files"] = {k: {"path": str(v.relative_to(REPO)), "sha256": _sha(v)} for k, v in paths.items()}
        rep[tag]["symmetrised"] = json.loads(paths["report"].read_text())["symmetrised"]
        print(tag, {k: _sha(v)[:12] for k, v in paths.items()}, "symmetrised:", rep[tag]["symmetrised"])
    _write(OUT / "products.json", json.dumps(rep, indent=1) + "\n", a.overwrite)
    return 0 if ok else 1


def cmd_control(a) -> int:
    t84 = REPO / "logs/l5_twoway/t84/sonata_style0"
    res = {"C_vs_T84_stations": T2.compare_dirs(OUT / "sonata/C", t84, BASE_ETAS), "C_vs_T2r1_stations": T2.compare_dirs(OUT / "sonata/C", T2.T2 / "base/r1", BASE_ETAS),
           "C_vs_T84_blade": T2.compare_blades(OUT / "products" / blade_name("C"), REPO / "logs/l5_twoway/t84/IEA-15-240-RWT_BeamDyn_blade_sonata_style0.dat"),
           "R_vs_T84_stations": T2.compare_dirs(OUT / "sonata/R", t84, BASE_ETAS), "R_vs_T90b_stations": T2.compare_dirs(OUT / "sonata/R", P.STATIONS_B, P.FIT_ETAS)}
    res["summary"] = {k: control_summary(v) for k, v in res.items()}
    res["blade_sha256"] = {"C": _sha(OUT / "products" / blade_name("C")), "R": _sha(OUT / "products" / blade_name("R")), "T2_adopted": _sha(S3.ADOPTED), "T84": _sha(S3.T84_BLADE)}
    _write(OUT / "control.json", json.dumps(res, indent=1) + "\n", a.overwrite)
    for k, s in res["summary"].items():
        print(k, s["verdict"], s["counts"], "worst %.2e" % s["worst"], "beyond 1e-9:", s["scattered"] + s["findings"])
    return 0 if res["summary"]["C_vs_T84_stations"]["verdict"] == "met" else 1


def cmd_decks(a) -> int:
    rep: dict = {"gates": {}}
    g = S3.rigid_blade_gate(S3.OLD_BLADE, S3.T3_STORED / "rigid" / BLADE)
    rep["gates"]["G-R0 rigid construction on the OLD blade = stored rigid blade file"] = g
    rep["gates"]["yaml sha256 official / derived"] = {"official": _sha(YAML_A), "derived": _sha(YAML_R), "ok": _sha(YAML_R) == P.YAML_B_SHA}
    blades = {"R": OUT / "products" / blade_name("R"), "C": OUT / "products" / blade_name("C"), "rigidR": BLADES / "rigid_R.dat"}
    _write(blades["rigidR"], S3.rigid_blade_text(blades["R"]))
    rep.update(build_decks(case_plan(RUNS), blades))
    rep["ok"] = bool(rep["ok"] and g["ok"] and rep["gates"]["yaml sha256 official / derived"]["ok"])
    _write(OUT / "decks.json", json.dumps(rep, indent=1) + "\n", a.overwrite)
    print(json.dumps({k: r["ok"] for k, r in rep["cases"].items()}), "G-R0", g["ok"])
    return 0 if rep["ok"] else 1


def cmd_runs(a) -> int:
    print("\n".join(group_runs(case_plan(RUNS), a.group, RUNS)))
    return 0


def cmd_read(a) -> int:
    plan = {c["id"]: c for c in case_plan(RUNS)}
    health = {c["id"]: S3._terminated(c["dst"]) for c in plan.values()}  # noqa: SLF001
    if not all(health.values()):
        print("runs that did not terminate normally:", [k for k, v in health.items() if not v])
        return 2
    flex = {c["dt"]: c["dst"] for c in plan.values() if c["kind"] == "ladder" and c["flavour"] == "flex"}
    rigid = {c["dt"]: c["dst"] for c in plan.values() if c["flavour"] == "rigid"}
    fr, rr = S3._read_dirs(flex, rigid)  # noqa: SLF001
    tab = OF.q0_table(fr, rr)
    ctl = S3._read_dirs({0.01: plan["ctl_flex_dt010"]["dst"]}, {})[0][0.01]  # noqa: SLF001
    t84 = S3._read_dirs({0.01: T84_RUNS / "ref_dt010/flex"}, {})[0][0.01]  # noqa: SLF001
    cr = control_reads(ctl, t84)
    g_run = cr["all"]
    # reader control: T84's stored flexible ladder read by this code equals the reads stored in T3's reads.json (the style-0 column is taken from there, not recomputed)
    fr84, _ = S3._read_dirs({dt: T84_RUNS / n / "flex" for dt, n in OF.DT_DIRS.items()}, {})  # noqa: SLF001
    stored = json.loads((REPO / "logs/sonata_style0/t3/reads.json").read_text())["ladder_flex_T84"]
    g_reader = max(S3.max_rel_diff(fr84[dt], stored[str(dt)])["max_rel"] for dt in fr84)
    doc = {"health": {k: bool(v) for k, v in health.items()}, "q0_style0R": tab, "ladder_flex": {str(k): v for k, v in fr.items()}, "ladder_rigid": {str(k): v for k, v in rr.items()}, "control_flex_dt010": ctl,
           "gates": {"G-K control run (control blade, DT 0.01 flexible) vs T84's stored run, LITERAL pre-set metric (all 19 reads)": {**g_run, "limit": RUN_LIMIT, "ok": g_run["max_rel"] <= RUN_LIMIT, "parts": {"row_values": cr["row_values"], "window_diagnostics": cr["window_diagnostics"]}},
                     "G-RD reader: T84's stored flexible ladder read here = the reads stored by T3": {"max_rel": g_reader, "limit": S3.GATE_REL, "ok": g_reader <= S3.GATE_REL}}}
    _write(OUT / "reads.json", json.dumps(doc, indent=1) + "\n", a.overwrite)
    print({k: v["ok"] for k, v in doc["gates"].items()}, "control max rel", g_run)
    return 0


def _refs() -> dict:
    reads = json.loads((OUT / "reads.json").read_text())
    return {"style2": S3.ref_summary(json.loads(P.Q0_S2.read_text())["table"]), "style0": S3.ref_summary(json.loads(P.Q0_S0.read_text())["q0_style0"]), "style0R": S3.ref_summary(reads["q0_style0R"])}


def cmd_table(a) -> int:
    refs = _refs()
    rows = closing(P.ours_rows(), refs)
    pred = json.loads((OUT / "pred/pred.json").read_text())
    sc = score(rows, pred)
    md = render_closing(rows, sc)
    _write(OUT / "closing_table.md", md, a.overwrite)
    _write(OUT / "closing_table.json", json.dumps({"rows": rows, "score": sc}, indent=1) + "\n", a.overwrite)
    print(md)
    return 0


def cmd_terms(a) -> int:
    bd = json.loads((OUT / "bd_R.json").read_text())
    reads = json.loads((OUT / "reads.json").read_text())
    qs = {"style2": old_q0_for_terms(), "style0": q0_for_terms(json.loads(P.Q0_S0.read_text())["q0_style0"]), "style0R": q0_for_terms(reads["q0_style0R"])}
    res = {n: terms_for(bd, q) for n, q in qs.items()}
    stored = json.loads((REPO / "logs/l5_twoway/t84/terms_style0/terms.json").read_text())["terms"]
    res["T84_blade_style0_vs_old_q0 (stored)"] = stored
    _write(OUT / "terms.json", json.dumps(res, indent=1) + "\n", a.overwrite)
    for n in ("style2", "style0", "style0R"):
        for k in ("flap", "edge"):
            t = res[n][k]
            print(f"{n:7s} {k}: shell {t['shell']:+.4f} BDlin {t['BDlin']:+.4f} BDnl {t['BDnl']:+.4f} q0 {t['q0_old']:+.4f} | lin {t['lin']:+.4f} nl {t['nl']:+.4f} clo {t['clo']:+.4f}")
    return 0


def _ratios(K_a, M_a, K_b, M_b) -> dict:
    """``{quantity: array of B / A}`` of the diagonal entries of ``P.QUANTITIES`` over all stations."""
    import numpy as np

    out = {}
    for q, (which, i) in P.QUANTITIES.items():
        a, b = (np.asarray(K_a), np.asarray(K_b)) if which == "K" else (np.asarray(M_a), np.asarray(M_b))
        out[q] = (b[:, i, i] / a[:, i, i])
    return out


def cmd_tables(a) -> int:
    """The table-level reading: measured B / A of the 0R table against the predicted one (hits), all stations, band means against style 0 / style 2 / the deck / the thin-wall integral, the mass gate, the EB drivers."""
    import numpy as np

    rd = lambda path: json.loads(Path(path).read_text())  # noqa: E731
    eta, K0, M0 = P.load_table(P.TABLE_S0)
    _, K2, M2 = P.load_table(P.TABLE_S2)
    raw, sym = rd(OUT / "products/sonata_style0_R.json"), rd(OUT / "products/sonata_style0_R_sym.json")
    KR, MR = np.array(raw["K"]), np.array(raw["M"])
    ratios = _ratios(K0, M0, KR, MR)
    pred = rd(OUT / "pred/pred.json")
    band_e = [float(e) for e in eta if P.BAND[0] - 1e-9 <= e <= P.BAND[1] + 1e-9]
    ix = [list(map(float, eta)).index(e) for e in band_e]
    hits = table_hits(band_e, {q: [pred["predicted_B_over_A_band"][q][f"{e:.3f}"] for e in band_e] for q in P.QUANTITIES}, {q: [float(ratios[q][i]) for i in ix] for q in P.QUANTITIES}, P.BAND, P.FIT_ETAS)
    deck, clt, yml = rd(REPO / "logs/l3v2/bd_variants/deck_table.json"), rd(REPO / "logs/l5_twoway/t79/clt_stations.json"), G.load_yaml(YAML_A)
    t0, t2 = rd(P.TABLE_S0), rd(P.TABLE_S2)
    reports = {"R_vs_style0": G.report(sym, t0, deck, clt, yml), "R_vs_style2": G.report(sym, t2, deck, clt, yml), "style0_vs_style2": G.report(t0, t2, deck, clt, yml)}
    zs, w, f_np, f_tp = P.EB._strips(P.EB.MEANS)  # noqa: SLF001
    z = eta * P.EB.BLADE_LENGTH
    KRs = np.array(sym["K"])
    drivers = {"flap_2to0": P.eb_ratio(z, K2, K0, "flap", zs, w, f_np, f_tp), "flap_0to0R": P.eb_ratio(z, K0, KRs, "flap", zs, w, f_np, f_tp), "edge_2to0": P.eb_ratio(z, K2, K0, "edge", zs, w, f_np, f_tp),
               "edge_0to0R": P.eb_ratio(z, K0, KRs, "edge", zs, w, f_np, f_tp), "mass_2to0": P.band_mean(eta, M0[:, 0, 0] / M2[:, 0, 0] - 1.0, P.BAND), "mass_0to0R": P.band_mean(eta, MR[:, 0, 0] / M0[:, 0, 0] - 1.0, P.BAND)}
    _, Ksh, _ = P.load_table(REPO / "logs/l3v2/sections/shell.json")
    eb_shell = {f"{kind}_shell_vs_{n}": P.eb_ratio(z, Kn, Ksh, kind, zs, w, f_np, f_tp) for n, Kn in (("style2", K2), ("style0", K0), ("style0R", KRs)) for kind in ("flap", "edge")}
    res = {"eb_shell_vs_sonata": eb_shell, "eta": eta.tolist(), "measured_B_over_A": {q: v.tolist() for q, v in ratios.items()}, "hits": hits, "reports": reports, "drivers_measured": drivers, "drivers_predicted": pred["drivers"],
           "mass_gate_R": reports["R_vs_style0"]["mass_gate"], "mass_gate_style0": reports["style0_vs_style2"]["mass_gate"]}
    _write(OUT / "tables.json", json.dumps(res, indent=1) + "\n", a.overwrite)
    L = ["# T92 table level: the style-0R table against style 0 (measured B / A), the prediction of README section 3, and the reports of T84's tool", "", "## 1 measured B / A at every deck station (R raw table / T84 style-0 table, diagonal entries, SONATA mesh 400, one build per station)", "",
         "| eta | " + " | ".join(P.QUANTITIES) + " |", "|---|" + "---|" * len(P.QUANTITIES)]
    L += [f"| {e:.3f} | " + " | ".join(f"{ratios[q][i]:.4f}" for q in P.QUANTITIES) + " |" for i, e in enumerate(eta)]
    L += ["", "## 2 predicted against measured B / A in the band 0.25-0.65 (tolerance in pp; `in` = the four stations the exponent was fitted on, `out` = out of sample)", "", "| quantity | tol pp | station | pred | meas | diff pp | hit | sample |", "|---|---|---|---|---|---|---|---|"]
    for q, h in hits.items():
        for st, v in h["stations"].items():
            L.append(f"| {q} | {h['tol_pp']} | {st} | {v['pred']:.4f} | {v['meas']:.4f} | {v['diff_pp']:+.2f} | {'yes' if v['hit'] else '**MISS**'} | {v['sample']} |")
    L += ["", "| quantity | in-sample hits | out-of-sample hits | band mean predicted | band mean measured | difference pp | band-mean hit |", "|---|---|---|---|---|---|---|"]
    L += [f"| {q} | {h['n_hit_in']} / {h['n_in']} | {h['n_hit_out']} / {h['n_out']} | {h['band_mean_pred']:.4f} | {h['band_mean_meas']:.4f} | {h['band_mean_diff_pp']:+.2f} | {'yes' if h['band_mean_hit'] else '**MISS**'} |" for q, h in hits.items()]
    L += ["", "## 3 band means of the diagonal ratios (`l5tw_t84_gate.report`; the 0R table = the symmetrised one, diagonals identical to the raw one)", "", "| report | band | reference | EA | EI_edge | EI_flap | GJ | predicted EI_flap / GJ (README) |", "|---|---|---|---|---|---|---|---|"]
    pr = {"R_vs_style0": pred["reports"]["pred_vs_style0"], "R_vs_style2": pred["reports"]["pred_vs_style2"], "style0_vs_style2": pred["reports"]["style0_vs_style2"]}
    for name, rep in reports.items():
        for b in ("band_mean_0.25_0.65", "band_mean_0.20_0.85"):
            for ref, key in (("table", "vs_old"), ("deck", "vs_deck"), ("thin-wall integral", "vs_clt")):
                v, pv = rep[key][b], pr[name][key][b]
                L.append(f"| {name} | {b[10:]} | {ref} | {v['EA']:.4f} | {v['EI_edge']:.4f} | {v['EI_flap']:.4f} | {v['GJ']:.4f} | {pv['EI_flap']:.4f} / {pv['GJ']:.4f} |")
    L += ["", "## 4 the four T90b stations against the thin-wall integral (R table / integral, `vs_clt`; stored style 0 beside)", "", "| eta | quantity | style 0 / integral | 0R / integral |", "|---|---|---|---|"]
    for e in ("0.25", "0.40", "0.50", "0.60"):
        for q in ("EA", "EI_edge", "EI_flap", "GJ"):
            L.append(f"| {e} | {q} | {reports['style0_vs_style2']['vs_clt']['stations'][e][q]:.4f} | {reports['R_vs_style0']['vs_clt']['stations'][e][q]:.4f} |")
    L += ["", "## 5 mass gate (S-1: mean |rel| over 0.20-0.85 against the yaml `inertia_matrix` mass, 5 %; reported, no new clause)", "", f"* style 0 (T84): mean {res['mass_gate_style0']['mean_abs_rel']:.4f}, worst {res['mass_gate_style0']['max_abs_rel']:.4f}", f"* 0R: mean {res['mass_gate_R']['mean_abs_rel']:.4f}, worst {res['mass_gate_R']['max_abs_rel']:.4f}",
          "", "## 6 Euler-Bernoulli drivers (production strip loads), measured table against predicted", "", "| driver | measured | predicted |", "|---|---|---|"]
    L += [f"| {k} | {v:+.5f} | {pred['drivers'][k]:+.5f} |" for k, v in drivers.items()]
    L += ["", "## 7 Euler-Bernoulli tip of the shell table (`logs/l3v2/sections/shell.json`) against each SONATA table, same loads (T4 D14 / study section K: style 2 -8.145 / -4.101 %, style 0 -2.345 / -0.173 %)", "", "| SONATA table | flap | edge |", "|---|---|---|"]
    L += [f"| {n} | {100 * eb_shell[f'flap_shell_vs_{n}']:+.3f} % | {100 * eb_shell[f'edge_shell_vs_{n}']:+.3f} % |" for n in ("style2", "style0", "style0R")]
    _write(OUT / "tables.md", "\n".join(L) + "\n", a.overwrite)
    for q, h in hits.items():
        print(q, "in", f"{h['n_hit_in']}/{h['n_in']}", "out", f"{h['n_hit_out']}/{h['n_out']}", "band mean pred %.4f meas %.4f diff %+.2f pp" % (h["band_mean_pred"], h["band_mean_meas"], h["band_mean_diff_pp"]))
    print("drivers", {k: round(v, 5) for k, v in drivers.items()})
    return 0


def stored_paths() -> list[Path]:
    """What this task reads and must leave byte-identical."""
    p = [REPO / s for s in ("logs/l5_twoway/t84/sonata_style0", "logs/l5_twoway/t84/sonata_style0_table.json", "logs/l5_twoway/t84/IEA-15-240-RWT_BeamDyn_blade_sonata_style0.dat", "logs/l5_twoway/t84/of_style0",
                            "logs/l5_twoway/t84/bd_style0.json", "logs/l5_twoway/t84/terms_style0", "logs/l5_twoway/t68/coupled.json", "logs/l5_twoway/t68/bd_read.json", "logs/l5_twoway/t69/mesh_table.json",
                            "logs/l5_twoway/t44/dt_refs5.json", "logs/sonata_style0/t2/products", "logs/sonata_style0/t2/base/r1", "logs/sonata_style0/t3/reads.json", "logs/sonata_style0/t3/closing_table.json",
                            "logs/l3v2/p7n71/sections/sonata_yaml.json", "logs/l3v2/bd_variants/deck_table.json", "logs/l5_twoway/t79/clt_stations.json", "logs/l5_twoway/t90/RESULT_b.md",
                            "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml", "tools/l7n_sonata.py", "tools/l5tw_t84_bd.py", "tools/l5tw_t84_of.py", "tools/l5tw_t84_gate.py", "tools/sonata_style0_t2.py", "tools/sonata_style0_t3.py")]
    p += [P.YAML_B, P.STATIONS_B] + [SCRATCH / "l5_twoway/t44" / n / fl / f for n in OF.DT_DIRS.values() for fl in ("flex", "rigid") for f in OF.INPUTS]
    p += [SCRATCH / "l5_twoway/t84/style0" / n / "flex" / "run.out" for n in OF.DT_DIRS.values()]
    return p


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for n in ("products", "control", "decks", "read", "terms", "table", "tables"):
        p = sub.add_parser(n)
        p.add_argument("--overwrite", action="store_true", help="re-write a derived product of this task (never a stored one)")
    r = sub.add_parser("runs")
    r.add_argument("group", choices=("A", "B"))
    m = sub.add_parser("manifest")
    m.add_argument("out", type=Path)
    c = sub.add_parser("compare-manifest")
    c.add_argument("a", type=Path)
    c.add_argument("b", type=Path)
    a = ap.parse_args(argv)
    if a.cmd == "runs":
        return cmd_runs(a)
    if a.cmd == "manifest":
        _write(a.out, json.dumps(T2.manifest(stored_paths()), indent=0) + "\n")
        return 0
    if a.cmd == "compare-manifest":
        res = T2.compare_manifests(json.loads(a.a.read_text()), json.loads(a.b.read_text()))
        print(json.dumps({k: (len(v) if isinstance(v, list) else v) for k, v in res.items()}))
        return 0 if res["identical"] else 1
    return {"products": cmd_products, "control": cmd_control, "decks": cmd_decks, "read": cmd_read, "terms": cmd_terms, "table": cmd_table, "tables": cmd_tables}[a.cmd](a)


if __name__ == "__main__":
    raise SystemExit(main())
