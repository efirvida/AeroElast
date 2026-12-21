"""sonata-style0-adoption T4 (logs/sonata_style0/t4/README.md): the L5 structure-side studies that read the style-2 SONATA blade, re-read on the ADOPTED style-0 blade and reported BESIDE the stored numbers.

Nothing under ``logs/l5_twoway/`` is written and no existing study tool is edited: this module imports them and calls their functions with new paths (the blade file, the table, the output directory).
Every reader is proven on the OLD blade first (PRESERVE tests in ``tools/tests/test_sonata_style0_t4.py`` for the readers; the control run of each sbatch for the BeamDyn runs).

    # D10  (T68 terms on the adopted blade): the BeamDyn runs are ``tools/l5tw_t84_bd.py run --blade <blade>`` (an existing CLI); this tool reads them
    scripts/aeroenv.sh python tools/sonata_style0_t4.py d10-read --old <bd_old.json> --adopted <bd_adopted.json> --out <dir>
    # D15  (T82 variants), D13 (T76 parked / rotating profiles): BeamDyn jobs and their readings
    scripts/aeroenv.sh python -u tools/sonata_style0_t4.py d15-run --blade <blade> --gate-ref <bd json> --work <dir> --out <json>
    scripts/aeroenv.sh python tools/sonata_style0_t4.py d15-read --new <json> --stored logs/l5_twoway/t82/bd_variants.json --out <dir>
    scripts/aeroenv.sh python -u tools/sonata_style0_t4.py d13-run --blade <blade> --work <dir> --out <json> [--no-block]
    scripts/aeroenv.sh python tools/sonata_style0_t4.py d13-read --bd <json> --blade <blade> --out <dir>
    # D14 (T79 arbiter + Euler-Bernoulli tips), D12 (T75 calibrated f) and the coupling arithmetic: login-node reads of stored products
    scripts/aeroenv.sh python tools/sonata_style0_t4.py d14 --table <sonata table json> --interpolated 0.55|none --tag <tag> --out <dir>
    scripts/aeroenv.sh python tools/sonata_style0_t4.py d12 --old <bd_old.json> --adopted <bd_adopted.json> --out <dir>
    scripts/aeroenv.sh python tools/sonata_style0_t4.py couplings --out <dir>
"""

from __future__ import annotations

import argparse
import ast
import contextlib
import hashlib
import io
import json
import os
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))

T68_DIR = REPO / "logs/l5_twoway/t68"
T75_DIR = REPO / "logs/l5_twoway/t75"
T76_DIR = REPO / "logs/l5_twoway/t76"
T79_DIR = REPO / "logs/l5_twoway/t79"
T82_DIR = REPO / "logs/l5_twoway/t82"
T84_DIR = REPO / "logs/l5_twoway/t84"
OLD_BLADE = REPO / "logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat"
T84_BLADE = T84_DIR / "IEA-15-240-RWT_BeamDyn_blade_sonata_style0.dat"
ADOPTED_BLADE = REPO / "logs/sonata_style0/t2/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_t2.dat"
OLD_TABLE = REPO / "logs/l3v2/p7n71/sections/sonata_yaml.json"
ADOPTED_TABLE = REPO / "logs/sonata_style0/t2/products/sonata_style0_base_r1.json"
GATE_REL = 1e-6  # BeamDyn reproduction: the G-A2 limit of T68 and the G-D2 limit of T82 (relative, max over the profile)
PROFILE_KEYS = ("flap", "edge", "rdzr", "axial")
CAPTION = ("DECLARED UNCERTAINTY of the adopted style-0 table (odd/tasks/sonata-style0-adoption.md L11): style-0 EI_edge is not mesh-converged at eta 0.45-0.50 (+1.41 % from SONATA mesh 300 to 400, "
           "+1.95 % from 400 to 500; 600 and 800 do not mesh); eta 0.1 scatters run to run (K 1.26e-5); the net mesh excess in the mass is within 0.5 % at 22 of 26 stations (0.10 +1.65 %, 0.15 -0.62 %, "
           "0.20 +1.21 %, 1.00 -0.89 %) with its stiffness effect unmeasured; the `noadh` table is unscreened; SONATA mesh 400 throughout; mesh evidence only at the stations of L6 and L8. "
           "Everything here is ONE load mesh (N20) and ONE SONATA mesh (400): nothing is mesh-converged.")


# ------------------------------------------------------------------------------------------------------------
# small helpers
# ------------------------------------------------------------------------------------------------------------
def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rel_diff(new: float, ref: float) -> float:
    return (float(new) - float(ref)) / abs(float(ref))


def in_range(x: float, lo: float, hi: float, eps: float = 1e-12) -> dict:
    """A written expectation against its measurement; a value on a line counts as on the line."""
    return {"measured": float(x), "lo": float(lo), "hi": float(hi), "inside": bool(lo - eps <= x <= hi + eps)}


def rescaled_ratio_pct(ratio_pct: float, factor: float) -> float:
    """``shell / BD - 1`` (in %) after the BD value is multiplied by ``factor``."""
    return 100.0 * ((1.0 + ratio_pct / 100.0) / factor - 1.0)


def _leaves(x, path=""):
    if isinstance(x, dict):
        for k, v in x.items():
            yield from _leaves(v, f"{path}/{k}" if path else str(k))
    elif isinstance(x, (list, tuple, np.ndarray)):
        for i, v in enumerate(x):
            yield from _leaves(v, f"{path}/{i}" if path else str(i))
    else:
        yield path, x


def compare_flat(a, b, skip=()) -> dict:
    """Element-wise relative difference of two nested json-like structures, ``a`` against the reference ``b``: ``{max_rel, where, n (numeric leaves), missing (paths of b absent in a)}``.  A non-numeric leaf that
    differs counts as an infinite difference; ``skip`` = path prefixes that are not compared."""
    fa = {p: v for p, v in _leaves(a) if not any(p == s or p.startswith(s + "/") for s in skip)}
    fb = {p: v for p, v in _leaves(b) if not any(p == s or p.startswith(s + "/") for s in skip)}
    worst, where, n = 0.0, "", 0
    for p, vb in fb.items():
        if p not in fa:
            continue
        va = fa[p]
        num = all(isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, bool) for v in (va, vb))
        if num:
            n += 1
            r = 0.0 if va == vb else abs(float(va) - float(vb)) / max(abs(float(vb)), 1e-300)
        else:
            r = 0.0 if va == vb else float("inf")
        if r > worst:
            worst, where = r, p
    return {"max_rel": worst, "where": where, "n": n, "missing": sorted(p for p in fb if p not in fa)}


def drop_key(x, key: str):
    """A copy of a nested json-like structure without any dict entry named ``key`` (e.g. the case hashes, which differ with the blade by construction)."""
    if isinstance(x, dict):
        return {k: drop_key(v, key) for k, v in x.items() if k != key}
    if isinstance(x, list):
        return [drop_key(v, key) for v in x]
    return x


def _write(path: Path, text: str, overwrite: bool = False) -> None:
    path = Path(path)
    if path.exists() and not overwrite:
        raise FileExistsError(str(path))
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


# ------------------------------------------------------------------------------------------------------------
# D10: the T68 terms on a blade (BeamDyn standalone under the t64 field, the T84 chain)
# ------------------------------------------------------------------------------------------------------------
def d10_terms(bd_doc: dict, rows: dict, field: str = "t64") -> dict:
    """``l5tw_t84_bd.terms`` of one BeamDyn run: shell and the old q0 are the stored ones of ``bd_read.json`` rows (the shell twin is not re-run)."""
    import l5tw_t84_bd as B84

    return B84.terms(B84.bd_values(bd_doc, field), rows)


def d10_closure(terms: dict, q0_table: dict) -> dict:
    """The decomposition against the CORRECTED OpenFAST q0 (as ``logs/l5_twoway/t84/result_numbers.py``, extended to the twist rows): ``lin = shell - BDlin``, ``nl = BDlin - BDnl``, ``clo = BDnl - q0_new``,
    ``gap = shell - q0_new``; ``sum_check = lin + nl + clo - gap`` (exact).  Tip rows in metres, twist rows in degrees; the percentages are of the OLD q0 value (T68's ruler)."""
    key = {"flap": "tip_flap_m/flex", "edge": "tip_edge_m/flex", "twist_0.6": "twist_0.6/flex", "twist_0.8": "twist_0.8/flex", "twist_0.95": "twist_0.95/flex"}
    out = {}
    for row, t in terms.items():
        q0n = float(q0_table["table"][key[row]]["richardson"]["q0_last"])
        clo, gap = t["BDnl"] - q0n, t["shell"] - q0n
        r = {"shell": t["shell"], "BDlin": t["BDlin"], "BDnl": t["BDnl"], "q0_old": t["q0_old"], "q0_new": q0n, "lin": t["lin"], "nl": t["nl"], "clo": clo, "gap": gap,
             "sum_check": t["lin"] + t["nl"] + clo - gap, "clo_old_q0": t["clo"]}
        for k in ("lin", "nl", "clo", "gap"):
            r[f"{k}_pct_q0old"] = 100.0 * r[k] / t["q0_old"]
        out[row] = r
    return out


def _field_values(doc: dict, field: str) -> dict:
    """BDlin / BDnl of one field of a BeamDyn run: the tip flap and tip edge (only where the run keeps the whole profile, i.e. the detail field t64) and, for the stations 0.6 / 0.8 / 0.95 R, flap, edge and RDzr."""
    nl, lin = doc["cases"][f"{field}_all_nl"], doc["cases"][f"{field}_all_lin"]
    out = {}
    if "profile" in nl and "profile" in lin:
        out.update({q: {"BDlin": lin["profile"][q][-1], "BDnl": nl["profile"][q][-1]} for q in ("flap", "edge")})
    for st in nl["stations"]:
        for q, name in (("flap", f"flap_{st}"), ("edge", f"edge_{st}"), ("rdzr", f"twist_{st}")):
            out[name] = {"BDlin": lin["stations"][st][q], "BDnl": nl["stations"][st][q]}
    return out


def field_factors(new: dict, old: dict, field: str = "t64") -> dict:
    """``new / old`` of BDlin and BDnl of one stored field of two BeamDyn runs (see ``_field_values``)."""
    a, b = _field_values(new, field), _field_values(old, field)
    return {k: {"BDlin": a[k]["BDlin"] / b[k]["BDlin"], "BDnl": a[k]["BDnl"] / b[k]["BDnl"]} for k in b}


def profile_diff(a: dict, b: dict) -> dict:
    """Max over the cases both runs have, and over flap / edge / rdzr / axial of ``max|a - b| / max|b|`` of the whole profile (T84's G-B1 arithmetic), and ``z``."""
    worst, where, n = 0.0, "", 0
    for case in a["cases"]:
        if case not in b["cases"] or "profile" not in a["cases"][case] or "profile" not in b["cases"][case]:
            continue  # only the detail field (t64) keeps whole profiles
        for q in PROFILE_KEYS:
            x, y = np.asarray(a["cases"][case]["profile"][q], float), np.asarray(b["cases"][case]["profile"][q], float)
            n += 1
            r = float(np.max(np.abs(x - y)) / max(float(np.max(np.abs(y))), 1e-300))
            if r > worst:
                worst, where = r, f"{case}/{q}"
    za, zb = np.asarray(a["z"], float), np.asarray(b["z"], float)
    rz = float(np.max(np.abs(za - zb)) / float(np.max(np.abs(zb))))
    if rz > worst:
        worst, where = rz, "z"
    return {"max_rel": worst, "where": where, "n": n}


def d10_report(old: dict, adopted: dict, t84: dict, stored: dict, rows: dict, q0: dict) -> dict:
    """The whole D10 table: the control (old blade through this chain against the stored T68 run), the terms of the old blade, T84's style-0 blade and the adopted blade, the decomposition against the corrected q0,
    the tip factors on the two stored fields and the differences between the adopted blade and T84's."""
    import l5tw_t84_bd as B84

    rep = {"gate_B1_old_vs_stored_T68": B84.gate_b1(old, stored), "profile_old_vs_T84_old": None}
    rep["terms"] = {tag: d10_terms(doc, rows) for tag, doc in (("old", old), ("t84", t84), ("adopted", adopted))}
    rep["closure"] = {tag: d10_closure(rep["terms"][tag], q0) for tag in ("t84", "adopted")}
    rep["factors_adopted_over_old"] = {f: field_factors(adopted, old, f) for f in ("t64", "t51")}
    rep["factors_t84_over_old"] = {f: field_factors(t84, old, f) for f in ("t64", "t51")}
    rep["adopted_vs_t84"] = profile_diff(adopted, t84)
    rep["adopted_vs_t84_terms"] = {row: {k: rep["terms"]["adopted"][row][k] - rep["terms"]["t84"][row][k] for k in ("lin", "nl", "BDlin", "BDnl")} for row in rep["terms"]["adopted"]}
    rep["preset"] = {tag: B84.preset_reading(rep["terms"][tag], rows) for tag in ("old", "t84", "adopted")}
    return rep


def render_d10(rep: dict) -> str:
    def f(x):
        return f"{x:+.4f}"

    g = rep["gate_B1_old_vs_stored_T68"]
    L = ["# T4 D10: the T68 same-load terms (BeamDyn standalone, field t64 = run 11790528 means, N20, 7.56 rpm, root coned 4 deg, q0's discretisation) on three blades\n",
         f"> {CAPTION}\n", (f"Gate G-B1 (old blade through this chain vs the stored T68 `bd_t64.json`): max rel {g['max_rel']:.3e} (limit {GATE_REL:g}) -> {'PASS' if g['ok'] else 'FAIL'}.  "
          f"Adopted vs T84's style-0 blade, whole profiles: max rel {rep['adopted_vs_t84']['max_rel']:.3e} at `{rep['adopted_vs_t84']['where']}`.\n"),
         "Shell = the stored twin of T68 (`bd_read.json`, not re-run); q0 old = the stored OpenFAST of T68; q0 new = the corrected Richardson q0 of T84 (`of_style0/q0_table.json`). Tip rows m, twist rows deg.\n",
         "| row | blade | shell | BDlin | BDnl | lin = shell-BDlin | nl = BDlin-BDnl | clo = BDnl - q0 (old q0 for `old`, corrected q0 for the others) | gap = shell - q0 | lin % q0old | nl % q0old |", "|---|---|---|---|---|---|---|---|---|---|---|"]
    for row in rep["terms"]["old"]:
        t = rep["terms"]["old"][row]
        L.append(f"| {row} | old (style 2) | {f(t['shell'])} | {f(t['BDlin'])} | {f(t['BDnl'])} | {f(t['lin'])} | {f(t['nl'])} | {f(t['clo'])} | {f(t['shell'] - t['q0_old'])} | "
                 + (f"{t['lin_pct_q0']:+.2f} | {t['nl_pct_q0']:+.2f} |" if "lin_pct_q0" in t else "- | - |"))
        for tag, name in (("t84", "T84 style 0"), ("adopted", "ADOPTED style 0")):
            c = rep["closure"][tag][row]
            L.append(f"| {row} | {name} | {f(c['shell'])} | {f(c['BDlin'])} | {f(c['BDnl'])} | {f(c['lin'])} | {f(c['nl'])} | {f(c['clo'])} | {f(c['gap'])} | {c['lin_pct_q0old']:+.2f} | {c['nl_pct_q0old']:+.2f} |")
    L += ["", "## Adopted over old: BDlin / BDnl scale per field (the D10 transfer factor of INVENTORY, measured)\n", "| field | row | BDlin adopted/old | BDnl adopted/old | BDlin T84/old |", "|---|---|---|---|---|"]
    for fld in ("t64", "t51"):
        for row, v in rep["factors_adopted_over_old"][fld].items():
            L.append(f"| {fld} | {row} | {v['BDlin']:.5f} | {v['BDnl']:.5f} | {rep['factors_t84_over_old'][fld][row]['BDlin']:.5f} |")
    L += ["", "## Adopted minus T84 (same loads)\n", "| row | dBDlin | dBDnl | dlin | dnl |", "|---|---|---|---|---|"]
    for row, v in rep["adopted_vs_t84_terms"].items():
        L.append(f"| {row} | {v['BDlin']:+.3e} | {v['BDnl']:+.3e} | {v['lin']:+.3e} | {v['nl']:+.3e} |")
    L += ["", "## Pre-set rules of T84 README 4, applied to the adopted blade (reported, not changed)\n"] + [f"* {k}: {v}" for k, v in rep["preset"]["adopted"].items()]
    return "\n".join(L) + "\n"


# ------------------------------------------------------------------------------------------------------------
# D15: T82 variants on a blade
# ------------------------------------------------------------------------------------------------------------
def variants_control(new: dict, stored: dict, limit: float = GATE_REL) -> dict:
    """The OLD blade through the T82 variant runner reproduces the stored ``bd_variants.json``: for every stored variant, nonlinear and linear, ``max|new - stored| / max|stored|`` of the whole flap / edge / rdzr /
    axial profile (stricter than T82's own G-D2, which compared V0 only)."""
    worst, where, ok_ids, failed = 0.0, "", [], []
    for vid, sv in stored["variants"].items():
        nv = new["variants"].get(vid)
        if sv.get("failed") or nv is None or nv.get("failed"):
            failed.append(vid)
            continue
        for st in ("nl", "lin"):
            for q in PROFILE_KEYS:
                a, b = np.asarray(nv["states"][st]["profile"][q], float), np.asarray(sv["states"][st]["profile"][q], float)
                r = float(np.max(np.abs(a - b)) / max(float(np.max(np.abs(b))), 1e-300)) if a.shape == b.shape else float("inf")
                if r > worst:
                    worst, where = r, f"{vid}/{st}/{q}"
        ok_ids.append(vid)
    return {"ok": bool(not failed and worst <= limit), "max_rel": worst, "where": where, "limit": limit, "variants": ok_ids, "failed": failed}


def table_shift(new: dict, old: dict) -> dict:
    """The T82 table of the adopted blade beside the stored one: per variant the difference of the changes (``dF1_pct``, ``dE1_pct``, ``dW1/2/3_deg``, new minus old), the pre-set class changes (F1 / E1 / W3 lines),
    and whether the pre-set sentence (W3 > 0.15 deg => discretisation-limited) is carried by the same variants."""
    import l5tw_t82_disc as T82

    rows, changes = {}, {}
    for vid, nr in new["rows"].items():
        orow = old["rows"].get(vid)
        if orow is None or "dF1_pct" not in nr or "dF1_pct" not in orow:
            continue
        rows[vid] = {k: nr[k] - orow[k] for k in ("dF1_pct", "dE1_pct", "dW1_deg", "dW2_deg", "dW3_deg")}
        for k in ("F1", "E1", "W3"):
            if nr[k] != orow[k]:
                changes.setdefault(vid, {})[k] = [orow[k], nr[k]]
    sn = T82.reference_sentence({k: r for k, r in new["rows"].items() if "W3" in r})
    so = T82.reference_sentence({k: r for k, r in old["rows"].items() if "W3" in r})
    return {"rows": rows, "class_changes": changes, "sentence_new": sn, "sentence_old": so, "sentence_same": bool(sn["limited_by"] == so["limited_by"])}


def d15_run(a) -> int:
    """The T82 variants (all 15 ids, V0 first) on the blade ``--blade``, under the t64 field.  G-D1 (V0's primary file = q0's deck) and G-D2 (V0's whole profile, nonlinear and linear, against ``--gate-ref``: the stored T68
    run for the old blade, the D10 run of the same blade for the adopted one) are evaluated BEFORE the other variants; a failed gate stops the run (exit 3), as T82's own."""
    import l5tw_t53_bd as B
    import l5tw_t68_bd as T68
    import l5tw_t82_disc as T82

    B.SONATA = Path(a.blade).resolve()
    B.MEANS[T82.FIELD] = T68.FIELD_T64
    h = B.harness()
    rows = B.load_rows(h, T82.FIELD)
    a.work.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    ref = json.load(open(a.gate_ref))
    doc: dict = {"config": {"field": str(T68.FIELD_T64), "blade": str(B.SONATA), "blade_sha256": sha256_file(B.SONATA), "gate_ref": str(a.gate_ref), "deck_dir": str(h["bp"].DECK_DIR), "beamdyn": h["bp"].BEAMDYN,
                           "up_deg": B.UP, "omega_rad_s": B.OMEGA, "lin_scale": T82.LIN_SCALE, "n_rows": int(len(rows)), "variants": [v.id for v in T82.VARIANTS]}, "variants": {}, "gates": {}}

    def save():
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(doc, indent=1, default=float) + "\n")

    for v in T82.VARIANTS:
        try:
            rec = T82.variant_record(v, a.work, rows)
        except Exception as e:  # reported as failed and not retried (T82 README 3.1)
            doc["variants"][v.id] = {"variant": v.id, "failed": f"{type(e).__name__}: {e}"}
            print(f"[{time.time() - t0:6.0f}s] {v.id}: FAILED {type(e).__name__}: {str(e)[:300]}", flush=True)
            save()
            continue
        doc["variants"][v.id] = rec
        print(f"[{time.time() - t0:6.0f}s] {v.id}: F1 {rec['states']['nl']['F1']:+.5f} E1 {rec['states']['nl']['E1']:+.5f} W3 {rec['states']['nl']['W3']:+.5f} nodes {rec['n_nodes']} G-D3 {rec['gate_D3']['pass']}", flush=True)
        if v.id == "V0":
            gd1 = T82.g_d1((a.work / "V0_nl" / "bd_primary.dat").read_text(), T82.Q0_DECK.read_text())
            gd2 = {}
            for kind in ("nl", "lin"):
                s = ref["cases"][f"{T82.FIELD}_all_{kind}"]
                gd2[kind] = {"profile": T82.baseline_gate(rec["states"][kind]["profile"], s["profile"], rec["z"], ref["z"])}
            gd2["pass"] = bool(all(gd2[k]["profile"]["pass"] for k in ("nl", "lin")))
            doc["gates"] = {"G-D1": gd1, "G-D2": gd2}
            print("G-D1", gd1["pass"], "G-D2", gd2["pass"], {k: gd2[k]["profile"]["max_rel"] for k in ("nl", "lin")}, flush=True)
            save()
            if not (gd1["pass"] and gd2["pass"]):
                print("gate failed: the other variants are NOT run", flush=True)
                return 3
        save()
    doc["elapsed_s"] = time.time() - t0
    save()
    return 0


def d15_read(a) -> int:
    import l5tw_t82_disc as T82

    new, stored = json.load(open(a.new)), json.load(open(a.stored))
    tn, to = T82.build_table(new), T82.build_table(stored)
    out = {"table_new": tn, "table_old": to, "shift": table_shift(tn, to)}
    if a.control:
        out["control"] = variants_control(new, stored)
    Path(a.out).mkdir(parents=True, exist_ok=True)
    _write(Path(a.out) / "table_new.md", f"> {CAPTION}\n\n" + T82.render_table(tn), a.overwrite)
    _write(Path(a.out) / "d15.json", json.dumps(out, indent=1, default=float) + "\n", a.overwrite)
    sh = out["shift"]
    print(T82.render_table(tn))
    print("control:", {k: v for k, v in out.get("control", {}).items() if k != "variants"})
    print("class changes:", sh["class_changes"], "sentence same:", sh["sentence_same"], "limited by (new / old):", sh["sentence_new"]["limited_by"], sh["sentence_old"]["limited_by"])
    return 0 if (not a.control or out["control"]["ok"]) else 1


# ------------------------------------------------------------------------------------------------------------
# D13: T76 parked / rotating profiles
# ------------------------------------------------------------------------------------------------------------
def d13_report(shell: dict, bd: dict, blade: Path) -> dict:
    """``l5tw_t76_read.build_report`` with the SONATA section profile (the EB arithmetic of section 3) read from ``blade``; the shell values and the deck are the stored ones; no instrument replay."""
    import l5tw_t76_read as R

    saved = R.SONATA_BLADE
    R.SONATA_BLADE = Path(blade)
    try:
        return R.build_report(shell, bd, None)
    finally:
        R.SONATA_BLADE = saved


def d13_run(a) -> int:
    """T76's BeamDyn job (``l5tw_t76_bd.cmd_run``) with the SONATA blade replaced.  Its reproduction gate G-R R2 compares the SONATA rotating linear tip flap with the stored OLD one: it blocks for the old blade
    (control) and is RECORDED, not blocking, with ``--no-block`` (the adopted blade has no stored value of the L180 run; the control ran first, in the same job)."""
    import l5tw_t53_bd as B
    import l5tw_t76_bd as T76BD
    import l5tw_t76_core as CORE

    B.SONATA = Path(a.blade).resolve()
    if a.no_block:
        real = CORE.repro_gate

        def recording(new, stored, tol=CORE.GATE_REPRO_REL):
            g = real(new, stored, tol)
            g["pass"] = True
            g["note"] = "recorded, not blocking: the stored value is the OLD blade's (T4 README D13)"
            return g

        CORE.repro_gate = recording
    return T76BD.cmd_run(argparse.Namespace(fields_dir=a.fields_dir, work=a.work, out=a.out))


def d13_rows(report: dict) -> dict:
    """The (case, state) rows of the reconciliation table: shell / SONATA, shell / deck and deck / SONATA tip-flap ratios in %."""
    return {f"{r['case']}/{r['state']}": {"shell_vs_sonata": 100 * r["r_vs_sonata"], "shell_vs_deck": 100 * r["r_vs_deck"], "deck_vs_sonata": 100 * r["r_deck_vs_sonata"],
                                          "bd_sonata": r["bd_sonata"], "bd_deck": r["bd_deck"], "shell": r["shell"]} for r in report["rows"]}


def d13_read(a) -> int:
    import l5tw_t76_read as R

    shell, bd = json.load(open(T76_DIR / "shell_m5.json")), json.load(open(a.bd))
    rep = d13_report(shell, bd, a.blade)
    stored_bd, stored_rep = json.load(open(T76_DIR / "bd_m5.json")), json.load(open(T76_DIR / "report_m5.json"))
    nosha = lambda d: drop_key(d, "sha256")  # noqa: E731  the case hashes differ with the blade by construction
    out = {"blade": str(a.blade), "report": rep, "rows_new": d13_rows(rep), "rows_stored": d13_rows(stored_rep),
           "deck_cases_vs_stored": compare_flat(nosha(bd["cases"]["deck"]), nosha(stored_bd["cases"]["deck"])), "base_deck_vs_stored": compare_flat(bd["base"]["deck"], stored_bd["base"]["deck"]),
           "sonata_cases_vs_stored": compare_flat(nosha(bd["cases"]["sonata"]), nosha(stored_bd["cases"]["sonata"]))}
    if a.control:
        out["control_report_vs_stored"] = compare_flat({k: rep[k] for k in rep if k != "sensitivity"}, {k: stored_rep[k] for k in rep if k != "sensitivity"})
    Path(a.out).mkdir(parents=True, exist_ok=True)
    _write(Path(a.out) / "d13.json", json.dumps(out, indent=1, default=float) + "\n", a.overwrite)
    _write(Path(a.out) / "report.md", f"> {CAPTION}\n\n" + R.render(rep, shell, bd), a.overwrite)
    print(json.dumps({"deck_cases_vs_stored": out["deck_cases_vs_stored"], "base_deck_vs_stored": out["base_deck_vs_stored"], "sonata_cases_vs_stored": out["sonata_cases_vs_stored"],
                      "control_report_vs_stored": out.get("control_report_vs_stored")}, indent=1, default=float))
    return 0


# ------------------------------------------------------------------------------------------------------------
# D14: T79 arbiter ratios and the Euler-Bernoulli tips with another SONATA table
# ------------------------------------------------------------------------------------------------------------
def d14_doc(stored_doc: dict, table_path: Path, interpolated) -> dict:
    """``clt_stations.json`` of T79 with the SONATA table replaced by ``table_path`` (the CLT integral of the yaml, the deck and shell tables and the yaml mass are the stored ones: they do not depend on the SONATA blade)."""
    import l5tw_t79_report as REP
    import l5tw_t79_tables as TB

    doc = json.loads(json.dumps(stored_doc))
    tab = TB.load(table_path)
    rows = []
    for eta in doc["etas"]:
        i = int(np.argmin(np.abs(np.asarray(tab["eta"]) - eta)))
        if abs(tab["eta"][i] - eta) > 1e-9:
            raise ValueError(f"eta {eta} is not a station of {table_path}")
        rows.append(REP.table_row(tab, i))
    doc["tables"]["sonata"] = rows
    doc["sonata_interpolated_etas"] = list(interpolated)
    return doc


def d14_markdown(doc: dict) -> str:
    """The text ``tools/l5tw_t79_read.py`` prints for ``doc``.  That tool flags eta 0.55 as interpolated unconditionally: when the table has no interpolated station the flag and its sentence are removed (a table whose 0.55
    IS interpolated is printed untouched, byte for byte as the stored ``tables.md``)."""
    import l5tw_t79_read as R

    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "clt.json"
        p.write_text(json.dumps(doc))
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            R.main(str(p))
    text = buf.getvalue()
    if not doc["sonata_interpolated_etas"]:
        text = text.replace("`*` = SONATA station 0.55 is a linear interpolation of its neighbours (SONATA did not build it). ", "SONATA station 0.55 is built directly (cutoff_style 0, no interpolation). ").replace("*", "")
    return text


def d14_eb(table_path: Path, principal: bool = False) -> dict:
    import l5tw_t79_eb as EB

    return EB.study_predictions(sonata=table_path, principal=principal)


def band_ratios(doc_a: dict, doc_b: dict, lo: float, hi: float) -> dict:
    """Band mean of the station ratios of the SONATA table of ``doc_a`` over that of ``doc_b`` (diagonal entries about the reference axis; GJ about the shear centre; EA; M11)."""
    keys = {"edge": "edge", "flap": "flap", "gj": "gj_sc", "ea": "ea", "mass": "mass"}
    idx = [i for i, e in enumerate(doc_a["etas"]) if lo - 1e-9 <= e <= hi + 1e-9]
    return {k: float(np.mean([doc_a["tables"]["sonata"][i][t] / doc_b["tables"]["sonata"][i][t] for i in idx])) for k, t in keys.items()}


def band_ratios_clt(doc: dict, lo: float, hi: float, model: str = "sonata") -> dict:
    """Band mean of the station ratios model / CLT (variant a) of T79."""
    keys = {"edge": ("edge", "edge"), "flap": ("flap", "flap"), "gj": ("gj_sc", "gj"), "ea": ("ea", "EA")}
    idx = [i for i, e in enumerate(doc["etas"]) if lo - 1e-9 <= e <= hi + 1e-9]
    return {k: float(np.mean([doc["tables"][model][i][t] / doc["clt"][i]["a"][c] for i in idx])) for k, (t, c) in keys.items()}


def cmd_d14(a) -> int:
    stored = json.load(open(T79_DIR / "clt_stations.json"))
    interp = [] if a.interpolated == "none" else [float(x) for x in a.interpolated.split(",")]
    doc = d14_doc(stored, Path(a.table), interp)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    _write(out / f"clt_stations_{a.tag}.json", json.dumps(doc, indent=1) + "\n", a.overwrite)
    _write(out / f"tables_{a.tag}.md", f"> {CAPTION}\n\n" + d14_markdown(doc), a.overwrite)
    old_doc = d14_doc(stored, OLD_TABLE, [0.55])
    rep = {"table": str(a.table), "table_sha256": sha256_file(a.table), "eb_diag": d14_eb(Path(a.table)), "eb_principal": d14_eb(Path(a.table), principal=True),
           "band_over_clt": {f"{lo}-{hi}": band_ratios_clt(doc, lo, hi) for lo, hi in ((0.25, 0.65), (0.2, 0.85))},
           "band_over_old": {f"{lo}-{hi}": band_ratios(doc, old_doc, lo, hi) for lo, hi in ((0.25, 0.65), (0.2, 0.85))}}
    _write(out / f"d14_{a.tag}.json", json.dumps(rep, indent=1) + "\n", a.overwrite)
    print(json.dumps({k: rep[k] for k in ("eb_diag", "band_over_clt", "band_over_old")}, indent=1)[:3500])
    return 0


# ------------------------------------------------------------------------------------------------------------
# D12: T75's calibrated f
# ------------------------------------------------------------------------------------------------------------
def d12_stored_calibration(t75_dir: Path) -> dict:
    """Every ``.../calibration/f`` of the json products of T75 (the tool writes the secant result of the flap-stiffness factor at ``ei/<mode>/calibration``).  ``found`` False = no calibrated f was ever stored."""
    vals, scanned = [], []
    for p in sorted(Path(t75_dir).glob("*.json")):
        scanned.append(p.name)
        for path, v in _leaves(json.loads(p.read_text())):
            if path.endswith("calibration/f"):
                vals.append({"file": p.name, "path": path, "f": float(v)})
    return {"found": bool(vals), "scanned": scanned, "values": vals}


def d12_arith(rows: dict, bdlin_old: float, bdlin_new: float) -> dict:
    """D-labelled arithmetic on stored numbers, NOT T75's calibrated f (which does not exist): the secant start of T75's calibration is ``BDlin tip flap / shell tip flap`` (``tools/l5tw_t75_bd.py`` ``K.calibrate(...,
    v1 / target)``); ``f_effective_tip`` = what the table change did to the tip flap; ``share_of_needed_swap`` = how much of the swap the old blade needed it delivered (first order in f)."""
    shell = float(rows["tip flap"]["values"]["shell"])
    f_old, f_new, f_eff = bdlin_old / shell, bdlin_new / shell, bdlin_old / bdlin_new
    return {"shell_tip_flap": shell, "bdlin_old": bdlin_old, "bdlin_new": bdlin_new, "f_start_old": f_old, "f_start_new": f_new, "f_effective_tip": f_eff,
            "share_of_needed_swap": (f_eff - 1.0) / (f_old - 1.0), "residual_after_adoption_pct": 100.0 * (f_new - 1.0)}


def cmd_d12(a) -> int:
    rows = json.load(open(T68_DIR / "bd_read.json"))["rows"]
    old, new = json.load(open(a.old)), json.load(open(a.adopted))
    tn, to = json.load(open(ADOPTED_TABLE)), json.load(open(OLD_TABLE))
    rep = {"stored_calibration": d12_stored_calibration(T75_DIR),
           "arith_adopted": d12_arith(rows, d10_terms(old, rows)["flap"]["BDlin"], d10_terms(new, rows)["flap"]["BDlin"]),
           "style_ratio_EI_flap_0.25_0.65": diagonal_ratios(tn, to, 0.25, 0.65)["EI_flap"], "style_ratio_EI_flap_0.20_0.85": diagonal_ratios(tn, to, 0.2, 0.85)["EI_flap"]}
    _write(Path(a.out) / "d12.json", json.dumps(rep, indent=1) + "\n", a.overwrite)
    print(json.dumps(rep, indent=1))
    return 0


# ------------------------------------------------------------------------------------------------------------
# the coupling and diagonal arithmetic on the stored tables (N09, Q8)
# ------------------------------------------------------------------------------------------------------------
def _band(table: dict, lo: float, hi: float) -> list[int]:
    return [i for i, e in enumerate(table["eta"]) if lo - 1e-9 <= e <= hi + 1e-9]


def diagonal_ratios(new: dict, old: dict, lo: float, hi: float) -> dict:
    """Band mean of the station ratios of the diagonal entries ``K[2,2]`` (EA), ``K[3,3]`` (EI_edge), ``K[4,4]`` (EI_flap), ``K[5,5]`` (GJ) of two section tables."""
    ix = {"EA": (2, 2), "EI_edge": (3, 3), "EI_flap": (4, 4), "GJ": (5, 5)}
    idx = _band(old, lo, hi)
    return {k: float(np.mean([np.asarray(new["K"][i])[p, q] / np.asarray(old["K"][i])[p, q] for i in idx])) for k, (p, q) in ix.items()}


def couplings_ratio(new: dict, old: dict, lo: float, hi: float) -> dict:
    """Off-diagonal entries of the 6x6 (0-based: ``K[0,5]``, ``K[1,5]`` shear-torsion, ``K[2,3]``, ``K[2,4]`` axial-bending, ``K[3,4]`` bending-bending): station ratios new / old, their band mean, and the dimensionless coupling
    coefficient ``K_ij / sqrt(K_ii K_jj)`` of each table (band mean).  A station whose old entry is below 1e-9 of its scale has no ratio (nan)."""
    ent = ((0, 5), (1, 5), (2, 3), (2, 4), (3, 4))
    idx = _band(old, lo, hi)
    stations, band, coef = [], {}, {}
    for i in idx:
        Kn, Ko = np.asarray(new["K"][i], float), np.asarray(old["K"][i], float)
        row = {"eta": old["eta"][i]}
        for p, q in ent:
            scale = np.sqrt(abs(Ko[p, p] * Ko[q, q]))
            row[f"K[{p},{q}]"] = float(Kn[p, q] / Ko[p, q]) if abs(Ko[p, q]) > 1e-9 * scale else float("nan")
        stations.append(row)
    for p, q in ent:
        k = f"K[{p},{q}]"
        band[k] = float(np.nanmean([s[k] for s in stations]))
        for tag, t in (("new", new), ("old", old)):
            coef.setdefault(k, {})[tag] = float(np.mean([np.asarray(t["K"][i])[p, q] / np.sqrt(abs(np.asarray(t["K"][i])[p, p] * np.asarray(t["K"][i])[q, q])) for i in idx]))
    return {"stations": stations, "band": band, "coef": coef, "diagonal": diagonal_ratios(new, old, lo, hi)}


def cmd_couplings(a) -> int:
    new, old, t84 = (json.load(open(p)) for p in (ADOPTED_TABLE, OLD_TABLE, T84_DIR / "sonata_style0_table.json"))
    rep = {f"{lo}-{hi}": couplings_ratio(new, old, lo, hi) for lo, hi in ((0.25, 0.65), (0.2, 0.85))}
    rep["adopted_over_t84_band_0.25_0.65"] = couplings_ratio(new, t84, 0.25, 0.65)["band"]
    _write(Path(a.out) / "couplings.json", json.dumps(rep, indent=1) + "\n", a.overwrite)
    print(json.dumps({k: (v["band"] if isinstance(v, dict) and "band" in v else v) for k, v in rep.items()}, indent=1))
    print("diagonal 0.25-0.65:", rep["0.25-0.65"]["diagonal"])
    return 0


# ------------------------------------------------------------------------------------------------------------
# item 6: the cross-applications (C04 OpenFAST run.out, C10 T5f cross json, C11 T2 gate json)
# ------------------------------------------------------------------------------------------------------------
CROSS_SCALARS = ("tip_flap", "tip_edge", "twist_0.6", "twist_0.8", "twist_0.95")


def _data_lines(path):
    with open(path) as fh:
        it = iter(fh)
        for ln in it:
            if ln.startswith("Time"):
                next(it)  # the units row
                break
        else:
            raise ValueError(f"{path}: no OpenFAST channel-name row")
        for ln in it:
            if ln.strip():
                yield ln


def runout_control(new_path, stored_path) -> dict:
    """The data lines of an OpenFAST ``run.out`` against a stored one (the header carries the run date and is not compared): ``identical`` = every line byte for byte; otherwise ``max_rel`` and ``where`` (1-based line
    of the data block, 0-based column) of the largest relative difference of the lines that differ."""
    import itertools

    worst, where, n_new, n_old, same = 0.0, "", 0, 0, True
    for i, (a, b) in enumerate(itertools.zip_longest(_data_lines(new_path), _data_lines(stored_path)), start=1):
        n_new += a is not None
        n_old += b is not None
        if a is None or b is None:
            same = False
            continue
        if a == b:
            continue
        same = False
        for j, (x, y) in enumerate(zip(a.split(), b.split(), strict=False)):
            if x != y:
                r = abs(float(x) - float(y)) / max(abs(float(y)), 1e-300)
                if r > worst:
                    worst, where = r, f"line {i} column {j}"
    return {"identical": bool(same), "n_lines": n_new, "n_lines_stored": n_old, "max_rel": worst, "where": where}


def _run_names(path) -> list[str]:
    with open(path) as fh:
        for ln in fh:
            if ln.startswith("Time"):
                return ln.split()
    raise ValueError(f"{path}: no OpenFAST channel-name row")


def runout_common(new_path, ref_path, only=None) -> dict:
    """The data blocks of two OpenFAST ``run.out`` compared CHANNEL BY CHANNEL, by name, over the channels both have (the T5d deck writes 350 AeroDyn channels the T3 deck does not).  ``identical`` = same number of data lines and
    every common token equal as a number; ``max_scaled`` = the largest ``max|new - ref|`` of a channel over ``max|ref|`` of that channel (a stored 0 does not blow the figure up: a channel whose reference is identically 0 but
    moves is ``inf``); ``where`` = that channel; ``only`` = compare just these channel names (``only_new`` / ``only_ref`` then count every channel not compared).  The relative difference of ``runout_control`` divides by the value of one line, which is 0 for many channels, so it is not a measure of the noise floor."""
    nn, nr = _run_names(new_path), _run_names(ref_path)
    pos = {n: i for i, n in enumerate(nn)}
    pairs = [(pos[n], j, n) for j, n in enumerate(nr) if n in pos and (only is None or n in only)]
    i_new, j_ref = np.array([p[0] for p in pairs]), np.array([p[1] for p in pairs])
    maxd, maxr = np.zeros(len(pairs)), np.zeros(len(pairs))
    n_rows, n_rows_ref, n_diff = 0, 0, 0
    import itertools

    for a, b in itertools.zip_longest(_data_lines(new_path), _data_lines(ref_path)):
        n_rows += a is not None
        n_rows_ref += b is not None
        if a is None or b is None:
            continue
        x, y = np.array(a.split(), dtype=float)[i_new], np.array(b.split(), dtype=float)[j_ref]
        n_diff += int(np.count_nonzero(x != y))
        maxd, maxr = np.maximum(maxd, np.abs(x - y)), np.maximum(maxr, np.abs(y))
    with np.errstate(divide="ignore", invalid="ignore"):
        scaled = np.where(maxd == 0.0, 0.0, np.where(maxr > 0.0, maxd / np.where(maxr > 0.0, maxr, 1.0), np.inf))
    k = int(np.argmax(scaled)) if len(scaled) else 0
    worst = float(scaled[k]) if len(scaled) else 0.0
    return {"identical": bool(n_rows == n_rows_ref and n_diff == 0), "n_rows": n_rows, "n_rows_ref": n_rows_ref, "n_common": len(pairs), "only_new": len(nn) - len(pairs), "only_ref": len(nr) - len(pairs),
            "n_tokens": min(n_rows, n_rows_ref) * len(pairs), "n_differing": n_diff, "max_scaled": worst, "where": pairs[k][2] if worst > 0.0 else ""}


def profile_shift(new, ref) -> float:
    """``max|new - ref| / max|ref|`` of two profiles (a spanwise load channel with a zero entry has no usable per-entry relative difference)."""
    a, b = np.asarray(new, float), np.asarray(ref, float)
    return float(np.max(np.abs(a - b)) / max(float(np.max(np.abs(b))), 1e-300))


def cross_compare(new: dict, stored: dict) -> dict:
    """A T5f-style cross json against the stored one, per group: BeamDyn leaves (gate 1e-6), shell leaves, load control, OpenFAST common values (``missing`` = stored paths absent from ``new``)."""
    out = {g: compare_flat(new.get(g, {}), stored[g]) for g in ("bd", "shell", "load_control", "applied_root_flap_moment_MNm", "openfast_common") if g in stored}
    out["ok_bd"] = bool(out["bd"]["max_rel"] <= GATE_REL and not out["bd"]["missing"])
    return out


def cross_table(doc: dict) -> dict:
    """Shell tip flap / edge / twist over the BeamDyn SONATA value of the same load set (``ours`` = the coned run's loads, ``ad`` = AeroDyn's), linear and nonlinear BeamDyn: ``{set: {kind: {q: {shell, bd, ratio_pct}}}}``."""
    out = {}
    for lab in ("ours", "ad"):
        for kind in ("nl", "lin"):
            sh, bd = doc["shell"][f"cone-4_{lab}"], doc["bd"][f"up4_{lab}_{kind}"]
            out.setdefault(lab, {})[kind] = {q: {"shell": sh[q], "bd": bd[q], "ratio_pct": 100.0 * (sh[q] / bd[q] - 1.0)} for q in CROSS_SCALARS}
    return out


def cross_factors(adopted: dict, old: dict) -> dict:
    """``adopted / old`` of every BeamDyn scalar of a cross json (tip flap, tip edge, twist at 0.6 / 0.8 / 0.95 R) per case."""
    return {case: {q: adopted["bd"][case][q] / old["bd"][case][q] for q in CROSS_SCALARS if old["bd"][case].get(q)} for case in old["bd"]}


def t2_compare(run: dict, bd: dict, run_stored: dict, bd_stored: dict) -> dict:
    """The T2 gate products against the stored ones: the shell / realisation json (``run``), the BeamDyn DECK fields and the BeamDyn SONATA fields of ``bd`` (the case hashes are not compared)."""
    real = ("min_norm", "wall_flow")
    sk = tuple(f"{r}/sonata/sha256" for r in real) + tuple(f"{r}/deck/sha256" for r in real)
    return {"run": compare_flat(run, run_stored, skip=("jobid", "elapsed_s")),
            "bd_deck": compare_flat({r: bd[r]["deck"] for r in real}, {r: bd_stored[r]["deck"] for r in real}, skip=tuple(f"{r}/sha256" for r in real)),
            "bd_sonata": compare_flat({r: bd[r]["sonata"] for r in real}, {r: bd_stored[r]["sonata"] for r in real}, skip=tuple(f"{r}/sha256" for r in real)), "skipped": sk}


# ------------------------------------------------------------------------------------------------------------
# commands
# ------------------------------------------------------------------------------------------------------------
def cmd_d10_read(a) -> int:
    old, adopted, t84 = (json.load(open(p)) for p in (a.old, a.adopted, a.t84))
    stored = json.load(open(T68_DIR / "bd_t64.json"))
    rows = json.load(open(T68_DIR / "bd_read.json"))["rows"]
    q0 = json.load(open(T84_DIR / "of_style0/q0_table.json"))
    rep = d10_report(old, adopted, t84, stored, rows, q0)
    rep["profile_old_vs_T84_old"] = profile_diff(old, json.load(open(T84_DIR / "bd_old.json")))
    Path(a.out).mkdir(parents=True, exist_ok=True)
    _write(Path(a.out) / "d10.json", json.dumps(rep, indent=1, default=float) + "\n", a.overwrite)
    _write(Path(a.out) / "d10.md", render_d10(rep), a.overwrite)
    print(render_d10(rep))
    return 0 if rep["gate_B1_old_vs_stored_T68"]["ok"] else 1


def cmd_gate(a) -> int:
    """Exit 0 iff the whole profiles of ``--new`` equal those of ``--stored`` to the BeamDyn reproduction limit (the control of a BeamDyn run on the old blade)."""
    d = profile_diff(json.load(open(a.new)), json.load(open(a.stored)))
    print(json.dumps({**d, "limit": GATE_REL, "ok": d["max_rel"] <= GATE_REL}))
    return 0 if d["max_rel"] <= GATE_REL else 1


def c04_decks(src: Path, root: Path, adopted_blade: Path) -> dict:
    """The C04 decks: ``root/old/flex`` = the five input files of ``src`` (the T5d OpenFAST SONATA deck with the AeroDyn outputs) unchanged (the control), ``root/adopted/flex`` = the same with ONLY the blade file replaced by
    ``adopted_blade``; ``../common`` is linked as in ``src`` (``sonata_style0_t3.build_case``).  An existing directory is refused."""
    import l5tw_t84_of as OF
    import sonata_style0_t3 as T3

    rep = {}
    for tag, blade in (("old", Path(src) / OF.BLADE), ("adopted", Path(adopted_blade))):
        dst = Path(root) / tag / "flex"
        T3.build_case(Path(src), dst, blade)
        want = [] if tag == "old" else [OF.BLADE]
        got = OF.file_diff(Path(src), dst)
        rep[tag] = {"dst": str(dst), "differing": got, "expected": want, "ok": got == want, "blade_sha256": sha256_file(dst / OF.BLADE)}
    rep["ok"] = bool(rep["old"]["ok"] and rep["adopted"]["ok"])
    return rep


def cmd_c04_read(a) -> int:
    import l5tw_t5d_defs as D

    rep = {"control_old_vs_stored": runout_control(a.old, a.stored), "adopted_vs_stored": runout_control(a.adopted, a.stored),
           "common_old_vs_stored": runout_common(a.old, a.stored), "common_adopted_vs_stored": runout_common(a.adopted, a.stored)}
    phys = ("Time", "B1TipTDxr", "B1TipTDyr", "B1TipTDzr", "B1TipRDzr", "RtAeroPwr", "RtAeroFxh", "RtAeroMxh")
    rep["physical_channels"] = list(phys)
    rep["common_old_vs_stored_physical"] = runout_common(a.old, a.stored, only=phys)
    if a.t3_adopted is not None:
        rep["common_adopted_vs_t3_adopted"] = runout_common(a.adopted, a.t3_adopted)
    means = {tag: D.of_means(Path(p)) for tag, p in (("stored", a.stored), ("old", a.old), ("adopted", a.adopted))}
    keep = lambda m: {"tip": m["tip"], "tip_rdzr_deg": m["tip_rdzr_deg"], "rotor": m["rotor"], "n_samples": m["n_samples"]}  # noqa: E731
    rep["means"] = {k: keep(v) for k, v in means.items()}
    rep["old_vs_stored_means"] = compare_flat(keep(means["old"]), keep(means["stored"]))
    rep["adopted_over_stored_means"] = {"tip_flap": means["adopted"]["tip"]["TDxr"] / means["stored"]["tip"]["TDxr"], "tip_edge": means["adopted"]["tip"]["TDyr"] / means["stored"]["tip"]["TDyr"],
                                        **{k: means["adopted"]["rotor"][k] / means["stored"]["rotor"][k] for k in means["stored"]["rotor"]}}
    chans = ("Fn", "Ft", "Fx", "Fy", "Mm", "Theta", "Curve", "Alpha", "Vrel", "Cl", "Cd", "Cm")
    rep["ad_profile_shift"] = {"adopted_over_old": {c: profile_shift(means["adopted"]["ad"][c], means["old"]["ad"][c]) for c in chans},
                               "old_over_stored": {c: profile_shift(means["old"]["ad"][c], means["stored"]["ad"][c]) for c in chans},
                               "tip_node_mean": {tag: {c: means[tag]["ad"][c][-1] for c in ("Fn", "Ft", "Mm", "Cl", "Cd", "Cm", "Theta")} for tag in ("stored", "old", "adopted")}}
    Path(a.out).mkdir(parents=True, exist_ok=True)
    _write(Path(a.out) / "c04.json", json.dumps(rep, indent=1, default=float) + "\n", a.overwrite)
    print(json.dumps({k: v for k, v in rep.items() if k != "means"}, indent=1, default=float))
    print(json.dumps(rep["means"], indent=1, default=float))
    return 0 if rep["control_old_vs_stored"]["identical"] else 1


def cmd_c10_read(a) -> int:
    old, adopted = json.load(open(a.old)), json.load(open(a.adopted))
    stored = json.load(open(REPO / "logs/l5_twoway/t5f/cross_n20.json"))
    rep = {"control_old_vs_stored": cross_compare(old, stored), "adopted_vs_old": cross_compare(adopted, old), "factors_adopted_over_old": cross_factors(adopted, old),
           "table_old": cross_table(old), "table_adopted": cross_table(adopted), "table_stored": cross_table(stored)}
    _write(Path(a.out) / "c10.json", json.dumps(rep, indent=1, default=float) + "\n", a.overwrite)
    print(json.dumps({"control": {k: (v if k == "ok_bd" else v["max_rel"]) for k, v in rep["control_old_vs_stored"].items()}, "factors": {c: {q: round(x, 5) for q, x in v.items()} for c, v in rep["factors_adopted_over_old"].items()}}, indent=1))
    return 0 if rep["control_old_vs_stored"]["ok_bd"] else 1


def cmd_c11_read(a) -> int:
    import l5tw_t2_verdict as V

    st_run, st_bd = (json.load(open(REPO / "logs/l5_twoway/t2/run" / n)) for n in ("t2_N20_base.json", "t2_N20_base_bd.json"))
    t20, summ = (json.load(open(REPO / p)) for p in ("logs/l5_oneway/t20/N20/t20_N20_base.json", "logs/l5_oneway/t20/summary.json"))
    rep, out = {}, Path(a.out)
    for tag, d in (("old", a.old_dir), ("adopted", a.adopted_dir)):
        run, bd = (json.load(open(Path(d) / n)) for n in ("t2_N20_base.json", "t2_N20_base_bd.json"))
        rep[f"{tag}_vs_stored"] = t2_compare(run, bd, st_run, st_bd)
        s = V.build(run, bd, t20, summ)
        out.mkdir(parents=True, exist_ok=True)
        _write(out / f"summary_{tag}.json", json.dumps(s, indent=1) + "\n", a.overwrite)
        _write(out / f"table_{tag}.md", V.render_md(s) + "\n", a.overwrite)
    _write(out / "c11.json", json.dumps(rep, indent=1, default=float) + "\n", a.overwrite)
    print(json.dumps({k: {g: v[g]["max_rel"] for g in ("run", "bd_deck", "bd_sonata")} for k, v in rep.items()}, indent=1))
    return 0 if all(rep["old_vs_stored"][g]["max_rel"] <= GATE_REL for g in ("bd_deck", "bd_sonata")) else 1


def cmd_c04_decks(a) -> int:
    rep = c04_decks(a.src, a.root, a.blade)
    _write(Path(a.out) / "c04_decks.json", json.dumps(rep, indent=1) + "\n", a.overwrite)
    print(json.dumps({k: (v["ok"] if isinstance(v, dict) else v) for k, v in rep.items()}))
    return 0 if rep["ok"] else 1




# ------------------------------------------------------------------------------------------------------------
# the pre-set expectations of README section 2, checked mechanically on the products of this unit
# ------------------------------------------------------------------------------------------------------------
INF = float("inf")


def check_expectations(root: Path) -> list[dict]:
    """Every expectation of ``logs/sonata_style0/t4/README.md`` section 2 whose measurement is on disk, against its measurement: ``{id, text, measured, lo, hi, inside, source, note}``.  ``lo`` / ``hi`` are the line the README
    WROTE; where it wrote only "about X" (no range) they are None, ``inside`` is None and the stated value is in ``text``: no tolerance is invented.  Where it wrote a rounded figure with a stated tolerance, the tolerance is used as written.
    Items 6c / 6d (C10, C11) have no measurement yet and are not listed."""
    root = Path(root)
    J = lambda *p: json.loads(root.joinpath(*p).read_text())  # noqa: E731
    d10, d12, cpl, d13, d13o, d15, d14a, d14o = (J("d10/d10.json"), J("d12/d12.json"), J("d6a/couplings.json"), J("d13/read_adopted/d13.json"), J("d13/read_old/d13.json"), J("d15/read_adopted/d15.json"),
                                                 J("d14/d14_adopted.json"), J("d14/d14_old.json"))
    out: list[dict] = []

    def add(id_, text, measured, lo, hi, source, note=""):
        r = {"id": id_, "text": text, "measured": measured, "lo": lo, "hi": hi, "source": source, "note": note}
        r["inside"] = None if lo is None and hi is None else in_range(measured, -INF if lo is None else lo, INF if hi is None else hi)["inside"]
        out.append(r)

    def flag(id_, text, ok, source, note=""):
        add(id_, text, float(bool(ok)), 1.0, 1.0, source, note)

    # ---- item 1 (D10)
    f64, f51, tm = d10["factors_adopted_over_old"]["t64"], d10["factors_adopted_over_old"]["t51"], d10["terms"]["adopted"]
    add("1a.profiles", "adopted BeamDyn whole profiles equal T84's bd_style0.json, max relative difference <= 1e-5", d10["adopted_vs_t84"]["max_rel"], 0.0, 1e-5, "d10/d10.json adopted_vs_t84")
    add("1a.terms", "every term of the five rows equals T84's to the digits printed there (half a unit of the 4th decimal: 5e-5 m or deg)", max(abs(v) for r in d10["adopted_vs_t84_terms"].values() for v in r.values()), 0.0, 5e-5,
        "d10/d10.json adopted_vs_t84_terms")
    printed = {"flap": 0.0229, "edge": 0.0236}
    add("1a.closure", "closure against the corrected q0: F1 +0.0229 m, E1 +0.0236 m", max(abs(d10["closure"]["adopted"][k]["clo"] - v) for k, v in printed.items()), 0.0, 5e-5, "d10/d10.json closure.adopted")
    add("1b.range", "BDlin tip flap adopted / old between 1/1.081 = 0.925 and 1.0", f64["flap"]["BDlin"], 1.0 / 1.081, 1.0, "d10/d10.json factors_adopted_over_old.t64.flap")
    add("1b.order", "'EI_edge rose less than EI_flap, so the edge tip factor should be closer to 1 than the flap one': edge factor minus flap factor >= 0", f64["edge"]["BDlin"] - f64["flap"]["BDlin"], 0.0, INF,
        "d10/d10.json factors_adopted_over_old.t64", "README 1b already stated that T84's stored numbers contradict this ordering")
    add("1c.t51", "t51 flap / edge factors at 0.95 R within +-0.01 of the t64 factors", max(abs(f51[k]["BDlin"] - f64[k]["BDlin"]) for k in ("flap_0.95", "edge_0.95")), 0.0, 0.01, "d10/d10.json factors_adopted_over_old.t51")
    # ---- item 2 (D15)
    ctl = ast.literal_eval(next(ln for ln in (root / "d15/control.out").read_text().splitlines() if ln.startswith("control:"))[len("control:"):])
    add("2a.control", "the old blade reproduces all 15 stored T82 variants (<= 1e-6)", ctl["max_rel"], 0.0, 1e-6, "d15/control.out", f"failed variants: {ctl['failed']}")
    v0 = d15["table_new"]["rows"]["V0"]["val"]
    add("2b.V0", "adopted V0 = the item-1 adopted BDnl (F1, E1, W3 at 0.95 R) to 1e-6", max(abs(v0[q] / tm[r]["BDnl"] - 1.0) for q, r in (("F1", "flap"), ("E1", "edge"), ("W3", "twist_0.95"))), 0.0, 1e-6,
        "d15/read_adopted/d15.json, d10/d10.json")
    sh = d15["shift"]["rows"]
    add("2c.F1_E1", "each variant's change dF1, dE1 differs from the stored one by <= 0.3 pp", max(max(abs(r["dF1_pct"]), abs(r["dE1_pct"])) for r in sh.values()), 0.0, 0.3, "d15/read_adopted/d15.json shift")
    add("2c.W3", "each variant's change dW3 differs from the stored one by <= 0.03 deg", max(abs(r["dW3_deg"]) for r in sh.values()), 0.0, 0.03, "d15/read_adopted/d15.json shift")
    flag("2d.sentence", "T82's sentence (W3 > 0.15 deg => discretisation-limited) stays TRUE, carried by the same variants (O6, G2, G3, G4)",
         d15["shift"]["sentence_same"] and d15["shift"]["sentence_new"]["limited"], "d15/read_adopted/d15.json shift", f"class changes (new vs stored, listed not tuned): {d15['shift']['class_changes']}")
    # ---- item 3 (D13)
    add("3a.deck", "the deck columns of the adopted run equal the stored ones (blade-independent)", max(d13["deck_cases_vs_stored"]["max_rel"], d13["base_deck_vs_stored"]["max_rel"]), 0.0, 1e-6, "d13/read_adopted/d13.json")
    add("3a.control", "old-blade control: the SONATA cases and the whole report equal the stored ones (<= 1e-12)", max(d13o["sonata_cases_vs_stored"]["max_rel"], d13o["control_report_vs_stored"]["max_rel"]), 0.0, 1e-12, "d13/read_old/d13.json")
    ratio = {k: d13["rows_new"][k]["bd_sonata"] / d13["rows_stored"][k]["bd_sonata"] for k in d13["rows_new"]}
    add("3b.c_rot", "BeamDyn SONATA tip-flap increment adopted / old, load case c rotating, 0.9476 +- 0.01", ratio["c/rot"], 0.9476 - 0.01, 0.9476 + 0.01, "d13/read_adopted/d13.json rows_new / rows_stored", f"all six: {({k: round(v, 4) for k, v in ratio.items()})}")
    add("3b.all_min", "each of the six cases in [0.92, 0.97] (smallest)", min(ratio.values()), 0.92, 0.97, "d13/read_adopted/d13.json")
    add("3b.all_max", "each of the six cases in [0.92, 0.97] (largest)", max(ratio.values()), 0.92, 0.97, "d13/read_adopted/d13.json")
    add("3c.c_rot", "shell / SONATA tip flap, c rotating: -7.61 % -> 'about -2.5 %' (no range written)", d13["rows_new"]["c/rot"]["shell_vs_sonata"], None, None, "d13/read_adopted/d13.json rows_new")
    add("3c.c_parked", "shell / SONATA tip flap, c parked: -8.14 % -> 'about -3.1 %' (no range written)", d13["rows_new"]["c/parked"]["shell_vs_sonata"], None, None, "d13/read_adopted/d13.json rows_new")
    add("3c.deck_sign", "deck / SONATA tip flap, c parked, 'changes sign to about +1.0 %': the sign is the written claim (magnitude has no range)", d13["rows_new"]["c/parked"]["deck_vs_sonata"], 0.0, INF,
        "d13/read_adopted/d13.json rows_new", "magnitude +1.58 % against the 'about +1.0 %'")
    rep, repo = d13["report"], d13o["report"]
    add("3d.band", "band mean shell / SONATA section ratio 1.0976 -> 'about 1.03' (no range written)", rep["section_ratio"]["band_mean_shell_over_sonata"], None, None, "d13/read_adopted/d13.json report.section_ratio")
    add("3d.bare", "'bare' term of the split -8.89 pp -> 'about -3 pp' (no range written)", rep["split_c_rot_vs_sonata_pp"]["bare"], None, None, "d13/read_adopted/d13.json report.split_c_rot_vs_sonata_pp")
    c0 = repo["split_c_rot_vs_sonata_pp"]["centrifugal"]
    add("3d.centrifugal", "centrifugal term within +-0.3 pp of its stored value (+0.526 pp)", rep["split_c_rot_vs_sonata_pp"]["centrifugal"], c0 - 0.3, c0 + 0.3, "d13/read_adopted/d13.json, d13/read_old/d13.json report.split_c_rot_vs_sonata_pp")
    # ---- item 4 (D14)
    stored_tables = (T79_DIR / "tables.md").read_text()
    flag("4a.tables", "the old table through the reader reproduces the stored T79 tables.md byte for byte (caption line removed)", (root / "d14/tables_old.md").read_text().split("\n\n", 1)[1] == stored_tables, "d14/tables_old.md, logs/l5_twoway/t79/tables.md")
    add("4a.eb", "the old table reproduces the stored Euler-Bernoulli tips flap -8.145 %, edge -4.101 % (3 decimals)", max(abs(d14o["eb_diag"]["flap_shell_vs_sonata_pct"] + 8.145), abs(d14o["eb_diag"]["edge_shell_vs_sonata_pct"] + 4.101)), 0.0, 5e-4, "d14/d14_old.json eb_diag")
    t84 = {"0.25-0.65": {"ea": 0.995, "edge": 0.928, "flap": 0.940, "gj": 0.970}, "0.2-0.85": {"ea": 0.998, "edge": 0.951, "flap": 0.973, "gj": 1.043}}
    for band, ref in t84.items():
        d = {k: d14a["band_over_clt"][band][k] - v for k, v in ref.items()}
        add(f"4b.{band}", f"SONATA / CLT band mean {band} equals T84's printed ratios within +-0.01", max(abs(v) for v in d.values()), 0.0, 0.01, "d14/d14_adopted.json band_over_clt, logs/l5_twoway/t84/RESULT.md",
            f"differences (mine minus T84): {({k: round(v, 4) for k, v in d.items()})}; T84's GJ definition is not stated in its RESULT")
    add("4b.branch", "band-mean SONATA flap / CLT 0.25-0.65 lies OUTSIDE the 0.88-0.92 branch (above 0.92)", d14a["band_over_clt"]["0.25-0.65"]["flap"], 0.92, INF, "d14/d14_adopted.json band_over_clt")
    add("4c.flap", "Euler-Bernoulli flap tip shell / SONATA: -8.145 % -> about -3.1 % (range -4 .. -2)", d14a["eb_diag"]["flap_shell_vs_sonata_pct"], -4.0, -2.0, "d14/d14_adopted.json eb_diag (diagonal K[4,4], the definition that reproduces -8.145)")
    add("4c.edge", "Euler-Bernoulli edge tip shell / SONATA: -4.101 % -> about +1.5 % (range +0.5 .. +2.5)", d14a["eb_diag"]["edge_shell_vs_sonata_pct"], 0.5, 2.5, "d14/d14_adopted.json eb_diag (diagonal K[3,3], the definition that reproduces -4.101)",
        f"the principal-axes variant gives {d14a['eb_principal']['edge_shell_vs_sonata_pct']:.3f} % (the old table: {d14o['eb_principal']['edge_shell_vs_sonata_pct']:.3f} %, not the stored -4.101)")

    def n_in_band(name):
        doc = J(f"d14/clt_stations_{name}.json")
        r = [t["flap"] / c["a"]["flap"] for e, t, c in zip(doc["etas"], doc["tables"]["sonata"], doc["clt"], strict=True) if 0.25 - 1e-9 <= e <= 0.65 + 1e-9]
        return sum(1 for x in r if 0.88 <= x <= 0.92), len(r)

    n_ad, n9 = n_in_band("adopted")
    add("4d.count", "SONATA flap / CLT inside 0.88-0.92 at none of the 9 stations of 0.25-0.65", float(n_ad), 0.0, 0.0, "d14/clt_stations_adopted.json", f"adopted {n_ad} of {n9}; the old table {n_in_band('old')[0]} of {n9} (the README's 'none' was not true of the old table either)")
    # ---- item 5 (D12)
    add("5a.found", "no calibrated f exists in the stored T75 products", float(d12["stored_calibration"]["found"]), 0.0, 0.0, "d12/d12.json stored_calibration")
    ar = d12["arith_adopted"]
    add("5b.start", "secant start BDlin / shell on the old blade within 0.1 % of the style factor EI_flap x1.081 (0.25-0.65)", abs(ar["f_start_old"] / d12["style_ratio_EI_flap_0.25_0.65"] - 1.0), 0.0, 1e-3, "d12/d12.json arith_adopted")
    add("5b.effective", "factor the table change delivered at the tip, 1.0553 (4 decimals)", ar["f_effective_tip"], 1.0553 - 5e-5, 1.0553 + 5e-5, "d12/d12.json arith_adopted")
    add("5b.share", "share of the swap the old blade needed that the table delivered, 'about 0.69'", ar["share_of_needed_swap"], 0.69 - 5e-3, 0.69 + 5e-3, "d12/d12.json arith_adopted", "tolerance = half a unit of the written digit, not a README tolerance")
    add("5b.needed", "factor still needed on the adopted blade, 'about 1.024'", ar["f_start_new"], 1.024 - 5e-4, 1.024 + 5e-4, "d12/d12.json arith_adopted", "tolerance = half a unit of the written digit, not a README tolerance")
    # ---- item 6a (couplings)
    ratios = [v for b in ("0.25-0.65", "0.2-0.85") for v in cpl[b]["band"].values()]
    add("6a.ratio_min", "band-mean ratio of the five off-diagonal entries between 0.8 and 1.3, same sign (smallest)", min(ratios), 0.8, 1.3, "d6a/couplings.json band")
    add("6a.ratio_max", "band-mean ratio of the five off-diagonal entries between 0.8 and 1.3 (largest)", max(ratios), 0.8, 1.3, "d6a/couplings.json band")
    add("6a.coef", "dimensionless coefficient K_ij / sqrt(K_ii K_jj) changes by <= 0.05 absolute", max(abs(v["new"] - v["old"]) for b in ("0.25-0.65", "0.2-0.85") for v in cpl[b]["coef"].values()), 0.0, 0.05, "d6a/couplings.json coef")
    # ---- item 6b (C04)
    c04 = J("c04/c04.json")
    t3 = json.loads((REPO / "logs/sonata_style0/t3/reads.json").read_text())["one_dt_flex"]["t3_new_flex"]
    m = c04["means"]["adopted"]
    add("6b.tip_flap", "C04 adopted mean tip flap equals T3's adopted flexible run to 0.01 %", abs(m["tip"]["TDxr"] / t3["tip_flap_m"] - 1.0), 0.0, 1e-4, "c04/c04.json means, logs/sonata_style0/t3/reads.json one_dt_flex.t3_new_flex")
    add("6b.power_thrust", "C04 adopted power / thrust within 0.01 % of that run", max(abs(m["rotor"]["power_MW"] / t3["power_MW"] - 1.0), abs(m["rotor"]["thrust_MN"] / t3["thrust_MN"] - 1.0)), 0.0, 1e-4, "c04/c04.json means, reads.json")
    flag("6b.old_bytes", "the old-blade copy's run.out data lines are byte-identical to the stored run (the pre-set control)", c04["control_old_vs_stored"]["identical"], "c04/c04.json control_old_vs_stored")
    return out


def render_expectations(rows: list[dict]) -> str:
    fmt = lambda x: "-" if x is None else (f"{x:.6g}")  # noqa: E731
    lines = ["| id | expectation (README section 2) | measured | written line lo .. hi | inside | source / note |", "|---|---|---|---|---|---|"]
    for r in rows:
        ins = "no range written" if r["inside"] is None else ("inside" if r["inside"] else "**OUTSIDE**")
        lines.append(f"| {r['id']} | {r['text']} | {fmt(r['measured'])} | {fmt(r['lo'])} .. {fmt(r['hi'])} | {ins} | {r['source']}{'; ' + r['note'] if r['note'] else ''} |")
    return "\n".join(lines) + "\n"


def cmd_expectations(a) -> int:
    rows = check_expectations(a.root)
    Path(a.out).mkdir(parents=True, exist_ok=True)
    _write(Path(a.out) / "expectations.json", json.dumps(rows, indent=1) + "\n", a.overwrite)
    _write(Path(a.out) / "expectations.md", f"> {CAPTION}\n\n" + render_expectations(rows), a.overwrite)
    print(render_expectations(rows))
    print(f"{sum(r['inside'] is True for r in rows)} inside, {sum(r['inside'] is False for r in rows)} outside, {sum(r['inside'] is None for r in rows)} with no written range, of {len(rows)}")
    return 0


COMMANDS = {"d10-read": cmd_d10_read, "d10-gate": cmd_gate, "d15-run": d15_run, "d15-read": d15_read, "d13-run": d13_run, "d13-read": d13_read, "d14": cmd_d14, "d12": cmd_d12, "couplings": cmd_couplings, "c04-decks": cmd_c04_decks, "c04-read": cmd_c04_read, "c10-read": cmd_c10_read, "c11-read": cmd_c11_read, "expectations": cmd_expectations}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)

    def add(name, *args):
        p = sub.add_parser(name)
        for flag, opts in args:
            p.add_argument(flag, **opts)
        p.add_argument("--overwrite", action="store_true", help="rewrite a derived product of this unit (a stored product is never written)")

    P, req = Path, {"required": True}
    add("d10-read", ("--old", {"type": P, **req}), ("--adopted", {"type": P, **req}), ("--t84", {"type": P, "default": T84_DIR / "bd_style0.json"}), ("--out", {"type": P, **req}))
    add("d10-gate", ("--new", {"type": P, **req}), ("--stored", {"type": P, "default": T68_DIR / "bd_t64.json"}))
    add("d15-run", ("--blade", {"type": P, **req}), ("--gate-ref", {"type": P, **req}), ("--work", {"type": P, **req}), ("--out", {"type": P, **req}))
    add("d15-read", ("--new", {"type": P, **req}), ("--stored", {"type": P, "default": T82_DIR / "bd_variants.json"}), ("--out", {"type": P, **req}), ("--control", {"action": "store_true"}))
    add("d13-run", ("--blade", {"type": P, **req}), ("--work", {"type": P, **req}), ("--out", {"type": P, **req}), ("--fields-dir", {"type": P, "default": Path(os.environ.get("SCRATCH", "")) / "l5_twoway/t76/m5"}),
        ("--no-block", {"action": "store_true"}))
    add("d13-read", ("--bd", {"type": P, **req}), ("--blade", {"type": P, **req}), ("--out", {"type": P, **req}), ("--control", {"action": "store_true"}))
    add("d14", ("--table", {"type": P, **req}), ("--interpolated", {"default": "none"}), ("--tag", {**req}), ("--out", {"type": P, **req}))
    add("d12", ("--old", {"type": P, **req}), ("--adopted", {"type": P, **req}), ("--out", {"type": P, **req}))
    add("couplings", ("--out", {"type": P, **req}))
    add("c04-decks", ("--src", {"type": P, "default": Path(os.environ.get("SCRATCH", "")) / "l5_twoway/t5d/of_flex"}), ("--root", {"type": P, **req}), ("--blade", {"type": P, **req}), ("--out", {"type": P, **req}))
    add("c04-read", ("--old", {"type": P, **req}), ("--adopted", {"type": P, **req}), ("--t3-adopted", {"type": P, "default": None}), ("--stored", {"type": P, "default": Path(os.environ.get("SCRATCH", "")) / "l5_twoway/t5d/of_flex/run.out"}), ("--out", {"type": P, **req}))
    add("c10-read", ("--old", {"type": P, **req}), ("--adopted", {"type": P, **req}), ("--out", {"type": P, **req}))
    add("expectations", ("--root", {"type": P, "default": REPO / "logs/sonata_style0/t4"}), ("--out", {"type": P, **req}))
    add("c11-read", ("--old-dir", {"type": P, **req}), ("--adopted-dir", {"type": P, **req}), ("--out", {"type": P, **req}))
    a = ap.parse_args(argv)
    return COMMANDS[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
