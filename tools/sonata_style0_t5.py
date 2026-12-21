"""sonata-style0-adoption T5: the L3 arbitration layer re-measured on the adopted SONATA style-0 tables, beside the stored style-2 numbers (nothing stored is replaced).

Pre-set rules: ``logs/sonata_style0/t5/README.md`` (written and hashed before any run).  Login node, ``scripts/aeroenv.sh python tools/sonata_style0_t5.py <command>``.  Pure readers of
stored tables / BeamDyn outputs; BeamDyn itself is driven by ``tools/sonata_style0_t5_bd.py``.  Every output goes to ``logs/sonata_style0/t5/`` and is refused when it exists.

    d18                              shell vs SONATA style 2 vs style 0 vs deck, diagonals, bands 0.20-0.85 / 0.25-0.65 (also without 0.55), T79 thin-wall arbiter (d18.json, d18.md)
    couplings                        k16, k26, K34, K35 of the deck, style 2 and style 0 tables (couplings.json, couplings.md)
    d20                              outboard GJ / EI_edge: base vs ``noadh`` tables, raw diagonals and shear-free metrics, T79 closed / open TE (d20.json, d20.md)
    d21 --control C --new N          BeamDyn tip twist of the T71 variants (``l7n_bd.py main`` outputs) against the stored ones (d21.json, d21.md)
    d23 --control C --new N          shear-centre shift D_F: recon of the 6x6 tables and the BeamDyn unit-load rows (``l7n_bd.py comp`` outputs) (d23.json, d23.md)
    d22 --control C --new N          S-7 BeamDyn theta ratios and 1-D integrals (``l7w_bd.py`` outputs) (d22.json, d22.md)
    d24                              T73 lever fits with the recon of each table (d24_<set>.txt, d24.md); control = the stored ``report_table.txt``
    ctl-bd --main M --comp C         the BeamDyn control gate: the style-2 job against the stored T71 outputs (ctl_bd.json)
    ctl-s7 --s7 S                    the S-7 control gate: the style-2 job against the numbers L133 prints (ctl_s7.json)
"""

from __future__ import annotations

import argparse
import contextlib
import io
import json
import os
import sys
import tempfile
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t79_tables as TB  # noqa: E402
import l5tw_t84_gate as G  # noqa: E402

T5 = REPO / "logs/sonata_style0/t5"
SEC = REPO / "logs/l3v2/p7n71/sections"
T2P = REPO / "logs/sonata_style0/t2/products"
PATHS = {
    "shell": REPO / "logs/l3v2/sections/shell.json",
    "deck": REPO / "logs/l3v2/bd_variants/deck_table.json",
    "s2": SEC / "sonata_yaml.json",
    "s2_noadh": SEC / "sonata_noadh.json",
    "s0": T2P / "sonata_style0_base_r1.json",
    "s0_noadh": T2P / "sonata_style0_noadh_r1.json",
}
CLT = REPO / "logs/l5_twoway/t79/clt_stations.json"
TRACKED_DECK = REPO / "tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
BANDS = {"0.20-0.85": (0.20, 0.85), "0.25-0.65": (0.25, 0.65)}
QUANT = ("EA", "EI_edge", "EI_flap", "GJ")
ZLIST = (40, 55, 70, 85, 100)  # T71 `axis` report (l7n_report.report_axis)
S7_BAND = (0.2, 0.85)  # l7w_report.BAND
T73 = REPO / "logs/l3v2/p7q73"
T73_SOLIDS = ("t1_base", "len_64_88", "len_66_86", "tmax15", "hchord018_l20", "zfine", "notilt", "ply_frozen", "te_ab20", "te_g1mm", "web_through", "aff_xy_notilt", "aff_xy_tilt", "aff_y_notilt",
              "aff_x_notilt")  # the order of the stored report_table.txt
TOL_PASS, TOL_CLOSE = 1e-6, 1e-3  # README section 2 (control classes)


# ------------------------------------------------------------------------------------------------------------ files
def write_new(path, text: str) -> None:
    """Write ``text`` to ``path``; an existing file is never replaced."""
    p = Path(path)
    if p.exists():
        raise FileExistsError(f"{p} exists: nothing stored is overwritten")
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(text)


def load_table(path) -> dict:
    d = json.loads(Path(path).read_text())
    return {"eta": np.asarray(d["eta"], float), "K": np.asarray(d["K"], float), "M": np.asarray(d["M"], float), "notes": d.get("notes", []), "source": d.get("source", "")}


# ------------------------------------------------------------------------------------------------------------ ratios
def station_ratios(a: dict, b: dict) -> dict:
    """Station-wise diagonal ratios a / b in the deck order (EA = K[2,2], EI_edge = K[3,3], EI_flap = K[4,4], GJ = K[5,5]): the T78 / T84 definition."""
    return {k: np.asarray(v, float) for k, v in G.diagonal_ratios(a["K"], b["K"]).items()}


def band_mean(etas, r: dict, lo: float, hi: float, exclude=()) -> dict:
    e = np.asarray(etas, float)
    sel = (e >= lo - 1e-9) & (e <= hi + 1e-9)
    for x in exclude:
        sel &= np.abs(e - x) > 1e-9
    return {k: (float(np.mean(np.asarray(v, float)[sel])) if sel.any() else float("nan")) for k, v in r.items()}


def pair_report(a: dict, b: dict) -> dict:
    """Station ratios a / b and band means (all stations of the band, and without 0.55: style 2 interpolates it, style 0 builds it)."""
    r = station_ratios(a, b)
    eta = a["eta"]
    out = {"stations": {f"{e:.3f}": {k: float(v[i]) for k, v in r.items()} for i, e in enumerate(eta)}, "bands": {}}
    for name, (lo, hi) in BANDS.items():
        out["bands"][name] = {"all": band_mean(eta, r, lo, hi), "ex_0.55": band_mean(eta, r, lo, hi, exclude=(0.55,))}
    return out


def clt_report(table: dict, clt: dict) -> dict:
    """model / thin-wall integral (T79 variant a), the primary definition of T79: diagonal entries about the reference axis (EA, edge = K[3,3], flap = K[4,4]) and GJ about the shear centre."""
    eta = np.asarray(clt["etas"], float)
    rat = {k: [] for k in ("EA", "edge", "flap", "gj", "mass")}
    for e, c in zip(eta, clt["clt"], strict=True):
        i = int(np.argmin(np.abs(table["eta"] - e)))
        K = table["K"][i]
        a = c["a"]
        rat["EA"].append(float(K[2, 2] / a["EA"]))
        rat["edge"].append(float(K[3, 3] / a["edge"]))
        rat["flap"].append(float(K[4, 4] / a["flap"]))
        rat["gj"].append(float(TB.decompose(K)["gj_sc"] / a["gj"]))
        rat["mass"].append(float(table["M"][i][0, 0] / a["mass"]))
    out = {"stations": {f"{e:.2f}": {k: rat[k][j] for k in rat} for j, e in enumerate(eta)}, "bands": {}}
    for name, (lo, hi) in BANDS.items():
        out["bands"][name] = band_mean(eta, {k: np.asarray(v) for k, v in rat.items()}, lo, hi)
    return out


def coupling_summary(eta, ref, a, b, lo: float, hi: float) -> dict:
    """rms over the stations of the band of (a - ref), (b - ref) and (b - a), each divided by rms(ref): how far two tables' coupling term sit from a reference and from each other."""
    e = np.asarray(eta, float)
    sel = (e >= lo - 1e-9) & (e <= hi + 1e-9)
    ref, a, b = (np.asarray(x, float)[sel] for x in (ref, a, b))
    rms = lambda x: float(np.sqrt(np.mean(x**2)))  # noqa: E731
    d = rms(ref)
    return {"a_minus_ref": rms(a - ref) / d, "b_minus_ref": rms(b - ref) / d, "b_minus_a": rms(b - a) / d, "n": int(sel.sum())}


def clt_te(c: dict) -> dict:
    """The thin-wall integral's GJ at one station: the primary value (closed TE cell + open-section part, ``gj``), its two parts, and the variant with the TE cell carrying no flow (``a_teopen``)."""
    a = c["a"]
    return {"gj": a["gj"], "gj_closed_part": a["gj_closed"], "gj_open_section_part": a["gj_open"], "gj_teopen": c["a_teopen"]["gj"], "teopen_over_primary": c["a_teopen"]["gj"] / a["gj"]}


def couplings(table: dict) -> dict:
    """The shear-centre / bend-twist terms of the 6x6 in the deck order: k16 = K[0,5], k26 = K[1,5], K34 = K[2,3], K35 = K[2,4]."""
    K = table["K"]
    return {"k16": K[:, 0, 5], "k26": K[:, 1, 5], "K34": K[:, 2, 3], "K35": K[:, 2, 4]}


def shear_free(K) -> dict:
    """The L23 metrics (``tools/l3_w1_metrics.py``): shear-free (EA, GJ, Mx, My) stiffness, bending after axial condensation, GJ pure = 1 / C[T,T]."""
    import l3_solid_section_ccx as TS

    raw, sf = TS.deck_metrics(np.asarray(K, float))
    idx = [2, 5, 3, 4]
    K4 = np.linalg.inv(np.linalg.inv(np.asarray(K, float))[np.ix_(idx, idx)])
    return {"EA": sf["EA"], "GJ": sf["GJ"], "EI_min": sf["EI_min"], "EI_max": sf["EI_max"], "GJ_pure": float(1.0 / np.linalg.inv(K4)[1, 1]), "GJ_sc_condensed": raw["GJ_sc"]}


# ------------------------------------------------------------------------------------------------------------ controls
def control_class(new: float, stored: float, abs_tol: float | None = None) -> str:
    """PASS / CLOSE / FAIL of a re-measured number against the stored one (README section 2).  Default: relative 1e-6 / 1e-3 (absolute 1e-9 / 1e-6 for a stored zero).  ``abs_tol`` is the rounding of a
    number the stored text prints to a few digits: PASS within it, CLOSE within 1e-3 relative, FAIL beyond."""
    if not np.isfinite(new) or not np.isfinite(stored):
        return "FAIL"
    d = abs(new - stored)
    if abs_tol is not None:
        return "PASS" if d <= abs_tol * (1 + 1e-9) else ("CLOSE" if d <= TOL_CLOSE * abs(stored) else "FAIL")
    if stored == 0.0:
        return "PASS" if d <= 1e-9 else ("CLOSE" if d <= 1e-6 else "FAIL")
    rel = d / abs(stored)
    return "PASS" if rel <= TOL_PASS else ("CLOSE" if rel <= TOL_CLOSE else "FAIL")


def worst_class(classes) -> str:
    order = {"PASS": 0, "CLOSE": 1, "FAIL": 2}
    return max(classes, key=lambda c: order[c]) if classes else "FAIL"


# ------------------------------------------------------------------------------------------------------------ BeamDyn readers
def lin(case: dict, key: str) -> float:
    """The linear (small-load) value of a T71 main case: noload + 100 x (rot - noload), as ``l7n_report.lin``."""
    n = float(case["noload"][key])
    return n + 100.0 * (float(case["rot"][key]) - n)


def merged_up0(main: dict, noadh: dict | None) -> dict:
    c = dict(main["cases"]["up+0"])
    if noadh is not None:
        c.update(noadh["cases"]["up+0"])
    return c


def d21_rows(main: dict, noadh: dict | None = None) -> list[dict]:
    c = merged_up0(main, noadh)
    deck = lin(c["deck"], "tip_twist_deg")
    rows = []
    for vn, cv in c.items():
        t = lin(cv, "tip_twist_deg")
        rows.append({"variant": vn, "twist_deg": t, "twist_pct_vs_deck": 100.0 * (t / deck - 1.0), "flap_m": lin(cv, "tip_flap_m"), "edge_m": lin(cv, "tip_edge_m")})
    return rows


def compare_cases(new: dict, stored: dict) -> dict:
    """Largest relative difference of every scalar tip value of every (variant, kind) the two main outputs share (control of a BeamDyn re-run)."""
    worst, n = 0.0, 0
    per = {}
    for vn, kinds in new.items():
        if vn not in stored:
            continue
        for kind, r in kinds.items():
            if kind not in stored[vn]:
                continue
            for k in ("tip_flap_m", "tip_edge_m", "tip_twist_deg"):
                a, b = float(r[k]), float(stored[vn][kind][k])
                rel = abs(a - b) / max(abs(b), 1e-30)
                per[f"{vn}/{kind}/{k}"] = rel
                worst, n = max(worst, rel), n + 1
    cls = "FAIL" if n == 0 else ("PASS" if worst <= TOL_PASS else ("CLOSE" if worst <= TOL_CLOSE else "FAIL"))
    return {"max_rel": worst, "n": n, "class": cls, "per": per}


def axis_rows(z, tw_f, tw_m, tw_e, zlist=ZLIST) -> np.ndarray:
    import l7n_report as NR

    return NR.axis_rows(np.asarray(z, float), np.asarray(tw_f, float), np.asarray(tw_m, float), np.asarray(tw_e, float), zlist)


def comp_control(rows: dict, stored_axis: dict) -> dict:
    """Per BeamDyn variant of a ``comp`` re-run: max |difference| of the [D_F, GJ_eff, D_E] rows against the stored ``axis_rows.json`` entry ``BD <variant>``, relative to its largest entry."""
    out = {}
    for vn, r in rows.items():
        key = f"BD {vn}"
        if key in stored_axis:
            ref = np.asarray(stored_axis[key], float)
            rel = float(np.abs(np.asarray(r, float) - ref).max() / np.abs(ref).max())
            out[vn] = {"max_rel": rel, "class": "PASS" if rel <= TOL_PASS else ("CLOSE" if rel <= TOL_CLOSE else "FAIL")}
    return out


def bd_controls(main: dict, comp: dict) -> dict:
    """The control of the two BeamDyn runs of a style-2 job against the stored T71 outputs: ``main`` against ``bd_main.json`` + ``bd_main_noadh.json`` (up 0), ``comp`` against ``axis_rows.json``."""
    stored = {**_load(REPO / "logs/l3v2/p7n71/bd_main.json")["cases"]["up+0"], **_load(REPO / "logs/l3v2/p7n71/bd_main_noadh.json")["cases"]["up+0"]}
    out = {"main": compare_cases(main["cases"]["up+0"], stored), "comp": comp_control(d23_bd_rows(comp), _load(REPO / "logs/l3v2/p7n71/axis_rows.json"))}
    out["class"] = worst_class([out["main"]["class"], *(c["class"] for c in out["comp"].values())])
    return out


def d23_bd_rows(comp: dict, zlist=ZLIST) -> dict:
    """Per BeamDyn variant the rows [D_F, GJ_eff, D_E] at ``zlist`` from the unit tip-load profiles of ``l7n_bd.py comp`` (state ``stat``), the ``l7n_report.report_axis`` definition."""
    out = {}
    for vn, st in comp["states"].items():
        s = st["stat"]
        pr = {k: np.asarray(s["cols"][f"117/{k}"]["profile"]["twist"], float) for k in ("flap", "tors", "edge")}
        out[vn] = axis_rows(s["z_qp"], pr["flap"], pr["tors"], pr["edge"], zlist)
    return out


def _deck_dir() -> None:
    """The tracked OpenFAST deck of the repository when ``IEA15_DECK_DIR`` is set (the historical ``$SCRATCH/ofruns`` path no longer exists, T20)."""
    import l5_oneway_bd_parity as bp

    env = os.environ.get("IEA15_DECK_DIR")
    if env:
        bp.DECK_DIR = Path(env)
    elif not bp.DECK_DIR.exists() and TRACKED_DECK.exists():
        bp.DECK_DIR = TRACKED_DECK


def recon_df(table: dict, zlist=ZLIST) -> list[float]:
    """D_F of the straight-beam reconstruction of the table at ``zlist`` for the unit tip loads at z = 117 (``l7p_recon.recon_set``, the L118 reference)."""
    _deck_dir()
    import l7p_recon as RC

    return [float(RC.recon_set(table["K"], table["eta"], float(z))["D_F"]) for z in zlist]


def recon_full(table: dict, zlist=ZLIST) -> list[dict]:
    _deck_dir()
    import l7p_recon as RC

    return [RC.recon_set(table["K"], table["eta"], float(z)) for z in zlist]


def s7_band_ratio(z, th, ref, band=S7_BAND) -> float:
    """Mean over the rings of 0.2-0.85 of the tip z of theta / theta_ref (``l7w_report.ratio_mean``)."""
    z, th, ref = (np.asarray(x, float) for x in (z, th, ref))
    zt = float(z.max())
    mask = (z >= band[0] * zt) & (z <= band[1] * zt)
    ok = mask & np.isfinite(th) & (np.abs(ref) > 0)
    return float(np.mean(th[ok] / ref[ok]))


def s7_table(out: dict) -> dict:
    """Band-mean theta / theta_ref66 of each BeamDyn variant and of each 1-D integral of a ``l7w_bd.py`` output; theta_ref66 = the 1-D integral with the deck raw K66."""
    z = np.asarray(out["variants"][next(iter(out["variants"]))]["z_ring"], float)
    ref = np.asarray(out["oneD"]["deck_K66"]["theta_about_tangent_deg"], float)
    bd = {vn: s7_band_ratio(z, v["theta_about_tangent_deg"], ref) for vn, v in out["variants"].items()}
    one = {k: s7_band_ratio(z, v["theta_about_tangent_deg"], ref) for k, v in out["oneD"].items() if isinstance(v, dict)}
    return {"bd": bd, "oneD": one, "rings": int(((z >= S7_BAND[0] * z.max()) & (z <= S7_BAND[1] * z.max())).sum()), "nonlinearity": {vn: v["nonlinearity_td"] for vn, v in out["variants"].items()}}


def fit_line(lev, y) -> tuple[float, float]:
    p = np.polyfit(np.asarray(lev, float), np.asarray(y, float), 1)
    return float(p[0]), float(p[1])


# ------------------------------------------------------------------------------------------------------------ T73 table with another SONATA 6x6
def t73_table(eta, K, shells=None, solids=None) -> list[str]:
    """``tools/l7q_table.py`` run unchanged with the straight-beam recon taken from the given SONATA 6x6 (the module's own cache ``_SETS`` is filled with it): the lines of ``report_table.txt``."""
    _deck_dir()
    import l7q_report as RP
    import l7q_table as QT

    shells = list(shells) if shells is not None else [T73 / f"shell_comp_N{n}.json" for n in (15, 20, 30)]
    solids = list(solids) if solids is not None else [T73 / "res" / f"{t}.json" for t in T73_SOLIDS]
    saved = dict(RP._SETS)
    RP._SETS.clear()
    RP._SETS["sonata_own_adhesive"] = (np.asarray(eta, float), np.asarray(K, float))
    old = sys.argv
    try:
        with tempfile.TemporaryDirectory() as d, contextlib.redirect_stdout(io.StringIO()):
            out = Path(d) / "t73.txt"
            sys.argv = ["l7q_table.py", str(out), *map(str, shells), "--", *map(str, solids)]
            QT.main()
            text = out.read_text()
    finally:
        sys.argv = old
        RP._SETS.clear()
        RP._SETS.update(saved)
    return text.splitlines()


# ------------------------------------------------------------------------------------------------------------ tables behind the BeamDyn runs
def gate_tables(root, table: dict, tol: float = 1e-9) -> dict:
    """The station directory ``root`` builds, through the loader the BeamDyn harness uses (``l7n_bd.load_sonata``, deck stations, 0.55 interpolated when missing), the stored table:
    ``max|dX| / max|X|`` per station for K and M must be <= ``tol`` (README section 4).  ``root`` None = the installed base directories (``SONATA_DIR`` and its ``sonata_extra`` sibling)."""
    import l7n_bd as N

    eta = np.asarray(table["eta"], float)
    K, M = N.load_sonata(eta, None if root is None else Path(root))
    Kr, Mr = np.asarray(table["K"], float), np.asarray(table["M"], float)
    rk = max(float(np.abs(K[i] - Kr[i]).max() / np.abs(Kr[i]).max()) for i in range(len(eta)))
    rm = max(float(np.abs(M[i] - Mr[i]).max() / np.abs(Mr[i]).max()) for i in range(len(eta)))
    return {"root": str(root) if root is not None else "installed base directories", "max_rel_K": rk, "max_rel_M": rm, "tol": tol, "ok": bool(rk <= tol and rm <= tol)}


def install(base_dir, noadh_dir) -> None:
    """Point the (unmodified) T71 BeamDyn harness at the station directories of the table under test: ``l7n_bd.write_case`` reads these module attributes at call time."""
    import l7n_bd as N

    N.SONATA_DIR, N.NOADH_DIR = Path(base_dir), Path(noadh_dir)


# ------------------------------------------------------------------------------------------------------------ reports (login node)
def _f(x, n=4) -> str:
    return f"{x:.{n}f}"


def _tables() -> dict:
    return {k: load_table(p) for k, p in PATHS.items()}


def cmd_d18(a) -> int:
    t = _tables()
    clt = json.loads(CLT.read_text())
    pairs = (("shell", "s2"), ("shell", "s0"), ("shell", "deck"), ("s2", "deck"), ("s0", "deck"), ("s0", "s2"))
    out = {"pairs": {f"{x}/{y}": pair_report(t[x], t[y]) for x, y in pairs}, "clt": {k: clt_report(t[k], clt) for k in ("shell", "s2", "s0", "deck")}}
    out["mass_over_clt_note"] = "mass column of clt_report = M11 of the table / thin-wall integral mass (T79 variant a)"
    write_new(T5 / "d18.json", json.dumps(out, indent=1) + "\n")
    L = ["# D18: section residuals, diagonals of the 6x6 in the deck order (EA = K33, EI_edge = K44, EI_flap = K55, GJ = K66 of the 1-based matrix); band mean of the per-station ratios\n"]
    for band in BANDS:
        for var in ("all", "ex_0.55"):
            L.append(f"\n## band {band}, {'all stations' if var == 'all' else 'without 0.55 (style 2 interpolates it)'}\n\n| ratio | EI_flap | EI_edge | GJ | EA |\n|---|---|---|---|---|")
            for k, rep in out["pairs"].items():
                m = rep["bands"][band][var]
                L.append(f"| {k} | {_f(m['EI_flap'], 3)} | {_f(m['EI_edge'], 3)} | {_f(m['GJ'], 3)} | {_f(m['EA'], 3)} |")
    L.append("\n## model / thin-wall integral (T79 variant a; edge = K44, flap = K55, GJ about the shear centre, EA, mass M11)\n")
    for band in BANDS:
        L.append(f"\nband {band}\n\n| model | edge | flap | GJ | EA | mass |\n|---|---|---|---|---|---|")
        for k, rep in out["clt"].items():
            m = rep["bands"][band]
            L.append(f"| {k}/CLT | {_f(m['edge'], 3)} | {_f(m['flap'], 3)} | {_f(m['gj'], 3)} | {_f(m['EA'], 3)} | {_f(m['mass'], 3)} |")
    L.append("\n## per station, shell / style 2, shell / style 0, style 0 / style 2 (EI_flap, EI_edge, GJ, EA)\n\n| eta | sh/s2 flap | edge | GJ | EA | sh/s0 flap | edge | GJ | EA | s0/s2 flap | edge | GJ | EA |\n|---|" + "---|" * 12)
    for e in out["pairs"]["shell/s2"]["stations"]:
        row = []
        for k in ("shell/s2", "shell/s0", "s0/s2"):
            s = out["pairs"][k]["stations"][e]
            row += [_f(s["EI_flap"], 3), _f(s["EI_edge"], 3), _f(s["GJ"], 3), _f(s["EA"], 3)]
        L.append(f"| {e} | " + " | ".join(row) + " |")
    write_new(T5 / "d18.md", "\n".join(L) + "\n")
    print("\n".join(L[:14]))
    return 0


def cmd_couplings(a) -> int:
    t = _tables()
    c = {k: {n: v.tolist() for n, v in couplings(t[k]).items()} for k in ("deck", "s2", "s0", "s2_noadh", "s0_noadh")}
    eta = t["deck"]["eta"]
    summ = {f"{n}/{band}": coupling_summary(eta, c["deck"][n], c["s2"][n], c["s0"][n], lo, hi) for n in ("k16", "k26", "K34", "K35") for band, (lo, hi) in BANDS.items()}
    write_new(T5 / "couplings.json", json.dumps({"eta": eta.tolist(), "couplings": c, "summary_rms": summ}, indent=1) + "\n")
    L = ["# couplings of the 6x6 (deck order), N m (k16, k26: shear force - twist; K34, K35: axial - bending)\n",
         "rms over the stations of the band, of the difference divided by rms(deck): style 2 - deck, style 0 - deck, style 0 - style 2\n\n| term / band | s2 - deck | s0 - deck | s0 - s2 | stations |\n|---|---|---|---|---|"]
    L += [f"| {k} | {v['a_minus_ref']:.3f} | {v['b_minus_ref']:.3f} | {v['b_minus_a']:.3f} | {v['n']} |" for k, v in summ.items()]
    for n in ("k16", "k26", "K34", "K35"):
        L.append(f"\n## {n}\n\n| eta | deck | style 2 | style 0 | s0 - s2 | s0 - deck | s2 - deck | style 2 noadh | style 0 noadh |\n|---|---|---|---|---|---|---|---|---|")
        for i, e in enumerate(eta):
            if 0.2 - 1e-9 <= e <= 0.85 + 1e-9:
                d, s2, s0 = c["deck"][n][i], c["s2"][n][i], c["s0"][n][i]
                L.append(f"| {e:.3f} | {d:.4e} | {s2:.4e} | {s0:.4e} | {s0 - s2:+.3e} | {s0 - d:+.3e} | {s2 - d:+.3e} | {c['s2_noadh'][n][i]:.4e} | {c['s0_noadh'][n][i]:.4e} |")
    write_new(T5 / "couplings.md", "\n".join(L) + "\n")
    return 0


D20_ETAS = (0.50, 0.65, 0.80, 0.85)


def cmd_d20(a) -> int:
    t = _tables()
    clt = json.loads(CLT.read_text())
    sets = ("deck", "shell", "s2", "s2_noadh", "s0", "s0_noadh")
    out = {"raw_over_deck": {}, "shear_free_over_deck": {}, "noadh_over_base": {}, "clt": {}}
    for e in D20_ETAS:
        i = int(np.argmin(np.abs(t["deck"]["eta"] - e)))
        raw = {k: {q: float(t[k]["K"][i][ix, ix] / t["deck"]["K"][i][ix, ix]) for q, ix in (("EA", 2), ("EI_edge", 3), ("EI_flap", 4), ("GJ", 5))} for k in sets}
        sf = {k: shear_free(t[k]["K"][i]) for k in sets if k != "shell"}
        out["raw_over_deck"][f"{e:.2f}"] = raw
        out["shear_free_over_deck"][f"{e:.2f}"] = {k: {q: sf[k][q] / sf["deck"][q] for q in ("EA", "GJ", "EI_min", "EI_max", "GJ_pure")} for k in sf}
        out["noadh_over_base"][f"{e:.2f}"] = {st: {q: float(t[f"{st}_noadh"]["K"][i][ix, ix] / t[st]["K"][i][ix, ix]) for q, ix in (("EA", 2), ("EI_edge", 3), ("EI_flap", 4), ("GJ", 5))} for st in ("s2", "s0")}
        j = int(np.argmin(np.abs(np.asarray(clt["etas"]) - e)))
        c = clt["clt"][j]["a"]
        out["clt"][f"{e:.2f}"] = {**clt_te(clt["clt"][j]), "edge": c["edge"], "flap": c["flap"], "EA": c["EA"], "gj_sc_over_clt": {k: float(TB.decompose(t[k]["K"][i])["gj_sc"] / c["gj"]) for k in sets}}
    write_new(T5 / "d20.json", json.dumps(out, indent=1) + "\n")
    L = ["# D20: outboard GJ / EI_edge (TE adhesive), tables at mesh 400; raw = diagonals of the 6x6 over the deck's; shear-free = the L23 metric (L23 used SONATA runs of its own, mesh r1200 / r800, and the CalculiX solid: stored, not re-measured)\n"]
    for e in out["raw_over_deck"]:
        L.append(f"\n## eta {e}\n\nraw diagonals over the deck\n\n| table | EA | EI_edge | EI_flap | GJ(K66) | GJ_sc / CLT |\n|---|---|---|---|---|---|")
        for k in sets:
            r = out["raw_over_deck"][e][k]
            L.append(f"| {k} | {_f(r['EA'], 3)} | {_f(r['EI_edge'], 3)} | {_f(r['EI_flap'], 3)} | {_f(r['GJ'], 3)} | {_f(out['clt'][e]['gj_sc_over_clt'][k], 3)} |")
        L.append("\nshear-free metrics over the deck's (EI_max = edge, EI_min = flap)\n\n| table | EA | GJ | GJ pure | EI_max | EI_min |\n|---|---|---|---|---|---|")
        for k, r in out["shear_free_over_deck"][e].items():
            L.append(f"| {k} | {_f(r['EA'], 3)} | {_f(r['GJ'], 3)} | {_f(r['GJ_pure'], 3)} | {_f(r['EI_max'], 3)} | {_f(r['EI_min'], 3)} |")
        L.append("\n`noadh` / base, raw diagonals\n\n| style | EA | EI_edge | EI_flap | GJ |\n|---|---|---|---|---|")
        for st, r in out["noadh_over_base"][e].items():
            L.append(f"| {st} | {_f(r['EA'], 3)} | {_f(r['EI_edge'], 3)} | {_f(r['EI_flap'], 3)} | {_f(r['GJ'], 3)} |")
        c = out["clt"][e]
        L.append(f"\nthin-wall integral (T79): GJ {c['gj']:.4e} (closed TE cell {c['gj_closed_part']:.4e} + open-section part {c['gj_open_section_part']:.4e}); TE cell carrying no flow {c['gj_teopen']:.4e} = {c['teopen_over_primary']:.3f} of it")
    write_new(T5 / "d20.md", "\n".join(L) + "\n")
    return 0


def _load(p):
    return json.loads(Path(p).read_text())


def cmd_d21(a) -> int:
    st_main, st_noadh = _load(REPO / "logs/l3v2/p7n71/bd_main.json"), _load(REPO / "logs/l3v2/p7n71/bd_main_noadh.json")
    ctrl, new = _load(a.control), _load(a.new)
    cmp_ = compare_cases(merged_up0(ctrl, None), {**st_main["cases"]["up+0"], **st_noadh["cases"]["up+0"]})
    rows = {"stored": d21_rows(st_main, st_noadh), "control": d21_rows(ctrl), "style0": d21_rows(new)}
    out = {"control_vs_stored": cmp_, "rows": rows}
    write_new(T5 / "d21.json", json.dumps(out, indent=1) + "\n")
    L = [f"# D21: BeamDyn linear tip twist, T71 harness (order 32, refine 32, up 0); control (style-2 directories through the T5 helper) vs stored: {cmp_['class']} (max rel {cmp_['max_rel']:.2e} over {cmp_['n']} values)\n",
         "| variant | stored style 2 twist [deg] (% of deck) | control | style 0 | style 0 flap [m] | style 0 edge [m] |\n|---|---|---|---|---|---|"]
    byv = {k: {r["variant"]: r for r in v} for k, v in rows.items()}
    for vn in byv["style0"]:
        s, c, n = byv["stored"].get(vn), byv["control"].get(vn), byv["style0"][vn]
        fmt = lambda r: f"{r['twist_deg']:+.4f} ({r['twist_pct_vs_deck']:+.1f} %)" if r else "-"  # noqa: E731
        L.append(f"| {vn} | {fmt(s)} | {fmt(c)} | {fmt(n)} | {n['flap_m']:.3f} | {n['edge_m']:.4f} |")
    write_new(T5 / "d21.md", "\n".join(L) + "\n")
    print("\n".join(L))
    return 0 if cmp_["class"] != "FAIL" else 1


def cmd_d23(a) -> int:
    t = _tables()
    stored_bd = _load(REPO / "logs/l3v2/p7n71/axis_rows.json")
    ctrl, new = d23_bd_rows(_load(a.control)), d23_bd_rows(_load(a.new))
    ctrl_n = _load(a.control_noadh) if a.control_noadh else None
    new_n = _load(a.new_noadh) if a.new_noadh else None
    for d, nj in ((ctrl, ctrl_n), (new, new_n)):
        if nj:
            d.update(d23_bd_rows(nj))
    cls = comp_control(ctrl, stored_bd)
    rec = {k: recon_df(t[k]) for k in ("deck", "s2", "s2_noadh", "s0", "s0_noadh")}
    recy = {k: [float(r["y_sc"]) for r in recon_full(t[k])] for k in ("deck", "s2", "s2_noadh", "s0", "s0_noadh")}
    out = {"zlist": list(ZLIST), "control_vs_stored": cls, "bd_rows": {"stored": {k: v for k, v in stored_bd.items() if k.startswith(("BD", "shell", "ccx"))}, "control": {k: v.tolist() for k, v in ctrl.items()},
                                                                                "style0": {k: v.tolist() for k, v in new.items()}}, "recon_D_F": rec, "recon_y_sc": recy}
    write_new(T5 / "d23.json", json.dumps(out, indent=1) + "\n")
    z = " ".join(f"{x:>8d}" for x in ZLIST)
    L = [f"# D23: shear-centre shift D_F [m] (flap tip force shift that cancels the twist rate), z = {list(ZLIST)}\n", f"control (style-2 directories, BeamDyn) vs stored: {cls}\n", f"| source | {z} |\n|---|{'---|' * 5}"]
    for k in ("shell N20 eq", "shell N20 skin", "shell N30 eq", "ccx (ccx job) N20 eq"):
        L.append(f"| stored {k} | " + " ".join(f"{x:+8.3f}" for x in np.asarray(stored_bd[k])[:, 0]) + " |")
    for k in ("deck", "son_full", "noadh_full"):
        if f"BD {k}" in stored_bd:
            L.append(f"| stored BD {k} (style 2) | " + " ".join(f"{x:+8.3f}" for x in np.asarray(stored_bd[f"BD {k}"])[:, 0]) + " |")
        if k in ctrl:
            L.append(f"| control BD {k} | " + " ".join(f"{x:+8.3f}" for x in ctrl[k][:, 0]) + " |")
        if k in new and k != "deck":
            L.append(f"| **style 0** BD {k} | " + " ".join(f"{x:+8.3f}" for x in new[k][:, 0]) + " |")
    for k, v in rec.items():
        L.append(f"| recon {k} | " + " ".join(f"{x:+8.3f}" for x in v) + " |")
    write_new(T5 / "d23.md", "\n".join(L) + "\n")
    print("\n".join(L))
    return 0


# the stored S-7 numbers that L133 prints (odd/tasks/l3-v2-closure.md:2341): theta_BD / theta_ref66 and the 1-D integrals against the deck K66
S7_STORED = {"bd": {"deck": (0.9568, 6e-5), "son_full": (1.0066, 6e-5), "noadh_full": (1.2203, 6e-5)}, "oneD": {"sonata_K66": (1.054, 6e-4), "noadh_K66": (1.244, 6e-4)}}
S7_SHELL = 1.176426  # the S-7 shell ratio of L133 (i), N20 (N15 1.178330, N30 1.175126), as the test reads it
S7_SHELL_OVER_BD = {"deck": 1.2468, "son_full": 1.1924, "noadh_full": 1.0166}


def s7_control(out: dict) -> dict:
    """The numbers L133 (iv) prints against a style-2 ``l7w_bd.py`` re-run, each with its rounding as the absolute tolerance (README section 4)."""
    t = s7_table(out)
    return {f"{grp}/{k}": {"new": t[grp][k], "stored": v, "class": control_class(t[grp][k], v, abs_tol=tol)} for grp, items in S7_STORED.items() for k, (v, tol) in items.items()}


def cmd_ctl_s7(a) -> int:
    """The gate read before the style-0 S-7 job is submitted (``ctl_s7.json``, exit 1 on FAIL)."""
    c = s7_control(_load(a.s7))
    write_new(T5 / "ctl_s7.json", json.dumps(c, indent=1) + "\n")
    print(json.dumps(c, indent=1))
    return 1 if any(v["class"] == "FAIL" for v in c.values()) else 0


def cmd_d22(a) -> int:
    ctrl, new = s7_table(_load(a.control)), s7_table(_load(a.new))
    cls = s7_control(_load(a.control))
    out = {"control_vs_stored": cls, "control": ctrl, "style0": new, "shell_s7": S7_SHELL, "shell_over_bd_stored": S7_SHELL_OVER_BD}
    write_new(T5 / "d22.json", json.dumps(out, indent=1) + "\n")
    L = ["# D22: S-7 theta_BD / theta_ref66 (band 0.2-0.85 of the tip z, rings of the N20 shell mesh), BeamDyn order 32 / refine 32, +-1000 N m\n", "control (style-2 directories through the T5 helper) vs the numbers L133 prints:\n",
         "| item | control | stored | class |\n|---|---|---|---|"]
    for k, c in cls.items():
        L.append(f"| {k} | {c['new']:.4f} | {c['stored']} | {c['class']} |")
    L.append("\n| BD variant | control | style 0 | style-0 shell/BD (ratio of band means, D) | control shell/BD (D) | stored shell/BD (mean of ring ratios) |\n|---|---|---|---|---|---|")
    for vn in new["bd"]:
        L.append(f"| {vn} | {ctrl['bd'].get(vn, float('nan')):.4f} | {new['bd'][vn]:.4f} | {S7_SHELL / new['bd'][vn]:.4f} | {S7_SHELL / ctrl['bd'].get(vn, float('nan')):.4f} | {S7_SHELL_OVER_BD.get(vn, '-')} |")
    L.append("\n| 1-D integral vs deck K66 | control | style 0 |\n|---|---|---|")
    for k in new["oneD"]:
        L.append(f"| {k} | {ctrl['oneD'].get(k, float('nan')):.4f} | {new['oneD'][k]:.4f} |")
    write_new(T5 / "d22.md", "\n".join(L) + "\n")
    print("\n".join(L))
    return 0


def cmd_d24(a) -> int:
    t = _tables()
    stored = (T73 / "report_table.txt").read_text()
    out, L = {}, ["# D24: T73 lever fits (shell N15 / N20 / N30 and the solid runs of L120) with the straight-beam recon of each SONATA 6x6 (the module reads the table in its `sonata_own_adhesive` slot)\n"]
    for key in ("s2", "s2_noadh", "s0", "s0_noadh"):
        lines = t73_table(t[key]["eta"], t[key]["K"])
        text = "\n".join(lines) + "\n"
        write_new(T5 / f"d24_{key}.txt", text)
        out[key] = {"lines": len(lines)}
        if key == "s2":
            out[key]["equals_stored_report_table"] = text.strip() == stored.strip()
            L.append(f"control: style-2 table through `l7q_table` == stored `report_table.txt`: {out[key]['equals_stored_report_table']}\n")
    write_new(T5 / "d24.json", json.dumps(out, indent=1) + "\n")
    write_new(T5 / "d24.md", "\n".join(L) + "\n")
    print("\n".join(L))
    return 0 if out["s2"]["equals_stored_report_table"] else 1


def cmd_ctl_bd(a) -> int:
    """The gate read before a style-0 BeamDyn job is submitted: the style-2 control job against the stored T71 outputs (``ctl_bd.json``, exit 1 on FAIL)."""
    r = bd_controls(_load(a.main), _load(a.comp))
    write_new(T5 / "ctl_bd.json", json.dumps(r, indent=1) + "\n")
    print(json.dumps({"class": r["class"], "main": {k: v for k, v in r["main"].items() if k != "per"}, "comp": r["comp"]}, indent=1))
    return 1 if r["class"] == "FAIL" else 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for n in ("d18", "couplings", "d20", "d24"):
        sub.add_parser(n)
    p = sub.add_parser("ctl-bd")
    p.add_argument("--main", required=True)
    p.add_argument("--comp", required=True)
    p = sub.add_parser("ctl-s7")
    p.add_argument("--s7", required=True)
    for n in ("d21", "d22", "d23"):
        p = sub.add_parser(n)
        p.add_argument("--control", required=True)
        p.add_argument("--new", required=True)
        if n == "d23":
            p.add_argument("--control-noadh")
            p.add_argument("--new-noadh")
    a = ap.parse_args(argv)
    return {"d18": cmd_d18, "couplings": cmd_couplings, "d20": cmd_d20, "d21": cmd_d21, "d22": cmd_d22, "d23": cmd_d23, "d24": cmd_d24, "ctl-bd": cmd_ctl_bd, "ctl-s7": cmd_ctl_s7}[a.cmd](a)


if __name__ == "__main__":
    raise SystemExit(main())
