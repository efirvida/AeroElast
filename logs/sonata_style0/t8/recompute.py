"""sonata-style0-adoption T8 part (a): recompute the deck / style-2 / style-0 ratios from the STORED tables and compare them with the numbers the documents quote.

    TMPDIR=$SCRATCH/tmp scripts/aeroenv.sh python -I logs/sonata_style0/t8/recompute.py logs/sonata_style0/t8

Login-node arithmetic only: no SONATA, no solver, no job.  Reads (read-only):
  deck      tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat                  (26 stations; parsed with logs/l5_twoway/t87/inventory_arith.py::parse_blade / diag)
  style 2   logs/l3v2/p7n71/sections/sonata_yaml.json                                (A04; SONATA c067e7a + ANBA4 9204862, mesh 400, default cutoff_style 2; station 0.55 interpolated)
  style 0   logs/sonata_style0/t2/products/sonata_style0_base_r1.json                (T2 replicate 1, the adopted table; also T84's logs/l5_twoway/t84/sonata_style0_table.json for the cross-check)
  CLT       logs/l5_twoway/t79/clt_stations.json                                     (T79 thin-wall laminate integral of the yaml, variant a; 14 stations 0.20-0.85)
  areas     logs/sonata_style0/t2/mesh05/areas.json, logs/sonata_style0/t6/deficit.json
Definitions (those of the inventory 1.4 and T79 / T5): deck frame diagonals EA = K[2,2], EI_edge = K[3,3], EI_flap = K[4,4], GJ = K[5,5] (raw diagonal); mass = M[0,0]; band mean = arithmetic mean of the per-station ratios.
Against the CLT (T5 clt_report definition): EA = K[2,2], edge = K[3,3], flap = K[4,4], GJ = decompose(K)["gj_sc"] (shear-centre GJ, tools/l5tw_t79_tables.py), mass = M[0,0].
Writes <outdir>/recompute.json, <outdir>/recompute.out (the printed text) and <outdir>/tables_per_station.md (the per-station tables the report embeds).  Its own three outputs are rewritten on every run.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t79_tables as TB  # noqa: E402  (pure numpy; decompose() is the T79 / T5 shear-centre GJ)

_spec = importlib.util.spec_from_file_location("inventory_arith", REPO / "logs/l5_twoway/t87/inventory_arith.py")
INV = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(INV)  # defines parse_blade / diag; main() is guarded

DECK = REPO / "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat"
S2 = REPO / "logs/l3v2/p7n71/sections/sonata_yaml.json"
S0 = REPO / "logs/sonata_style0/t2/products/sonata_style0_base_r1.json"
S0_T84 = REPO / "logs/l5_twoway/t84/sonata_style0_table.json"
CLT = REPO / "logs/l5_twoway/t79/clt_stations.json"
AREAS_M05 = REPO / "logs/sonata_style0/t2/mesh05/areas.json"
DEFICIT = REPO / "logs/sonata_style0/t6/deficit.json"
NAMES = ("EA", "EI_edge", "EI_flap", "GJ", "mass")  # inventory order
BANDS = {"0.25-0.65": (0.25, 0.65), "0.20-0.85": (0.20, 0.85)}

out_lines: list[str] = []


def say(s: str = "") -> None:
    print(s)
    out_lines.append(s)


def load_table(path):
    d = json.loads(Path(path).read_text())
    return {"eta": np.asarray(d["eta"], float), "K": np.asarray(d["K"], float), "M": np.asarray(d["M"], float), "notes": d.get("notes", [])}


def sel(eta, lo, hi, exclude=()):
    m = (eta >= lo - 1e-9) & (eta <= hi + 1e-9)
    for x in exclude:
        m &= np.abs(eta - x) > 1e-9
    return m


def inv_diag(t):
    return INV.diag(t["K"], t["M"])  # columns EA, EI_edge, EI_flap, GJ, mass


def check(label, mine, quoted, tol, source):
    """Compare a recomputed vector with the quoted one; a difference beyond ``tol`` is a DISAGREEMENT (reported, never absorbed)."""
    mine, quoted = np.asarray(mine, float), np.asarray(quoted, float)
    d = mine - quoted
    bad = np.abs(d) > tol + 1e-12
    flag = "DISAGREES" if bad.any() else "agrees"
    say(f"  [{flag}] {label} ({source}): mine {np.round(mine, 4).tolist()} quoted {quoted.tolist()} diff {np.round(d, 4).tolist()} (tol {tol})")
    return {"label": label, "source": source, "mine": mine.tolist(), "quoted": quoted.tolist(), "diff": d.tolist(), "tol": tol, "disagrees": bool(bad.any())}


def main(outdir: Path) -> int:
    deck_eta, Kd, Md = INV.parse_blade(DECK)
    t2, t0, t84 = load_table(S2), load_table(S0), load_table(S0_T84)
    eta = deck_eta
    assert np.allclose(eta, t2["eta"]) and np.allclose(eta, t0["eta"]) and np.allclose(eta, t84["eta"]), "station grids differ"
    D = INV.diag(Kd, Md)
    A, B, B84 = inv_diag(t2), inv_diag(t0), inv_diag(t84)
    res: dict = {"stations": eta.tolist(), "checks": []}

    say("== 0. what the three tables are (read back from the stored files) ==")
    say(f"stations {len(eta)}: {eta.tolist()}")
    say(f"style 2 (A04) notes: {t2['notes'][1]}")
    say(f"style 0 (T2 r1) notes: {t0['notes'][1]}")
    dd = np.abs(B / B84 - 1)
    say("style 0 T2 replicate 1 vs T84 table, max |ratio-1| over the 5 quantities per station (nonzero only where the table differs): " + str({f"{e:.3f}": float(dd[i].max()) for i, e in enumerate(eta) if dd[i].max() > 1e-12}))
    say(f"deck mass column == yaml mass column is a T2 massprobe fact (not recomputed here); deck M[0,0] at 0.55 = {D[list(eta).index(0.55), 4]:.2f} kg/m")

    # ---------------------------------------------------------------- per-station ratios and band means
    R2d, R0d, R02 = A / D, B / D, B / A
    res["ratios_per_station"] = {f"{e:.3f}": {"s2/deck": R2d[i].tolist(), "s0/deck": R0d[i].tolist(), "s0/s2": R02[i].tolist()} for i, e in enumerate(eta)}
    res["names"] = list(NAMES)
    res["band_means"] = {}
    say("\n== 1. band means of the per-station ratios (EA, EI_edge, EI_flap, GJ, mass) ==")
    for name, (lo, hi) in BANDS.items():
        m = sel(eta, lo, hi)
        m_ex = sel(eta, lo, hi, exclude=(0.55,))
        row = {
            "n": int(m.sum()),
            "s2/deck": R2d[m].mean(0).tolist(),
            "s0/deck": R0d[m].mean(0).tolist(),
            "s0/s2": R02[m].mean(0).tolist(),
            "s2/deck_ex0.55": R2d[m_ex].mean(0).tolist(),
            "s0/deck_ex0.55": R0d[m_ex].mean(0).tolist(),
            "s0/s2_ex0.55": R02[m_ex].mean(0).tolist(),
            "mean_abs_values": {"deck": D[m].mean(0).tolist(), "s2": A[m].mean(0).tolist(), "s0": B[m].mean(0).tolist()},
        }
        res["band_means"][name] = row
        say(f"band {name} (n={row['n']}): s2/deck {np.round(row['s2/deck'], 3).tolist()} | s0/deck {np.round(row['s0/deck'], 3).tolist()} | s0/s2 {np.round(row['s0/s2'], 3).tolist()}")
        say(f"   without 0.55 (style 2 interpolates it): s2/deck {np.round(row['s2/deck_ex0.55'], 3).tolist()} | s0/deck {np.round(row['s0/deck_ex0.55'], 3).tolist()} | s0/s2 {np.round(row['s0/s2_ex0.55'], 3).tolist()}")

    # ---------------------------------------------------------------- checks against the inventory 1.4 (order EA edge flap GJ mass; 3 decimals => tol 0.0015)
    say("\n== 2. checks against INVENTORY 1.4 (3-decimal quotes: a difference above 0.0015 is a disagreement) ==")
    inv_band = {
        "0.25-0.65": {"s2/deck": [0.986, 0.884, 0.931, 0.938, 0.968], "s0/deck": [1.070, 0.932, 1.007, 0.951, 1.021], "s0/s2": [1.085, 1.054, 1.081, 1.014, 1.055]},
        "0.20-0.85": {"s2/deck": [0.989, 0.872, 0.956, 0.951, 0.971], "s0/deck": [1.059, 0.919, 1.019, 0.964, 1.016], "s0/s2": [1.071, 1.054, 1.066, 1.014, 1.046]},
    }
    for band, d in inv_band.items():
        for k, q in d.items():
            res["checks"].append(check(f"inventory 1.4 band {band} {k}", res["band_means"][band][k], q, 0.0015, "INVENTORY.md 1.4"))
    inv_st = {
        0.30: ([0.974, 0.818, 0.911, 0.905, 0.935], [1.058, 0.852, 0.990, 0.914, 0.983]),
        0.40: ([0.982, 0.862, 0.906, 0.931, 0.959], [1.073, 0.904, 0.986, 0.942, 1.016]),
        0.50: ([0.989, 0.937, 0.881, 0.906, 0.982], [1.077, 1.021, 0.950, 0.918, 1.044]),
        0.60: ([0.991, 0.940, 0.879, 0.905, 0.987], [1.069, 0.979, 0.939, 0.918, 1.039]),
        0.80: ([0.991, 0.811, 0.999, 0.962, 0.979], [1.022, 0.851, 1.023, 0.974, 1.001]),
    }
    for e, (q2, q0) in inv_st.items():
        i = int(np.argmin(np.abs(eta - e)))
        res["checks"].append(check(f"inventory 1.4 station {e:.2f} s2/deck", R2d[i], q2, 0.0015, "INVENTORY.md 1.4"))
        res["checks"].append(check(f"inventory 1.4 station {e:.2f} s0/deck", R0d[i], q0, 0.0015, "INVENTORY.md 1.4"))

    # T5 D18 / T84 (order EI_flap, EI_edge, GJ, EA for T5; EA edge flap GJ for T84)
    say("\n== 3. checks against T5 D18 (EI_flap, EI_edge, GJ, EA) and T84 (EA, EI_edge, EI_flap, GJ) ==")
    m = sel(eta, 0.20, 0.85)
    m65 = sel(eta, 0.25, 0.65)
    perm_t5 = [2, 1, 3, 0]  # my (EA, edge, flap, GJ, mass) -> T5's (flap, edge, GJ, EA)
    for tag, mm, qs in (
        ("0.20-0.85", m, {"s2/deck": [0.956, 0.872, 0.951, 0.989], "s0/deck": [1.019, 0.919, 0.964, 1.059], "s0/s2": [1.066, 1.054, 1.014, 1.071]}),
        ("0.25-0.65", m65, {"s0/deck": [1.007, 0.932, 0.951, 1.070]}),
    ):
        for k, q in qs.items():
            arr = {"s2/deck": R2d, "s0/deck": R0d, "s0/s2": R02}[k][mm].mean(0)[perm_t5]
            res["checks"].append(check(f"T5 D18 band {tag} {k} (flap, edge, GJ, EA)", arr, q, 0.0015, "t5/RESULT.md section 2"))
    res["checks"].append(check("T84 new/old SONATA band 0.25-0.65 (EA, edge, flap, GJ)", R02[m65].mean(0)[:4], [1.085, 1.054, 1.081, 1.014], 0.0015, "t84/RESULT.md section 1"))
    res["checks"].append(check("T84 new/old SONATA band 0.20-0.85 (EA, edge, flap, GJ)", R02[m].mean(0)[:4], [1.071, 1.054, 1.066, 1.014], 0.0015, "t84/RESULT.md section 1"))

    # the inventory's "reading as arithmetic" sentences (INVENTORY 1.4), recomputed as ranges over the stated stations
    say("\n  INVENTORY 1.4 reading sentences, recomputed (percent):")

    def rng(arr):
        return f"{arr.min():.1f} .. {arr.max():.1f}"

    five = [int(np.argmin(np.abs(eta - e))) for e in (0.30, 0.40, 0.50, 0.60, 0.80)]  # the five stations of INVENTORY 1.4's station table
    m3 = sel(eta, 0.30, 0.80)
    m36 = sel(eta, 0.30, 0.60)
    m46 = sel(eta, 0.40, 0.60)
    f4 = [i for i in five if eta[i] <= 0.60]
    f3 = [i for i in five if 0.40 <= eta[i] <= 0.60]
    say("    over the FIVE stations of the inventory's station table (0.30 0.40 0.50 0.60 0.80) | over every grid station in the same eta range (0.30, 0.35 ... 0.80):")
    say(f"    deck EA above style-2 EA: {rng(100 * (D[five, 0] / A[five, 0] - 1))} | {rng(100 * (D[m3, 0] / A[m3, 0] - 1))} (quoted 1-3); deck EA below style-0 EA: {rng(100 * (1 - D[five, 0] / B[five, 0]))} | {rng(100 * (1 - D[m3, 0] / B[m3, 0]))} (quoted 2-7)")
    say(f"    deck EI_flap above style 2 over 0.30-0.60: {rng(100 * (D[f4, 2] / A[f4, 2] - 1))} | {rng(100 * (D[m36, 2] / A[m36, 2] - 1))} (quoted 10-14); above style 0: {rng(100 * (D[f4, 2] / B[f4, 2] - 1))} | {rng(100 * (D[m36, 2] / B[m36, 2] - 1))} (quoted 1-6.5); at 0.80 deck/s2 {D[five[4], 2] / A[five[4], 2]:.3f}, s0/deck {B[five[4], 2] / D[five[4], 2]:.3f}")
    say(f"    deck mass above style 2 over 0.30-0.60: {rng(100 * (D[f4, 4] / A[f4, 4] - 1))} | {rng(100 * (D[m36, 4] / A[m36, 4] - 1))} (quoted 1.3-7); below style 0 over 0.40-0.60: {rng(100 * (1 - D[f3, 4] / B[f3, 4]))} | {rng(100 * (1 - D[m46, 4] / B[m46, 4]))} (quoted 1.6-4.2); deck above style 0 at 0.30: {100 * (D[five[0], 4] / B[five[0], 4] - 1):.1f} (quoted 1.8)")

    # ---------------------------------------------------------------- mass gate (T2 RESULT 6)
    say("\n== 4. mass against the deck / yaml mass column, band 0.20-0.85 (T2 RESULT 6: style 0 mean |rel| 2.48 %, worst 0.55 +5.76 %; style 2 mean 2.91 %, worst 0.30 -6.52 %) ==")
    rel0, rel2 = 100 * (R0d[m, 4] - 1), 100 * (R2d[m, 4] - 1)
    e14 = eta[m]
    say(f"  style 0: mean |rel| {np.abs(rel0).mean():.2f} %, worst {e14[np.abs(rel0).argmax()]:.2f} {rel0[np.abs(rel0).argmax()]:+.2f} %; style 2: mean |rel| {np.abs(rel2).mean():.2f} %, worst {e14[np.abs(rel2).argmax()]:.2f} {rel2[np.abs(rel2).argmax()]:+.2f} %")
    res["checks"].append(check("T2 mass gate (s0 mean|rel|, s0 worst, s2 mean|rel|, s2 worst), %", [np.abs(rel0).mean(), rel0[np.abs(rel0).argmax()], np.abs(rel2).mean(), rel2[np.abs(rel2).argmax()]], [2.48, 5.76, 2.91, -6.52], 0.006, "t2/RESULT.md section 6"))

    # ---------------------------------------------------------------- against the independent thin-wall integral (T79), 14 stations
    clt = json.loads(CLT.read_text())
    cetas = np.asarray(clt["etas"], float)
    say("\n== 5. model / T79 thin-wall laminate integral (variant a), the 14 stations of T79: EA, EI_edge, EI_flap, GJ(shear centre), mass ==")

    def vs_clt(t):
        rows = []
        for e, c in zip(cetas, clt["clt"], strict=True):
            i = int(np.argmin(np.abs(t["eta"] - e)))
            K = t["K"][i]
            a = c["a"]
            rows.append([K[2, 2] / a["EA"], K[3, 3] / a["edge"], K[4, 4] / a["flap"], TB.decompose(K)["gj_sc"] / a["gj"], t["M"][i][0, 0] / a["mass"]])
        return np.asarray(rows)

    deck_t = {"eta": deck_eta, "K": Kd, "M": Md}
    C2, C0, CD = vs_clt(t2), vs_clt(t0), vs_clt(deck_t)
    res["clt_stations"] = cetas.tolist()
    res["clt_per_station"] = {f"{e:.2f}": {"deck": CD[i].tolist(), "s2": C2[i].tolist(), "s0": C0[i].tolist()} for i, e in enumerate(cetas)}
    res["clt_bands"] = {}
    for name, (lo, hi) in BANDS.items():
        mm = sel(cetas, lo, hi)
        res["clt_bands"][name] = {"n": int(mm.sum()), "deck": CD[mm].mean(0).tolist(), "s2": C2[mm].mean(0).tolist(), "s0": C0[mm].mean(0).tolist()}
        say(f"band {name} (n={int(mm.sum())}): deck {np.round(CD[mm].mean(0), 3).tolist()} | s2 {np.round(C2[mm].mean(0), 3).tolist()} | s0 {np.round(C0[mm].mean(0), 3).tolist()}")
    # tally against the CLT: at how many of the 14 stations is each model the closest to the integral, and within 5 % of it (arithmetic on the table above, no threshold is claimed)
    say("\n  tally per quantity over the 14 T79 stations 0.20-0.85 (closest to the integral | within 5 % of it), models deck / style 2 / style 0; bands 0.25-0.65 in the second line:")
    res["tally"] = {}
    for nm, (lo, hi) in (("0.20-0.85", (0.20, 0.85)), ("0.25-0.65", (0.25, 0.65))):
        mm = sel(cetas, lo, hi)
        for qi, qn in enumerate(("EA", "EI_edge", "EI_flap", "GJ(sc)", "mass")):
            dev = np.abs(np.stack([CD[mm, qi], C2[mm, qi], C0[mm, qi]], axis=1) - 1)
            closest = np.bincount(dev.argmin(1), minlength=3).tolist()
            within5 = (dev <= 0.05).sum(0).tolist()
            res["tally"][f"{nm} {qn}"] = {"closest(deck,s2,s0)": closest, "within5(deck,s2,s0)": within5, "n": int(mm.sum())}
            say(f"    {nm} {qn}: closest {closest}, within 5 % {within5} of n={int(mm.sum())}")
    # T5 quotes (edge, flap, GJ, EA, mass) for 0.20-0.85 and (edge, flap, GJ, EA) for 0.25-0.65
    perm = [1, 2, 3, 0]  # my (EA, edge, flap, GJ, mass) -> (edge, flap, GJ, EA)
    q5_wide = {"deck": [1.043, 0.954, 1.062, 0.943, 0.987], "s2": [0.903, 0.914, 1.010, 0.933, 0.958], "s0": [0.951, 0.973, 1.023, 0.998, 1.002]}
    q5_narrow = {"deck": [0.999, 0.934, 1.011, 0.930], "s2": [0.880, 0.869, 0.950, 0.917], "s0": [0.928, 0.940, 0.962, 0.995]}
    for k, cc in (("deck", CD), ("s2", C2), ("s0", C0)):
        mine_w = cc[sel(cetas, 0.20, 0.85)].mean(0)[[1, 2, 3, 0, 4]]
        mine_n = cc[sel(cetas, 0.25, 0.65)].mean(0)[perm]
        res["checks"].append(check(f"T5 D18 model/CLT {k} band 0.20-0.85 (edge, flap, GJ, EA, mass)", mine_w, q5_wide[k], 0.0015, "t5/RESULT.md section 2"))
        res["checks"].append(check(f"T5 D18 model/CLT {k} band 0.25-0.65 (edge, flap, GJ, EA)", mine_n, q5_narrow[k], 0.0015, "t5/RESULT.md section 2"))
    q84 = {"0.25-0.65": [0.995, 0.928, 0.940, 0.970], "0.20-0.85": [0.998, 0.951, 0.973, 1.043]}  # T84 new / T79 (EA, edge, flap, GJ)
    for band, q in q84.items():
        res["checks"].append(check(f"T84 style0/T79 band {band} (EA, edge, flap, GJ)", np.asarray(res["clt_bands"][band]["s0"])[:4], q, 0.0015, "t84/RESULT.md section 1"))
    # which GJ definition gives T84's quoted 0.970 / 1.043 (T84 states none, T4 / T5 noted it)?  candidates against the T79 'a' integral
    def gj_cands(t):
        rows = []
        for e, c in zip(cetas, clt["clt"], strict=True):
            i = int(np.argmin(np.abs(t["eta"] - e)))
            K = t["K"][i]
            a = c["a"]
            rows.append([TB.decompose(K)["gj_sc"] / a["gj"], K[5, 5] / a["gj"], TB.torsion_raw(K) / a["gj"], TB.decompose(K)["gj_sc"] / a["gj_closed"], K[5, 5] / a["gj_closed"]])
        return np.asarray(rows)

    G0 = gj_cands(t0)
    say("  GJ definition candidates, style 0 / T79 (columns gj_sc/gj, K66/gj, torsion_raw/gj, gj_sc/gj_closed, K66/gj_closed), bands 0.25-0.65 and 0.20-0.85; T84 quoted 0.970 and 1.043:")
    for nm, (lo, hi) in BANDS.items():
        say(f"    {nm}: {np.round(G0[sel(cetas, lo, hi)].mean(0), 4).tolist()}")
    res["gj_candidates_s0"] = {nm: G0[sel(cetas, lo, hi)].mean(0).tolist() for nm, (lo, hi) in BANDS.items()}
    q4 = {"0.25-0.65": {"s2": [0.880, 0.869, 0.950, 0.917], "s0": [0.928, 0.940, 0.962, 0.995]}, "0.20-0.85": {"s2": [0.903, 0.914, 1.010, 0.933], "s0": [0.951, 0.973, 1.0225, 0.998]}}
    for band, dd2 in q4.items():
        for k, q in dd2.items():
            res["checks"].append(check(f"T4 D14 SONATA/CLT {k} band {band} (edge, flap, GJ, EA)", np.asarray(res["clt_bands"][band][k])[perm], q, 0.0015, "t4/RESULT.md section 2 (D14)"))
    q79 = {"0.20-0.85": {"s2": [0.903, 0.914, 1.010], "deck": [1.043, 0.954, 1.062]}, "0.25-0.65": {"s2": [0.880, 0.869, 0.950], "deck": [0.999, 0.934, 1.011]}}
    for band, dd2 in q79.items():
        for k, q in dd2.items():
            res["checks"].append(check(f"T79 {k}/CLT band {band} (edge, flap, GJ)", np.asarray(res["clt_bands"][band][k])[[1, 2, 3]], q, 0.0015, "t79/RESULT.md section 5"))

    # shell / SONATA and shell / deck (T5 D18, T79 stored shell table, 14 stations; GJ = raw K66 diagonal)
    say("\n== 6. shell / SONATA and shell / deck from the T79 stored shell table (14 stations, raw diagonals; T5 D18 order EI_flap, EI_edge, GJ, EA) ==")
    sh = clt["tables"]["shell"]
    SH = np.asarray([[r["flap"], r["edge"], r["tors_raw"], r["ea"]] for r in sh], float)

    def diag4(t):  # (flap, edge, GJ, EA) at the 14 stations
        idx = [int(np.argmin(np.abs(t["eta"] - e))) for e in cetas]
        return np.asarray([[t["K"][i][4, 4], t["K"][i][3, 3], t["K"][i][5, 5], t["K"][i][2, 2]] for i in idx])

    P2, P0, PD = diag4(t2), diag4(t0), diag4(deck_t)
    res["checks"].append(check("T5 D18 shell/style2 band 0.20-0.85", (SH / P2).mean(0), [1.096, 1.095, 0.951, 1.076], 0.0015, "t5/RESULT.md section 2"))
    res["checks"].append(check("T5 D18 shell/style0 band 0.20-0.85", (SH / P0).mean(0), [1.027, 1.039, 0.938, 1.005], 0.0015, "t5/RESULT.md section 2"))
    res["checks"].append(check("T5 D18 shell/deck band 0.20-0.85", (SH / PD).mean(0), [1.044, 0.953, 0.901, 1.064], 0.0015, "t5/RESULT.md section 2"))
    stored_s2 = np.asarray([[r["flap"], r["edge"], r["tors_raw"], r["ea"]] for r in clt["tables"]["sonata"]], float)
    say(f"  T79 stored 'sonata' table equals A04 at the 14 stations: max |ratio-1| {float(np.max(np.abs(stored_s2 / P2 - 1))):.2e}")

    # ---------------------------------------------------------------- CarbonUD area against the yaml cap area
    say("\n== 7. CarbonUD (cap) area against the yaml A_off, mesh 400 ==")
    ar = json.loads(AREAS_M05.read_text())
    for sty in ("s2", "s0"):
        v = [100 * ar[k]["carbonud_vs_yaml"] for k in ar if k.startswith(f"{sty}/m400/") and "carbonud_vs_yaml" in ar[k]]
        say(f"  IEA-15 {sty} mesh 400, eta 0.45-0.65 (mesh05/areas.json): {np.round(v, 2).tolist()} % (min {min(v):+.2f}, max {max(v):+.2f})")
        res[f"area_iea15_{sty}_0.45-0.65_pct"] = v
    dfc = json.loads(DEFICIT.read_text())
    res["area_t6"] = {}
    for blade, d in dfc.items():
        if blade == "iea15_control_vs_t84":
            continue
        for sty in ("style2", "style0"):
            vals = {}
            for e, row in d.items():
                s = row.get(sty, {})
                if "layers_deficit" in s or "material_deficit" in s:
                    vals[e] = {"layers_pct": 100 * s["layers_deficit"] if s.get("cap_layers_found") and "layers_deficit" in s else None, "material_pct": 100 * s["material_deficit"] if "material_deficit" in s else None, "cap_layers_found": s.get("cap_layers_found")}
            res["area_t6"][f"{blade}_{sty}"] = vals
            say(f"  {blade} {sty}: " + ", ".join(f"{float(e):.2f}: layers {v['layers_pct']:+.2f} / material {v['material_pct']:+.2f}" if v["layers_pct"] is not None and v["material_pct"] is not None else f"{float(e):.2f}: layers {v['layers_pct']} / material {v['material_pct']}" for e, v in vals.items()))
    quoted_area = {"iea15_style2": [-8.22, -9.38, -9.01, -8.26, -3.70], "iea15_style0": [-0.01, 0.09, -0.20, -0.28, -0.43]}  # T6 RESULT 6 at 0.25 .40 .50 .60 .80
    for k, q in quoted_area.items():
        d = res["area_t6"].get(k.replace("iea15", "iea15"), {})
        keys = ["0.250000", "0.400000", "0.500000", "0.600000", "0.800000"]
        mine = [d[x]["layers_pct"] for x in keys if x in d and d[x]["layers_pct"] is not None]
        if len(mine) == 5:
            res["checks"].append(check(f"T6 N04 {k} at eta 0.25 .40 .50 .60 .80 (%)", mine, q, 0.011, "t6/RESULT.md section 6"))

    n_bad = sum(c["disagrees"] for c in res["checks"])
    say(f"\n== SUMMARY: {len(res['checks'])} quoted vectors checked, {n_bad} disagree ==")
    for c in res["checks"]:
        if c["disagrees"]:
            say(f"  DISAGREES: {c['label']} [{c['source']}]: diff {np.round(c['diff'], 4).tolist()}")

    # ---------------------------------------------------------------- per-station tables (markdown) for the report
    md = ["# Per-station tables (generated by `recompute.py`; stored tables only)", ""]
    for qi, qn in enumerate(NAMES):
        unit = "kg/m" if qn == "mass" else "N / N m2 / N m2 / N m2"
        md.append(f"## {qn} (deck | style 2 | style 0 | style 2 / deck | style 0 / deck | style 0 / style 2)")
        md.append("")
        md.append("| eta | deck | style 2 | style 0 | s2/deck | s0/deck | s0/s2 |")
        md.append("|---|---|---|---|---|---|---|")
        for i, e in enumerate(eta):
            star = " (s2 interpolated)" if abs(e - 0.55) < 1e-9 else ""
            md.append(f"| {e:.3f}{star} | {D[i, qi]:.5g} | {A[i, qi]:.5g} | {B[i, qi]:.5g} | {R2d[i, qi]:.3f} | {R0d[i, qi]:.3f} | {R02[i, qi]:.3f} |")
        md.append("")
    md.append("## model / T79 thin-wall integral (variant a) per station: EA | EI_edge | EI_flap | GJ(sc) | mass; deck, style 2, style 0")
    md.append("")
    md.append("| eta | deck EA | deck edge | deck flap | deck GJ | deck mass | s2 EA | s2 edge | s2 flap | s2 GJ | s2 mass | s0 EA | s0 edge | s0 flap | s0 GJ | s0 mass |")
    md.append("|" + "---|" * 16)
    for i, e in enumerate(cetas):
        md.append(f"| {e:.2f} | " + " | ".join(f"{x:.3f}" for x in list(CD[i]) + list(C2[i]) + list(C0[i])) + " |")
    md.append("")

    outdir.mkdir(parents=True, exist_ok=True)
    for name, text in (("recompute.json", json.dumps(res, indent=1)), ("recompute.out", "\n".join(out_lines) + "\n"), ("tables_per_station.md", "\n".join(md))):
        p = outdir / name
        p.write_text(text)  # the outputs of this script only (outdir is this task's own directory)
    return 0


if __name__ == "__main__":
    sys.exit(main(Path(sys.argv[1])))
