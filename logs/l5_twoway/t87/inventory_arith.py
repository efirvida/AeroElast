"""T87 arithmetic on STORED tables only (no run, no solver, no SONATA): deck / style-2 SONATA / style-0 SONATA diagonals at the 26 deck stations.

    scripts/aeroenv.sh python logs/l5_twoway/t87/inventory_arith.py > logs/l5_twoway/t87/arith.out

Reads (read-only):
  deck     tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat            (upstream IEA-15 BeamDyn deck, parsed as in tools/twist_p1.parse_blade)
  style 2  logs/l3v2/p7n71/sections/sonata_yaml.json                            (tools/l7n_sonata.py + tools/l7n_tables.py, SONATA default cutoff_style 2)
  style 0  logs/l5_twoway/t84/sonata_style0_table.json                          (tools/l5tw_t84_sonata.py, cutoff_style 0)
Deck frame and DOF order [Fx Fy Fz Mx My Mz]: K[2,2] = EA, K[3,3] = EI_edge (Mx, x = flap direction), K[4,4] = EI_flap (My), K[5,5] = GJ (raw diagonals, as T84 `step2_report.json`; mapping fixed by the stored L3 ratios at eta 0.50 / 0.80, l3-outboard-section-stiffness.md L23), M[0,0] = mass per length.
"""
import json
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
DECK = REPO / "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat"
S2 = REPO / "logs/l3v2/p7n71/sections/sonata_yaml.json"
S0 = REPO / "logs/l5_twoway/t84/sonata_style0_table.json"
NAMES = ("EA", "EI_edge", "EI_flap", "GJ", "mass")


def parse_blade(path):
    lines = Path(path).read_text().splitlines()
    k0 = next(i for i, ln in enumerate(lines) if "DISTRIBUTED PROPERTIES" in ln) + 1
    rows = [ln.split() for ln in lines[k0:] if ln.strip()]
    eta, K, M = [], [], []
    i = 0
    while i < len(rows):
        if len(rows[i]) != 1:
            break
        eta.append(float(rows[i][0]))
        K.append([[float(v) for v in r] for r in rows[i + 1:i + 7]])
        M.append([[float(v) for v in r] for r in rows[i + 7:i + 13]])
        i += 13
    return np.array(eta), np.array(K), np.array(M)


def diag(K, M):
    return np.stack([K[:, 2, 2], K[:, 3, 3], K[:, 4, 4], K[:, 5, 5], M[:, 0, 0]], axis=1)  # EA, EI_edge (K44 in 1-based), EI_flap (K55), GJ, mass


def main():
    eta, Kd, Md = parse_blade(DECK)
    d = json.loads(S2.read_text())
    e2, K2, M2 = np.array(d["eta"]), np.array(d["K"]), np.array(d["M"])
    d0 = json.loads(S0.read_text())
    e0, K0, M0 = np.array(d0["eta"]), np.array(d0["K"]), np.array(d0["M"])
    assert np.allclose(eta, e2) and np.allclose(eta, e0), "station grids differ"
    D, A, B = diag(Kd, Md), diag(K2, M2), diag(K0, M0)
    print("stations", len(eta), "| columns: " + ", ".join(NAMES))
    print("eta    | style0/style2 (EA edge flap GJ mass) | style2/deck | style0/deck")
    for i, e in enumerate(eta):
        f = lambda r: " ".join(f"{x:6.3f}" for x in r)  # noqa: E731
        print(f"{e:6.3f} | {f(B[i] / A[i])} | {f(A[i] / D[i])} | {f(B[i] / D[i])}")
    for lo, hi in ((0.25, 0.65), (0.20, 0.85)):
        m = (eta >= lo - 1e-9) & (eta <= hi + 1e-9)
        print(f"mean over eta {lo}-{hi} (n={int(m.sum())}): style0/style2 {np.round((B[m] / A[m]).mean(0), 4)} | style2/deck {np.round((A[m] / D[m]).mean(0), 4)} | style0/deck {np.round((B[m] / D[m]).mean(0), 4)}")
    # the extra stations asked for by T87 point 5
    for e in (0.30, 0.50, 0.55, 0.80):
        i = int(np.argmin(np.abs(eta - e)))
        print(f"station {eta[i]:.3f}: mass deck {D[i, 4]:.2f} style2 {A[i, 4]:.2f} style0 {B[i, 4]:.2f} kg/m; style0/deck {B[i, 4] / D[i, 4]:.4f}, style2/deck {A[i, 4] / D[i, 4]:.4f}")


def derived():
    """Section 2: D (derived by arithmetic) estimates from the stored T84 ratios; every input is a stored product, none is measured here."""
    r = json.loads((REPO / "logs/l5_twoway/t84/result_numbers.json").read_text())
    eta, Kd, Md = parse_blade(DECK)
    a = json.loads(S2.read_text())
    b = json.loads(S0.read_text())
    A, B, Dk = diag(np.array(a["K"]), np.array(a["M"])), diag(np.array(b["K"]), np.array(b["M"])), diag(Kd, Md)
    m = (eta >= 0.20 - 1e-9) & (eta <= 0.85 + 1e-9)
    s02 = (B[m] / A[m]).mean(0)  # style0 / style2, band 0.20-0.85, mean of per-station ratios (T84 RESULT.md:42)
    print("\n== D estimates (arithmetic on stored products) ==")
    print("style0/style2 band 0.20-0.85 (EA, EI_edge, EI_flap, GJ, mass):", np.round(s02, 4))
    # (1) the L3 / causal-study residuals shell vs SONATA (l5-causal-study.md:112, band 0.2-0.85, diagonal entries)
    shell_son = {"EA": 1.076, "EI_edge": 1.095, "EI_flap": 1.096, "GJ": 0.951}
    idx = {"EA": 0, "EI_edge": 1, "EI_flap": 2, "GJ": 3}
    print("shell / SONATA(style 2) stored  ->  shell / SONATA(style 0) D = stored / (style0/style2):", {k: round(float(v / s02[idx[k]]), 3) for k, v in shell_son.items()})
    shell_deck = {"EA": 1.064, "EI_edge": 0.953, "EI_flap": 1.044, "GJ": 0.901}  # l5-causal-study.md:112 (shell / deck)
    s0d = (B[m] / Dk[m]).mean(0)
    print("style0 / deck band 0.20-0.85 (EA, EI_edge, EI_flap, GJ, mass):", np.round(s0d, 4), "; shell / style0 via deck:", {k: round(float(v / s0d[idx[k]]), 3) for k, v in shell_deck.items()})
    # (2) same-load BeamDyn linear tip, t64 field (T84 RESULT.md:51-54)
    fl_old, ed_old = 15.2532, -1.4913  # old-blade BDlin, RESULT.md:51 and :53; the new ones are stored in result_numbers.json
    kf, ke = r["flap"]["BDlin"] / fl_old, r["edge"]["BDlin"] / ed_old
    print(f"BDlin tip new/old on the t64 field: flap {kf:.4f}, edge {ke:.4f} (M, T84; used below as the transfer ratio of a same-shape load: D)")
    # (3) Euler-Bernoulli predictions (shell / SONATA tip, same loads): -8.145 % flap, -4.101 % edge (l5-causal-study.md:22-23)
    print(f"EB shell/ref tip with the ref scaled by the BDlin ratio: flap {100 * ((1 - 0.08145) / kf - 1):+.2f} % (M same-load shell - BDlin: {r['flap']['lin_pct_q0new']:+.2f} % of q0 new), edge {100 * ((1 - 0.04101) / ke - 1):+.2f} % (M edge lin, % of q0 new: {r['edge']['lin_pct_q0new']:+.2f} %)")
    # (4) row 34 / S-7 note: theta_BD / theta_ref66 = 1.0066 (SONATA own adhesive), diagonal-GJ scaling only
    print(f"row 34 note: 1.0066 / GJ ratio(style0/style2, 0.20-0.85 {s02[3]:.4f}) = {1.0066 / s02[3]:.4f} (D, GJ-only; couplings k16 / k26 of the new table not used)")
    # (5) frequency order of magnitude: sqrt(EI / mass), band 0.25-0.65
    m2 = (eta >= 0.25 - 1e-9) & (eta <= 0.65 + 1e-9)
    q = (B[m2] / A[m2]).mean(0)
    print(f"1F order of magnitude sqrt(EI_flap ratio / mass ratio) band 0.25-0.65: {np.sqrt(q[2] / q[4]):.4f}; 1E: {np.sqrt(q[1] / q[4]):.4f} (D, crude: uniform-section scaling, not an eigenproblem)")
    print("style0 / deck mass 0.20-0.85 per station:", np.round(B[m, 4] / Dk[m, 4], 3).tolist())


if __name__ == "__main__":
    main()
    derived()
