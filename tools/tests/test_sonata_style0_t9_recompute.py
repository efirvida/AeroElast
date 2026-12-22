"""Independent recomputation of stored sonata-style0-adoption products (T9 probes; S1 S2). Stdlib only."""
import json
import math
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]


def _j(p):
    return json.loads((REPO / p).read_text())


def test_iea15_c3_rows_from_raw_shell_and_bd():  # S1: T6 C3 LC1-LC4 style 0 / style 2
    d = _j("logs/sonata_style0/t6/c3_iea15.json")["rows"]
    want = {"style 0 (this unit)": {"LC1": -3.9953, "LC2": 4.8701, "LC3": -0.3972, "LC4": -3.6837},
            "style 2 (stored)": {"LC1": -5.9339, "LC2": 0.1632, "LC3": -4.8182, "LC4": -9.1063}}
    for sty, exp in want.items():
        for r in d[sty]:
            if r["quantity"] in exp:
                assert abs(100 * (r["shell"] / r["bd"]["adh"] - 1) - exp[r["quantity"]]) < 5e-5


def test_c10_pair_eight_tip_factors_and_c11_flap_factor():  # S1: T4 C10 / C11
    o, a = _j("logs/sonata_style0/t4/c10/cross_old.json")["bd"], _j("logs/sonata_style0/t4/c10/cross_adopted.json")["bd"]
    exp = {"up4_ours_nl": (0.94998, 0.95009), "up4_ours_lin": (0.94773, 0.94506), "up4_ad_nl": (0.94457, 0.94808), "up4_ad_lin": (0.94217, 0.94328)}
    for k, (ef, ee) in exp.items():
        assert abs(a[k]["tip_flap"] / o[k]["tip_flap"] - ef) < 6e-6 and abs(a[k]["tip_edge"] / o[k]["tip_edge"] - ee) < 6e-6
        assert 0.9276 <= a[k]["tip_flap"] / o[k]["tip_flap"] <= 0.9676 and 0.9250 <= a[k]["tip_edge"] / o[k]["tip_edge"] <= 0.9650  # pre-set bounds
    o, a = (_j(f"logs/sonata_style0/t4/c11/{x}/t2_N20_base_bd.json")["wall_flow"]["sonata"]["u"][-1] for x in ("old", "adopted"))
    assert abs(a[1] / o[1] - 0.94971) < 5e-6


def test_t7_fc_terms_and_verdicts_from_means():  # S1: T7 six table_fc rows, no allowance
    old, new, tab = _j("logs/l5_twoway/t38/means.json"), _j("logs/sonata_style0/t7/means_style0.json"), _j("logs/sonata_style0/t7/table_fc.json")["new"]
    zhou_p, L = 14.76, (lambda m, n: m[n]["last"])
    for s in ("w8", "w8z"):
        fb, rb, f, r = L(new, "flex_bem_lc"), L(new, "rigid_bem_lc"), L(new, "flex_" + s), L(old, "rigid_ed_" + s)
        D = lambda x, y, k: 100 * (x[k] / y[k] - 1)  # noqa: E731
        got = {"delta_thrust": D(fb, rb, "thrust_MN") - D(f, r, "thrust_MN"), "delta_power": D(fb, rb, "power_MW") - D(f, r, "power_MW"),
               "flex_power": 100 * (fb["power_MW"] - f["power_MW"]) / zhou_p, "tip_flap": fb["tip_flap_m"] - f["tip_flap_m"],
               "tip_edge": f["tip_edge_m"] - fb["tip_edge_m"], "tip_twist": f["tip_twist_deg"] - fb["tip_twist_deg"]}
        for k, v in got.items():
            assert math.isclose(v, tab[k]["terms"][s], abs_tol=1e-9)
    assert {k: v["verdict"] for k, v in tab.items()}["tip_flap"] == "NOT DECIDED"


def test_report_band_mean_ratios_style0_over_deck():  # S2: REPORT section 2.1, deck parsed independently
    lines = (REPO / "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat").read_text().splitlines()
    rows = [[float(x) for x in ln.split()] for ln in lines[[i for i, ln in enumerate(lines) if "DISTRIBUTED PROPERTIES" in ln][0] + 1:] if ln.strip()]
    deck = {round(rows[k][0], 6): [rows[k + 3][2], rows[k + 4][3], rows[k + 5][4], rows[k + 6][5], rows[k + 7][0]] for k in range(0, len(rows), 13)}
    t = _j("logs/sonata_style0/t2/products/sonata_style0_base_r1.json")
    s0 = {round(e, 6): [K[2][2], K[3][3], K[4][4], K[5][5], M[0][0]] for e, K, M in zip(t["eta"], t["K"], t["M"], strict=True)}
    et = [e for e in sorted(deck) if 0.25 - 1e-9 <= e <= 0.65 + 1e-9]
    got = [sum(s0[e][j] / deck[e][j] for e in et) / len(et) for j in range(5)]
    assert all(abs(g - w) < 6e-4 for g, w in zip(got, (1.070, 0.932, 1.007, 0.951, 1.021), strict=True))
