"""sonata-style0-adoption T5 helper (tools/sonata_style0_t5.py): L3 arbitration layer re-measured on the adopted style-0 tables beside the stored style-2 ones.

Pre-set rules: logs/sonata_style0/t5/README.md (written before any run).  No SONATA and no BeamDyn here: the pure readers are fed synthetic arrays and, for the controls, the STORED style-2 products
(a stored-data test is skipped with a stated reason when its file is absent).  The control of every reader is that it reproduces the number the stored documents print.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import sonata_style0_t5 as T  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
SEC = REPO / "logs/l3v2/p7n71/sections"
SHELL = REPO / "logs/l3v2/sections/shell.json"
DECK = REPO / "logs/l3v2/bd_variants/deck_table.json"
CLT = REPO / "logs/l5_twoway/t79/clt_stations.json"
BDMAIN = REPO / "logs/l3v2/p7n71/bd_main.json"
BDCOMP = REPO / "logs/l3v2/p7n71/bd_comp.json"
AXIS = REPO / "logs/l3v2/p7n71/axis_rows.json"
Q73 = REPO / "logs/l3v2/p7q73"


def need(*paths):
    miss = [str(p) for p in paths if not Path(p).exists()]
    if miss:
        pytest.skip(f"stored product absent: {miss}")


def synth(etas, diag):
    """A table dict with K = diag(diag(eta)) per station (deck order [Fx Fy EA | Mx My Mz]) and unit mass."""
    K = np.array([np.diag(d) for d in diag], float)
    M = np.array([np.eye(6) for _ in etas], float)
    return {"eta": np.asarray(etas, float), "K": K, "M": M}


# ---------------------------------------------------------------------------------------------- bands and ratios
def test_station_ratios_use_the_deck_order_diagonals():
    etas = [0.2, 0.3]
    a = synth(etas, [[1, 2, 3, 4, 5, 6], [1, 2, 3, 4, 5, 6]])
    b = synth(etas, [[1, 1, 1, 1, 1, 1], [1, 1, 1, 1, 1, 1]])
    r = T.station_ratios(a, b)
    assert r["EA"].tolist() == [3.0, 3.0]
    assert r["EI_edge"].tolist() == [4.0, 4.0]
    assert r["EI_flap"].tolist() == [5.0, 5.0]
    assert r["GJ"].tolist() == [6.0, 6.0]


def test_band_mean_is_closed_and_can_exclude_a_station():
    etas = np.array([0.15, 0.20, 0.55, 0.85, 0.90])
    r = {"EA": np.array([100.0, 1.0, 5.0, 3.0, 100.0])}
    assert T.band_mean(etas, r, 0.20, 0.85)["EA"] == pytest.approx(3.0)
    assert T.band_mean(etas, r, 0.20, 0.85, exclude=(0.55,))["EA"] == pytest.approx(2.0)


def test_pair_report_of_a_table_with_itself_is_one_everywhere():
    etas = [0.2, 0.3, 0.55, 0.6, 0.85]
    a = synth(etas, [[2, 3, 4, 5, 6, 7]] * 5)
    rep = T.pair_report(a, a)
    for band in rep["bands"].values():
        for variant in band.values():
            assert all(v == pytest.approx(1.0) for v in variant.values())


def test_band_mean_of_an_empty_selection_is_nan_not_an_exception():
    assert np.isnan(T.band_mean(np.array([0.9]), {"EA": np.array([1.0])}, 0.2, 0.85)["EA"])


# ---------------------------------------------------------------------------------------------- control classification
@pytest.mark.parametrize(
    "new, stored, expect",
    [(1.0, 1.0, "PASS"), (1.0 + 5e-7, 1.0, "PASS"), (1.0 + 1e-5, 1.0, "CLOSE"), (1.0 + 2e-3, 1.0, "FAIL"), (float("nan"), 1.0, "FAIL"), (-2.4738 * (1 + 1e-7), -2.4738, "PASS")],
)
def test_control_class(new, stored, expect):
    assert T.control_class(new, stored) == expect


def test_control_class_with_an_absolute_floor_for_a_stored_zero():
    assert T.control_class(1e-12, 0.0) == "PASS"
    assert T.control_class(1e-3, 0.0) == "FAIL"


def test_control_class_uses_the_given_rounding_of_the_stored_number():
    # a stored 4-digit number is compared to its own rounding step, not at 1e-6
    assert T.control_class(0.95684, 0.9568, abs_tol=6e-5) == "PASS"
    assert T.control_class(0.9569, 0.9568, abs_tol=6e-5) == "CLOSE"
    assert T.control_class(0.9600, 0.9568, abs_tol=6e-5) == "FAIL"


# ---------------------------------------------------------------------------------------------- BeamDyn readers
def test_tip_twist_lin_is_noload_plus_100_times_the_rotation_increment():
    case = {"noload": {"tip_twist_deg": -0.2}, "rot": {"tip_twist_deg": -0.21}}
    assert T.lin(case, "tip_twist_deg") == pytest.approx(-0.2 + 100 * (-0.01))


def test_s7_band_ratio_masks_02_to_085_of_the_tip_height_and_skips_non_finite():
    z = np.linspace(10.0, 100.0, 10)
    ref = np.ones(10)
    th = np.where((z >= 0.2 * 100) & (z <= 0.85 * 100), 2.0, 50.0)
    th[3] = np.nan
    assert T.s7_band_ratio(z, th, ref) == pytest.approx(2.0)


def test_fit_line_returns_slope_then_intercept():
    lev = np.array([0.0, 1.0, 2.0])
    b, a = T.fit_line(lev, 3.0 - 0.5 * lev)
    assert (b, a) == (pytest.approx(-0.5), pytest.approx(3.0))


def test_axis_rows_are_the_l7n_report_definition_on_a_linear_twist_profile():
    z = np.linspace(0, 117, 801)
    tw_f, tw_m, tw_e = 0.002 * z, 0.01 * z, 0.03 * z
    rows = T.axis_rows(z, tw_f, tw_m, tw_e, (40, 100))
    assert rows[0] == pytest.approx([-0.2, 100.0, 3.0])


# ---------------------------------------------------------------------------------------------- couplings and metrics
def test_coupling_columns_are_k16_k26_k34_k35():
    K = np.zeros((1, 6, 6))
    K[0, 0, 5] = 1.0
    K[0, 1, 5] = 2.0
    K[0, 2, 3] = 3.0
    K[0, 2, 4] = 4.0
    c = T.couplings({"eta": np.array([0.5]), "K": K, "M": np.zeros((1, 6, 6))})
    assert (c["k16"][0], c["k26"][0], c["K34"][0], c["K35"][0]) == (1.0, 2.0, 3.0, 4.0)


def test_shear_free_metrics_of_a_diagonal_section_are_its_diagonals():
    K = np.diag([3.0, 4.0, 9.0, 5.0, 8.0, 7.0])
    m = T.shear_free(K)
    assert (m["EA"], m["GJ"], m["EI_min"], m["EI_max"]) == (pytest.approx(9.0), pytest.approx(7.0), pytest.approx(5.0), pytest.approx(8.0))


# ---------------------------------------------------------------------------------------------- the stored style-2 controls
def test_control_d18_shell_over_style2_band_means_are_the_t78_numbers():
    need(SHELL, SEC / "sonata_yaml.json")
    rep = T.pair_report(T.load_table(SHELL), T.load_table(SEC / "sonata_yaml.json"))
    m = rep["bands"]["0.20-0.85"]["all"]
    # odd/tasks/l5-causal-study.md B1: EI_flap 1.096, EI_edge 1.095, GJ 0.951, EA 1.076 (printed to 3 digits)
    assert (m["EI_flap"], m["EI_edge"], m["GJ"], m["EA"]) == pytest.approx((1.096, 1.095, 0.951, 1.076), abs=1.5e-3)


def test_control_d18_deck_ratios_are_the_stored_ones():
    need(SHELL, SEC / "sonata_yaml.json", DECK)
    sh, s2, dk = T.load_table(SHELL), T.load_table(SEC / "sonata_yaml.json"), T.load_table(DECK)
    m = T.pair_report(s2, dk)["bands"]["0.20-0.85"]["all"]
    assert (m["EA"], m["EI_edge"], m["EI_flap"], m["GJ"]) == pytest.approx((0.989, 0.872, 0.956, 0.951), abs=1.5e-3)  # SONATA / deck, causal study B1
    m = T.pair_report(sh, dk)["bands"]["0.20-0.85"]["all"]
    assert (m["EA"], m["EI_edge"], m["EI_flap"], m["GJ"]) == pytest.approx((1.064, 0.953, 1.044, 0.901), abs=1.5e-3)  # shell / deck


def test_control_d18_t79_arbiter_reads_the_stored_headline():
    need(SHELL, SEC / "sonata_yaml.json", DECK, CLT)
    clt = json.loads(CLT.read_text())
    got = {n: T.clt_report(T.load_table(p), clt)["bands"]["0.20-0.85"] for n, p in (("shell", SHELL), ("sonata", SEC / "sonata_yaml.json"), ("deck", DECK))}
    # logs/l5_twoway/t79/RESULT.md section 5, band 0.2-0.85, model / CLT: edge, flap, gj
    assert (got["shell"]["edge"], got["shell"]["flap"], got["shell"]["gj"]) == pytest.approx((0.987, 0.996, 0.950), abs=1.5e-3)
    assert (got["sonata"]["edge"], got["sonata"]["flap"], got["sonata"]["gj"]) == pytest.approx((0.903, 0.914, 1.010), abs=1.5e-3)
    assert (got["deck"]["edge"], got["deck"]["flap"], got["deck"]["gj"]) == pytest.approx((1.043, 0.954, 1.062), abs=1.5e-3)


def test_control_d21_tip_twists_are_the_stored_l117_numbers():
    need(BDMAIN, REPO / "logs/l3v2/p7n71/bd_main_noadh.json")
    rows = T.d21_rows(json.loads(BDMAIN.read_text()), json.loads((REPO / "logs/l3v2/p7n71/bd_main_noadh.json").read_text()))
    t = {r["variant"]: r["twist_deg"] for r in rows}
    assert t["deck"] == pytest.approx(-2.4738, abs=6e-5)
    assert t["son_full"] == pytest.approx(-2.9722, abs=6e-5)
    assert t["son_diag"] == pytest.approx(-2.4685, abs=6e-5)
    assert t["deck_sonSC"] == pytest.approx(-2.7552, abs=6e-5)
    assert t["noadh_full"] == pytest.approx(-6.3044, abs=6e-5)


def test_control_d23_bd_axis_rows_are_the_stored_ones():
    need(BDCOMP, AXIS)
    rows = T.d23_bd_rows(json.loads(BDCOMP.read_text()))
    stored = json.loads(AXIS.read_text())
    for vn in ("deck", "son_full", "son_diag"):
        assert np.allclose(rows[vn], stored[f"BD {vn}"], rtol=1e-9, atol=1e-12)


def test_control_d24_t73_table_is_the_stored_report_byte_for_byte():
    need(T.TRACKED_DECK / "IEA-15-240-RWT_BeamDyn.dat", Q73 / "report_table.txt", Q73 / "shell_comp_N15.json", Q73 / "res/t1_base.json", SEC / "sonata_yaml.json")
    stored = (Q73 / "report_table.txt").read_text()
    eta = np.asarray(json.loads((SEC / "sonata_yaml.json").read_text())["eta"])
    K = np.asarray(json.loads((SEC / "sonata_yaml.json").read_text())["K"])
    lines = T.t73_table(eta, K)
    assert "\n".join(lines).strip() == stored.strip()


def test_control_d23_recon_of_the_stored_style2_table_is_within_the_t72_validation_of_the_bd_response(monkeypatch):
    need(AXIS, SEC / "sonata_yaml.json")
    deck = REPO / "tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
    if not (deck / "IEA-15-240-RWT_BeamDyn.dat").exists():
        pytest.skip("tracked OpenFAST deck absent")
    monkeypatch.setenv("IEA15_DECK_DIR", str(deck))
    rec = T.recon_df(T.load_table(SEC / "sonata_yaml.json"), (55, 70, 85, 100))
    bd = np.asarray(json.loads(AXIS.read_text())["BD son_full"])[:, 0]
    # l7p_recon validate prints recon - BD <= 0.009 m at every z of the five
    assert np.abs(np.asarray(rec) - bd[1:]).max() <= 0.009


# ---------------------------------------------------------------------------------------------- tables behind the station directories
def _station(root, eta, K, M):
    d = Path(root) / f"eta_{eta:.6f}"
    d.mkdir(parents=True)
    rows = lambda A: ["\t " + " \t ".join(f"{v:.16e}" for v in r) for r in A]  # noqa: E731
    (d / "IEA-15-240-RWT_BeamDyn_Blade.dat").write_text("\n".join(["header", "DISTRIBUTED PROPERTIES", f"\t {eta:.6f} ", *rows(K), "", *rows(M), ""]) + "\n")


def test_gate_tables_accepts_directories_that_build_the_stored_table_and_refuses_a_perturbed_one(tmp_path):
    etas = [0.0, 0.5, 1.0]
    Ks = [np.diag([3.0, 4.0, 9.0, 5.0, 8.0, 7.0]) * (1 + e) for e in etas]
    Ms = [np.eye(6) * (1 + e) for e in etas]
    for e, K, M in zip(etas, Ks, Ms, strict=True):
        _station(tmp_path / "d", e, K, M)
    table = {"eta": etas, "K": [k.tolist() for k in Ks], "M": [m.tolist() for m in Ms]}
    ok = T.gate_tables(tmp_path / "d", table)
    assert ok["ok"] and ok["max_rel_K"] <= 1e-9
    bad = {**table, "K": [(np.asarray(k) * (1 + 1e-6)).tolist() for k in table["K"]]}
    assert not T.gate_tables(tmp_path / "d", bad)["ok"]


def test_install_points_the_l7n_bd_module_at_the_given_directories(tmp_path):
    import l7n_bd as N

    old = (N.SONATA_DIR, N.NOADH_DIR)
    try:
        T.install(tmp_path / "b", tmp_path / "n")
        assert (N.SONATA_DIR, N.NOADH_DIR) == (tmp_path / "b", tmp_path / "n")
    finally:
        N.SONATA_DIR, N.NOADH_DIR = old


# ---------------------------------------------------------------------------------------------- never overwrite
def test_write_new_refuses_an_existing_file(tmp_path):
    p = tmp_path / "x.json"
    T.write_new(p, "a")
    with pytest.raises(FileExistsError):
        T.write_new(p, "b")
    assert p.read_text() == "a"


# ---------------------------------------------------------------------------------------------- the BeamDyn control gate (read before any style-0 job is submitted)
def test_compare_cases_is_zero_for_equal_outputs_and_names_a_moved_value():
    a = {"deck": {"rot": {"tip_flap_m": 1.0, "tip_edge_m": 2.0, "tip_twist_deg": -3.0}}}
    assert T.compare_cases(a, a)["class"] == "PASS"
    b = {"deck": {"rot": {"tip_flap_m": 1.0, "tip_edge_m": 2.0, "tip_twist_deg": -3.0 * (1 + 1e-4)}}}
    c = T.compare_cases(b, a)
    assert c["class"] == "CLOSE" and c["max_rel"] == pytest.approx(1e-4)
    d = {"deck": {"rot": {"tip_flap_m": 1.1, "tip_edge_m": 2.0, "tip_twist_deg": -3.0}}}
    assert T.compare_cases(d, a)["class"] == "FAIL"


def test_compare_cases_with_nothing_in_common_fails_instead_of_passing_vacuously():
    assert T.compare_cases({"x": {"rot": {"tip_flap_m": 1, "tip_edge_m": 1, "tip_twist_deg": 1}}}, {"y": {}})["class"] == "FAIL"


def test_bd_control_of_the_stored_outputs_against_themselves_passes():
    need(BDMAIN, BDCOMP, AXIS, REPO / "logs/l3v2/p7n71/bd_main_noadh.json")
    r = T.bd_controls(json.loads(BDMAIN.read_text()), json.loads(BDCOMP.read_text()))
    assert r["main"]["class"] == "PASS" and r["comp"]["deck"]["class"] == "PASS"


def _s7_out(bd_ratio: dict, one_ratio: dict) -> dict:
    z = np.linspace(10.0, 117.0, 32)
    ref = 0.01 * z
    mk = lambda r: {"theta_about_tangent_deg": (r * ref).tolist()}  # noqa: E731
    return {"variants": {vn: {**mk(r), "z_ring": z.tolist(), "nonlinearity_td": 0.0} for vn, r in bd_ratio.items()},
            "oneD": {"deck_K66": mk(1.0), **{k: mk(r) for k, r in one_ratio.items()}}}


def test_s7_control_reads_the_numbers_l133_prints_and_classes_each():
    out = _s7_out({"deck": 0.9568, "son_full": 1.0066, "noadh_full": 1.2203}, {"sonata_K66": 1.054, "noadh_K66": 1.244})
    c = T.s7_control(out)
    assert {k: v["class"] for k, v in c.items()} == {"bd/deck": "PASS", "bd/son_full": "PASS", "bd/noadh_full": "PASS", "oneD/sonata_K66": "PASS", "oneD/noadh_K66": "PASS"}
    moved = T.s7_control(_s7_out({"deck": 0.9568, "son_full": 1.0200, "noadh_full": 1.2203}, {"sonata_K66": 1.054, "noadh_K66": 1.244}))
    assert moved["bd/son_full"]["class"] == "FAIL" and moved["bd/deck"]["class"] == "PASS"


def test_te_open_ratio_reads_the_a_teopen_variant_not_the_open_section_part():
    c = {"a": {"gj": 10.0, "gj_closed": 9.0, "gj_open": 1.0}, "a_teopen": {"gj": 4.0}}
    r = T.clt_te(c)
    assert r["gj"] == 10.0 and r["gj_teopen"] == 4.0 and r["teopen_over_primary"] == pytest.approx(0.4)
    assert r["gj_open_section_part"] == 1.0 and r["gj_closed_part"] == 9.0


def test_te_open_ratio_of_the_stored_t79_stations():
    need(CLT)
    clt = json.loads(CLT.read_text())
    j = clt["etas"].index(0.5)
    assert T.clt_te(clt["clt"][j])["teopen_over_primary"] == pytest.approx(0.4733, abs=5e-4)  # T79 RESULT: 0.49 band mean 0.25-0.65 (0.47 at 0.50)


def test_coupling_summary_is_rms_of_the_difference_over_the_rms_of_the_reference_in_the_band():
    eta = np.array([0.1, 0.3, 0.5, 0.9])
    ref = np.array([100.0, 3.0, 4.0, 100.0])
    a = np.array([0.0, 3.0, 4.0, 0.0])
    b = np.array([0.0, 6.0, 8.0, 0.0])
    s = T.coupling_summary(eta, ref, a, b, 0.2, 0.85)
    assert s["a_minus_ref"] == pytest.approx(0.0) and s["b_minus_ref"] == pytest.approx(1.0) and s["b_minus_a"] == pytest.approx(1.0)
    assert s["n"] == 2
