"""sonata-style0-adoption T4 (tools/sonata_style0_t4.py): the L5 structure-side studies re-read on the adopted style-0 blade, beside the stored numbers.

Pure parts only (no BeamDyn, no OpenFAST, no SLURM).  The STORED OLD-blade products are the fixtures of the PRESERVE tests: every reader, run with the old blade / old table, must reproduce the
stored product of the study it re-reads (the login-node half of the old-blade control; the job half is the control run of each sbatch)."""

from __future__ import annotations

import copy
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import sonata_style0_t4 as S  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
T68 = REPO / "logs/l5_twoway/t68"
T75 = REPO / "logs/l5_twoway/t75"
T76 = REPO / "logs/l5_twoway/t76"
T79 = REPO / "logs/l5_twoway/t79"
T82 = REPO / "logs/l5_twoway/t82"
T84 = REPO / "logs/l5_twoway/t84"


def load(p):
    return json.loads(Path(p).read_text())


@pytest.fixture(scope="module")
def stored():
    return {"bd_old": load(T68 / "bd_t64.json"), "bd_t84": load(T84 / "bd_style0.json"), "rows": load(T68 / "bd_read.json")["rows"], "q0": load(T84 / "of_style0/q0_table.json"),
            "numbers": load(T84 / "result_numbers.json")}


# ------------------------------------------------------------------------------------------------------------
# D10
# ------------------------------------------------------------------------------------------------------------
def test_old_blade_terms_reproduce_the_stored_T68_terms(stored):
    t = S.d10_terms(stored["bd_old"], stored["rows"])
    assert t["flap"]["lin"] == pytest.approx(-1.1338, abs=5e-5) and t["flap"]["nl"] == pytest.approx(0.3314, abs=5e-5)
    assert t["edge"]["lin"] == pytest.approx(0.0658, abs=5e-5) and t["edge"]["nl"] == pytest.approx(0.0376, abs=5e-5)
    assert t["flap"]["lin_pct_q0"] == pytest.approx(-7.56, abs=5e-3)


def test_closure_against_the_corrected_q0_reproduces_T84_result_numbers(stored):
    t = S.d10_terms(stored["bd_t84"], stored["rows"])
    c = S.d10_closure(t, stored["q0"])
    for row in ("flap", "edge"):
        for k_new, k_old in (("clo", "clo_new_m"), ("gap", "gap_new_m"), ("q0_new", "q0_new")):
            assert c[row][k_new] == pytest.approx(stored["numbers"][row][k_old], rel=1e-12)
        assert abs(c[row]["sum_check"]) < 1e-12  # lin + nl + clo = gap, exactly


def test_closure_has_twist_rows_in_degrees_that_also_close(stored):
    c = S.d10_closure(S.d10_terms(stored["bd_t84"], stored["rows"]), stored["q0"])
    for k in ("twist_0.6", "twist_0.8", "twist_0.95"):
        assert abs(c[k]["sum_check"]) < 1e-12
    assert c["twist_0.95"]["q0_new"] == pytest.approx(stored["q0"]["table"]["twist_0.95/flex"]["richardson"]["q0_last"], rel=1e-12)


def test_field_factors_of_a_blade_over_itself_are_one(stored):
    f = S.field_factors(stored["bd_old"], stored["bd_old"], "t64")
    assert all(v["BDlin"] == 1.0 and v["BDnl"] == 1.0 for v in f.values())
    assert set(f) >= {"flap", "edge", "twist_0.6", "twist_0.8", "twist_0.95"}


def test_field_factors_of_T84_blade_over_old_are_the_inventory_D10_numbers(stored):
    f = S.field_factors(stored["bd_t84"], stored["bd_old"], "t64")
    assert f["flap"]["BDlin"] == pytest.approx(0.9476, abs=5e-4) and f["edge"]["BDlin"] == pytest.approx(0.9450, abs=5e-4)
    g = S.field_factors(stored["bd_t84"], stored["bd_old"], "t51")  # the other stored field (T52 / T53) is in the same run
    assert 0.9 < g["flap_0.95"]["BDlin"] < 1.0


def test_profile_diff_is_zero_for_the_same_run_and_positive_between_blades(stored):
    assert S.profile_diff(stored["bd_old"], stored["bd_old"])["max_rel"] == 0.0
    d = S.profile_diff(stored["bd_t84"], stored["bd_old"])
    assert d["max_rel"] > 1e-3 and d["where"]


def test_profile_diff_sees_a_single_perturbed_value(stored):
    b = copy.deepcopy(stored["bd_old"])
    b["cases"]["t64_all_nl"]["profile"]["flap"][-1] *= 1.0 + 1e-4
    d = S.profile_diff(b, stored["bd_old"])
    assert d["max_rel"] == pytest.approx(1e-4, rel=1e-2) and d["where"] == "t64_all_nl/flap"


def test_in_range_states_inside_or_outside_and_keeps_the_numbers():
    r = S.in_range(0.9476, 0.92, 0.96)
    assert r["inside"] is True and r["measured"] == 0.9476
    assert S.in_range(0.97, 0.92, 0.96)["inside"] is False
    assert S.in_range(0.92, 0.92, 0.96)["inside"] is True  # a value on a line counts as on the line


# ------------------------------------------------------------------------------------------------------------
# D15
# ------------------------------------------------------------------------------------------------------------
def test_variant_control_of_the_stored_T82_run_against_itself_passes():
    d = load(T82 / "bd_variants.json")
    c = S.variants_control(d, d)
    assert c["ok"] is True and c["max_rel"] == 0.0 and len(c["variants"]) == 15


def test_variant_control_fails_on_a_changed_variant():
    d = load(T82 / "bd_variants.json")
    b = copy.deepcopy(d)
    b["variants"]["O6"]["states"]["nl"]["profile"]["flap"][-1] *= 1.001
    c = S.variants_control(b, d)
    assert c["ok"] is False and c["where"].startswith("O6/nl/flap")


def test_variant_control_reports_a_failed_variant_as_not_reproduced():
    d = load(T82 / "bd_variants.json")
    b = copy.deepcopy(d)
    b["variants"]["R4"] = {"variant": "R4", "failed": "RuntimeError: x"}
    c = S.variants_control(b, d)
    assert c["ok"] is False and "R4" in c["failed"]


def test_table_shift_of_a_table_over_itself_is_zero_and_class_changes_are_empty():
    import l5tw_t82_disc as T82D

    t = T82D.build_table(load(T82 / "bd_variants.json"))
    s = S.table_shift(t, t)
    assert all(v["dF1_pct"] == 0.0 and v["dE1_pct"] == 0.0 and v["dW3_deg"] == 0.0 for v in s["rows"].values())
    assert s["class_changes"] == {} and s["sentence_same"] is True


def test_table_shift_reports_a_class_change():
    import l5tw_t82_disc as T82D

    t = T82D.build_table(load(T82 / "bd_variants.json"))
    u = copy.deepcopy(t)
    u["rows"]["O12"]["W3"] = "discretisation-limited"
    s = S.table_shift(u, t)
    assert s["class_changes"] == {"O12": {"W3": ["outside the 0.05 deg line, not discretisation-limited", "discretisation-limited"]}}
    assert s["sentence_same"] is False


# ------------------------------------------------------------------------------------------------------------
# D13
# ------------------------------------------------------------------------------------------------------------
def test_T76_report_with_the_old_blade_reproduces_the_stored_report():
    shell, bd = load(T76 / "shell_m5.json"), load(T76 / "bd_m5.json")
    new = S.d13_report(shell, bd, S.OLD_BLADE)
    old = load(T76 / "report_m5.json")
    cmp = S.compare_flat({k: new[k] for k in new if k != "sensitivity"}, {k: old[k] for k in new if k != "sensitivity"})
    assert cmp["max_rel"] <= 1e-12 and not cmp["missing"], cmp


def test_T76_report_with_the_adopted_blade_has_a_smaller_section_ratio_gap():
    shell, bd = load(T76 / "shell_m5.json"), load(T76 / "bd_m5.json")
    old = S.d13_report(shell, bd, S.OLD_BLADE)["section_ratio"]
    new = S.d13_report(shell, bd, S.ADOPTED_BLADE)["section_ratio"]
    assert new["band_mean_shell_over_sonata"] < old["band_mean_shell_over_sonata"]  # a stiffer SONATA blade is closer to the shell
    assert new["band_mean_shell_over_sonata"] > 1.0


def test_flap_ratio_rescaling_arithmetic():
    # shell / BD - 1 = -7.61 % with the BD tip scaled by 0.9476 -> shell / BD' - 1
    assert S.rescaled_ratio_pct(-7.61, 0.9476) == pytest.approx(100 * (0.9239 / 0.9476 - 1), abs=1e-9)
    assert S.rescaled_ratio_pct(0.0, 1.0) == 0.0


# ------------------------------------------------------------------------------------------------------------
# D14
# ------------------------------------------------------------------------------------------------------------
def test_T79_doc_with_the_old_table_is_the_stored_doc():
    stored_doc = load(T79 / "clt_stations.json")
    doc = S.d14_doc(stored_doc, S.OLD_TABLE, interpolated=[0.55])
    assert doc["tables"]["sonata"] == stored_doc["tables"]["sonata"] or S.compare_flat(doc["tables"]["sonata"], stored_doc["tables"]["sonata"])["max_rel"] <= 1e-12
    assert doc["clt"] == stored_doc["clt"] and doc["etas"] == stored_doc["etas"] and doc["yaml_mass"] == stored_doc["yaml_mass"]
    assert doc["tables"]["deck"] == stored_doc["tables"]["deck"] and doc["tables"]["shell"] == stored_doc["tables"]["shell"]


def test_T79_markdown_with_the_old_table_is_the_stored_tables_md():
    stored_doc = load(T79 / "clt_stations.json")
    md = S.d14_markdown(S.d14_doc(stored_doc, S.OLD_TABLE, interpolated=[0.55]))
    assert md == (T79 / "tables.md").read_text()


def test_T79_eb_tips_with_the_old_table_are_the_stored_ones():
    e = S.d14_eb(S.OLD_TABLE)
    s = load(T79 / "eb_reproduction.json")["diagonal_entries"]
    for k in ("flap_shell_vs_sonata_pct", "edge_shell_vs_sonata_pct", "flap_deck_vs_sonata_pct"):
        assert e[k] == pytest.approx(s[k], rel=1e-12)


def test_T79_eb_tips_with_the_adopted_table_move_toward_zero():
    old, new = S.d14_eb(S.OLD_TABLE), S.d14_eb(S.ADOPTED_TABLE)
    assert abs(new["flap_shell_vs_sonata_pct"]) < abs(old["flap_shell_vs_sonata_pct"])


def test_band_ratios_of_a_table_over_itself_are_one():
    doc = S.d14_doc(load(T79 / "clt_stations.json"), S.OLD_TABLE, interpolated=[0.55])
    r = S.band_ratios(doc, doc, lo=0.25, hi=0.65)
    assert all(v == pytest.approx(1.0, abs=1e-12) for v in r.values()) and set(r) == {"edge", "flap", "gj", "ea", "mass"}


# ------------------------------------------------------------------------------------------------------------
# D12 and the couplings
# ------------------------------------------------------------------------------------------------------------
def test_no_calibrated_f_exists_in_the_stored_T75_products():
    r = S.d12_stored_calibration(T75)
    assert r["found"] is False and r["scanned"], r


def test_d12_finds_a_calibration_when_a_stored_file_has_one(tmp_path):
    (tmp_path / "x.json").write_text(json.dumps({"ei": {"diag": {"f": 1.07, "calibration": {"converged": True, "f": 1.07}}}}))
    r = S.d12_stored_calibration(tmp_path)
    assert r["found"] is True and r["values"] == [{"file": "x.json", "path": "ei/diag/calibration/f", "f": 1.07}]


def test_d12_secant_start_is_the_ratio_of_the_linear_tip_flap_to_the_shell_tip_flap(stored):
    a = S.d12_arith(stored["rows"], S.d10_terms(stored["bd_old"], stored["rows"])["flap"]["BDlin"], S.d10_terms(stored["bd_t84"], stored["rows"])["flap"]["BDlin"])
    assert a["f_start_old"] == pytest.approx(15.2532 / 14.1194, abs=1e-4)
    assert a["f_start_new"] == pytest.approx(14.4540 / 14.1194, abs=1e-4)
    assert a["f_effective_tip"] == pytest.approx(15.2532 / 14.4540, abs=1e-4)
    assert a["share_of_needed_swap"] == pytest.approx((a["f_effective_tip"] - 1) / (a["f_start_old"] - 1), abs=1e-12)


def test_couplings_of_a_table_over_itself_are_one_and_named():
    t = load(S.OLD_TABLE)
    r = S.couplings_ratio(t, t, lo=0.25, hi=0.65)
    assert r["band"]["K[0,5]"] == pytest.approx(1.0) and set(r["band"]) >= {"K[0,5]", "K[1,5]", "K[2,3]", "K[2,4]", "K[3,4]"}
    assert len(r["stations"]) == 9  # 0.25 .. 0.65 step 0.05


def test_diagonal_ratios_of_the_adopted_table_over_the_old_are_the_style_ratios():
    r = S.diagonal_ratios(load(S.ADOPTED_TABLE), load(S.OLD_TABLE), lo=0.25, hi=0.65)
    # T84 RESULT section 1: EA 1.085, EI_edge 1.054, EI_flap 1.081, GJ 1.014 (0.25-0.65)
    assert r["EA"] == pytest.approx(1.085, abs=1e-3) and r["EI_edge"] == pytest.approx(1.054, abs=1e-3)
    assert r["EI_flap"] == pytest.approx(1.081, abs=1e-3) and r["GJ"] == pytest.approx(1.014, abs=1e-3)


# ------------------------------------------------------------------------------------------------------------
# generic reads
# ------------------------------------------------------------------------------------------------------------
def test_compare_flat_equal_different_and_missing():
    a = {"x": 1.0, "y": {"z": [1.0, 2.0]}, "s": "t"}
    assert S.compare_flat(a, copy.deepcopy(a)) == {"max_rel": 0.0, "where": "", "n": 3, "missing": []}
    b = {"x": 1.0, "y": {"z": [1.0, 2.2]}, "s": "t"}
    c = S.compare_flat(b, a)
    assert c["max_rel"] == pytest.approx(0.1) and c["where"] == "y/z/1"
    assert S.compare_flat({"x": 1.0}, {"x": 1.0, "q": 2.0})["missing"] == ["q"]


def test_compare_flat_skips_listed_prefixes():
    a, b = {"keep": 1.0, "elapsed_s": 3.0}, {"keep": 1.0, "elapsed_s": 99.0}
    assert S.compare_flat(a, b, skip=("elapsed_s",))["max_rel"] == 0.0
    assert S.compare_flat(a, b)["max_rel"] > 0.5


def test_sha256_of_a_file(tmp_path):
    p = tmp_path / "f"
    p.write_bytes(b"abc")
    assert S.sha256_file(p) == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"


def test_the_blade_files_named_by_the_task_exist_and_differ():
    shas = {k: S.sha256_file(p) for k, p in (("old", S.OLD_BLADE), ("t84", S.T84_BLADE), ("adopted", S.ADOPTED_BLADE))}
    assert len(set(shas.values())) == 3
    assert shas["old"].startswith("7fd81ce35295") and shas["t84"].startswith("cb24f9449ef2") and shas["adopted"].startswith("1891864880f0")


def test_every_item_of_the_task_has_a_command():
    assert {"d10-read", "d15-run", "d15-read", "d13-run", "d13-read", "d14", "d12", "couplings"} <= set(S.COMMANDS)


def test_rel_diff_is_relative_to_the_reference():
    assert S.rel_diff(1.1, 1.0) == pytest.approx(0.1) and S.rel_diff(0.9, 1.0) == pytest.approx(-0.1)


# ------------------------------------------------------------------------------------------------------------
# item 6: the cross-applications (C04 OpenFAST run.out, C10 T5f cross json, C11 T2 gate json)
# ------------------------------------------------------------------------------------------------------------
def _runout(path, rows, header="Generated by OpenFAST on 2026-12-06"):
    text = f"{header}\n\nTime\tA\tB\n(s)\t(-)\t(-)\n" + "\n".join("\t".join(f"{v:.6e}" for v in r) for r in rows) + "\n"
    Path(path).write_text(text)


def test_runout_control_ignores_the_header_and_accepts_identical_data(tmp_path):
    rows = [[0.0, 1.0, 2.0], [0.01, 1.5, 2.5]]
    _runout(tmp_path / "a.out", rows, "Generated on 2026-12-06")
    _runout(tmp_path / "b.out", rows, "Generated on 2026-12-21")
    c = S.runout_control(tmp_path / "a.out", tmp_path / "b.out")
    assert c == {"identical": True, "n_lines": 2, "n_lines_stored": 2, "max_rel": 0.0, "where": ""}


def test_runout_control_reports_a_changed_data_value_and_its_position(tmp_path):
    _runout(tmp_path / "a.out", [[0.0, 1.0, 2.0], [0.01, 1.5, 2.5]])
    _runout(tmp_path / "b.out", [[0.0, 1.0, 2.0], [0.01, 1.5, 2.75]])
    c = S.runout_control(tmp_path / "b.out", tmp_path / "a.out")  # new = b, stored = a: relative to the stored value
    assert c["identical"] is False and c["max_rel"] == pytest.approx(0.1, rel=1e-6) and c["where"] == "line 2 column 2"


def test_runout_control_refuses_a_different_number_of_data_lines(tmp_path):
    _runout(tmp_path / "a.out", [[0.0, 1.0, 2.0]])
    _runout(tmp_path / "b.out", [[0.0, 1.0, 2.0], [0.01, 1.5, 2.5]])
    c = S.runout_control(tmp_path / "a.out", tmp_path / "b.out")
    assert c["identical"] is False and c["n_lines"] == 1 and c["n_lines_stored"] == 2


def test_cross_compare_of_the_stored_T5f_cross_with_itself_is_clean():
    d = load(REPO / "logs/l5_twoway/t5f/cross_n20.json")
    c = S.cross_compare(d, d)
    assert c["bd"]["max_rel"] == 0.0 and c["shell"]["max_rel"] == 0.0 and c["ok_bd"] is True
    assert c["bd"]["n"] > 50 and c["shell"]["n"] > 20


def test_cross_compare_sees_a_changed_beamdyn_leaf():
    d = load(REPO / "logs/l5_twoway/t5f/cross_n20.json")
    e = copy.deepcopy(d)
    e["bd"]["up4_ours_nl"]["tip_flap"] *= 1.01
    c = S.cross_compare(e, d)
    assert c["ok_bd"] is False and c["bd"]["where"] == "up4_ours_nl/tip_flap" and c["shell"]["max_rel"] == 0.0


def test_cross_table_ratios_are_shell_over_beamdyn_minus_one():
    d = load(REPO / "logs/l5_twoway/t5f/cross_n20.json")
    t = S.cross_table(d)
    shell, bd = d["shell"]["cone-4_ours"]["tip_flap"], d["bd"]["up4_ours_nl"]["tip_flap"]
    assert t["ours"]["nl"]["tip_flap"]["ratio_pct"] == pytest.approx(100 * (shell / bd - 1), rel=1e-12)
    assert set(t) == {"ours", "ad"} and set(t["ours"]) == {"nl", "lin"}


def test_cross_factors_of_a_cross_over_itself_are_one():
    d = load(REPO / "logs/l5_twoway/t5f/cross_n20.json")
    f = S.cross_factors(d, d)
    assert all(v == 1.0 for case in f.values() for v in case.values()) and "up4_ours_nl" in f


def test_t2_gate_compare_of_the_stored_pair_is_clean_and_names_the_sonata_leaves():
    run, bd = load(REPO / "logs/l5_twoway/t2/run/t2_N20_base.json"), load(REPO / "logs/l5_twoway/t2/run/t2_N20_base_bd.json")
    c = S.t2_compare(run, bd, run, bd)
    assert c["run"]["max_rel"] == 0.0 and c["bd_deck"]["max_rel"] == 0.0 and c["bd_sonata"]["max_rel"] == 0.0 and c["bd_sonata"]["n"] > 10


def test_drop_key_removes_a_key_at_every_depth_and_leaves_the_input_alone():
    d = {"a": {"sha256": {"f": "x"}, "b": 1.0}, "c": [{"sha256": "y", "d": 2.0}], "sha256": "z"}
    assert S.drop_key(d, "sha256") == {"a": {"b": 1.0}, "c": [{"d": 2.0}]}
    assert "sha256" in d and "sha256" in d["a"]


def test_c04_decks_old_copy_is_the_source_and_adopted_differs_only_in_the_blade(tmp_path):
    import l5tw_t84_of as OF

    src = tmp_path / "t5d" / "of_flex"
    src.mkdir(parents=True)
    for f in OF.INPUTS:
        (src / f).write_text(f"content of {f}\n")
    (src.parent / "common").mkdir()
    (src.parent / "common" / "InflowFile.dat").write_text("wind\n")
    blade = tmp_path / "adopted_blade.dat"
    blade.write_text("another blade\n")
    rep = S.c04_decks(src, tmp_path / "root", blade)
    assert rep["ok"] is True and rep["old"]["differing"] == [] and rep["adopted"]["differing"] == [OF.BLADE]
    for tag in ("old", "adopted"):
        assert (tmp_path / "root" / tag / "common" / "InflowFile.dat").read_text() == "wind\n"  # `../common` resolves from the deck directory
    assert (tmp_path / "root" / "adopted" / "flex" / OF.BLADE).read_text() == "another blade\n"
    with pytest.raises(FileExistsError):
        S.c04_decks(src, tmp_path / "root", blade)


# ------------------------------------------------------------------------------------------------------------
# C04 control read by channel name (the stored run is a login-node run of 2026-12-06 with 1786 channels; the T3 run it must agree with has 1436)
# ------------------------------------------------------------------------------------------------------------
def _runout_named(path, names, rows):
    text = "Generated by OpenFAST\n\n" + "\t".join(names) + "\n" + "\t".join("(-)" for _ in names) + "\n" + "\n".join("\t".join(f"{v:.6e}" for v in r) for r in rows) + "\n"
    Path(path).write_text(text)


def test_runout_common_matches_channels_by_name_and_counts_the_extra_ones(tmp_path):
    _runout_named(tmp_path / "ref.out", ["Time", "A", "B"], [[0.0, 1.0, 2.0], [0.01, 1.5, 2.5]])
    _runout_named(tmp_path / "new.out", ["Time", "X", "B", "A"], [[0.0, 9.0, 2.0, 1.0], [0.01, 9.0, 2.5, 1.5]])
    c = S.runout_common(tmp_path / "new.out", tmp_path / "ref.out")
    assert c["identical"] is True and c["n_common"] == 3 and c["only_new"] == 1 and c["only_ref"] == 0
    assert c["n_tokens"] == 6 and c["n_differing"] == 0 and c["max_scaled"] == 0.0 and c["where"] == ""


def test_runout_common_scales_a_difference_by_the_range_of_the_channel_not_by_the_value(tmp_path):
    # the stored value of B at row 1 is exactly 0: a relative difference there is infinite, the range-scaled one is not
    _runout_named(tmp_path / "ref.out", ["Time", "B"], [[0.0, 0.0], [0.01, 2.0]])
    _runout_named(tmp_path / "new.out", ["Time", "B"], [[0.0, 1.0e-3], [0.01, 2.0]])
    c = S.runout_common(tmp_path / "new.out", tmp_path / "ref.out")
    assert c["identical"] is False and c["n_differing"] == 1 and c["where"] == "B"
    assert c["max_scaled"] == pytest.approx(1.0e-3 / 2.0, rel=1e-6)


def test_runout_common_refuses_a_different_number_of_rows_and_a_channel_that_is_constant_zero_but_moves(tmp_path):
    _runout_named(tmp_path / "ref.out", ["Time", "B"], [[0.0, 0.0]])
    _runout_named(tmp_path / "new.out", ["Time", "B"], [[0.0, 0.0], [0.01, 0.0]])
    assert S.runout_common(tmp_path / "new.out", tmp_path / "ref.out")["identical"] is False
    _runout_named(tmp_path / "new.out", ["Time", "B"], [[0.0, 5.0]])
    c = S.runout_common(tmp_path / "new.out", tmp_path / "ref.out")
    assert c["identical"] is False and c["max_scaled"] == float("inf") and c["where"] == "B"


def test_profile_shift_is_scaled_by_the_range_of_the_reference_profile():
    assert S.profile_shift([1.0, 2.0, 4.0], [1.0, 2.0, 4.0]) == 0.0
    assert S.profile_shift([0.0, 2.0, 4.4], [0.0, 2.0, 4.0]) == pytest.approx(0.1)
    assert S.profile_shift([1e-9, 2.0], [0.0, 2.0]) == pytest.approx(0.5e-9)  # a zero reference entry does not blow the figure up


# ------------------------------------------------------------------------------------------------------------
# the pre-set expectations of the README (section 2), checked mechanically on the stored products of this unit
# ------------------------------------------------------------------------------------------------------------
T4_LOGS = REPO / "logs/sonata_style0/t4"


@pytest.mark.skipif(not (T4_LOGS / "d10/d10.json").exists(), reason="the products of this unit are not on disk")
def test_expectations_cover_every_item_and_report_inside_and_outside():
    ex = {e["id"]: e for e in S.check_expectations(T4_LOGS)}
    assert {i.split(".")[0] for i in ex} >= {"1a", "1b", "1c", "2a", "2b", "2c", "2d", "3a", "3b", "3c", "3d", "4a", "4b", "4c", "4d", "5a", "5b", "6a", "6b"}
    assert ex["1b.range"]["inside"] is True and ex["1b.order"]["inside"] is False  # 0.9476 is in [0.925, 1], but edge 0.9450 < flap 0.9476 contradicts the stated ordering
    assert ex["3d.centrifugal"]["inside"] is False  # +0.197 pp against the stored +0.526 pp +- 0.3
    assert ex["4c.edge"]["inside"] is False and ex["4c.flap"]["inside"] is True
    assert ex["2c.F1_E1"]["inside"] is True and ex["2c.W3"]["inside"] is True
    for e in ex.values():
        assert set(e) >= {"id", "text", "measured", "inside", "source"}


def test_expectations_has_a_command():
    assert "expectations" in S.COMMANDS


def test_runout_common_can_be_restricted_to_named_channels(tmp_path):
    _runout_named(tmp_path / "ref.out", ["Time", "A", "Noise"], [[0.0, 1.0, 1e-9], [0.01, 2.0, 2e-9]])
    _runout_named(tmp_path / "new.out", ["Time", "A", "Noise"], [[0.0, 1.0, 5e-9], [0.01, 2.0, 1e-9]])
    assert S.runout_common(tmp_path / "new.out", tmp_path / "ref.out")["identical"] is False
    c = S.runout_common(tmp_path / "new.out", tmp_path / "ref.out", only=("Time", "A"))
    assert c["identical"] is True and c["n_common"] == 2 and c["only_new"] == 1 and c["n_tokens"] == 4
