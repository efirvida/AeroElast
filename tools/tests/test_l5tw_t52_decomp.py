"""L5 two-way T52 H-E1a: ``tools/l5tw_t52_decomp.py`` (telescoping decomposition of the tip-edge gap, closure residual, reading, CLI on synthetic files)."""

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t52_decomp as K  # noqa: E402

# O ours coupled, S shell static, B BeamDyn nl (our loads), A BeamDyn nl (AeroDyn loads), P OpenFAST profile read, T OpenFAST tip node, Q reference
V = dict(O=-1.40, S=-1.41, B=-1.50, A=-1.45, P=-1.52, T=-1.53, Q=-1.55)


def test_telescope_terms_are_signed_differences_and_sum_to_the_gap_exactly():
    d = K.telescope(**V)
    assert d["gap"] == pytest.approx(0.15, abs=1e-15)
    t = d["terms_m"]
    assert t["t0_coupled_vs_static"] == pytest.approx(0.01)
    assert t["t1_structure"] == pytest.approx(0.09)
    assert t["t2_loads"] == pytest.approx(-0.05)
    assert t["t3_static_vs_openfast_profile"] == pytest.approx(0.07)
    assert t["t4_read_definition"] == pytest.approx(0.01)
    assert t["t5_dt_vs_q0"] == pytest.approx(0.02)
    assert sum(t.values()) == pytest.approx(d["gap"], abs=1e-14)
    assert d["arithmetic_check_m"] == pytest.approx(0.0, abs=1e-14)


def test_closure_residual_is_everything_that_is_neither_structure_nor_loads():
    d = K.telescope(**V)
    assert d["closure_residual_m"] == pytest.approx(0.01 + 0.07 + 0.01 + 0.02)
    assert d["closure_residual_m"] + d["terms_m"]["t1_structure"] + d["terms_m"]["t2_loads"] == pytest.approx(d["gap"])


def test_percent_of_the_reference_magnitude_not_of_the_gap():
    d = K.telescope(**V)
    assert d["gap_pct_of_ref"] == pytest.approx(0.15 / 1.55 * 100)
    assert d["terms_pct_of_ref"]["t1_structure"] == pytest.approx(0.09 / 1.55 * 100)
    assert d["closure_residual_pct_of_ref"] == pytest.approx(0.11 / 1.55 * 100)


def test_user_three_term_form_has_zero_residual_by_construction():
    u = K.telescope(**V)["user_form_m"]
    assert u["structure"] == pytest.approx(0.10)  # t0 + t1 = O - B
    assert u["loads"] == pytest.approx(0.05)  # t2 + t3 + t4 + t5 = B - Q
    assert u["residual"] == pytest.approx(0.0, abs=1e-14)


def test_reading_is_bookkeeping_at_or_below_one_percent_of_the_reference_and_unexplained_above():
    assert K.closure_reading(0.0155, -1.56) == "bookkeeping"
    assert K.closure_reading(-0.0155, -1.56) == "bookkeeping"  # sign-free
    assert K.closure_reading(0.01 * 1.56, -1.56).startswith("bookkeeping")  # exactly 1 % of the reference is the boundary, inclusive
    assert K.closure_reading(0.0157, -1.56).startswith("unexplained")
    assert K.closure_reading(-0.06, -1.56).startswith("unexplained")


def test_reading_text_names_the_size_when_unexplained():
    r = K.closure_reading(0.0624, -1.56)
    assert "4.00" in r and "% of the reference" in r


def test_l77_ratio_definitions_are_not_additive_terms_of_the_telescope():
    r = K.l77_ratios(S=-1.43, B=-1.54, S_ad=-1.40)
    assert r["structure_pct"] == pytest.approx((1.43 / 1.54 - 1) * 100)  # shell / BeamDyn nl at our loads - 1
    assert r["load_pct"] == pytest.approx((1.43 / 1.40 - 1) * 100)  # same shell, our loads over AeroDyn loads - 1


def test_structure_split_into_linear_and_nonlinear_parts_adds_up():
    s = K.structure_split(S=-1.43, B_lin=-1.50, B_nl=-1.54)
    assert s["linear"] == pytest.approx(0.07)
    assert s["nonlinear"] == pytest.approx(0.04)
    assert s["linear"] + s["nonlinear"] == pytest.approx(s["total"])
    assert s["total"] == pytest.approx(0.11)


def test_of_profile_read_continues_the_last_two_points_linearly_to_z117():
    z, e = [115.0, 116.0, 116.5], [-1.0, -1.2, -1.3]
    assert K.of_profile_read(z, e) == pytest.approx(-1.3 + 0.5 * (-0.1 / 0.5))


def _cross(doc_shell=-1.43, lin=-1.50, nl=-1.54, ad_nl=-1.50, ad_shell=-1.40):
    return {"shell": {"cone-4_ours": {"tip_edge": doc_shell}, "cone-4_ad": {"tip_edge": ad_shell}},
            "bd": {"up4_ours_nl": {"tip_edge": nl}, "up4_ours_lin": {"tip_edge": lin}, "up4_ad_nl": {"tip_edge": ad_nl}}}


def test_read_cross_pulls_the_five_values_by_their_keys():
    c = K.read_cross(_cross())
    assert c == {"S": -1.43, "B_nl": -1.54, "B_lin": -1.50, "A": -1.50, "S_ad": -1.40}


def test_read_cross_names_the_missing_key():
    bad = _cross()
    del bad["bd"]["up4_ad_nl"]
    with pytest.raises(SystemExit, match="up4_ad_nl"):
        K.read_cross(bad)


def test_cli_end_to_end_on_synthetic_files(tmp_path):
    (tmp_path / "cross.json").write_text(json.dumps(_cross(doc_shell=-1.41, nl=-1.50, ad_nl=-1.45, ad_shell=-1.40)))
    (tmp_path / "table.json").write_text(json.dumps({"rows": [{"name": "tip edge m, axis read z 117", "new": -1.40, "ref": -1.43}]}))
    (tmp_path / "refs.json").write_text(json.dumps({"table": {"tip_edge_m/flex": {"richardson": {"q0_last": -1.55}, "ours": -1.43, "values": [-1.57, -1.56]}}}))
    (tmp_path / "of.json").write_text(json.dumps({"z_qp": [115.0, 116.0, 116.5], "edge": [-1.0, -1.2, -1.3], "tip": -1.53}))
    rc = K.main(["--cross", str(tmp_path / "cross.json"), "--coupled-table", str(tmp_path / "table.json"), "--refs", str(tmp_path / "refs.json"),
                 "--of-read", str(tmp_path / "of.json"), "--out", str(tmp_path / "decomp")])
    assert rc == 0
    d = json.loads((tmp_path / "decomp.json").read_text())
    t = d["t51"]
    assert t["inputs_m"]["O"] == -1.40 and t["inputs_m"]["Q"] == -1.55
    assert t["inputs_m"]["P"] == pytest.approx(-1.3 + 0.5 * (-0.2))
    assert sum(t["terms_m"].values()) == pytest.approx(t["gap"], abs=1e-12)
    assert (tmp_path / "decomp.md").read_text().startswith("# T52 H-E1a")


def test_cli_rejects_a_reference_file_without_the_q0_key(tmp_path):
    (tmp_path / "cross.json").write_text(json.dumps(_cross()))
    (tmp_path / "table.json").write_text(json.dumps({"rows": [{"name": "tip edge m, axis read z 117", "new": -1.40}]}))
    (tmp_path / "refs.json").write_text(json.dumps({"table": {}}))
    (tmp_path / "of.json").write_text(json.dumps({"z_qp": [1.0, 2.0], "edge": [0.0, 1.0], "tip": 0.0}))
    with pytest.raises(SystemExit, match="tip_edge_m/flex"):
        K.main(["--cross", str(tmp_path / "cross.json"), "--coupled-table", str(tmp_path / "table.json"), "--refs", str(tmp_path / "refs.json"),
                "--of-read", str(tmp_path / "of.json"), "--out", str(tmp_path / "decomp")])


def test_label_names_the_openfast_source_it_was_given(tmp_path):
    (tmp_path / "cross.json").write_text(json.dumps(_cross()))
    (tmp_path / "table.json").write_text(json.dumps({"rows": [{"name": "tip edge m, axis read z 117", "new": -1.40}]}))
    (tmp_path / "refs.json").write_text(json.dumps({"table": {"tip_edge_m/flex": {"richardson": {"q0_last": -1.55}}}}))
    (tmp_path / "of.json").write_text(json.dumps({"z_qp": [115.0, 116.0, 116.5], "edge": [-1.0, -1.2, -1.3], "tip": -1.53}))
    K.main(["--cross", str(tmp_path / "cross.json"), "--coupled-table", str(tmp_path / "table.json"), "--refs", str(tmp_path / "refs.json"),
            "--of-read", str(tmp_path / "of.json"), "--out", str(tmp_path / "decomp")])
    label = json.loads((tmp_path / "decomp.json").read_text())["t51"]["label"]
    assert str(tmp_path / "of.json") in label and "DT 0.00125" not in label
