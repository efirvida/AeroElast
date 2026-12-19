"""L5 T81 (odd/tasks/l5-causal-study.md H.2 test 3; README logs/l5_twoway/t81/README.md sections 3-5): the ring-sampling arithmetic of the W2 read.

``tools/l5tw_t81_ring_sampling.py``: the "+-1 chord average" (which rings, which weights), the pre-set reading rule (P-avg <= 0.05 deg, P-box <= 0.01 deg, >= 0.1 deg), the row mapping of the
interpolation at r/R 0.8, the ring map and the refusal to read when a gate failed.  Synthetic data only; nothing stored is read here."""

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t81_ring_sampling as T  # noqa: E402


# ---------------------------------------------------------------------------------------------------------------- window and weights
def test_window_includes_the_boundary_on_both_sides():
    z = np.array([1.0, 1.5, 2.0, 3.5, 4.0])
    assert T.window_mask(z, 2.5, 1.0).tolist() == [False, True, True, True, False]


def test_equal_weight_average_counts_rings_and_drops_nan():
    z = np.array([0.0, 1.0, 2.0, 3.0, 4.0, 9.0])
    v = np.array([99.0, 10.0, math.nan, 40.0, 70.0, 99.0])
    r = T.ring_average(z, v, 2.5, 1.5)  # window [1, 4]: rings 1, 2, 3, 4; ring 2 is NaN
    assert r["n_window"] == 4 and r["n_nan"] == 1 and r["n_used"] == 3
    assert r["mean"] == pytest.approx((10.0 + 40.0 + 70.0) / 3.0)


def test_z_tributary_weights_are_half_gaps_cut_at_the_window_edges():
    z = np.array([0.0, 1.0, 2.0, 3.0, 4.0])
    v = np.array([0.0, 10.0, 20.0, 40.0, 0.0])
    r = T.ring_average(z, v, 2.0, 1.0)  # window [1, 3]: weights 0.5, 1, 0.5
    assert r["weights_z"] == pytest.approx([0.5, 1.0, 0.5])
    assert r["mean_z"] == pytest.approx((0.5 * 10.0 + 20.0 + 0.5 * 40.0) / 2.0)
    assert r["mean"] == pytest.approx((10.0 + 20.0 + 40.0) / 3.0)  # the primary read stays the equal-weight one


def test_empty_window_is_an_error_not_a_nan():
    with pytest.raises(ValueError, match="no ring"):
        T.ring_average(np.array([0.0, 1.0]), np.array([1.0, 2.0]), 10.0, 1.0)


# ---------------------------------------------------------------------------------------------------------------- the pre-set reading rule
@pytest.mark.parametrize(
    "d_avg, d_box, p_avg, p_box, reading",
    [
        (0.05, 0.01, "HELD", "HELD", "R-a"),  # boundaries included
        (-0.05, -0.01, "HELD", "HELD", "R-a"),  # the sign never matters
        (0.0, 0.0, "HELD", "HELD", "R-a"),
        (0.0500001, 0.0, "REFUTED", "HELD", "R-c"),  # between the two pre-written outcomes
        (0.0999999, 0.0, "REFUTED", "HELD", "R-c"),
        (0.1, 0.0, "REFUTED", "HELD", "R-b"),  # ">= 0.1 deg remains" includes 0.1
        (-0.2, 0.0, "REFUTED", "HELD", "R-b"),
        (0.2, 0.5, "REFUTED", "REFUTED", "R-b"),  # R-b takes precedence, the box status is separate
        (0.03, 0.0100001, "HELD", "REFUTED", "R-d"),
    ],
)
def test_reading_rule_as_pre_set(d_avg, d_box, p_avg, p_box, reading):
    c = T.classify(d_avg, d_box)
    assert (c["p_avg"], c["p_box"], c["reading"]) == (p_avg, p_box, reading)


def test_the_reading_text_of_the_undecided_case_says_so():
    assert "not decided by the pre-set" in T.classify(0.07, 0.0)["text"]
    assert "depends on N" in T.classify(0.12, 0.0)["text"]
    assert "ring sampling" in T.classify(0.01, 0.0)["text"]


def test_a_nan_difference_is_never_classified():
    with pytest.raises(ValueError, match="finite"):
        T.classify(math.nan, 0.0)


# ---------------------------------------------------------------------------------------------------------------- row mapping
def test_row_value_replaces_strips_and_interpolates_without_touching_the_input():
    r = np.array([0.0, 10.0, 20.0, 30.0])
    prof = np.array([0.0, 1.0, 2.0, 3.0])
    out = T.row_value(r, prof, 0.15, {2: 10.0}, R=100.0)  # x = 15 m: halfway between strips 1 and 2
    assert out == pytest.approx(0.5 * 1.0 + 0.5 * 10.0)
    assert prof.tolist() == [0.0, 1.0, 2.0, 3.0]
    assert T.row_value(r, prof, 0.15, {}, R=100.0) == pytest.approx(1.5)


# ---------------------------------------------------------------------------------------------------------------- ring map
def test_ring_map_counts_the_window_the_onset_zone_and_the_irregular_rings():
    z = np.array([89.0, 90.5, 91.0, 92.0, 93.0, 93.5, 94.2, 95.0, 95.5, 97.0])
    n_skin = np.array([44, 44, 45, 45, 44, 44, 46, 46, 46, 48])
    n_junc = np.array([4, 4, 5, 4, 4, 4, 12, 4, 4, 4])
    m = T.ring_map(z, n_skin, n_junc, zc=93.0, c=2.0, z_strip38=90.5, z_point=92.806)
    assert m["n_rings"] == 10
    assert m["n_window"] == 6  # 91.0 92.0 93.0 93.5 94.2 95.0: [91, 95], boundary included
    assert m["window_spacing"]["min"] == pytest.approx(0.5) and m["window_spacing"]["max"] == pytest.approx(1.0)
    assert m["window_spacing"]["median"] == pytest.approx(0.8)
    assert m["n_window_in_onset"] == 4  # 93.0 93.5 94.2 95.0 lie in the onset zone [93.0, 95.5]
    assert m["zc_minus_onset_start"] == pytest.approx(0.0)
    assert m["z90_95"]["n_rings"] == 7  # 90.5 91 92 93 93.5 94.2 95 (the interval is closed)
    assert m["z90_95"]["n_skin_changes"] == 3  # 44 -> 45 at 91.0, 45 -> 44 at 93.0, 44 -> 46 at 94.2
    assert m["z90_95"]["n_not_4_junctions"] == 2  # 5 at 91.0 and 12 at 94.2
    assert [k["z"] for k in m["nearest3"]] == [93.0, 93.5, 92.0]
    assert [k["offset"] for k in m["nearest3"]] == pytest.approx([0.0, 0.5, -1.0])


# ---------------------------------------------------------------------------------------------------------------- evaluate (pure)
def _mesh(z, skin, box, strip_skin, strip_box, chord=2.0, zc=10.0, z38=7.0):
    n = 53
    sz = np.linspace(0.0, 100.0, n)
    sz[38], sz[39] = z38, zc
    sk = np.zeros(n)
    sb = np.zeros(n)
    sk[38], sk[39] = strip_skin[0], strip_skin[1]
    sb[38], sb[39] = strip_box[0], strip_box[1]
    return {"z": list(z), "skin_arc": list(skin), "box": list(box), "n_skin": [40] * len(z), "n_junctions": [4] * len(z), "strip_z": sz.tolist(), "strip_skin_arc": sk.tolist(),
            "strip_box": sb.tolist(), "chord39": chord, "chord38": chord}


def test_evaluate_reports_the_primary_comparison_and_the_single_ring_difference():
    z = np.linspace(6.0, 14.0, 17)  # spacing 0.5, window zc 10 +- 2
    a = _mesh(z, [1.0] * 17, [0.0] * 17, (0.0, 5.0), (0.0, 0.5))
    b = _mesh(z, [1.0] * 17, [0.0] * 17, (0.0, 4.0), (0.0, 0.495))
    r = T.evaluate({"n20": a, "n30": b}, r_m=np.linspace(0.0, 120.0, 53))
    assert r["d_avg"] == pytest.approx(0.0)  # the averaged reads agree ...
    assert r["d_single"] == pytest.approx(1.0)  # ... where the single-ring strip reads differ
    assert r["d_box"] == pytest.approx(0.005)
    assert r["classification"]["reading"] == "R-a"
    assert r["per_mesh"]["n20"]["n_window"] == 9


def test_evaluate_without_n15_still_works_and_with_n15_adds_the_point_values():
    z = np.linspace(6.0, 14.0, 17)
    a = _mesh(z, [1.0] * 17, [0.0] * 17, (0.0, 5.0), (0.0, 0.5))
    b = _mesh(z, [2.0] * 17, [0.0] * 17, (0.0, 4.0), (0.0, 0.5))
    c = _mesh(z, [3.0] * 17, [0.0] * 17, (0.0, 4.5), (0.0, 0.5))
    r = T.evaluate({"n20": a, "n30": b, "n15": c}, r_m=np.linspace(0.0, 120.0, 53))
    assert r["d_avg"] == pytest.approx(-1.0) and r["classification"]["reading"] == "R-b"
    assert r["n15"]["n15_minus_n20"] == pytest.approx(2.0) and r["n15"]["n30_minus_n15"] == pytest.approx(-1.0)
    assert "classification" not in r["n15"]  # no criterion on N15


# ---------------------------------------------------------------------------------------------------------------- gates
def test_gate_tolerance_is_inclusive_and_nan_fails():
    assert T.within(0.5, 0.5) and T.within(-0.5, 0.5) and not T.within(0.5000001, 0.5)
    assert not T.within(math.nan, 1.0)


def test_result_refuses_to_read_when_a_gate_failed_and_writes_nothing(tmp_path):
    (tmp_path / "gates.json").write_text(json.dumps({"all_pass": False, "failed": ["G2 n30"]}))
    assert T.main(["result", "--dir", str(tmp_path)]) == 4
    assert not (tmp_path / "result.json").exists() and not (tmp_path / "result.md").exists()


def test_result_refuses_when_there_is_no_gate_record(tmp_path):
    assert T.main(["result", "--dir", str(tmp_path)]) == 4
    assert not (tmp_path / "result.json").exists()
