"""L5 T73 (odd/tasks/l5-two-way.md T68 follow-up, S5 S11; README logs/l5_twoway/t73/README.md): the effect of each RED row's OWN gap on D1-D3 and on rotor power / torque / thrust.

Pure helpers of ``tools/l5tw_t73_bands.py``: the four spanwise twist bands and their partition, the masked twist target, the effect of a one-field swap, the share of the S5 gap it explains (resolution of
S5, user decision L185 (1)), the additivity and reproduction gates, the CCBlade azimuth means and the assembly of the table rows."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t73_bands as K  # noqa: E402


def test_band_edges_are_the_midpoints_between_the_stations_and_each_station_sits_in_its_own_band():
    """Fixed BEFORE any number: edges halfway between consecutive stations (0.6, 0.8, 0.95 R), the lower edge of W1 symmetric about 0.6 R."""
    assert K.BAND_EDGES == (0.5, 0.7, 0.875)
    assert K.BAND_NAMES == ("inboard", "W1", "W2", "W3")
    assert K.BAND_EDGES[1] == pytest.approx(0.5 * (0.6 + 0.8))
    assert K.BAND_EDGES[2] == pytest.approx(0.5 * (0.8 + 0.95))
    assert K.BAND_EDGES[0] == pytest.approx(0.6 - (K.BAND_EDGES[1] - 0.6))
    names = K.band_of(np.array([0.6, 0.8, 0.95]))
    assert list(names) == ["W1", "W2", "W3"]


def test_band_masks_partition_the_strips_edges_go_to_the_outer_band_and_the_tip_is_inside():
    rr = np.array([0.033, 0.4999, 0.5, 0.6999, 0.7, 0.8749, 0.875, 0.995, 1.0])
    m = K.band_masks(rr)
    assert set(m) == {"inboard", "W1", "W2", "W3"}
    stack = np.vstack([m[n] for n in K.BAND_NAMES])
    assert (stack.sum(axis=0) == 1).all()  # a partition: every strip in exactly one band
    assert list(K.band_of(rr)) == ["inboard", "inboard", "W1", "W1", "W2", "W2", "W3", "W3", "W3"]


def test_band_masks_refuse_a_radius_outside_the_blade():
    with pytest.raises(ValueError, match="outside"):
        K.band_masks(np.array([0.5, 1.2]))
    with pytest.raises(ValueError, match="outside"):
        K.band_masks(np.array([-0.1, 0.5]))


def test_masked_twist_target_is_the_reference_value_inside_the_band_and_ours_outside():
    ours = np.array([-1.0, -2.0, -3.0])
    ref = np.array([-0.5, -2.5, -3.5])
    assert K.masked_twist_target(ours, ref, np.array([False, True, False])).tolist() == [-1.0, -2.5, -3.0]
    assert K.masked_twist_target(ours, ref, np.ones(3, bool)).tolist() == ref.tolist()
    assert K.masked_twist_target(ours, ref, np.zeros(3, bool)).tolist() == ours.tolist()
    with pytest.raises(ValueError, match="shape"):
        K.masked_twist_target(ours, ref[:2], np.ones(3, bool))


def test_the_four_band_targets_sum_to_the_whole_swap_increment():
    """The masks partition the span, so the four band increments (target - ours) add up to the whole-twist increment exactly: what is left for the additivity gate is the BEM, not the field."""
    rr = np.linspace(0.05, 1.0, 40)
    ours, ref = np.sin(rr), np.cos(rr)
    m = K.band_masks(rr)
    inc = sum(K.masked_twist_target(ours, ref, m[n]) - ours for n in K.BAND_NAMES)
    assert inc == pytest.approx(ref - ours)


def test_effect_is_the_variant_minus_ours_and_the_rotor_change_is_a_percentage_of_ours():
    assert K.effect(-4.0, -4.447) == pytest.approx(-0.447)
    assert K.pct_change(15.0e6, 15.15e6) == pytest.approx(1.0)
    assert K.rotor_change({"power": 100.0, "torque": 50.0, "thrust": 10.0}, {"power": 99.0, "torque": 50.5, "thrust": 10.0}) == pytest.approx({"dP": -1.0, "dQ": 1.0, "dT": 0.0})


def test_share_of_the_gap_is_positive_when_the_swap_moves_ours_toward_the_reference():
    # ours -4.3363, reference -3.9618 (gap -0.3745); a swap that adds +0.270 moves toward the reference: share +0.72
    assert K.share_of_gap(0.270, -4.3363, -3.9618) == pytest.approx(0.270 / 0.3745, rel=1e-3)
    assert K.share_of_gap(-0.447, -4.3363, -3.9618) == pytest.approx(-0.447 / 0.3745, rel=1e-3)  # away from the reference: negative


def test_share_of_the_gap_for_a_positive_gap_follows_the_same_sign_rule():
    # D3: ours -11.1594, q0 -12.1715, gap +1.0121; the twist swap effect -0.667 moves toward q0: share +0.659
    assert K.share_of_gap(-0.667, -11.1594, -12.1715) == pytest.approx(0.667 / 1.0121, rel=1e-3)


def test_a_gap_of_at_most_the_s5_resolution_is_declared_not_resolved_and_has_no_share():
    assert K.RESOLUTION_PP == 0.2
    assert K.share_of_gap(0.1, -3.7641, -3.9618) is None  # gap +0.1977 pp
    assert K.share_of_gap(0.1, -4.0, -3.8) is None  # exactly 0.2 pp: not resolved
    assert K.share_of_gap(0.1, -4.0001, -3.8) is not None


def test_additivity_gate_compares_the_sum_of_the_band_effects_with_the_whole_swap_per_channel():
    bands = {"inboard": {"D1": 0.01, "D2": 0.01, "D3": -0.02}, "W1": {"D1": 0.1, "D2": 0.1, "D3": -0.3}, "W2": {"D1": 0.05, "D2": 0.05, "D3": -0.1}, "W3": {"D1": 0.11, "D2": 0.11, "D3": -0.25}}
    whole = {"D1": 0.27, "D2": 0.27, "D3": -0.667}
    g = K.additivity_gate(bands, whole, limit=0.05)
    assert g["residual"]["D1"] == pytest.approx(0.01 + 0.1 + 0.05 + 0.11 - 0.27)
    assert g["residual"]["D3"] == pytest.approx(-0.67 + 0.667)
    assert g["pass"] is True and g["limit_pp"] == 0.05
    bad = K.additivity_gate(bands, {"D1": 0.27, "D2": 0.27, "D3": -0.5}, limit=0.05)
    assert bad["pass"] is False  # D3: -0.67 against -0.5


def test_the_additivity_limit_and_the_reproduction_limit_are_the_preset_ones():
    assert K.ADDITIVITY_LIMIT_PP == 0.05
    assert K.REPRODUCTION_LIMIT_PP == 0.001
    assert K.L178_F == {"flap": {"D1": -0.447, "D2": -0.447, "D3": -0.238}, "edge": {"D1": -0.118, "D2": -0.118, "D3": -0.022}, "twist": {"D1": 0.270, "D2": 0.270, "D3": -0.667}}


def test_reproduction_gate_passes_inside_the_limit_and_names_every_number_that_misses():
    ok = {"flap": {"D1": -0.4469, "D2": -0.4469, "D3": -0.2379}, "edge": {"D1": -0.1181, "D2": -0.1181, "D3": -0.0221}, "twist": {"D1": 0.2701, "D2": 0.2701, "D3": -0.6669}}
    g = K.reproduction_gate(ok)
    assert g["pass"] is True and g["misses"] == []
    ok["twist"]["D3"] = -0.62
    g = K.reproduction_gate(ok)
    assert g["pass"] is False and g["misses"] == ["twist D3"]
    assert g["diff"]["twist"]["D3"] == pytest.approx(0.047)


def test_ccblade_azimuth_mean_and_spread():
    res = [{"power": 10.0, "torque": 2.0, "thrust": 1.0}, {"power": 12.0, "torque": 2.0, "thrust": 1.0}]
    m = K.ccblade_mean(res)
    assert m["mean"] == {"power": 11.0, "torque": 2.0, "thrust": 1.0}
    assert m["spread_rel"]["power"] == pytest.approx(2.0 / 11.0) and m["spread_rel"]["torque"] == 0.0


def _doc():
    """A synthetic job record: the nodal and CCBlade rotor values of each variant against one rigid twin."""
    rig = {"fed": {"power": 16.0e6, "torque": 20.0e6, "thrust": 2.5e6}, "ccb": {"power": 16.0e6, "torque": 20.0e6, "thrust": 2.5e6}}

    def var(dq):
        v = {"power": 15.0e6 * (1 + dq), "torque": 19.0e6 * (1 + dq), "thrust": 2.2e6 * (1 + 2 * dq)}
        return {"fed": v, "ccb": v}

    return {"rigid": rig, "variants": {"V0_ours": var(0.0), "flap": var(-0.01), "edge": var(-0.002), "twist_whole": var(0.004), "twist_inboard": var(0.0004), "twist_W1": var(0.0012), "twist_W2": var(0.0008), "twist_W3": var(0.0016)}}


def test_table_rows_carry_the_effect_on_d_the_rotor_changes_and_the_share_of_each_row_s_own_gap():
    refs = {"nodal": {"D1": -3.9618, "D2": -3.9618, "D3": -12.1715}, "ccb": {"D1": -3.9618, "D2": -3.9618, "D3": -12.1715}}
    s5 = {"nodal": {"D1": -4.3363, "D2": -4.3355, "D3": -11.1594}, "ccb": {"D1": -3.7641, "D2": -3.7641, "D3": -10.677}}
    rows = K.build_rows(_doc(), s5, refs)
    by = {r["id"]: r for r in rows}
    assert [r["id"] for r in rows] == ["F1", "E1", "W1", "W2", "W3", "inboard", "whole twist", "sum of the four bands"]
    f1 = by["F1"]
    assert f1["variant"] == "flap" and f1["band"] == "whole span"
    # the flap variant: power -1 % of V0 (and torque, thrust -2 %); D1 = -6.25 - 0 -> flexible 14.85 / 16 = -7.1875 vs V0 -6.25: effect -0.9375
    assert f1["effect"]["nodal"]["D1"] == pytest.approx(100 * (14.85e6 / 16e6 - 15e6 / 16e6))
    assert f1["change"]["nodal"]["dP"] == pytest.approx(-1.0) and f1["change"]["nodal"]["dT"] == pytest.approx(-2.0)
    assert f1["share"]["nodal"]["D1"] == pytest.approx(-f1["effect"]["nodal"]["D1"] / (-4.3363 - -3.9618))
    # CCBlade D1 gap is +0.1977 pp (<= 0.2): no share
    assert f1["share"]["ccb"]["D1"] is None
    assert by["whole twist"]["band"] == "all strips"
    # the sum row adds the four band effects of each channel
    four = ("inboard", "W1", "W2", "W3")
    assert by["sum of the four bands"]["effect"]["nodal"]["D3"] == pytest.approx(sum(by[n]["effect"]["nodal"]["D3"] for n in four))


def test_render_marks_an_unresolved_share_and_names_the_gates():
    refs = {"nodal": {"D1": -3.9618, "D2": -3.9618, "D3": -12.1715}, "ccb": {"D1": -3.9618, "D2": -3.9618, "D3": -12.1715}}
    s5 = {"nodal": {"D1": -4.3363, "D2": -4.3355, "D3": -11.1594}, "ccb": {"D1": -3.7641, "D2": -3.7641, "D3": -10.677}}
    rows = K.build_rows(_doc(), s5, refs)
    text = K.render_table(rows)
    assert "n/r" in text  # the CCBlade D1 / D2 gap is below the resolution
    for rid in ("F1", "E1", "W1", "W2", "W3", "whole twist", "sum of the four bands"):
        assert f"| {rid} |" in text


def test_gaps_list_the_s5_gap_the_replay_gap_and_their_difference_with_the_resolution_flag():
    refs = {"nodal": {"D1": -3.9618, "D2": -3.9618, "D3": -12.1715}, "ccb": {"D1": -3.9618, "D2": -3.9618, "D3": -12.1715}}
    s5 = {"nodal": {"D1": -4.3363, "D2": -4.3355, "D3": -11.1594}, "ccb": {"D1": -3.7641, "D2": -3.7641, "D3": -10.677}}
    g = K.gaps(_doc(), s5, refs)
    assert g["nodal"]["D1"]["s5_gap"] == pytest.approx(-4.3363 + 3.9618) and g["nodal"]["D1"]["resolved"] is True
    d1_v0 = 100 * (15.0e6 / 16.0e6 - 1)  # the synthetic V0
    assert g["nodal"]["D1"]["replay_gap"] == pytest.approx(d1_v0 + 3.9618)
    assert g["nodal"]["D1"]["replay_minus_s5"] == pytest.approx(d1_v0 + 4.3363)
    assert g["ccb"]["D1"]["resolved"] is False  # +0.1977 pp
    assert g["nodal"]["D3"]["resolved"] is True
