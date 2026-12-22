"""L5 T92: the pure prediction arithmetic of tools/l5tw_t92_pred.py (blend thickness ratio of the resampled masters, the exponent law, the Euler-Bernoulli drivers, the scaled row change).
No SONATA, no OpenFAST: the chain is exercised by the jobs and by test_l5tw_t92_chain.py."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t90_blend as B  # noqa: E402
import l5tw_t92_pred as P  # noqa: E402


def sym(t: float, n_side: int, spacing: str = "cosine") -> np.ndarray:
    """Symmetric NACA 00tt surface (open TE), TE (upper) -> LE -> TE (lower); ``n_side + 1`` points per side sharing the LE, so ``2 n_side + 1`` points, LE at index ``n_side``."""
    u = np.linspace(0.0, 1.0, n_side + 1)
    x = 0.5 * (1 - np.cos(np.pi * u)) if spacing == "cosine" else u**1.7
    yt = 5 * t * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1015 * x**4)
    return np.vstack([np.stack([x, yt], 1)[::-1], np.stack([x, -yt], 1)[1:]])


def doc_of(masters: dict, stations: list) -> dict:
    """A yaml-like document: ``masters`` = {name: (n,2) array}, ``stations`` = [(spanwise_position, name)]."""
    return {
        "airfoils": [{"name": k, "coordinates": {"x": v[:, 0].tolist(), "y": v[:, 1].tolist()}} for k, v in masters.items()],
        "components": {"blade": {"outer_shape": {"airfoils": [{"spanwise_position": p, "name": n} for p, n in stations]}}},
    }


def two_master_doc(resampled: bool) -> dict:
    thin, thick = sym(0.12, 99, "cosine"), sym(0.24, 128, "power")  # 199 and 257 points, different LE index and chordwise distribution
    if resampled:
        thin, thick = (B.resample_master(a)[0] for a in (thin, thick))
    return doc_of({"thin": thin, "thick": thick}, [(0.0, "thin"), (1.0, "thick")])


# --------------------------------------------------------------------------------------------- blend thickness
def test_master_pair_follows_the_linear_span_rule_and_a_master_station_is_the_master_itself():
    d = two_master_doc(False)
    assert P.master_pair(d, 0.25) == ("thin", "thick", 0.25)
    assert P.master_pair(d, 0.0)[0] == "thin" and P.master_pair(d, 1.0)[1] == "thick"
    assert P.blend_tc(d, 0.0) == pytest.approx(B.outline_tc(P.master_xy(d, "thin")), rel=1e-12)
    assert P.blend_tc(d, 1.0) == pytest.approx(B.outline_tc(P.master_xy(d, "thick")), rel=1e-12)


def test_unequal_lists_blend_thinner_than_the_mean_and_resampled_masters_blend_to_the_mean():
    a, b = two_master_doc(False), two_master_doc(True)
    mean = 0.5 * (0.12 + 0.24)
    assert P.blend_tc(a, 0.5) < 0.99 * mean  # the index blend of unequal lists (T90 section 5)
    assert P.blend_tc(b, 0.5) == pytest.approx(mean, rel=3e-3)
    r = P.tc_ratio(a, b, 0.5)
    assert r > 1.01 and r == pytest.approx(P.blend_tc(b, 0.5) / P.blend_tc(a, 0.5), rel=1e-12)


def test_equal_lists_are_unchanged_by_the_resampling_to_the_precision_of_the_resampling():
    thin, thick = sym(0.12, 99), sym(0.24, 99)
    a = doc_of({"thin": thin, "thick": thick}, [(0.0, "thin"), (1.0, "thick")])
    b = doc_of({k: B.resample_master(v)[0] for k, v in (("thin", thin), ("thick", thick))}, [(0.0, "thin"), (1.0, "thick")])
    assert P.tc_ratio(a, b, 0.5) == pytest.approx(1.0, abs=2e-3)


# --------------------------------------------------------------------------------------------- the exponent law
def test_fit_exponent_recovers_the_power_and_predicted_ratio_applies_it():
    r_t = np.array([1.004, 1.045, 1.056, 1.055])
    assert P.fit_exponent(r_t, r_t**2.4) == pytest.approx(2.4, rel=1e-12)
    assert P.predicted_ratio(1.05, 2.4) == pytest.approx(1.05**2.4, rel=1e-12)


def test_fit_exponent_refuses_a_set_with_no_thickness_change():
    with pytest.raises(ValueError, match="no thickness change"):
        P.fit_exponent(np.ones(4), np.array([1.0, 1.01, 1.02, 1.03]))


def test_fit_exponent_refuses_unequal_lengths():
    with pytest.raises(ValueError, match="same length"):
        P.fit_exponent(np.array([1.1, 1.2]), np.array([1.2]))


# --------------------------------------------------------------------------------------------- tables
def table(n=5, k0=1.0e9):
    eta = np.linspace(0.0, 1.0, n)
    K = np.stack([np.diag([k0 * (j + 1) for j in range(6)]) * (1.0 + 0.1 * i) for i in range(n)])
    M = np.stack([np.diag([100.0 * (1 + i), 100.0 * (1 + i), 100.0, 1.0, 1.0, 1.0]) for i in range(n)])
    return eta, K, M


def test_scale_table_scales_only_the_named_diagonals_inside_the_band_and_does_not_mutate():
    eta, K, M = table()
    K0, M0 = K.copy(), M.copy()
    ratios = {"EI_flap": np.array([1.1] * 5), "EI_edge": np.array([1.02] * 5), "EA": np.array([1.0] * 5), "GJ": np.array([1.2] * 5), "mass": np.array([1.01] * 5)}
    K2, M2 = P.scale_table(eta, K, M, ratios, (0.25, 0.75))
    inside = (eta >= 0.25) & (eta <= 0.75)
    assert np.array_equal(K, K0) and np.array_equal(M, M0)
    assert np.allclose(K2[inside, 4, 4], K[inside, 4, 4] * 1.1) and np.allclose(K2[inside, 3, 3], K[inside, 3, 3] * 1.02) and np.allclose(K2[inside, 5, 5], K[inside, 5, 5] * 1.2)
    assert np.array_equal(K2[~inside], K[~inside]) and np.array_equal(M2[~inside], M[~inside])
    assert np.allclose(M2[inside, 0, 0], M[inside, 0, 0] * 1.01)
    off = ~np.eye(6, dtype=bool)
    assert np.array_equal(K2[:, off], K[:, off])  # off-diagonal entries are not predicted


def test_band_mean_is_over_the_inclusive_band():
    eta = np.array([0.2, 0.25, 0.3, 0.65, 0.7])
    assert P.band_mean(eta, np.array([9.0, 1.0, 2.0, 3.0, 9.0]), (0.25, 0.65)) == pytest.approx(2.0)


# --------------------------------------------------------------------------------------------- Euler-Bernoulli driver
def test_eb_ratio_of_a_uniformly_stiffer_table_is_the_inverse_stiffness():
    eta, K, _ = table(n=11)
    z = eta * 117.0
    zs = np.linspace(2.0, 116.0, 40)
    f = np.full_like(zs, 1.0e4)
    w = np.full_like(zs, 3.0)
    K2 = K.copy()
    K2[:, 4, 4] *= 1.25
    r = P.eb_ratio(z, K, K2, "flap", zs, w, f, f)
    assert r == pytest.approx(1.0 / 1.25 - 1.0, rel=1e-3)
    assert P.eb_ratio(z, K, K2, "edge", zs, w, f, f) == pytest.approx(0.0, abs=1e-12)  # the edge entry did not change


def test_eb_ratio_refuses_an_unknown_kind():
    eta, K, _ = table()
    with pytest.raises(ValueError, match="kind"):
        P.eb_ratio(eta * 117.0, K, K, "twist", np.array([1.0]), np.array([1.0]), np.array([1.0]), np.array([1.0]))


# --------------------------------------------------------------------------------------------- the scaled row change
def test_scaled_change_scales_the_calibration_step_by_the_driver_ratio():
    assert P.scaled_change(-5.66, d_new=-0.075, d_cal=-0.0705) == pytest.approx(-5.66 * 0.075 / 0.0705, rel=1e-12)
    assert P.scaled_change(0.0, d_new=-0.07, d_cal=-0.07) == 0.0


def test_scaled_change_refuses_a_zero_calibration_driver():
    with pytest.raises(ValueError, match="calibration driver"):
        P.scaled_change(1.0, d_new=-0.07, d_cal=0.0)


def test_hit_requires_the_sign_and_a_size_within_the_stated_share_or_both_inside_the_resolution():
    assert P.hit(pred=-6.0, meas=-5.0, resolution=0.1, share=0.5)  # same sign, 17 % off
    assert not P.hit(pred=-6.0, meas=-2.0, resolution=0.1, share=0.5)  # 67 % off
    assert not P.hit(pred=-6.0, meas=+5.0, resolution=0.1, share=0.5)  # wrong sign
    assert P.hit(pred=0.01, meas=-0.02, resolution=0.1, share=0.5)  # both inside the resolution: "no change" is the prediction and it holds
    assert not P.hit(pred=0.01, meas=-0.5, resolution=0.1, share=0.5)  # predicted no change, a resolved change measured


# --------------------------------------------------------------------------------------------- the reading rule per row
def test_row_class_band_rows_use_the_five_percent_band_and_carry_the_sign():
    assert P.row_class("P1", False, rel_pct=-0.18, gap=-0.03) == "PASS"
    assert P.row_class("F1", False, rel_pct=+5.0, gap=0.7) == "PASS"  # the band is |rel| <= 5 (S5, unchanged)
    assert P.row_class("F1", False, rel_pct=+5.01, gap=0.7) == "RED+"
    assert P.row_class("W3", False, rel_pct=-7.0, gap=0.3) == "RED-"
    assert P.row_class("R2", False, rel_pct=-0.34, gap=0.0) == "PASS"


def test_row_class_delta_rows_use_the_attribution_rule_in_pp_not_a_band():
    assert P.row_class("D1", False, rel_pct=+10.8, gap=-0.4221) == "resolved-"  # nodal, 0.2 pp resolution (S5, L185 (1)); the 10 % colour plays no part
    assert P.row_class("D3", False, rel_pct=-9.7, gap=+1.2002) == "resolved+"
    assert P.row_class("D1", True, rel_pct=-3.8, gap=+0.150) == "not resolved"  # the CCBlade diagnostic at 0.150 pp
    assert P.row_class("D2", False, rel_pct=0.0, gap=0.2) == "not resolved"  # <= 0.2 pp is not resolved


def test_row_class_w1_w2_are_diagnostic_colours_not_s5_judged_rows():
    assert P.row_class("W1", False, rel_pct=-58.0, gap=0.5) == "diag RED-"
    assert P.row_class("W2", False, rel_pct=+3.0, gap=0.1) == "diag PASS"


# --------------------------------------------------------------------------------------------- predicted references
def refs(scale):
    return {"tip_flap_m/flex": {"q0": 15.0 * scale, "unc": 1e-3}, "tip_edge_m/flex": {"q0": -1.56 * scale, "unc": 1e-4}, "delta_power": {"q0": -3.96 + 0.05 * (scale < 1), "unc": 1e-3},
            "power_MW/rigid": {"q0": 15.8842, "unc": 2e-4}, "twist_0.95/flex": {"q0": -3.67 * (2 - scale), "unc": 8e-4}}


def test_predict_refs_scales_each_calibration_step_with_its_driver_and_keeps_the_unit():
    old, s0 = refs(1.0), refs(0.9434)
    drv = {"flap": (-0.075, -0.0705), "edge": (-0.005, -0.04), "mass": (0.004, 0.055)}
    out = P.predict_refs(old, s0, drv)
    f = out["tip_flap_m/flex"]
    assert f["unit"] == "%" and f["cal"] == pytest.approx(100 * (0.9434 - 1.0))
    assert f["pred_change"] == pytest.approx(f["cal"] * 0.075 / 0.0705)
    assert f["q0_pred"] == pytest.approx(s0["tip_flap_m/flex"]["q0"] * (1 + f["pred_change"] / 100))
    e = out["tip_edge_m/flex"]
    assert e["pred_change"] == pytest.approx(e["cal"] * 0.005 / 0.04)  # E1 is driven by the edge ratio
    d = out["delta_power"]
    assert d["unit"] == "pp" and d["cal"] == pytest.approx(0.05) and d["pred_change"] == pytest.approx(0.05 * 0.075 / 0.0705)
    assert d["q0_pred"] == pytest.approx(s0["delta_power"]["q0"] + d["pred_change"])
    r = out["power_MW/rigid"]
    assert r["unit"] == "%" and r["pred_change"] == 0.0 and r["q0_pred"] == pytest.approx(15.8842)  # no calibration change: nothing to scale
    w = out["twist_0.95/flex"]
    assert w["pred_change"] == pytest.approx(w["cal"] * 0.075 / 0.0705)  # twist follows the flap driver


def test_predict_refs_resolution_is_twice_the_stored_uncertainty_in_the_unit_of_the_row():
    old, s0 = refs(1.0), refs(0.9434)
    out = P.predict_refs(old, s0, {"flap": (-0.07, -0.07), "edge": (-0.01, -0.04), "mass": (0.004, 0.055)})
    assert out["delta_power"]["resolution"] == pytest.approx(2e-3)  # pp
    assert out["tip_flap_m/flex"]["resolution"] == pytest.approx(100 * 2e-3 / 14.151, rel=1e-3)  # % of the style-0 reference


# --------------------------------------------------------------------------------------------- the label of a row (class at both meshes and the S6 band)
def test_reading_label_names_the_class_and_whether_the_mesh_band_and_the_two_meshes_agree():
    same = {"n20": {"class": "PASS"}, "n30": {"class": "PASS"}}
    flip = {"n20": {"class": "PASS"}, "n30": {"class": "RED+"}}
    assert P.reading_label(same, s6_inside=True) == "PASS / mesh-stable"
    assert P.reading_label(same, s6_inside=False) == "PASS / mesh-open (S6 outside)"
    assert P.reading_label(flip, s6_inside=True) == "PASS / mesh-open (N30 RED+)"
    assert P.reading_label(flip, s6_inside=False) == "PASS / mesh-open (N30 RED+)"


def test_row_reading_gives_the_same_rule_at_both_meshes_and_the_signed_gap():
    row = {"id": "F1", "diagnostic": False, "ours_n20": 14.1195, "ours_n30": 14.0690}
    r = P.row_reading(row, 13.5)
    assert r["n20"]["gap"] == pytest.approx(0.6195) and r["n20"]["rel"] == pytest.approx(100 * (14.1195 / 13.5 - 1))
    assert (r["n20"]["class"], r["n30"]["class"]) == ("PASS", "PASS")
    assert P.row_reading(row, 12.0)["n20"]["class"] == "RED+"
