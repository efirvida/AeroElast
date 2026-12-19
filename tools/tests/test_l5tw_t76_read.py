"""L5 T76 (logs/l5_twoway/t76/README.md 3): the reading tool ``tools/l5tw_t76_read.py`` on hand-built documents.

The documents are the shapes the two jobs write (``shell_<tag>.json``: tip flap and profiles per case and operator; ``bd_<tag>.json``: increments per blade, state and case) and the instrument's output
(``instrument_*.json``: per set, the D1-D3 of each variant).  Every number below is built so that the expected result is known by hand.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t76_read as R  # noqa: E402


def _shell_doc():
    def prof(tip):
        z = np.linspace(0.0, 117.0, 235)
        return {"z": z.tolist(), "flap": (tip * (z / 117.0) ** 2).tolist(), "tip_flap": tip}

    return {"cases": {"a": {"K": prof(8.0), "K+K_G": prof(7.6), "K_eff": prof(7.0)}, "b": {"K": prof(10.0), "K+K_G": prof(9.4), "K_eff": prof(9.0)},
                      "c": {"K": prof(15.0), "K+K_G": prof(14.0), "K_eff": prof(13.0)}}}


def _bd_doc():
    def rec(tip):
        z = np.linspace(0.0, 117.0, 120)
        return {"inc": {"flap": (tip * (z / 117.0) ** 2).tolist()}, "tip_flap_inc": tip}

    z = np.linspace(0.0, 117.0, 120)
    mk = lambda s, d, r: {"a": rec(s), "b": rec(d), "c": rec(r)}  # noqa: E731
    return {"z": z.tolist(), "cases": {"sonata": {"parked": mk(8.8, 11.0, 16.5), "rot": mk(7.7, 9.9, 14.4)}, "deck": {"parked": mk(8.4, 10.6, 15.8), "rot": mk(7.3, 9.5, 13.7)}}}


def test_recon_rows_carry_every_case_and_state_with_the_three_ratios():
    rows = R.recon_rows(_shell_doc(), _bd_doc())
    by = {(r["case"], r["state"]): r for r in rows}
    assert set(by) == {(c, s) for c in "abc" for s in ("parked", "rot")}
    p = by[("b", "parked")]
    assert p["shell"] == 10.0 and p["bd_sonata"] == 11.0 and p["bd_deck"] == 10.6
    assert p["r_vs_sonata"] == pytest.approx(10.0 / 11.0 - 1.0) and p["r_vs_deck"] == pytest.approx(10.0 / 10.6 - 1.0)
    assert p["chain_error"] == pytest.approx(0.0, abs=1e-12)
    r = by[("c", "rot")]
    assert r["shell"] == 13.0 and r["bd_sonata"] == 14.4 and r["operator"] == "K_eff"
    assert r["r_kg_vs_sonata"] == pytest.approx(14.0 / 14.4 - 1.0)  # the K + K_G solve beside the K_eff one (the centrifugal split)


def test_flap_loads_blade_frame_without_precone_are_the_y_components_at_the_blade_heights():
    x = np.array([[0.0, 0.0, 10.0], [0.0, 0.0, 20.0], [0.0, 0.0, 5.0]])
    f = np.array([[0.0, 1.0, 0.0], [0.0, 2.0, 0.0], [3.0, 0.0, 0.0]])
    z, flap = R.flap_loads_blade_frame(x, f, precone_deg=0.0, center=(0.0, 0.0, 0.0))
    assert z.tolist() == [10.0, 20.0, 5.0] and flap.tolist() == [1.0, 2.0, 0.0]
    m = R.flap_moment(x, f, np.array([0.0, 15.0]), precone_deg=0.0, center=(0.0, 0.0, 0.0))
    assert m.tolist() == pytest.approx([1.0 * 10.0 + 2.0 * 20.0, 2.0 * 5.0])


def test_flap_at_rr_reads_the_profile_at_the_hub_datum_station():
    z = np.linspace(0.0, 117.0, 1171)
    w = z**2
    assert R.flap_at_rr(z, w, 0.5) == pytest.approx((0.5 * 120.97 - 3.97) ** 2, rel=1e-6)


def test_section_ratios_use_the_condensed_bending_stiffness_of_each_file():
    def block(k44, k55):
        k = np.diag([1e9, 1e9, 1e10, k44, k55, 1e8])
        return "\n".join("\t " + " ".join(f"{v:.16e}" for v in row) for row in k)

    def fil(eta_k):
        parts = ["header", "2   station_total", " ---------------------- DISTRIBUTED PROPERTIES---------------------------------"]
        for eta, (k44, k55) in eta_k:
            parts += [f"\t {eta:.6f} ", block(k44, k55), "", block(1.0, 1.0), ""]
        return "\n".join(parts)

    deck, sonata = fil([(0.0, (2e9, 3e9)), (1.0, (4e8, 6e8))]), fil([(0.0, (1e9, 3e9)), (1.0, (4e8, 5e8))])
    s = R.section_profiles(deck, sonata, shell_ratio_eta=[0.0, 1.0], shell_ratio=[1.1, 1.0], length=100.0)
    assert s["z"].tolist() == [0.0, 100.0]
    assert s["ei_deck"].tolist() == pytest.approx([2e9, 4e8]) and s["ei_sonata"].tolist() == pytest.approx([1e9, 4e8])
    assert s["ei_shell"].tolist() == pytest.approx([2.2e9, 4e8])


def test_eb_rows_give_the_inverse_stiffness_ratio_for_a_uniformly_scaled_profile():
    z = np.linspace(0.0, 100.0, 201)
    s = {"z": z, "ei_deck": np.full_like(z, 1e9), "ei_sonata": np.full_like(z, 0.9e9), "ei_shell": np.full_like(z, 1.08e9)}
    m = 0.5 * (100.0 - z) ** 2
    e = R.eb_row(s, m)
    assert e["shell_vs_deck"] == pytest.approx(1.0 / 1.08 - 1.0, rel=1e-12)
    assert e["shell_vs_sonata"] == pytest.approx(0.9 / 1.08 - 1.0, rel=1e-12)
    assert e["deck_vs_sonata"] == pytest.approx(0.9 - 1.0, rel=1e-12)


def test_mean_ei_ratio_over_the_s1_band_uses_eta_between_0_2_and_0_85():
    eta = np.array([0.0, 0.1, 0.3, 0.5, 0.8, 0.9])
    ratio = np.array([5.0, 5.0, 1.1, 1.2, 1.3, 9.0])
    assert R.band_mean(eta, ratio) == pytest.approx((1.1 + 1.2 + 1.3) / 3.0)


# ---------------------------------------------------------------- the sensitivity replay (Q3)
def _of_doc():
    z = [0.0, 1.0, 2.0]
    return {"sets": {"carrier_fo": {"flex": {"z_qp": z, "bd": {"flap": [0.0, 1.0, 3.0], "edge": [0.0, 0.1, 0.2], "rdzr_deg": [0.0, 0.1, 0.2]}}, "shortening": {"posthoc_total_axis": {"class": "carries"}}}}}


def test_sens_set_replaces_only_the_flap_channel_of_the_carrier_set_on_the_sets_own_stations():
    doc = _of_doc()
    out = R.sens_set(doc, "carrier_fo", np.array([0.0, 1.0, 2.0]), np.array([0.0, 1.5, 3.5]))
    s = out["sets"]["carrier_fo"]
    assert s["flex"]["bd"]["flap"] == [0.0, 1.5, 3.5] and s["flex"]["bd"]["edge"] == [0.0, 0.1, 0.2]
    assert doc["sets"]["carrier_fo"]["flex"]["bd"]["flap"] == [0.0, 1.0, 3.0]  # the input is not edited
    # BeamDyn's driver stations differ from OpenFAST's output stations by < 0.05 m: the profile is interpolated onto the set's own
    out2 = R.sens_set(doc, "carrier_fo", np.array([0.0, 0.5, 1.0, 1.5, 2.001]), np.array([0.0, 0.75, 1.5, 2.5, 3.5]), new_name="x")
    assert out2["sets"]["x"]["flex"]["bd"]["flap"] == pytest.approx([0.0, 1.5, 3.5], abs=2e-3)
    assert out2["sets"]["carrier_fo"]["flex"]["bd"]["flap"] == [0.0, 1.0, 3.0]
    with pytest.raises(ValueError):  # the new profile must cover the set's stations to within 0.05 m
        R.sens_set(doc, "carrier_fo", np.array([0.0, 1.0]), np.array([0.0, 1.0]))


def test_sens_rows_are_the_differences_of_the_flap_variant_against_our_field():
    instr = {"sets": {"t76_deck": {"variants": {"V0_ours": {"fed": {"power": 100.0, "torque": 50.0, "thrust": 10.0}, "D_fed": {"D1": -4.0, "D2": -4.0, "D3": -11.0}},
                                                "V2_flap": {"fed": {"power": 99.5, "torque": 49.75, "thrust": 9.96}, "D_fed": {"D1": -4.5, "D2": -4.5, "D3": -11.3}}}}}}
    r = R.sens_rows(instr, ["t76_deck"])["t76_deck"]
    assert r["delta_pp"] == pytest.approx({"D1": -0.5, "D2": -0.5, "D3": -0.3})
    assert r["delta_means_pct"] == pytest.approx({"power": -0.5, "torque": -0.5, "thrust": -0.4})


# ---------------------------------------------------------------- the M3' case
def test_m3p_case_yaml_drops_the_web_floor_and_closes_the_tip_cap_option():
    text = "mesh:\n  generator:\n    params:\n      chord_divisions: 20\n      web_min_thickness: 0.001\n      span_aspect: 1.0\nsolver:\n  type: x\n"
    out = R.m3p_case_yaml(text)
    assert "web_min_thickness" not in out and "tip_cap: false" in out
    assert "chord_divisions: 20" in out and "span_aspect: 1.0" in out and "type: x" in out
    with pytest.raises(ValueError):
        R.m3p_case_yaml("mesh: {generator: {params: {}}}\nsolver: {}\n")  # nothing to drop: the case is not the run's
