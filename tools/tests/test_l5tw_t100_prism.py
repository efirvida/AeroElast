"""L5 T100 (logs/l5_twoway/t100/README.md sections 3 and 5): the pure parts of ``tools/l5tw_t100_prism.py`` (laminate audit, web cavity, the layup scaling of the web variant, the decision rule).

Written BEFORE the module existed (RED first).  References are hand arithmetic: the membrane stiffness of a 0 degree orthotropic ply (``A66 = t G12``,
``A11 = t E1 / (1 - nu12 nu21)`` with ``nu21 = nu12 E2 / E1``), the cavity of a web between two caps of known thickness, and the rule of README section 5.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import l5tw_t100_prism as P  # noqa: E402


def test_the_expected_membrane_stiffness_of_zero_degree_plies_is_the_textbook_one():
    mats = {"uni": {"E": [40.0e9, 10.0e9, 10.0e9], "nu": [0.3, 0.3, 0.3], "G": [4.0e9, 3.0e9, 3.0e9]}, "iso": {"E": 70.0e9, "nu": 0.3, "G": None}}
    out = P.expected_membrane([["uni", 0.01, 0.0], ["uni", 0.03, 0.0], ["iso", 0.002, 0.0]], mats)
    nu21 = 0.3 * 10.0e9 / 40.0e9
    assert out["A66"] == pytest.approx(0.04 * 4.0e9 + 0.002 * 70.0e9 / (2 * 1.3), rel=1e-12)
    assert out["A11"] == pytest.approx(0.04 * 40.0e9 / (1 - 0.3 * nu21) + 0.002 * 70.0e9 / (1 - 0.09), rel=1e-12)
    assert out["A22"] == pytest.approx(0.04 * 10.0e9 / (1 - 0.3 * nu21) + 0.002 * 70.0e9 / (1 - 0.09), rel=1e-12)


def test_an_off_axis_ply_is_refused_not_guessed():
    with pytest.raises(ValueError, match="0 deg"):
        P.expected_membrane([["uni", 0.01, 45.0]], {"uni": {"E": [1.0, 1.0, 1.0], "nu": [0.3] * 3, "G": [1.0] * 3}})


def test_the_cavity_of_a_web_is_the_oml_span_minus_the_cap_thickness_projected_on_the_web():
    # a vertical web between two horizontal caps: OML feet 1.0 m apart, caps 0.04 m (0.02 half) and 0.02 m thick, outward normals along +-z, inset along the inward normals
    P0, P1 = np.array([0.0, 0.0, 0.0]), np.array([0.0, 0.0, 1.0])
    n0, n1 = np.array([0.0, 0.0, 1.0]), np.array([0.0, 0.0, -1.0])  # inward normals (the direction of the inset)
    out = P.web_cavity(P0, P1, 0.02, 0.01, n0, n1)
    assert out["h_oml"] == pytest.approx(1.0) and out["h_mid"] == pytest.approx(1.0 - 0.02 - 0.01)
    assert out["h_cavity"] == pytest.approx(1.0 - 0.04 - 0.02)
    assert out["ratio"] == pytest.approx((1.0 - 0.06) / 0.97)
    tilted = P.web_cavity(P0, P1, 0.02, 0.01, np.array([np.sin(0.3), 0.0, np.cos(0.3)]), n1)  # a cap whose normal is 0.3 rad off the web direction: its thickness projects with cos
    assert tilted["h_cavity"] == pytest.approx(1.0 - 0.04 * np.cos(0.3) - 0.02, abs=1e-12)


def test_the_web_variant_scales_every_ply_of_the_layups_that_only_the_web_uses():
    tables = {"layups": [[["a", 0.01, 0.0], ["b", 0.02, 0.0]], [["a", 0.05, 0.0]], [["c", 0.01, 0.0]]], "materials": {}, "surfaces": ["skin", "web0", "web1"]}
    layup_surface = {0: {"web0"}, 1: {"skin"}, 2: {"web1"}}
    out = P.scale_web_layups(tables, layup_surface, {"web0": 0.9, "web1": 0.8})
    assert out["layups"][0] == [["a", pytest.approx(0.009), 0.0], ["b", pytest.approx(0.018), 0.0]]
    assert out["layups"][1] == [["a", 0.05, 0.0]]  # the skin is not touched
    assert out["layups"][2] == [["c", pytest.approx(0.008), 0.0]]
    assert tables["layups"][0][0][1] == 0.01  # the input is not modified
    with pytest.raises(ValueError, match="skin and a web"):
        P.scale_web_layups(tables, {0: {"web0", "skin"}, 1: {"skin"}, 2: {"web1"}}, {"web0": 0.9, "web1": 0.8})


def test_decision_D1_names_the_section_model_defect_and_its_sub_cause():
    # |Delta_P| beyond eps_P -> H1; the variant that brings c back inside eps_P is the sub-cause
    res = P.decide_D1(c_P=-0.015, c_S=-0.0709, eps_P=0.03, variants={"rigid": -0.016, "Q": -0.014, "web": -0.066})
    assert res["class"] == "SECTION MODEL (H1)" and res["sub_cause"] == ["web"]
    none = P.decide_D1(c_P=-0.015, c_S=-0.0709, eps_P=0.03, variants={"rigid": -0.016, "Q": -0.014, "web": -0.020})
    assert none["class"] == "SECTION MODEL (H1)" and none["sub_cause"] == []
    ok = P.decide_D1(c_P=-0.066, c_S=-0.0709, eps_P=0.03, variants={})
    assert ok["class"] == "H1 EXCLUDED"
    assert P.decide_D1(c_P=-0.0709 + 0.03, c_S=-0.0709, eps_P=0.03, variants={})["class"] == "H1 EXCLUDED"  # the boundary counts as inside


def test_the_resolution_eps_P_is_the_sum_of_its_four_terms():
    assert P.eps_P(eps_ver=0.001, c_n14=-0.060, c_n20=-0.063, read_values=[-0.063, -0.060, -0.065], eps_S=0.0048) == pytest.approx(0.001 + 0.003 + 0.005 + 0.0048)
