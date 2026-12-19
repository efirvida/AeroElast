"""L5 T79 (logs/l5_twoway/t79/README.md sections 2 and 6): the table reduction and the Euler-Bernoulli reproduction of the study's tip predictions.

Written BEFORE ``tools/l5tw_t79_tables.py`` and ``tools/l5tw_t79_eb.py`` existed (RED first).  The closed-form cases pin the integral; the last test is gate G-E of the README: the
study's printed values (``odd/tasks/l5-causal-study.md`` section 0 item 1, section J) from the stored products, each within 0.05 pp.  A mismatch there is a finding, not a tolerance to widen.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
import l5tw_t79_eb as EB  # noqa: E402
import l5tw_t79_tables as TB  # noqa: E402

DECK = REPO / "logs/l3v2/bd_variants/deck_table.json"
SHELL = REPO / "logs/l3v2/sections/shell.json"
SONATA = REPO / "logs/l3v2/p7n71/sections/sonata_yaml.json"
MEANS = REPO / "logs/l5_twoway/t64/long/means.npz"
stored = pytest.mark.skipif(not (DECK.exists() and SHELL.exists() and SONATA.exists() and MEANS.exists()), reason="stored products absent")


# ---------------------------------------------------------------- Euler-Bernoulli on closed forms
def test_tip_deflection_of_a_point_load_matches_the_closed_form():
    big_l, a, ei, force = 117.0, 100.0, 5.0e9, 2.0e5
    z = np.linspace(0.0, big_l, 4)
    got = EB.tip_deflection(z, np.full_like(z, ei), np.array([a]), np.array([force]), length=big_l)
    assert got == pytest.approx(force / ei * (big_l * a**2 / 2.0 - a**3 / 6.0), rel=1e-4)


def test_tip_deflection_of_a_uniform_load_matches_q_l4_over_8ei():
    big_l, ei, q = 117.0, 3.0e9, 1.0e3
    n = 2000
    edges = np.linspace(0.0, big_l, n + 1)
    zs, w = 0.5 * (edges[1:] + edges[:-1]), np.diff(edges)
    z = np.linspace(0.0, big_l, 3)
    got = EB.tip_deflection(z, np.full_like(z, ei), zs, np.full(n, q), weights=w, length=big_l)
    assert got == pytest.approx(q * big_l**4 / (8.0 * ei), rel=2e-3)


def test_tip_deflection_is_inversely_proportional_to_a_uniform_stiffness_scale():
    zs, f = np.array([20.0, 60.0, 110.0]), np.array([1.0e4, 2.0e4, 3.0e4])
    z = np.linspace(0.0, 117.0, 26)
    ei = 1.0e9 * (1.0 + 0.5 * np.cos(z / 40.0))
    a = EB.tip_deflection(z, ei, zs, f, length=117.0)
    b = EB.tip_deflection(z, 2.0 * ei, zs, f, length=117.0)
    assert a / b == pytest.approx(2.0, rel=1e-9)


def test_agrees_with_the_t76_integrator_on_the_same_loads():
    import l5tw_t76_core as T76

    z = np.linspace(0.0, 117.0, 26)
    ei = 4.0e9 * (1.2 - z / 200.0)
    zs, f = np.linspace(1.0, 116.0, 50), np.linspace(1.0e3, 2.0e4, 50)
    w = np.full(50, 2.3)
    fine = np.linspace(0.0, 117.0, 4681)
    m = T76.moment_from_loads(fine, zs, f * w)
    ref = T76.eb_tip_response(fine, np.interp(fine, z, ei), m, length=117.0)
    assert EB.tip_deflection(z, ei, zs, f, weights=w, length=117.0) == pytest.approx(ref, rel=1e-4)


# ---------------------------------------------------------------- the table reduction
@stored
def test_decompose_equals_the_l3v2_beamdyn_reduction_on_every_deck_station():
    import l3v2_beamdyn as L3

    table = TB.load(DECK)
    for K in table["K"]:
        mine, theirs = TB.decompose(K), L3.decompose(K)
        assert mine["ea"] == pytest.approx(theirs["ea"])
        assert mine["lo"] == pytest.approx(theirs["lo"]) and mine["hi"] == pytest.approx(theirs["hi"])
        assert mine["gj_sc"] == pytest.approx(theirs["gj_sc"])
        assert np.allclose(mine["offset"], theirs["offset"])


@stored
def test_diagonal_entries_are_the_study_definition_k33_edge_k44_flap_k55_torsion():
    table = TB.load(DECK)
    i = table["eta"].index(0.5)
    K = table["K"][i]
    assert TB.edge(K) == K[3, 3] and TB.flap(K) == K[4, 4] and TB.torsion_raw(K) == K[5, 5]
    assert TB.edge(K) > TB.flap(K)


@stored
def test_band_selects_the_stations_of_the_closed_range():
    table = TB.load(DECK)
    idx = TB.band(table["eta"], 0.2, 0.85)
    assert [round(table["eta"][i], 4) for i in idx] == [round(0.2 + 0.05 * k, 4) for k in range(14)]


@stored
def test_band_mean_of_diagonal_ratios_reproduces_the_study_numbers_of_section_0():
    deck, shell, son = TB.load(DECK), TB.load(SHELL), TB.load(SONATA)
    idx = TB.band(deck["eta"], 0.2, 0.85)

    def mean_ratio(a, b, f):
        return float(np.mean([f(a["K"][i]) / f(b["K"][i]) for i in idx]))

    assert mean_ratio(shell, deck, TB.flap) == pytest.approx(1.044, abs=1e-3)
    assert mean_ratio(son, deck, TB.flap) == pytest.approx(0.956, abs=1e-3)
    assert mean_ratio(shell, son, TB.flap) == pytest.approx(1.096, abs=1e-3)
    assert mean_ratio(shell, deck, TB.edge) == pytest.approx(0.953, abs=1e-3)
    assert mean_ratio(son, deck, TB.edge) == pytest.approx(0.872, abs=1e-3)
    assert mean_ratio(shell, son, TB.edge) == pytest.approx(1.095, abs=1e-3)


# ---------------------------------------------------------------- gate G-E: the study's tip predictions from the stored products
@stored
def test_study_tip_predictions_are_reproduced_within_005_pp():
    r = EB.study_predictions(DECK, SHELL, SONATA, MEANS)
    assert r["flap_shell_vs_sonata_pct"] == pytest.approx(-8.15, abs=0.05)
    assert r["flap_shell_vs_deck_pct"] == pytest.approx(-4.01, abs=0.05)
    assert r["flap_deck_vs_sonata_pct"] == pytest.approx(-4.31, abs=0.05)
    assert r["edge_shell_vs_sonata_pct"] == pytest.approx(-4.10, abs=0.05)


# ---------------------------------------------------------------- README section 6, informational: the CLT spliced into a table
@stored
def test_splicing_a_table_s_own_values_back_into_itself_changes_nothing():
    deck = TB.load(DECK)
    idx = TB.band(deck["eta"], 0.2, 0.85)
    own = {"etas": [deck["eta"][i] for i in idx], "flap": [TB.flap(deck["K"][i]) for i in idx], "edge": [TB.edge(deck["K"][i]) for i in idx]}
    r = EB.splice_effect(DECK, own, MEANS)
    assert r["flap_pct"] == pytest.approx(0.0, abs=1e-9) and r["edge_pct"] == pytest.approx(0.0, abs=1e-9)


@stored
def test_splicing_a_uniformly_stiffer_band_shortens_the_tip_deflection():
    deck = TB.load(DECK)
    idx = TB.band(deck["eta"], 0.2, 0.85)
    stiff = {"etas": [deck["eta"][i] for i in idx], "flap": [1.1 * TB.flap(deck["K"][i]) for i in idx], "edge": [1.1 * TB.edge(deck["K"][i]) for i in idx]}
    r = EB.splice_effect(DECK, stiff, MEANS)
    assert -10.0 < r["flap_pct"] < -3.0 and -10.0 < r["edge_pct"] < -3.0
