"""S36(c) ``tools/l7b_beam.py``: the 1D cantilever against closed forms, the property transfer and the S-4 log parser.

Nothing here reads the blade, the deck or the shell table: a uniform beam has Euler-Bernoulli roots (beta L = 1.8751, 4.6941), the
modal energy shares sum to one, and the shell/deck ratio is held at the end stations.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l7b_beam as lb  # noqa: E402

L, EI, M = 10.0, 2.0e6, 50.0


def _freq(beta_l: float) -> float:
    return beta_l**2 / (2 * np.pi) * np.sqrt(EI / (M * L**4))


def test_uniform_cantilever_matches_the_euler_bernoulli_roots():
    n = 200
    f, _vec, _ke, _me = lb.cantilever_modes(np.full(n, EI), np.full(n, M), L, n_modes=2)
    assert f[0] == pytest.approx(_freq(1.8751040687), rel=1e-6)
    assert f[1] == pytest.approx(_freq(4.6940911330), rel=1e-6)


def test_frequency_scales_as_sqrt_ei_over_m():
    n = 100
    f0 = lb.cantilever_modes(np.full(n, EI), np.full(n, M), L, 1)[0][0]
    f1 = lb.cantilever_modes(np.full(n, 4 * EI), np.full(n, M), L, 1)[0][0]
    f2 = lb.cantilever_modes(np.full(n, EI), np.full(n, 4 * M), L, 1)[0][0]
    assert f1 / f0 == pytest.approx(2.0, rel=1e-12)
    assert f2 / f0 == pytest.approx(0.5, rel=1e-12)


def test_energy_shares_sum_to_one_and_the_first_order_shift_matches_a_small_perturbation():
    n = 120
    ei, m = np.full(n, EI), np.full(n, M)
    f, vec, ke, me = lb.cantilever_modes(ei, m, L, 1)
    u, t = lb.element_energy_shares(vec[:, 0], ei, m, ke, me)
    assert u.sum() == pytest.approx(1.0) and t.sum() == pytest.approx(1.0)
    eps = np.zeros(n)
    eps[: n // 3] = 1e-5  # +0.001 % EI in the clamped third
    f2 = lb.cantilever_modes(ei * (1 + eps), m, L, 1)[0][0]
    predicted = 0.5 * float((eps * u).sum())
    assert f2 / f[0] - 1 == pytest.approx(predicted, rel=1e-3)


def test_ratio_property_interpolates_the_ratio_and_holds_it_at_the_ends():
    z_st = np.array([2.0, 4.0, 6.0])
    deck_st = np.array([10.0, 10.0, 10.0])
    shell_st = np.array([11.0, 12.0, 9.0])
    z_el = np.array([0.5, 3.0, 5.0, 9.0])

    def deck(z):
        return np.full_like(np.asarray(z, float), 10.0)

    prop, ratio = lb.ratio_property(deck, z_st, shell_st, deck_st, z_el)
    assert ratio.tolist() == pytest.approx([1.1, 1.15, 1.05, 0.9])
    assert prop.tolist() == pytest.approx([11.0, 11.5, 10.5, 9.0])


def test_band_integrals_sum_to_the_total_mass_difference():
    ell = lb.BLADE_LENGTH / 10
    z_el = (np.arange(10) + 0.5) * ell
    dm = np.linspace(-1.0, 2.0, 10)
    bands = lb.band_integrals(z_el, dm, np.full(10, 5.0), ell)
    assert sum(b["dM_kg"] for b in bands) == pytest.approx(dm.sum() * ell)
    assert sum(b["deck_M_kg"] for b in bands) == pytest.approx(50.0 * ell)


def test_parse_s4_log_reads_the_test_print(tmp_path):
    log = tmp_path / "s4.out"
    log.write_text(
        "noise\n"
        "S-4 v2 parked 1st flap [Hz]: shell 0.518440 | BeamDyn p20 0.507083 (+2.2398%, asserted, bound 5%) | ElastoDyn MBC3 0.544 "
        "(-4.7059%, printed; ElastoDyn vs BeamDyn +7.2827%)\n"
        "S-4 v2 rotating 2nd flap [Hz]: shell 1.507110 | BeamDyn p20 1.508057 (-0.0626%, asserted, bound 5%) | ElastoDyn MBC3 1.6372 "
        "(-7.9%, printed; ElastoDyn vs BeamDyn +8.6%)\n"
    )
    got = lb.parse_s4_log(log)
    assert got["parked"]["1st flap"] == (0.518440, 0.507083, 0.544)
    assert got["rotating"]["2nd flap"] == (1.507110, 1.508057, 1.6372)
    assert "1st edge" not in got["parked"]
