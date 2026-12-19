"""L5 T76 (logs/l5_twoway/t76/README.md 3, gate G-E): ``tools/l5tw_t76_sections.py``, the S-1 sections re-extracted on the current tree and the Euler-Bernoulli predictions of L23 on them.

Only the pure part is tested here (the extraction is a job: PETSc, the N20 mesh).  The hand cases pin the L23 convention: stations with an invalid EI (non-finite or <= 0) are dropped on BOTH sides, the cantilever length is the
largest z of the extraction BEFORE the drop.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t76_core as CORE  # noqa: E402
import l5tw_t76_sections as S  # noqa: E402


def test_eb_tip_response_takes_the_cantilever_length_explicitly():
    z = np.linspace(0.0, 90.0, 901)
    ei = np.full_like(z, 1e6)
    w = CORE.eb_tip_response(z, ei, 1.0 * (100.0 - z), length=100.0)
    assert w == pytest.approx(np.trapezoid((100.0 - z) ** 2 / 1e6, z))
    assert CORE.eb_tip_response(z, ei, 1.0 * (90.0 - z)) == pytest.approx(np.trapezoid((90.0 - z) ** 2 / 1e6, z))


def test_s1_grid_drops_the_invalid_stations_on_both_sides_and_keeps_the_length_before_the_drop():
    r = {"z": [10.0, 50.0, 90.0, 115.0], "ei_flap": [4.0, 2.0, np.nan, 0.5], "ei_flap_bd": [4.0, 2.0, 1.0, -1.0]}
    g = S.s1_grid(r, sonata_over_deck=lambda z: np.full_like(np.asarray(z, float), 0.9))
    assert g["z"].tolist() == [10.0, 50.0] and g["length"] == 115.0
    assert g["ei_sonata"].tolist() == pytest.approx([3.6, 1.8]) and g["ei_shell"].tolist() == [4.0, 2.0]


def test_s1_eb_reproduces_the_l23_formulas_for_the_tip_force_and_the_uniform_load():
    z = np.linspace(5.0, 95.0, 91)
    r = {"z": z.tolist(), "ei_flap": (1.05e6 * np.ones_like(z)).tolist(), "ei_flap_bd": (1e6 * np.ones_like(z)).tolist()}
    g = S.s1_grid(r, sonata_over_deck=lambda zz: np.ones_like(np.asarray(zz, float)))
    out = S.l23_predictions(g)
    assert out["LC2"] == pytest.approx(1.0 / 1.05 - 1.0, rel=1e-12) and out["LC4"] == pytest.approx(1.0 / 1.05 - 1.0, rel=1e-12)
