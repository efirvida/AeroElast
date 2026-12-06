"""T11c pure helpers: the exact elastica against its published table, edge weights, error bookkeeping."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t11c_core as C  # noqa: E402


def test_sze_strip_constants():
    assert C.EI == pytest.approx(100.0)  # alpha = P L^2 / EI = P for L = 10
    assert C.L == 10.0 and C.NU == 0.0


@pytest.mark.parametrize("alpha", [1.0, 2.0])
def test_elastica_matches_the_published_table(alpha):
    w_ref, u_ref = C.PUBLISHED[alpha]
    r = C.elastica_tip(alpha)
    assert r["w"] == pytest.approx(w_ref, abs=6e-6)
    assert r["u"] == pytest.approx(u_ref, abs=6e-6)


def test_elastica_small_load_is_the_linear_beam_and_tip_slope_closed_form():
    a = 0.01
    r = C.elastica_tip(a)
    assert r["w"] == pytest.approx(a / 3.0, rel=2e-3)  # w = P L^3 / 3EI
    assert r["theta"] == pytest.approx(a / 2.0, rel=2e-3)  # theta = P L^2 / 2EI
    assert C.elastica_tip(0.0) == {"w": 0.0, "u": 0.0, "theta": 0.0}


def test_elastica_is_monotone_in_load_and_the_tip_stays_inside_the_unit_disc():
    rs = [C.elastica_tip(a) for a in (0.5, 1, 2, 3, 4)]
    assert all(b["theta"] > a["theta"] and b["w"] > a["w"] and b["u"] < a["u"] for a, b in zip(rs, rs[1:]))
    assert all(np.hypot(r["w"], 1.0 + r["u"]) < 1.0 for r in rs)


@pytest.mark.parametrize("n,quad", [(2, False), (5, False), (3, True), (5, True)])
def test_edge_weights_sum_to_one_and_follow_the_rule(n, quad):
    w = C.edge_weights(n, quad)
    assert w.sum() == pytest.approx(1.0)
    if quad and n == 3:
        assert w == pytest.approx([1 / 6, 4 / 6, 1 / 6])
    if not quad and n == 5:
        assert w == pytest.approx([0.125, 0.25, 0.25, 0.25, 0.125])


def test_error_table_and_first_exceeding():
    ref = C.elastica_tip(2.0)
    rows = C.error_table([{"alpha": 2.0, "w": ref["w"] * 1.02, "u": ref["u"] * 0.97}, {"alpha": 1.0, "w": C.elastica_tip(1.0)["w"], "u": C.elastica_tip(1.0)["u"]}])
    assert rows[0]["ew"] == pytest.approx(2.0) and rows[0]["eu"] == pytest.approx(3.0)  # u < 0: 0.97 u is a smaller shortening
    assert rows[1]["ew"] == pytest.approx(0.0, abs=1e-9)
    assert C.first_exceeding(rows, "ew", 1.0) == pytest.approx(rows[0]["phi"])
    assert C.first_exceeding(rows, "ew", 5.0) is None
    assert np.isnan(C.rel_err(1.0, 0.0))
