"""L5 two-way T101: the pure parts of ``tools/l5tw_t101_bd.py`` (BeamDyn standalone on the 0R blade: N30 loads, preload off, discretisation floor; pre-set ``logs/l5_twoway/t101/README.md`` sections 3, 4)."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t101_bd as BD  # noqa: E402


def rec(base: float, lin: float, nl: float) -> dict:
    """One field record: station twist (rdzr, deg) of the base state and of the linear and nonlinear totals at the three stations."""
    st = {"0.6": 1.0, "0.8": 2.0, "0.95": 3.0}  # a station-dependent offset so that the station keys are not interchangeable
    return {"base": {k: {"rdzr": base * v} for k, v in st.items()}, "lin": {k: {"rdzr": lin * v} for k, v in st.items()}, "nl": {k: {"rdzr": nl * v} for k, v in st.items()}}


def test_terms_nl_term_is_bdlin_minus_bdnl_per_station():
    t = BD.terms(rec(-0.1, -1.0, -1.5))
    assert t["0.8"]["BDlin"] == pytest.approx(-2.0) and t["0.8"]["BDnl"] == pytest.approx(-3.0)
    assert t["0.8"]["nl_term"] == pytest.approx(1.0)
    assert t["0.95"]["nl_term"] == pytest.approx(1.5)
    assert t["0.6"]["base"] == pytest.approx(-0.1)


def test_load_induced_linear_twist_is_total_minus_base():
    t = BD.terms(rec(-0.1, -1.0, -1.5))
    assert t["0.8"]["lin_induced"] == pytest.approx(-2.0 - (-0.2))


def test_preload_effect_is_the_difference_of_the_load_induced_linear_twist_with_and_without_rotation():
    w = rec(-0.4, -1.0, -1.5)
    z = rec(0.0, -0.9, -1.4)
    d = BD.preload_effect(w, z)
    # load-induced with rotation: (-1.0 + 0.4) = -0.6 ; without: -0.9 ; effect = +0.3 at station factor 1
    assert d["0.6"] == pytest.approx(0.3)
    assert d["0.95"] == pytest.approx(0.9)


def test_mesh_delta_reports_every_term_first_minus_second():
    a, b = rec(-0.1, -1.00, -1.5), rec(-0.1, -1.01, -1.49)
    d = BD.mesh_delta(a, b)
    assert d["0.8"]["BDlin"] == pytest.approx(0.02) and d["0.8"]["BDnl"] == pytest.approx(-0.02) and d["0.8"]["base"] == pytest.approx(0.0)
    assert d["0.8"]["nl_term"] == pytest.approx(0.04)


def test_prediction_check_is_a_closed_interval():
    assert BD.check_interval(0.0, -0.05, 0.10)["hit"]
    assert BD.check_interval(0.10, -0.05, 0.10)["hit"]
    miss = BD.check_interval(0.1001, -0.05, 0.10)
    assert not miss["hit"] and miss["excess"] == pytest.approx(0.0001)
    assert BD.check_interval(-0.07, -0.05, 0.10)["excess"] == pytest.approx(-0.02)


def test_control_is_a_gate_on_the_relative_difference():
    assert BD.control_ok(0.0) and BD.control_ok(9.9e-7) and not BD.control_ok(1.1e-6)


def test_use_omega_and_use_blade_restore_the_module_values():
    import l5tw_t53_bd as B

    old_o, old_s = B.OMEGA, B.SONATA
    with BD.use_omega(0.0), BD.use_blade(Path("/nonexistent/blade.dat")):
        assert B.OMEGA == 0.0 and B.SONATA == Path("/nonexistent/blade.dat")
    assert B.OMEGA == old_o and B.SONATA == old_s
    with pytest.raises(RuntimeError), BD.use_omega(0.0):
        raise RuntimeError("boom")
    assert B.OMEGA == old_o


def test_field_registry_names_the_two_load_sets():
    assert BD.FIELDS["n20"].name == "means.npz" and "t64" in str(BD.FIELDS["n20"])
    assert BD.FIELDS["n30"].name == "means.npz" and "t69" in str(BD.FIELDS["n30"])
