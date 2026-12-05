"""L5 two-way T8: the tables of ``tools/l5tw_t8_report.py`` on a synthetic run JSON with a known nonlinearity (closed forms)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t8_report as R  # noqa: E402

Z = np.linspace(1.0, 100.0, 100)
RR = Z + 3.97  # strip radius = z + hub (not used for anything but the fraction)


def doc():
    """Shell twist per unit load t(z) (1 + a lam) z/100 deg; BD twist (1 + 2 a lam) z/100; flap 10 (1 - 0.1 lam)."""
    a = -0.3
    d = {"strips": {"z": Z.tolist(), "r": RR.tolist()}, "linear": {}, "nl": {}, "bd": {}}
    for state in ("parked", "rot"):
        d["linear"][state] = {"full": {"tip_flap_y_m": 10.0, "tip_edge_x_m": 1.0, "production_deg": (Z / 100.0).tolist()}}
        scales = {}
        for lam in (0.01, 0.5, 1.0):
            scales[f"{lam:g}"] = {"tip_flap_y_m": 10.0 * (1 - 0.1 * lam), "tip_edge_x_m": 1.0, "production_deg": ((1 + a * lam) * Z / 100.0).tolist(),
                                  "iterations": 3, "residual": 1e-6}
        d["nl"][state] = {"full": {"converged": True, "halvings": 0, "scales": scales}}
        bz = np.linspace(0.0, 100.0, 21)
        d["bd"][state] = {"full": {"z": bz.tolist(), **{f"{lam:g}": {"u": np.column_stack([np.ones_like(bz), 10 * (1 - 0.1 * lam) * np.ones_like(bz), bz * 0]).tolist(),
                                                              "twist_deg": ((1 + 2 * a * lam) * bz / 100.0).tolist()} for lam in (0.01, 0.5, 1.0)}}}
    return d


def test_station_reads_interpolate_both_profiles_at_the_same_span():
    d = doc()
    rd = R.at_stations(d, doc()["nl"]["rot"]["full"]["scales"]["1"]["production_deg"], d["bd"]["rot"]["full"]["z"], d["bd"]["rot"]["full"]["1"]["twist_deg"])
    # r/R f -> r = f (z_end + hub); z = r - hub
    for f, v in rd.items():
        z0 = f * RR[-1] - 3.97
        assert v["shell_deg"] == pytest.approx(0.7 * z0 / 100.0, rel=1e-6)
        assert v["bd_deg"] == pytest.approx(0.4 * z0 / 100.0, rel=1e-6)


def test_table_rows_carry_nonlinear_minus_linear_for_shell_and_beamdyn():
    t = R.summarise(doc())
    row = t["rot"]["full"]
    # twist at 0.95: shell nl(1) - nl(0.01) = a (1 - 0.01) z0/100 ; BD twice that
    z0 = 0.95 * RR[-1] - 3.97
    assert row["shell_nl_minus_lin_deg"][0.95] == pytest.approx(-0.3 * 0.99 * z0 / 100.0, rel=1e-6)
    assert row["bd_nl_minus_lin_deg"][0.95] == pytest.approx(-0.6 * 0.99 * z0 / 100.0, rel=1e-6)
    assert row["captured_fraction"][0.95] == pytest.approx(0.5, rel=1e-6)


def test_linear_limit_is_the_smallest_scale_against_the_linear_solve():
    t = R.summarise(doc())
    ll = t["parked"]["full"]["linear_limit"]
    assert ll["scale"] == 0.01
    assert ll["tip_flap_rel"] == pytest.approx(abs(10 * (1 - 0.001) - 10.0) / 10.0, rel=1e-9)
    assert ll["twist_max_abs_deg"] == pytest.approx(0.3 * 0.01 * Z[-1] / 100.0, rel=1e-6)


def test_missing_nonlinear_state_is_reported_not_invented():
    d = doc()
    d["nl"]["rot"]["full"] = {"converged": False, "halvings": 8, "scales": {}}
    t = R.summarise(d)
    assert t["rot"]["full"]["converged"] is False and "shell_nl_minus_lin_deg" not in t["rot"]["full"]


def test_initial_stress_update_uses_the_same_schema_under_its_own_key():
    d = doc()
    d["kg"] = d["nl"]
    assert R.summarise(d, "kg") == R.summarise(d, "nl")
    assert R.summarise({"nl": d["nl"], "linear": d["linear"], "bd": d["bd"], "strips": d["strips"]}, "kg") == {}
    md = R.tables(d, R.summarise(d, "kg"), "kg", "initial-stress")
    assert "initial-stress" in md and "captured fraction" in md
