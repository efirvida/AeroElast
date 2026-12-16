"""L5 two-way T53 (H-W3b): the BeamDyn-free parts of ``tools/l5tw_t53_bd.py`` (rescaling of the totals, load rows, definitions at a station).

The BeamDyn driver itself is not run in the tests; the pipeline gate against the stored T24 cross values is part of the table stage (README A.4).
"""

import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t53_bd as B  # noqa: E402


def test_total_rescales_every_quantity_about_the_base_state():
    base = {"rdzr": np.array([-0.2, -0.4]), "flap": np.array([0.0, 1.0])}
    loaded = {
        "rdzr": base["rdzr"] + 0.01 * np.array([-3.0, -4.0]),
        "flap": base["flap"] + 0.01 * np.array([2.0, 5.0]),
    }
    t = B.total(base, loaded, 0.01)
    assert t["rdzr"] == pytest.approx([-3.2, -4.4])
    assert t["flap"] == pytest.approx([2.0, 6.0])
    full = B.total(base, loaded, 1.0)
    assert full["rdzr"] == pytest.approx(loaded["rdzr"])


def test_scaled_rows_scale_forces_and_moments_but_not_the_station_coordinate_or_the_input():
    rows = np.array([[0.3, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]])
    out = B.scaled(rows, 0.5)
    assert out[0].tolist() == [0.3, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
    assert rows[0, 1] == 1.0


def test_stations_interpolate_at_x_R_minus_hub():
    z = np.linspace(0.0, 117.0, 118)
    out = B.stations(z, {"rdzr": -0.05 * z})
    assert out["0.95"]["rdzr"] == pytest.approx(-0.05 * (0.95 * 120.97 - 3.97))
    assert set(out) == {"0.6", "0.8", "0.95"}


def test_stations_outside_the_profile_is_an_error_not_a_clamp():
    with pytest.raises(ValueError):
        B.stations(np.linspace(0.0, 100.0, 11), {"rdzr": np.zeros(11)})


def test_the_constants_match_the_cross_tool_recipe():
    assert (B.UP, B.PRECONE, B.LIN_SCALE) == (4.0, -4.0, 0.01)
    assert B.OMEGA == pytest.approx(7.56 * 2.0 * np.pi / 60.0)


def test_load_rows_bins_the_blade_frame_points_with_the_blade_frame_forces(monkeypatch, tmp_path):
    """The coned run stores rotor-frame forces on coned coordinates: ``bin_rows`` must see both in the blade frame (the first launch of this tool passed the coned points and was caught by the F2 / F3 gate)."""
    import l5tw_t5d_core as C5D

    X = np.array([[0.0, 1.0, 10.0], [0.5, -1.0, 20.0]])
    F = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])
    f = tmp_path / "means.npz"
    np.savez(f, X=X, F=F)
    monkeypatch.setitem(B.MEANS, "fake", f)
    seen = {}

    def fake_bin_rows(Xb, Fb, kp):
        seen.update(X=Xb, F=Fb, kp=kp)
        return (np.zeros((1, 7)),)

    h = {"bp": SimpleNamespace(bin_rows=fake_bin_rows), "kp_bd": "kp"}
    B.load_rows(h, "fake")
    assert seen["X"] == pytest.approx(C5D.to_blade_frame_points(X, -4.0, (0.0, 0.0, -3.97)))
    assert seen["F"] == pytest.approx(C5D.to_blade_frame_vectors(F, -4.0))
    assert abs(seen["X"][1, 2] - X[1, 2]) > 1e-3  # the coning is not the identity
    assert seen["kp"] == "kp"
