"""The reader and the deck builder of the shear study (logs/dyn_shear/PRESET.md)."""

import numpy as np
import pytest

from tools import dynshear_decks as decks
from tools import dynshear_read as rd


def test_harmonics_recover_amplitude_phase_and_mean_with_higher_harmonics_present():
    psi = np.linspace(0, 4 * np.pi, 641)[:-1]
    x = 7.0 + 2.0 * np.cos(psi + 0.3) + 0.5 * np.cos(3 * psi - 1.0)
    mean, h = rd.harmonics(psi, x)
    assert mean == pytest.approx(7.0)
    assert abs(h[0]) == pytest.approx(2.0) and np.angle(h[0]) == pytest.approx(0.3)
    assert abs(h[2]) == pytest.approx(0.5) and np.angle(h[2]) == pytest.approx(-1.0)


def test_the_increment_removes_what_both_runs_share():
    psi = np.linspace(0, 4 * np.pi, 640, endpoint=False)
    tilt, shear = 3.0 * np.cos(psi + 1.0), 0.7 * np.cos(psi - 0.2)
    d = rd.harmonics(psi, tilt + shear)[1][0] - rd.harmonics(psi, tilt)[1][0]
    assert abs(d) == pytest.approx(0.7) and np.angle(d) == pytest.approx(-0.2)


@pytest.mark.parametrize(("amp", "deg", "ok"), [(1.049, 0.0, True), (1.051, 0.0, False), (1.0, 2.8, True), (1.0, -3.0, False)])
def test_a_row_needs_both_amplitude_and_phase(amp, deg, ok):
    assert rd.compare(amp * np.exp(1j * np.deg2rad(deg)), 1.0 + 0j)["pass"] is ok


def test_drift_sees_a_decaying_oscillation():
    t = np.arange(0, 60.0001, 0.025)
    psi = rd.OMEGA * t
    steady = rd.reading(t, psi, {"x": np.cos(psi)})["x"]["drift"]
    decaying = rd.reading(t, psi, {"x": np.exp(-0.01 * t) * np.cos(psi)})["x"]["drift"]
    assert steady < 1e-6 and decaying > 0.05


def test_set_value_changes_one_named_line_and_refuses_an_unknown_name():
    text = "0.0     PLexp   - Power law\n60.0   DT_Out  - x\n0.01   DT   - y\n"
    out = decks.set_value(text, "DT", "0.005")
    assert "0.005   DT   - y" in out and "60.0   DT_Out" in out
    with pytest.raises(ValueError, match="0 lines"):
        decks.set_value(text, "Nope", "1")


def test_scale_mu_touches_the_six_coefficients_only():
    text = "head\n mu1 mu2 mu3 mu4 mu5 mu6\n (-) (-) (-) (-) (-) (-)\n 1.0 2.0 3.0 4.0 5.0 6.0\n 7.0 8.0\n"
    out = decks.scale_mu(text, 6.0).splitlines()
    assert [float(v) for v in out[3].split()] == [6, 12, 18, 24, 30, 36]
    assert out[4] == " 7.0 8.0"


def test_a_displacement_fixed_in_the_blade_comes_back_constant():
    """Rotate a blade-fixed vector with Rodrigues about +y, as the solver does, and read it back."""
    psi = np.linspace(0, 2 * np.pi, 50)
    edge, flap, span = -1.4, 14.0, 0.3
    ca, sa = np.cos(rd.CONE), np.sin(rd.CONE)
    v = np.array([edge, flap * ca - span * sa, flap * sa + span * ca])
    k = np.array([0.0, 1.0, 0.0])
    disp = np.array([v * np.cos(p) + np.cross(k, v) * np.sin(p) + k * (k @ v) * (1 - np.cos(p)) for p in psi])
    out = rd.to_blade(disp, psi)
    for name, value in (("edge_x", edge), ("flap", flap), ("span", span)):
        np.testing.assert_allclose(out[name], value, atol=1e-12)
