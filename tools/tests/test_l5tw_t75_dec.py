"""L5 T75 (logs/l5_twoway/t75/README.md 2): the pure helpers of ``tools/l5tw_t75_dec.py`` (the replay itself is verified by its gates G-D1 / G-B3, the OpenFAST reconstruction by hand cases)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t68_span as SP  # noqa: E402
import l5tw_t75_dec as T  # noqa: E402


def _variants():
    mk = lambda a, b: {"D_fed": {"D1": a, "D2": a, "D3": b}, "D_axial": {"D1": a - 0.4, "D2": a - 0.4, "D3": b - 0.1}}  # noqa: E731
    return {"V0": {"0": mk(-4.0, -11.0), "1": mk(-2.0, -10.5)}, "V1": {"0": mk(-3.7, -10.9)}, "V2": {"0": mk(-4.45, -11.2)}, "V3": {"0": mk(-4.1, -11.0)},
            "V5": {"0": mk(-4.2, -11.5), "1": mk(-2.2, -11.0)}, "V5-T": {"0": mk(-4.5, -11.6)}}


def test_to_d_keys_every_evaluation_by_variant_and_lambda():
    d = T.to_d(_variants(), "D1")
    assert d[("V0", 0)] == {"fed": -4.0, "axial": -4.4} and d[("V5", 1)] == {"fed": -2.2, "axial": -2.6}
    assert ("V5-T", 0) in d and ("V0", 1) in d
    assert T.to_d(_variants(), "D3")[("V1", 0)] == {"fed": -10.9, "axial": -11.0}


def test_reproduction_gate_compares_every_stored_value_to_a_relative_tolerance():
    stored = {"V0": {"0": {"D_fed": {"D1": -4.0, "D3": -11.0}, "D_axial": {"D1": -4.4, "D3": -11.1}}}}
    new = {"V0": {"0": {"D_fed": {"D1": -4.0 * (1 + 5e-10), "D3": -11.0}, "D_axial": {"D1": -4.4, "D3": -11.1}}}}
    g = T.reproduction_gate(new, stored, 1e-9)
    assert g["pass"] is True and g["max_rel"] == pytest.approx(5e-10)
    new["V0"]["0"]["D_axial"]["D3"] = -11.1 * (1 + 3e-9)
    assert T.reproduction_gate(new, stored, 1e-9)["pass"] is False
    with pytest.raises(ValueError, match="missing"):
        T.reproduction_gate({"V0": {}}, stored, 1e-9)


def test_stored_variant_names_map_the_replay_variants_of_t68():
    assert T.STORED_NAME == {"V0": "V0_ours", "V1": "V1_twist", "V2": "V2_flap", "V3": "V3_edge", "V5": "V5_all3"}


def test_follow_thrust_reconstruction_gate_uses_the_t68_limits_on_the_thrust_part():
    g = T.thrust_gate(recon_flex=2.18e6 * 0.9990, recon_rigid=2.49e6 * 1.0030, actual_flex=2.18e6, actual_rigid=2.49e6, d3_actual=-12.17)
    assert g["rel"]["flex"] == pytest.approx(-0.001) and g["rel"]["rigid"] == pytest.approx(0.003)
    d3 = 100.0 * (2.18e6 * 0.9990 / (2.49e6 * 1.0030) - 1.0)
    assert g["d3_recon"] == pytest.approx(d3) and g["d3_diff_pp"] == pytest.approx(d3 + 12.17)
    assert g["pass"] is False  # D3 off by about 0.4 pp against the limit 0.10
    ok = T.thrust_gate(2.18e6, 2.49e6, 2.18e6, 2.49e6, 100.0 * (2.18e6 / 2.49e6 - 1.0))
    assert ok["pass"] is True


def test_flap_slope_is_the_arctangent_of_the_profile_gradient_at_the_nodes():
    z = np.linspace(0.0, 100.0, 11)
    flap = 0.1 * z  # a straight tilted line: slope 0.1
    s = np.array([5.0, 50.0, 95.0])
    assert T.flap_slope(z, flap, s) == pytest.approx(np.arctan(0.1) * np.ones(3))


def test_the_thrust_projection_is_the_t68_one_when_lambda_is_zero():
    s = np.linspace(0.0, 90.0, 10)
    fx = np.full(10, 1000.0)
    ref = SP.reconstruct_rotor(fx, np.zeros(10), s, np.ones(10), 4.0)["thrust"]
    assert T.reconstruct_thrust(fx, s, 4.0, np.zeros(10), 0.0) == pytest.approx(ref)
