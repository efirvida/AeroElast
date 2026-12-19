"""L5 T75 (logs/l5_twoway/t75/README.md 0.1): the load cases of ``tools/l5tw_t75_fields.py`` (unit tip loads, components) pinned on hand cases."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t75_fields as FL  # noqa: E402


def test_ref_axis_mesh_xy_maps_the_beamdyn_key_points_to_the_mesh_plane():
    kp = np.array([[0.0, 0.0, 0.0, 0.0], [2.0, -1.0, 10.0, 0.0]])  # BD (x flap, y edge, z, twist)
    xy = FL.ref_axis_mesh_xy(kp, [0.0, 5.0, 10.0])
    assert np.allclose(xy, [[0.0, 0.0], [0.5, 1.0], [1.0, 2.0]])  # mesh (x, y) = (-BD y, BD x)


def test_tip_slab_is_the_last_half_metre_group():
    z = np.array([1.1, 1.2, 1.3, 1.6, 1.7])
    assert FL.tip_slab(z, width=0.5, min_nodes=2).tolist() == [3, 4]


def test_unit_wrench_follows_the_beamdyn_axes():
    f, m = FL.unit_wrench("flap")
    assert np.allclose(f, [0.0, FL.FORCE_N, 0.0]) and np.allclose(m, 0.0)  # BD x (flap) = mesh y
    f, m = FL.unit_wrench("edge")
    assert np.allclose(f, [-FL.FORCE_N, 0.0, 0.0]) and np.allclose(m, 0.0)  # BD y (edge) = mesh -x
    f, m = FL.unit_wrench("tors")
    assert np.allclose(f, 0.0) and np.allclose(m, [0.0, 0.0, FL.MOMENT_NM])
    with pytest.raises(ValueError, match="kind"):
        FL.unit_wrench("other")


def _tip_nodes():
    a = np.linspace(0.0, 2.0 * np.pi, 16, endpoint=False)
    ring = np.column_stack([1.2 * np.cos(a), 0.4 * np.sin(a), 116.75 + 0.1 * np.cos(2 * a)])
    inboard = np.column_stack([np.linspace(-1, 1, 30), np.zeros(30), np.linspace(10.0, 100.0, 30)])
    return np.vstack([inboard, ring]), np.arange(30, 46)


@pytest.mark.parametrize("kind", ["flap", "edge", "tors"])
def test_unit_tip_field_carries_exactly_the_wrench_about_the_reference_point_and_nothing_elsewhere(kind):
    x, idx = _tip_nodes()
    r0 = np.array([0.1, 0.0, 116.75])
    f = FL.unit_tip_field(x, idx, r0, kind)
    assert f.shape == x.shape and np.all(f[:30] == 0.0)
    force, moment = FL.unit_wrench(kind)
    g = FL.identity_gate(f, x, r0, force, moment)
    assert g["pass"] is True and g["force_rel"] < 1e-12 and g["moment_rel"] < 1e-12


def test_identity_gate_fails_on_a_wrong_resultant():
    x, idx = _tip_nodes()
    r0 = np.array([0.0, 0.0, 116.75])
    f = FL.unit_tip_field(x, idx, r0, "flap")
    f[idx[0], 1] += 1.0  # one newton in the wrong place
    force, moment = FL.unit_wrench("flap")
    assert FL.identity_gate(f, x, r0, force, moment)["pass"] is False


def test_unit_tip_field_refuses_a_slab_that_cannot_carry_the_wrench():
    x = np.column_stack([np.zeros(5), np.zeros(5), np.full(5, 116.75) + np.arange(5) * 0.01])
    with pytest.raises(ValueError, match="rank"):
        FL.unit_tip_field(x, np.arange(5), np.array([0.0, 0.0, 116.75]), "tors")
