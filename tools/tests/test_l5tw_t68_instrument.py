"""L5 T68 (odd/tasks/l5-two-way.md S5 S11): B3 of logs/l5_twoway/t68/README.md, the BEM as the instrument: OpenFAST's deformation fed into the production participant of run 11790528.

Pure helpers of ``tools/l5tw_t68_instrument.py``: the rigid-section increment (rotation about the span axis through the displaced section centre plus a translation) added to the nodal displacement, the BeamDyn -> mesh
translation, the clamped table interpolation, the hand-off gate, and the D1-D3 of a variant against the rigid twin of the same job (the nodal definition of T65)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t5_core as C5  # noqa: E402
import l5tw_t68_instrument as K  # noqa: E402


def test_bd_translation_maps_flap_to_mesh_y_and_edge_to_minus_mesh_x():
    """``mesh_to_bd``: BD (flap, edge, axial) = mesh (y, -x, z), so the mesh translation of (flap, edge, axial) is (-edge, flap, axial)."""
    t = K.bd_to_mesh(np.array([2.0]), np.array([0.5]), np.array([-0.1]))
    assert t.tolist() == [[-0.5, 2.0, -0.1]]


def test_rigid_increment_rotates_a_ring_about_its_centre_and_translates_it():
    """A ring of four nodes at distance 1 from its centre rotated by 0.01 rad about +z: every node moves by 0.01 perpendicular to its radius; the centre does not move."""
    rel = np.array([[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]])
    u = K.rigid_increment(rel, np.full(4, 0.01), np.zeros((4, 3)))
    assert u == pytest.approx(np.array([[0.0, 0.01, 0.0], [-0.01, 0.0, 0.0], [0.0, -0.01, 0.0], [0.01, 0.0, 0.0]]))
    t = K.rigid_increment(np.zeros((1, 2)), np.array([0.3]), np.array([[0.1, 0.2, 0.3]]))
    assert t == pytest.approx(np.array([[0.1, 0.2, 0.3]]))  # the centre only translates


def test_interp_table_is_linear_inside_and_constant_outside():
    z = np.array([0.0, 10.0, 20.0])
    v = np.array([0.0, 1.0, 3.0])
    assert K.interp_table(np.array([-5.0, 5.0, 15.0, 30.0]), z, v) == pytest.approx([0.0, 0.5, 2.0, 3.0])


def test_ring_twist_read_follows_the_applied_rotation_for_a_rigid_ring():
    """The twist read of a rigid ring (the antisymmetric part of the in-plane affine fit) is the rotation angle: the increment of ``rigid_increment`` with ``d_omega`` gives back ``d_omega``."""
    th = np.linspace(0.0, 2 * np.pi, 24, endpoint=False)
    rel = np.column_stack([2.0 * np.cos(th), 0.3 * np.sin(th)])
    u = K.rigid_increment(rel, np.full(len(th), 0.02), np.zeros((len(th), 3)))
    assert K.antisymmetric_rotation(rel, u[:, :2]) == pytest.approx(0.02, rel=1e-3)


def test_increment_gate_uses_the_preset_tolerances():
    ok = K.gate_increment(np.array([0.0, 0.004, -0.0099]), np.zeros(3), 0.01)
    assert ok["pass"] is True and ok["max_abs"] == pytest.approx(0.0099)
    bad = K.gate_increment(np.array([0.0, 0.0101]), np.zeros(2), 0.01)
    assert bad["pass"] is False
    with pytest.raises(ValueError, match="shape"):
        K.gate_increment(np.zeros(3), np.zeros(2), 0.01)


def test_variant_deltas_are_in_the_nodal_definition_against_the_rigid_twin_of_the_same_job():
    flex = {"torque": 19.0e6, "thrust": 2.2e6, "power": 15.0e6}
    rigid = {"torque": 20.0e6, "thrust": 2.5e6, "power": 16.0e6}
    d = K.variant_deltas(flex, rigid)
    assert d == pytest.approx({"D1": -6.25, "D2": -5.0, "D3": -12.0})
    assert C5.BAND_PCT == 5.0  # the band is not an input of this module


# ------------------------------------------------------------------------------------------------------------
# item B (README 6.2): the partial follower scan
# ------------------------------------------------------------------------------------------------------------
def test_blend_cone_is_the_reference_angle_at_zero_and_the_deformed_angle_at_one():
    ref, deformed = np.array([0.0, 0.02]), np.array([0.1, 0.12])
    assert K.blend_cone(ref, deformed, 0.0) == pytest.approx(ref)
    assert K.blend_cone(ref, deformed, 1.0) == pytest.approx(deformed)
    assert K.blend_cone(ref, deformed, 0.25) == pytest.approx([0.025, 0.045])
    with pytest.raises(ValueError, match="lambda"):
        K.blend_cone(ref, deformed, 1.5)


def test_lambda_star_is_the_linear_crossing_inside_the_scan_or_none():
    lams = [0.0, 0.5, 1.0]
    assert K.lambda_star(lams, [-1.0, 0.0, 1.0], 0.0) == pytest.approx(0.5)
    assert K.lambda_star(lams, [-1.0, -0.5, 1.0], 0.0) == pytest.approx(0.5 + 0.5 * 0.5 / 1.5)
    assert K.lambda_star(lams, [-3.0, -2.0, -1.0], 0.0) is None  # no sign change: no crossing
    assert K.lambda_star(lams, [-1.0, -2.0, -3.0], -1.0) == pytest.approx(0.0)  # the first point is on the reference


def test_scan_errors_use_the_s5_band_and_the_one_scalar_reading_needs_both_crossings_within_015():
    err = K.scan_error([0.0, 1.0], [-4.0, -3.0], -3.9618)
    assert err[0]["error_pct"] == pytest.approx(100 * (-4.0 / -3.9618 - 1))
    assert err[0]["verdict"] == "PASS" and err[1]["verdict"] == "RED"
    assert K.one_scalar([0.0, 1.0], [-4.0, -3.0], -3.5, [-12.0, -11.0], -11.5) == {"lambda_D1": 0.5, "lambda_D3": 0.5, "one_scalar": True}
    assert K.one_scalar([0.0, 1.0], [-4.0, -3.0], -3.5, [-12.0, -11.0], -11.9)["one_scalar"] is False
    assert K.one_scalar([0.0, 1.0], [-4.0, -3.0], -5.0, [-12.0, -11.0], -11.5)["one_scalar"] is False  # D1 never crosses
