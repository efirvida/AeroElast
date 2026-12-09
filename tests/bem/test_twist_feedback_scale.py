"""``bem.twist_feedback_scale`` (L5 two-way T19 / S9): a diagnostic multiplier of the ELASTIC twist fed to the BEM.

T18 found the 0.79 Hz growing tip-flap oscillation disappears with ``deformed_twist: false``.  To test whether the sign or
the magnitude of the twist handed to the BEM is the cause, ``twist_feedback_scale`` ``s`` gives
``theta_def = theta_ref + s * (twist_mesh_to_bem * omega)``; the default ``1.0`` is the unchanged behaviour.

The stub below has exactly the state ``_compute_deformed_geometry`` reads and uses the production section-rotation
estimator (``_section_rotation`` on a four-node ring per strip), so the field is an exact rigid rotation of every section
about the span axis and the elastic twist of every strip is known in closed form: ``-RIGID_ANGLE`` (a +z rotation is
nose-up and lowers theta, ``_twist_mesh_to_bem = -1``).  Metrics and tolerances:

* default (key absent, or ``1.0``): the twist equals the pre-key computation **exactly** (``array_equal``; the factor is a
  multiplication by one);
* ``0``: equals ``deformed_twist: false`` exactly (the reference twist);
* ``-1``: ``ref - elastic`` to 1e-15 absolute (one multiplication by -1: exact in floating point, 1e-15 is only slack);
* ``0.5``: ``ref + 0.5 * elastic`` to 1e-15;
* a non-finite, non-numeric or boolean value raises ``ValueError`` naming the key; ``deformed_twist: false`` still returns
  the reference twist whatever the scale.
The tolerances state arithmetic exactness, not a physical bound.
"""

from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed (pip install -e '.[bem]')")
pytest.importorskip("_aeroelast", reason="Rust backend not available")

from aeroelast.solvers.bem import fsi_participant as fp  # noqa: E402

N_STRIPS = 6
RIGID_ANGLE = 0.03  # rad, about +z
TWIST_MESH_TO_BEM = -1.0
REF_TWIST = np.linspace(0.20, 0.01, N_STRIPS)  # rad
REF_R = np.linspace(5.0, 60.0, N_STRIPS)
ABS_TOL = 1e-15


def _stub(cfg):
    """One four-node square ring per strip at span ``z_k``; ring and node sets coincide."""
    p = object.__new__(fp.BEMFSIParticipant)
    p._bem_cfg = dict(cfg)
    z = np.linspace(0.0, 55.0, N_STRIPS)
    square = np.array([[-1.0, -0.5], [1.0, -0.5], [1.0, 0.5], [-1.0, 0.5]])
    coords = np.vstack([np.column_stack([square, np.full(4, zk)]) for zk in z])
    p._ref_coords = coords
    p._span_dir = np.array([0.0, 0.0, 1.0])
    idx = [np.arange(4 * k, 4 * k + 4) for k in range(N_STRIPS)]
    p._strip_node_indices = idx
    p._strip_ring_indices = idx
    p._ref_r = REF_R.copy()
    p._ref_twist = REF_TWIST.copy()
    p._twist_mesh_to_bem = TWIST_MESH_TO_BEM
    p._strip_span = z.copy()
    p._root_span = -1.0
    p._skin_edges = None  # equal nodal weights (the named fallback of _ring_weights)
    return p


def _rigid_z_rotation(p, angle=RIGID_ANGLE):
    """Displacement of an exact rigid rotation by ``angle`` about +z of every section about its own centroid."""
    c = p._ref_coords
    u = np.zeros_like(c)
    for idx in p._strip_ring_indices:
        xy = c[idx, :2] - c[idx, :2].mean(axis=0)
        u[idx, 0] = -angle * xy[:, 1]
        u[idx, 1] = angle * xy[:, 0]
    return u


def _twist(cfg):
    p = _stub(cfg)
    _, twist_def = p._compute_deformed_geometry(_rigid_z_rotation(p))
    return p, twist_def


def test_stub_reads_the_closed_form_elastic_twist():
    """Anchor of the stub: the production estimator returns the rigid angle (sense: +z nose-up lowers theta)."""
    _, twist = _twist({})
    np.testing.assert_allclose(
        twist - REF_TWIST, TWIST_MESH_TO_BEM * RIGID_ANGLE, rtol=0.0, atol=1e-12
    )


@pytest.mark.parametrize("cfg", [{}, {"twist_feedback_scale": 1.0}, {"twist_feedback_scale": 1}])
def test_default_scale_gives_the_current_twist_exactly(cfg):
    p, twist = _twist(cfg)
    kin = p._section_kinematics_table(_rigid_z_rotation(p))
    expected = np.array(
        [
            REF_TWIST[k]
            + TWIST_MESH_TO_BEM
            * p._section_rotation(_rigid_z_rotation(p), p._strip_ring_indices[k], kin)
            for k in range(N_STRIPS)
        ]
    )  # the pre-key expression: ref + factor * omega
    assert np.array_equal(twist, expected)


def test_scale_zero_equals_deformed_twist_false():
    _, zero = _twist({"twist_feedback_scale": 0.0})
    _, off = _twist({"deformed_twist": False})
    assert np.array_equal(zero, off)
    assert np.array_equal(zero, REF_TWIST)


def test_scale_minus_one_gives_ref_minus_elastic():
    _, base = _twist({})
    _, flipped = _twist({"twist_feedback_scale": -1.0})
    np.testing.assert_allclose(flipped, REF_TWIST - (base - REF_TWIST), rtol=0.0, atol=ABS_TOL)
    assert np.all(flipped > REF_TWIST)  # +z (nose-up) rotation, sense reversed: theta rises


def test_scale_half_scales_only_the_elastic_part():
    _, base = _twist({})
    _, half = _twist({"twist_feedback_scale": 0.5})
    np.testing.assert_allclose(half, REF_TWIST + 0.5 * (base - REF_TWIST), rtol=0.0, atol=ABS_TOL)


def test_scale_does_not_touch_radius_and_has_nothing_to_scale_without_deformation():
    p = _stub({})
    u = _rigid_z_rotation(p)
    r_default, _ = p._compute_deformed_geometry(u)
    r_scaled, _ = _stub({"twist_feedback_scale": -1.0})._compute_deformed_geometry(u)
    assert np.array_equal(r_default, r_scaled)
    _, twist_zero_u = _stub({"twist_feedback_scale": -1.0})._compute_deformed_geometry(
        np.zeros_like(u)
    )
    assert np.array_equal(twist_zero_u, REF_TWIST)


def test_deformed_twist_false_wins_over_the_scale():
    _, twist = _twist({"deformed_twist": False, "twist_feedback_scale": -1.0})
    assert np.array_equal(twist, REF_TWIST)


@pytest.mark.parametrize(
    "bad", [float("nan"), float("inf"), -float("inf"), "0.5", None, [1.0], True]
)
def test_invalid_scale_is_rejected_with_a_clear_error(bad):
    p = _stub({"twist_feedback_scale": bad})
    with pytest.raises(ValueError, match=r"bem\.twist_feedback_scale must be a finite real number"):
        p._compute_deformed_geometry(_rigid_z_rotation(p))
