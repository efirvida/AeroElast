"""L5 T45 (S19 S18 S5): the machine CCBlade runs, derived independently of CCBlade's own frame code (ground frame X downwind, Z up)."""
import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed (pip install -e '.[bem]')")

from aeroelast.models.blade.aerodynamics import load_blade_aero  # noqa: E402
from aeroelast.solvers.bem.engine import BEMSolver  # noqa: E402
from tests.support.paths import V2_BLADE_YAML  # noqa: E402

U, RPM = 10.59, 7.56
OMEGA = RPM * 2.0 * np.pi / 60.0
DECK = {"rho": 1.225, "mu": 1.81206e-5, "precone": -4.0, "tilt": -6.0, "yaw": 0.0, "hub_height": 150.0, "shear_exp": 0.0}


@pytest.fixture(scope="module")
def blade():
    return load_blade_aero(str(V2_BLADE_YAML))


def _physical_inflow(blade, rotor_r, psi):
    t, cu = np.radians(6.0), np.radians(4.0)
    shaft = np.array([np.cos(t), 0.0, -np.sin(t)])
    up = np.array([np.sin(t), 0.0, np.cos(t)])
    right = np.array([0.0, -1.0, 0.0])
    b = np.cos(psi) * up + np.sin(psi) * right
    span = np.cos(cu) * b - np.sin(cu) * shaft
    nrm = np.cos(cu) * shaft + np.sin(cu) * b
    pts = np.array([r * span + p * nrm for r, p in zip(rotor_r, blade.prebend, strict=True)])
    seg = np.diff(pts, axis=0)
    ang = np.array([np.arctan2(-(g @ shaft), g @ b) for g in seg])
    cone = np.concatenate(([ang[0]], 0.5 * (ang[:-1] + ang[1:]), [ang[-1]]))
    rel = np.array([U, 0.0, 0.0])[None, :] - np.cross(OMEGA * shaft, pts)
    n_loc = np.cos(cone)[:, None] * shaft + np.sin(cone)[:, None] * b
    return np.einsum("ij,ij->i", rel, n_loc), -(rel @ np.cross(shaft, b))


@pytest.mark.parametrize("psi_deg", [0.0, 45.0, 90.0, 135.0, 180.0, 225.0, 270.0, 315.0])
def test_ccblade_inflow_is_the_inflow_of_the_deck_machine(blade, psi_deg):
    rot = BEMSolver(blade, **DECK).rotor
    vx_cc, vy_cc, *_ = rot._CCBlade__windComponents(U, RPM, np.radians(psi_deg))
    vx, vy = _physical_inflow(blade, np.asarray(rot.r), np.radians(psi_deg))
    inner = slice(0, rot.r.size - 2)
    np.testing.assert_allclose(vx_cc[inner], vx[inner], rtol=0, atol=1e-9)
    np.testing.assert_allclose(vy_cc[inner], vy[inner], rtol=0, atol=1e-9)


def test_nose_up_upwind_rotor_sees_more_axial_inflow_on_the_blade_pointing_up(blade):
    rot = BEMSolver(blade, **DECK).rotor
    top = rot._CCBlade__windComponents(U, RPM, 0.0)[0]
    bottom = rot._CCBlade__windComponents(U, RPM, np.pi)[0]
    assert np.all((top - bottom)[5:-2] > 0.0)


def test_np_sin_psi_part_is_positive_for_the_deck_machine(blade):
    s = BEMSolver(blade, **DECK)
    psi = np.arange(0.0, 360.0, 30.0)
    Np = np.array([s.compute(U, RPM, 0.0, azimuth=p).Np for p in psi])
    sin_coef = 2.0 * (Np * np.sin(np.radians(psi))[:, None]).mean(axis=0)
    k = (blade.r / blade.tip_radius > 0.5) & (blade.r / blade.tip_radius < 0.95)
    assert np.all(sin_coef[k] > 0.0)
    assert 0.010 < np.mean(sin_coef[k] / Np.mean(axis=0)[k]) < 0.020


def test_projector_load_normal_is_the_direction_ccblade_np_acts_along():
    from ccblade import _bem

    import tests.validation.bem.test_load_frame_local_tangent as T

    b = T._prebent_blade(T.PREBEND_TIP, True)
    rot = BEMSolver(b, precone=-4.0).rotor
    _, proj = T._projector(b, -4.0)
    rf = np.concatenate(([rot.Rhub], rot.r, [rot.Rtip]))
    cf = np.concatenate(([0.0], rot.precurve, [rot.precurveTip]))
    cone = np.asarray(_bem.definecurvature(rf, cf, np.zeros_like(rf), rot.precone)[3])[1:-1]
    expect = np.stack([np.zeros_like(cone), np.cos(cone), np.sin(cone)], axis=1)
    got = np.array([proj._strip_load_normal(k) for k in range(cone.size)])
    np.testing.assert_allclose(got, expect, rtol=0, atol=1e-12)
