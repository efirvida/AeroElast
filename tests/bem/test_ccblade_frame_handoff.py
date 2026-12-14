"""The engine hands CCBlade the geometry in CCBlade's own frame (L5 T42 / T45, S18 S5).

CCBlade's frame has ``x`` downwind: ``x_az = -r sin(precone) + precurve cos(precone)`` (``bem.f90:187``), so
``precone > 0`` and ``tilt > 0`` mean tip upwind / rotor up and ``precurve > 0`` means downwind.  The decks and the case
YAMLs (OpenFAST, windIO ``reference_axis.x``) say the opposite: ``precone -4``, ``tilt -6``, prebend negative = upwind.
The engine used to pass those values as they are, so CCBlade ran the x-mirror of the machine (T42:
``logs/l5_twoway/t42/README.md``).  The engine now converts at its one hand-off:
``precone_ccblade = -precone``, ``tilt_ccblade = -tilt``, ``precurve_ccblade = +prebend`` (deck values stay as they are).

What the mirror does and does not change (T42 measured, here asserted):

* the azimuth means of thrust / torque / power and of every strip's ``Np`` / ``Tp`` are mirror-invariant (the PRESERVE
  reference ``data/ccblade_frame_handoff_reference.json`` was recorded on the code before the fix; the means must
  reproduce it to 1e-12 relative);
* the per-azimuth load of the old engine at ``psi`` is the physical load at ``-psi`` (only the ``sin(psi)`` part of the
  tilt 1P is reversed): the fixed engine at ``psi`` must equal the recorded old one at ``-psi``, to 1e-12 of the strip
  mean (T42 measured <= 6e-14);
* the sweep term ``dVx = -Omega y sin(c_u)`` is odd in the cone: a section displaced toward the leading edge on a blade
  that leans downwind lowers the angle of attack (AeroDyn's own sign, T42: -0.1064 deg physical, +0.1052 deg before).

Independent arbiter: an OpenFAST rigid-structure twin with ``Skew_Mod 0`` / ``UA_Mod 0``
(``data/openfast_skew0_ua0_rigid_np_1p.json``, copied from ``logs/l5_twoway/t42/adload_A8_skew0_ua0.json``) agrees with
CCBlade's physical frame to 0.2-0.6 deg of 1P phase and 0.2 % of 1P amplitude; the old frame was 88-97 deg away.
"""

from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed (pip install -e '.[bem]')")
pytest.importorskip("_aeroelast", reason="Rust backend not available")

from tests.bem import ccblade_frame_handoff_states as H  # noqa: E402

DATA = Path(__file__).resolve().parent / "data"
MEAN_RTOL = 1e-12  # PRESERVE: the same arithmetic up to the order of a few sums (T42 measured 3e-16)
MIRROR_RTOL = 1e-12  # per-azimuth mirror, of the strip mean (T42 measured <= 6e-14)
# T42's agreement of AeroDyn (Skew_Mod 0, UA_Mod 0) with CCBlade's physical frame, rounded up: phase 0.63 deg at most, amplitude 0.17 %.
PHASE_TOL_DEG = 0.7
AMP_RTOL = 0.002
R_STRIP_C = 0.9605  # r/R of the strip of the sweep test (T42 strip 47)
EDGE_Y = 1.4592  # m, the OpenFAST flexible-run edge displacement at that strip (T42: TDyr = -1.4592, toward the LE)


@pytest.fixture(scope="module")
def reference():
    return json.loads((DATA / "ccblade_frame_handoff_reference.json").read_text())


@pytest.fixture(scope="module")
def twin():
    return json.loads((DATA / "openfast_skew0_ua0_rigid_np_1p.json").read_text())


@pytest.fixture(scope="module")
def blade(iea_blade_yaml):
    return H.rated_blade()


@pytest.fixture(scope="module")
def states(blade):
    return {name: H.State(name, blade) for name in H.STATES}


@pytest.fixture(scope="module")
def scans36(states):
    """``(Np, Tp)`` over the 36-azimuth grid per state, through the production call."""
    out = {}
    for name, st in states.items():
        Np, Tp, res = H.scan(st, H.PSI36)
        out[name] = {"Np": Np, "Tp": Tp, "res": res}
    return out


@pytest.fixture(scope="module")
def scans8(states):
    out = {}
    for name, st in states.items():
        Np, Tp, _ = H.scan(st, H.PSI8)
        out[name] = {"Np": Np, "Tp": Tp}
    return out


def _wrap(a: float) -> float:
    return (a + 180.0) % 360.0 - 180.0


def _curve(solver, presweep=None):
    """CCBlade's own geometry of ``solver.rotor`` on the path [Rhub, r, Rtip]: ``x_az, y_az, z_az, cone`` (cone > 0 = upwind)."""
    from ccblade import _bem  # pyright: ignore[reportMissingImports]

    rot = solver.rotor
    rfull = np.concatenate([[rot.Rhub], rot.r, [rot.Rtip]])
    cfull = np.concatenate([[0.0], rot.precurve, [rot.precurveTip]])
    sw = rot.presweep if presweep is None else presweep
    sfull = np.concatenate([[0.0], sw, [rot.presweepTip]])
    x_az, y_az, z_az, cone, _s = _bem.definecurvature(rfull, cfull, sfull, rot.precone)
    return x_az, y_az, z_az, cone


# ---------------------------------------------------------------------------------------------------------------
# (a) the geometry the engine builds is the machine's, in CCBlade's frame
# ---------------------------------------------------------------------------------------------------------------
def test_tip_station_is_upwind_in_ccblades_own_frame(states):
    """Deck precone -4 and prebend (negative upwind): the IEA-15 blade leans upwind, i.e. ``x_az < 0`` (T42: +12.43 m before, -12.43 m physical)."""
    x_az, _y, _z, cone = _curve(states["rigid"].solver)
    assert x_az[-1] < 0.0
    assert x_az[-1] == pytest.approx(-12.43, abs=0.01)
    # CCBlade's own handedness: precone > 0 is tip upwind, so the deck's -4 deg arrives as +4 deg
    assert states["rigid"].solver.rotor.precone == pytest.approx(math.radians(4.0), abs=1e-14)
    assert states["rigid"].solver.rotor.tilt == pytest.approx(math.radians(6.0), abs=1e-14)
    assert cone[1:-1].min() > 0.0  # the whole rigid blade leans upwind


def test_downwind_flap_moves_the_tip_downwind_in_ccblades_frame(states):
    """The deformed-precurve path: prebend + downwind displacement (shell sign) is CCBlade's precurve as it is (positive downwind)."""
    x_rigid = _curve(states["rigid"].solver)[0][-1]
    x_def = _curve(states["deformed_precurve"].solver)[0][-1]
    assert x_def - x_rigid > 0.9 * H.TIP_FLAP_M * math.cos(math.radians(4.0))
    rot = states["deformed_precurve"].solver.rotor
    ba = states["rigid"].ba
    u = H.deformation_field(ba)
    np.testing.assert_allclose(
        rot.precurve[:-1], (np.asarray(ba.prebend) + u[: len(ba.prebend), 1])[:-1], rtol=0, atol=1e-12
    )


# ---------------------------------------------------------------------------------------------------------------
# (b) per azimuth: the fixed engine at psi is the old engine at -psi; 1P phase against AeroDyn (Skew_Mod 0, UA_Mod 0)
# ---------------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", H.STATES)
def test_per_azimuth_load_is_the_recorded_prefix_load_at_minus_psi(name, scans8, reference):
    ref = reference["states"][name]
    psi = np.asarray(reference["provenance"]["psi8_deg"])
    pre = {"Np": np.asarray(ref["psi8_Np"]), "Tp": np.asarray(ref["psi8_Tp"])}
    mean = {"Np": np.asarray(ref["strip_mean_Np"]), "Tp": np.asarray(ref["strip_mean_Tp"])}
    mirrored = [int(np.argmin(np.abs(((psi - (-p)) + 180.0) % 360.0 - 180.0))) for p in psi]
    for q in ("Np", "Tp"):
        got = scans8[name][q]
        want = pre[q][mirrored]
        err = np.abs(got - want)
        assert np.all(err <= MIRROR_RTOL * np.abs(mean[q])[None, :] + 1e-300), (name, q, float(np.max(err / np.abs(mean[q])[None, :])))
    # the test must discriminate: at psi = 90 deg the two frames differ (the sin(psi) tilt part), by percent
    i90 = int(np.argmin(np.abs(psi - 90.0)))
    diff = np.abs(scans8[name]["Np"][i90] - pre["Np"][i90])
    loaded = np.abs(mean["Np"]) > 0.5 * np.max(np.abs(mean["Np"]))
    assert np.max(diff[loaded] / np.abs(mean["Np"])[loaded]) > 0.02


@pytest.mark.parametrize("name", H.STATES)
def test_blade_thrust_1p_phase_is_the_negative_of_the_prefix_phase(name, scans8, states, reference):
    ref = reference["states"][name]
    psi = reference["provenance"]["psi8_deg"]
    st = states[name]
    thrust = [H.blade_thrust(st.solver, scans8[name]["Np"][i], scans8[name]["Tp"][i]) for i in range(len(psi))]
    _a0, amp, phi = H.harmonic_1p(psi, thrust)
    _a0p, amp_p, phi_p = H.harmonic_1p(psi, ref["psi8_blade_thrust"])
    assert amp == pytest.approx(amp_p, rel=1e-9)
    assert abs(phi_p) > 30.0  # not a vacuous phase
    assert _wrap(phi + phi_p) == pytest.approx(0.0, abs=1e-6)


def test_1p_phase_and_amplitude_match_the_openfast_skew0_ua0_twin(states, twin, reference):
    """AeroDyn node Fx 1P of the rigid twin vs the engine's Np(psi) at the node's radius; the pre-fix frame is far outside."""
    st = states["rigid"]
    psi = np.asarray(H.PSI36)
    Np = np.array([st.loads(p).Np for p in psi])
    r = np.asarray(st.loads(0.0).r)
    pre_psi = np.asarray(reference["provenance"]["psi8_deg"])
    pre_np = np.asarray(reference["states"]["rigid"]["psi8_Np"])
    for row in twin["rows"]:
        k = int(np.argmin(np.abs(r - row["ccblade_r_m_at_T42"])))
        assert abs(r[k] - row["ccblade_r_m_at_T42"]) < 1e-3
        _a0, amp, phi = H.harmonic_1p(psi, Np[:, k])
        assert abs(_wrap(phi - row["phi_deg"])) <= PHASE_TOL_DEG, (row["rR"], phi, row["phi_deg"])
        assert amp == pytest.approx(row["A_N_per_m"], rel=AMP_RTOL), row["rR"]
        _a0p, _ap, phi_pre = H.harmonic_1p(pre_psi, pre_np[:, k])
        assert abs(_wrap(row["phi_deg"] - phi_pre)) > 80.0, row["rR"]  # T42: the old frame was 88-97 deg away


# ---------------------------------------------------------------------------------------------------------------
# (c) the sweep (presweep) sign of the geometry object the engine builds
# ---------------------------------------------------------------------------------------------------------------
def _mean_alpha(solver, k, presweep, psi=H.PSI36):
    rot = solver.rotor
    rot.presweep = presweep
    a = 0.0
    for p in psi:
        loads, _ = rot.distributedAeroLoads(H.V_RATED, H.RPM_RATED, H.PITCH, float(p))
        a += float(loads["alpha"][k]) / len(psi)
    return a


def test_sweep_toward_the_le_on_the_downwind_leaning_blade_lowers_the_angle_of_attack(blade):
    """``dVx = -Omega y sin(c_u)``; ``y < 0`` (LE) and ``c_u < 0`` (downwind) give ``dAoA < 0``; the engine exposes no presweep argument,
    so it is set on the CCBlade rotor the engine builds (``rotor.presweep``, ``+y`` = TE in both codes)."""
    st = H.State("deformed_precurve", blade)
    solver = st.solver
    rot = solver.rotor
    k = int(np.argmin(np.abs(rot.r / rot.r[-1] - R_STRIP_C)))
    zero = np.zeros_like(rot.r)
    base = _mean_alpha(solver, k, zero)
    _x, _y, z_az, cone = _curve(solver)
    c_u = float(cone[1 + k])  # CCBlade's own cone at the strip, positive = upwind
    assert c_u < 0.0  # the deformed blade leans downwind here
    omega = H.OMEGA_RADS
    vx0, vy0 = H.V_RATED * math.cos(c_u), omega * float(z_az[1 + k])
    ratios = []
    for y, sign in ((-EDGE_Y, -1), (+EDGE_Y, +1)):
        pw = zero.copy()
        pw[k] = y
        d_alpha = _mean_alpha(solver, k, pw) - base
        dvx = -omega * y * math.sin(c_u)
        closed = math.degrees(vy0 * dvx / (vx0**2 + vy0**2))
        assert np.sign(d_alpha) == sign, (y, d_alpha)
        assert np.sign(closed) == sign
        ratios.append(d_alpha / closed)
    # T42: BEM / closed form 1.13-1.15 (the closed form is open loop, no induction)
    for ratio in ratios:
        assert 1.10 <= ratio <= 1.20, ratios
    # odd in y
    assert ratios[0] == pytest.approx(ratios[1], rel=0.02)


def test_sweep_sign_flips_with_the_side_of_the_cone(blade):
    """The rigid blade leans upwind (``c_u > 0``): the same LE displacement raises the angle of attack."""
    st = H.State("rigid", blade)
    solver = st.solver
    rot = solver.rotor
    k = int(np.argmin(np.abs(rot.r / rot.r[-1] - R_STRIP_C)))
    zero = np.zeros_like(rot.r)
    base = _mean_alpha(solver, k, zero)
    assert float(_curve(solver)[3][1 + k]) > 0.0
    pw = zero.copy()
    pw[k] = -EDGE_Y
    assert _mean_alpha(solver, k, pw) - base > 0.0


# ---------------------------------------------------------------------------------------------------------------
# structural velocity keeps its physical sense in the fixed frame
# ---------------------------------------------------------------------------------------------------------------
def test_structural_velocity_senses_in_the_coned_tilted_frame(blade):
    """``v_t`` along the sense of rotation is a higher rotor speed; ``v_n`` downwind lowers the flap load (no sign change was needed)."""
    st = H.State("rigid", blade)
    solver = st.solver
    n = blade.r.size
    _x, _y, z_az, _c = _curve(solver)
    d_rpm = 0.2
    v_t = d_rpm * 2.0 * math.pi / 60.0 * z_az[1:-1]  # Vy = Omega z_az in CCBlade's frame
    for psi in (0.0, 90.0, 270.0):
        moving = solver.compute(H.V_RATED, H.RPM_RATED, H.PITCH, azimuth=psi, structural_velocity=(np.zeros(n), v_t))
        faster = solver.compute(H.V_RATED, H.RPM_RATED + d_rpm, H.PITCH, azimuth=psi)
        np.testing.assert_allclose(moving.Np, faster.Np, rtol=1e-9, atol=0.0)
        np.testing.assert_allclose(moving.Tp, faster.Tp, rtol=1e-9, atol=0.0)
        v_n = np.full(n, 0.5)
        flap = solver.compute(H.V_RATED, H.RPM_RATED, H.PITCH, azimuth=psi, structural_velocity=(v_n, np.zeros(n)))
        base = solver.compute(H.V_RATED, H.RPM_RATED, H.PITCH, azimuth=psi)
        assert float(np.sum((flap.Np - base.Np) * v_n)) < 0.0


# ---------------------------------------------------------------------------------------------------------------
# (d) PRESERVE: what the mirror cannot change
# ---------------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("name", H.STATES)
def test_azimuth_means_equal_the_prefix_reference(name, scans36, reference):
    ref = reference["states"][name]
    res = scans36[name]["res"]
    assert res[0].thrust == pytest.approx(ref["thrust"], rel=MEAN_RTOL)
    assert res[0].torque == pytest.approx(ref["torque"], rel=MEAN_RTOL)
    assert res[0].power == pytest.approx(ref["power"], rel=MEAN_RTOL)
    for q in ("Np", "Tp"):
        mean = scans36[name][q].mean(axis=0)
        want = np.asarray(ref[f"strip_mean_{q}"])
        np.testing.assert_allclose(mean, want, rtol=MEAN_RTOL, atol=MEAN_RTOL * np.max(np.abs(want)), err_msg=f"{name} {q}")
