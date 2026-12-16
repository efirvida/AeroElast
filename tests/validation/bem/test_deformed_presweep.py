"""``bem.deformed_presweep`` (L5 two-way T50 / S7): the BEM receives the deformed in-plane (edge) axis.

The edge twin of ``bem.deformed_precurve`` (``test_deformed_precurve.py``).  With the key on, each strip's presweep is
the reference sweep plus the strip-mean displacement along the **trailing-edge** direction of the blade frame, which
the engine hands CCBlade as ``presweep`` (``presweepTip`` = the last strip, as ``precurveTip``).  The key defaults to
``true`` (user decision 2026-12-15, ``odd/tasks/l5-two-way.md`` S7); explicit ``false``: CCBlade is built with exactly the
arguments it had before the key existed (no ``presweep`` keyword at all).

Edge direction.  CCBlade (``bem.f90``) and AeroDyn (``BlSwpAC``) both take the blade ``+y`` toward the trailing edge (T42,
``logs/l5_twoway/t42/README.md``), so a section moving toward the trailing edge is positive presweep.  The projector's
``_rotor_tangential_dir`` is the direction ``+Tp`` is applied on, the sense of rotation = the leading-edge side (it is
the measured leading edge of the mesh, and refuses a configured ``tangential_direction`` pointing away from it), hence
``e_TE = -(t - (t.s) s - (t.n) n) / |.|`` with ``s`` / ``n`` the cone-rotated span / downwind normal.  The participant's
own ``_tangential_dir`` is only the configured reference and is not used.  The mesh stub below has ``+x`` = leading edge:
CCBlade's ``y_b = z_b x x_b`` with ``x_b`` = mesh ``+y`` (downwind) and ``z_b`` = mesh ``+z`` (span) gives ``-x``.

What the tests pin:

* key absent = on (config dataclass, participant constructor and per-step path); explicit ``false``: CCBlade receives no
  ``presweep`` / ``presweepTip`` keyword and the loads are bit-identical to the two-argument rebuild (the pre-default path);
* independence: the default does not look at ``deformed_precurve`` / ``deformed_twist`` / ``deformed_radius``; with no
  displacement, or an all-zero reference sweep, the default hands CCBlade the arguments the key off does;
* key on: ``presweep_k = sweep_k^ref - mean_i(u_i . t_perp)``, flap and axial components not fed, empty strip keeps
  its reference, and the direction follows the projector's leading edge (also on a coned frame, with a ``t`` that is not
  exactly orthogonal to ``s`` and ``n``);
* physical anchor: a rigid lag rotation ``g`` of the blade about its clamped root toward the trailing edge, delivered as
  the field a linear solve returns (``u = -g (z - z_root)`` along the leading-edge axis), reproduces CCBlade handed the
  exactly rotated axis (radius ``z cos g``, presweep ``z sin g``) to ``O(g^3)``; the same field with the key off misses by
  ``O(g)``;
* sign anchor (T42 closed form, independent of the participant): ``dVx = -Omega y sin(c_u)``, ``dAoA = Vy dVx / (Vx^2 + Vy^2)``
  with ``y`` toward the trailing edge and ``c_u`` the local lean upwind: on the downwind-leaning deformed blade a
  trailing-edge displacement raises the angle of attack, a leading-edge one lowers it, and the loads follow.
"""

from __future__ import annotations

import dataclasses
import math

import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed (pip install -e '.[bem]')")
pytest.importorskip("_aeroelast", reason="Rust backend not available")

from aeroelast.core.config import BEMConfig  # noqa: E402
from aeroelast.core.mesh.cone import cone_directions  # noqa: E402
from aeroelast.solvers.bem import fsi_participant as fp  # noqa: E402
from aeroelast.solvers.bem.engine import BEMSolver  # noqa: E402

from tests.bem import ccblade_frame_handoff_states as H  # noqa: E402
from tests.support.paths import V2_BLADE_YAML  # noqa: E402

LE_AXIS = np.array([1.0, 0.0, 0.0])  # the stub's leading-edge side: the sense of rotation, the direction +Tp rides on
R_STRIP_C = 0.9605  # r/R of the sign strip (T42 strip 47)
EDGE_Y = 1.4592  # m, the OpenFAST flexible-run edge displacement at that strip (T42)
LAG = 0.02  # rad
LAG_TOL = 3.0 * LAG**3  # the first-order field + shortening reproduce the rotation up to O(g^3 z), O(g^4 z)
ROOT_Z = H.ROOT_Z
RPM = H.OMEGA_RADS * 60.0 / (2.0 * math.pi)  # the participant's own rad/s -> rpm conversion (7.56 up to one ulp)


@pytest.fixture(scope="module")
def blade():
    if not V2_BLADE_YAML.exists():
        pytest.skip(f"official blade yaml not found: {V2_BLADE_YAML}")
    return H.rated_blade()


def _participant(ba, **cfg):
    """The shared stub participant of the frame hand-off tests, with the projector's leading edge and the keys of ``cfg``."""
    p = H.participant(ba)
    p._bem_cfg = {"wind_speed": H.V_RATED, "omega": H.OMEGA_RADS, "pitch": 0.0, "deformed_twist": False, **cfg}
    p._projector._rotor_tangential_dir = LE_AXIS.copy()
    if cfg.get("deformed_presweep", True):  # the production default (the real constructor is pinned below)
        p._bem_solver_kwargs = dict(H.KW, use_presweep=True)
        p._bem_solver = BEMSolver(ba, **p._bem_solver_kwargs)
    return p


def _loads(p, u, azimuth=0.0):
    p._partner_theta = math.radians(azimuth)
    return p._compute_forces(u)[1]


def _edge_field(p, te_amplitude):
    """Displacement of every node ``te_amplitude(z)`` toward the trailing edge (``-LE_AXIS``), z = mesh span coordinate."""
    u = np.zeros_like(p._ref_coords)
    u[:, :] = -np.outer(te_amplitude(p._ref_coords[:, 2]), LE_AXIS)
    return u


# ---------------------------------------------------------------------------------------------------------------
# the key and the default-off path
# ---------------------------------------------------------------------------------------------------------------
def test_config_key_exists_and_defaults_on():
    assert BEMConfig.__dataclass_fields__["deformed_presweep"].default is True
    assert BEMConfig().deformed_presweep is True
    assert BEMConfig(deformed_presweep=False).deformed_presweep is False


def test_key_explicit_false_is_the_pre_default_path_bit_for_bit(blade, monkeypatch):
    import ccblade.ccblade as cc

    seen = []
    real = cc.CCBlade

    def recording(*args, **kwargs):
        seen.append(dict(kwargs))
        return real(*args, **kwargs)

    monkeypatch.setattr(cc, "CCBlade", recording)
    u = _edge_field(_participant(blade), lambda z: 0.01 * (z - ROOT_Z))
    for cfg in ({"deformed_presweep": False},):
        p = _participant(blade, **cfg)
        r_def, twist_def = p._compute_deformed_geometry(u)
        seen.clear()
        solver, _ = p._rebuild_bem_solver(r_def, twist_def)  # HEAD's two-argument call
        ref = solver.compute(H.V_RATED, RPM, 0.0, azimuth=0.0)
        assert len(seen) == 1
        assert "presweep" not in seen[0] and "presweepTip" not in seen[0]
        seen.clear()
        got = _loads(p, u)
        assert all("presweep" not in k and "presweepTip" not in k for k in seen), seen
        for name in ("Np", "Tp", "thrust", "torque", "power"):
            np.testing.assert_array_equal(getattr(got, name), getattr(ref, name))
        assert p._compute_deformed_presweep(u) is None
    seen.clear()
    BEMSolver(blade, **H.KW)  # the engine's default: no presweep argument either
    assert "presweep" not in seen[0] and "presweepTip" not in seen[0]
    np.testing.assert_array_equal(solver.rotor.presweep, np.zeros_like(solver.rotor.presweep))


# ---------------------------------------------------------------------------------------------------------------
# the default is on (user decision 2026-12-15): absent key = the edge channel is fed
# ---------------------------------------------------------------------------------------------------------------
def test_key_absent_feeds_the_presweep_through_the_participant_path(blade):
    """Absent key = key true: per-step presweep from the displacement, CCBlade handed ``presweep``, loads equal the explicit true."""
    u = _edge_field(_participant(blade), lambda z: 0.01 * (z - ROOT_Z))
    absent = _participant(blade, deformed_presweep=True)
    absent._bem_cfg.pop("deformed_presweep")  # the key is not in the config at all
    explicit = _participant(blade, deformed_presweep=True)
    pre = absent._compute_deformed_presweep(u)
    assert pre is not None
    np.testing.assert_array_equal(pre, explicit._compute_deformed_presweep(u))
    assert np.max(np.abs(pre - blade.sweep)) > 0.0
    got, ref = _loads(absent, u), _loads(explicit, u)
    for name in ("Np", "Tp", "thrust", "torque", "power"):
        np.testing.assert_array_equal(getattr(got, name), getattr(ref, name))
    # and the loads differ from the explicit false: the default really changes the production numbers
    off = _participant(blade, deformed_presweep=False)
    assert abs(_loads(off, u).torque / got.torque - 1.0) > 1e-4


def _constructor_kwargs(monkeypatch, cfg):
    """``BEMSolver`` keyword arguments the REAL ``BEMFSIParticipant.__init__`` builds its solvers with, for the bem config ``cfg``."""
    from tests.validation.bem.test_prebend_guard import BEM_CONFIG, _mesh
    from tests.validation.bem.test_load_frame_local_tangent import _prebent_blade

    seen = []

    class _Recorder:
        def __init__(self, blade_aero, **kwargs):
            seen.append(dict(kwargs))

    monkeypatch.setattr(fp, "BEMSolver", _Recorder)
    part = fp.BEMFSIParticipant(_mesh(), _prebent_blade(-1.5), {**BEM_CONFIG, **cfg})
    return seen[0], part._bem_solver_kwargs


def test_constructor_reads_an_absent_key_as_on_and_explicit_false_as_off(monkeypatch):
    kw_absent, stored_absent = _constructor_kwargs(monkeypatch, {})
    assert kw_absent["use_presweep"] is True and stored_absent["use_presweep"] is True
    kw_true, _ = _constructor_kwargs(monkeypatch, {"deformed_presweep": True})
    assert kw_true == kw_absent
    kw_false, stored_false = _constructor_kwargs(monkeypatch, {"deformed_presweep": False})
    assert "use_presweep" not in kw_false and "use_presweep" not in stored_false  # no new argument at all: the pre-default call


def test_the_default_is_independent_of_the_other_feedback_keys(blade):
    """The edge key does not look at ``deformed_precurve`` / ``deformed_twist`` / ``deformed_radius`` (T50 design).

    So an absent key feeds the edge also in a configuration that feeds no other deformation (a one-way case): that case
    must say ``deformed_presweep: false`` itself, which ``tests/test_deformed_presweep_default.py`` pins on the case files.
    """
    u = _edge_field(_participant(blade), lambda z: 0.01 * (z - ROOT_Z))
    for other in ({}, {"deformed_precurve": False}, {"deformed_twist": False, "deformed_radius": False, "deformed_precurve": False}):
        p = _participant(blade, **other)
        assert p._compute_deformed_presweep(u) is not None, other
    # and with the flap channel off the prebend is still the reference one: the two keys do not feed each other
    p = _participant(blade, deformed_precurve=False)
    assert p._compute_deformed_prebend(u) is None
    p_both = _participant(blade, deformed_precurve=True)
    assert p_both._compute_deformed_prebend(u) is not None and p_both._compute_deformed_presweep(u) is not None


def test_default_on_leaves_a_rigid_step_and_an_all_zero_sweep_untouched(blade, monkeypatch):
    """No displacement (the participant's reference solver) and the official blade's identically-zero sweep: the default
    hands CCBlade the arguments the explicit false does, and the loads are bit-identical."""
    import ccblade.ccblade as cc

    assert np.all(blade.sweep == 0.0)  # the only accepted blade input
    seen = []
    real = cc.CCBlade

    def recording(*args, **kwargs):
        seen.append(dict(kwargs))
        return real(*args, **kwargs)

    monkeypatch.setattr(cc, "CCBlade", recording)
    zero = np.zeros_like(_participant(blade)._ref_coords)
    on, off = _participant(blade), _participant(blade, deformed_presweep=False)  # on = the default
    assert on._bem_solver_kwargs.get("use_presweep") is True and "use_presweep" not in off._bem_solver_kwargs
    seen.clear()
    got = _loads(on, zero)  # disp_max < 1e-12: the pre-built reference solver, no rebuild
    ref = _loads(off, zero)
    for name in ("Np", "Tp", "thrust", "torque", "power"):
        np.testing.assert_array_equal(getattr(got, name), getattr(ref, name))
    assert all("presweep" not in k and "presweepTip" not in k for k in seen), seen
    # the reference BEM the default builds holds no presweep either (all-zero sweep), as the pre-default one
    np.testing.assert_array_equal(on._bem_solver.rotor.presweep, off._bem_solver.rotor.presweep)
    assert on._bem_solver.presweep is None and off._bem_solver.presweep is None


# ---------------------------------------------------------------------------------------------------------------
# what the key on feeds
# ---------------------------------------------------------------------------------------------------------------
def test_key_on_feeds_reference_sweep_plus_te_displacement_and_nothing_else(blade):
    sweep_ref = 0.05 * np.sin(np.linspace(0.0, 3.0, len(blade.stations)))  # a non-zero reference sweep
    ba = dataclasses.replace(
        blade, stations=[dataclasses.replace(st, sweep=float(s)) for st, s in zip(blade.stations, sweep_ref, strict=True)]
    )
    p = _participant(ba, deformed_presweep=True, deformed_precurve=False)
    n = len(ba.stations)
    u = np.zeros_like(p._ref_coords)
    u[:n, 0] = np.linspace(0.0, 5.0, n)  # along +LE: a leading-edge displacement, negative presweep
    u[:n, 1] = 7.0  # flap: not fed
    u[:n, 2] = 3.0  # axial: not fed (r_def's business)
    pre = p._compute_deformed_presweep(u)
    np.testing.assert_allclose(pre, sweep_ref - u[:n, 0], rtol=0, atol=1e-12)
    r_def, twist_def = p._compute_deformed_geometry(u)
    solver, rebuilt = p._rebuild_bem_solver(r_def, twist_def, presweep=pre)
    np.testing.assert_allclose(solver.rotor.presweep[:-1], pre[:-1], rtol=0, atol=1e-12)
    assert solver.rotor.presweepTip == pytest.approx(pre[-1], abs=1e-12)  # presweepTip as precurveTip: the last strip
    np.testing.assert_allclose(rebuilt.sweep, pre, rtol=0, atol=1e-12)
    # the reference sweep alone (zero displacement) is the geometry: handed to CCBlade as it is
    ref_solver, _ = p._rebuild_bem_solver(p._ref_r, p._ref_twist)
    np.testing.assert_allclose(ref_solver.rotor.presweep[:-1], sweep_ref[:-1], rtol=0, atol=1e-12)
    np.testing.assert_allclose(p._bem_solver.rotor.presweep[:-1], sweep_ref[:-1], rtol=0, atol=1e-12)
    # the reference blade is not modified
    np.testing.assert_array_equal(ba.sweep, sweep_ref)


def test_empty_strip_keeps_its_reference_sweep(blade):
    sweep_ref = np.full(len(blade.stations), 0.03)
    ba = dataclasses.replace(blade, stations=[dataclasses.replace(st, sweep=0.03) for st in blade.stations])
    p = _participant(ba, deformed_presweep=True)
    p._strip_node_indices[3] = np.array([], dtype=int)
    u = _edge_field(p, lambda z: 0.01 * (z - ROOT_Z))
    pre = p._compute_deformed_presweep(u)
    assert pre[3] == sweep_ref[3]
    assert pre[4] != sweep_ref[4]


def test_edge_direction_is_the_projectors_leading_edge_orthogonal_to_span_and_normal(blade):
    p = _participant(blade, deformed_presweep=True)
    n = len(blade.stations)
    u = np.zeros_like(p._ref_coords)
    u[:n, 0] = 2.0
    # a leading edge on the -x side of the mesh: the same displacement is now toward the trailing edge
    p._projector._rotor_tangential_dir = -LE_AXIS
    np.testing.assert_allclose(p._compute_deformed_presweep(u), blade.sweep + 2.0, rtol=0, atol=1e-12)
    # coned frame, and a tangent that is not exactly orthogonal to the span and the normal: only the in-plane part counts
    span, normal = cone_directions(-4.0)
    p._span_dir, p._normal_dir = span, normal
    p._projector._rotor_tangential_dir = LE_AXIS + 0.1 * span + 0.2 * normal
    e_te = -LE_AXIS
    u = np.zeros_like(p._ref_coords)
    u[:n] = 3.0 * e_te + 4.0 * span + 5.0 * normal  # TE 3 m, span 4 m, flap 5 m
    np.testing.assert_allclose(p._compute_deformed_presweep(u), blade.sweep + 3.0, rtol=0, atol=1e-12)
    # the participant's own configured tangential is not the source
    p._tangential_dir = -LE_AXIS
    np.testing.assert_allclose(p._compute_deformed_presweep(u), blade.sweep + 3.0, rtol=0, atol=1e-12)


def test_a_tangent_without_an_in_plane_part_is_rejected(blade):
    p = _participant(blade, deformed_presweep=True)
    p._projector._rotor_tangential_dir = np.array([0.0, 1.0, 0.0])  # along the normal: no trailing-edge direction exists
    with pytest.raises(ValueError, match="trailing-edge direction is undefined"):
        p._compute_deformed_presweep(np.zeros_like(p._ref_coords))


# ---------------------------------------------------------------------------------------------------------------
# physical anchors
# ---------------------------------------------------------------------------------------------------------------
def _exact_lag_rotation_loads(p, g, azimuth):
    """CCBlade built directly with the exactly rotated axis: radius ``z cos g``, presweep ``z sin g`` (``z`` from the root).

    The rotor is constructed with ``presweep`` / ``presweepTip`` (CCBlade re-interpolates the tip entry in its constructor),
    from the arrays of the plain rebuild, so none of the new engine code takes part.
    """
    from ccblade.ccblade import CCBlade  # pyright: ignore[reportMissingImports]

    z_rel = (p._ref_r - p._blade_aero.hub_radius) - ROOT_Z
    r_exact = p._ref_r + z_rel * (math.cos(g) - 1.0)
    presweep = z_rel * math.sin(g)
    solver, deformed = p._rebuild_bem_solver(r_exact, p._ref_twist)  # today's path, no presweep keyword
    old = solver.rotor
    solver.rotor = CCBlade(
        r=deformed.r,
        chord=deformed.chord,
        theta=np.rad2deg(deformed.twist),
        af=old.af,
        Rhub=old.Rhub,
        Rtip=old.Rtip,
        B=old.B,
        rho=old.rho,
        mu=old.mu,
        precone=np.rad2deg(old.precone),
        tilt=np.rad2deg(old.tilt),
        yaw=np.rad2deg(old.yaw),
        hubHt=old.hubHt,
        shearExp=old.shearExp,
        precurve=np.asarray(deformed.prebend, dtype=float),
        precurveTip=float(deformed.prebend[-1]),
        presweep=presweep,
        presweepTip=float(presweep[-1]),
    )
    return solver.compute(H.V_RATED, RPM, 0.0, azimuth=azimuth)


def _lag_residual(p, g):
    u = _edge_field(p, lambda z: g * (z - ROOT_Z))
    u[-1] = 0.0  # the clamped root node does not move
    worst = 0.0
    for az in (0.0, 90.0):
        got = _loads(p, u, az)
        ref = _exact_lag_rotation_loads(p, g, az)
        worst = max(
            worst,
            abs(got.thrust / ref.thrust - 1.0),
            abs(got.torque / ref.torque - 1.0),
            float(np.max(np.abs(got.Np[1:] - ref.Np[1:])) / np.max(np.abs(ref.Np))),
            float(np.max(np.abs(got.Tp[1:] - ref.Tp[1:])) / np.max(np.abs(ref.Tp))),
        )
    return worst


def test_rigid_lag_rotation_through_the_new_path_equals_ccblade_given_the_rotated_axis(blade):
    p = _participant(blade, deformed_presweep=True)
    res = _lag_residual(p, LAG)
    assert res < LAG_TOL, f"lag residual {res:.3e} exceeds {LAG_TOL:.3e}"
    # the channel is what closes it: the same field with the key off misses the rotated axis by O(g)
    off = _participant(blade, deformed_presweep=False)
    assert _lag_residual(off, LAG) > 5.0 * res


def test_te_displacement_raises_and_le_displacement_lowers_the_angle_of_attack_as_the_closed_form(blade):
    """T42 oracle through the participant: ``dVx = -Omega y sin(c_u)``, ``y`` toward the trailing edge, ``c_u`` the lean upwind."""
    st = H.State("deformed_precurve", blade)  # smooth downwind flap field: the blade leans downwind at the tip
    flap_u = st._u  # the stub's own field: flap + axial, one node per strip + the root
    p = _participant(blade, deformed_presweep=True, deformed_precurve=True)
    n = len(blade.stations)
    rot = st.solver.rotor
    k = int(np.argmin(np.abs(rot.r / rot.r[-1] - R_STRIP_C)))

    def mean_alpha(edge_te):
        u = flap_u.copy()
        u[k] += -edge_te * LE_AXIS  # one strip moves toward the trailing edge by edge_te (negative = leading edge)
        a = 0.0
        for psi in H.PSI36:
            a += float(_loads(p, u, psi).alpha[k]) / len(H.PSI36)
        return a

    base = mean_alpha(0.0)
    # CCBlade's own local lean at the strip (positive = upwind) and the open-loop inflow
    from ccblade import _bem  # pyright: ignore[reportMissingImports]

    rfull = np.concatenate([[rot.Rhub], rot.r, [rot.Rtip]])
    cfull = np.concatenate([[0.0], rot.precurve, [rot.precurveTip]])
    _x, _y, z_az, cone, _s = _bem.definecurvature(rfull, cfull, np.zeros_like(rfull), rot.precone)
    c_u = float(cone[1 + k])
    assert c_u < 0.0  # downwind lean
    vx0, vy0 = H.V_RATED * math.cos(c_u), H.OMEGA_RADS * float(z_az[1 + k])
    ratios = []
    for y, sign in ((+EDGE_Y, +1), (-EDGE_Y, -1)):
        d_alpha = mean_alpha(y) - base
        closed = math.degrees(vy0 * (-H.OMEGA_RADS * y * math.sin(c_u)) / (vx0**2 + vy0**2))
        assert np.sign(closed) == sign
        assert np.sign(d_alpha) == sign, (y, d_alpha, closed)
        ratios.append(d_alpha / closed)
    # T42 / T45: BEM over closed form 1.13-1.15 (the closed form is open loop, no induction); odd in y
    for ratio in ratios:
        assert 1.10 <= ratio <= 1.20, ratios
    assert ratios[0] == pytest.approx(ratios[1], rel=0.02)
    assert n == len(p._blade_aero.stations)


def test_te_displacement_changes_the_loads_in_the_direction_the_angle_of_attack_does(blade):
    """The strip load follows the angle of attack: trailing-edge displacement raises the strip's ``Np``, leading-edge lowers it."""
    st = H.State("deformed_precurve", blade)
    flap_u = st._u
    p = _participant(blade, deformed_presweep=True, deformed_precurve=True)
    k = int(np.argmin(np.abs(blade.r / blade.r[-1] - R_STRIP_C)))
    mean = {}
    for name, y in (("zero", 0.0), ("te", EDGE_Y), ("le", -EDGE_Y)):
        u = flap_u.copy()
        u[k] += -y * LE_AXIS
        mean[name] = np.mean([float(_loads(p, u, psi).Np[k]) for psi in H.PSI36])
    assert mean["te"] > mean["zero"] > mean["le"]
