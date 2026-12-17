"""Conservation of the rated production load: nodal resultants the projector hands to the shell vs the BEM integrals.

L3 v2 closure S35 (c), T55 (``odd/tasks/l3-v2-closure.md`` P7-4): no test asserted that the nodal torque equals the BEM
torque at the production load; the existing frame test bounds thrust at 2 % and power > 0 only, so the L37 bug (the
rebuilt BEM solver dropped the prebend: thrust -1.1 %, torque -1.9 % vs the prebend-carrying solver) would pass it.

What is compared (rated 10.59 m/s, 7.56 rpm, pitch 0, tilt -6 / precone -4, windIO polars, 53 stations, 36-azimuth mean --
the production load of ``cases/l5_oneway_rated/fluid/fluid.yaml``, built exactly as ``run_bem_fsi.main`` builds it, on the
gmsh chord-scaled N20 AR 1 mid-surface coupling mesh):

* ``F_axial = sum_i f_i . y``                       (rotor axis = mesh +y, ``bem.normal_direction``)
* ``Q_nodal = sum_i ((X_i - X0) x f_i) . y``         (X0 = (0, 0, -hub_radius), the point the structure rotates about)

taken from the nodal forces of the **production path** (the rebuilt branch, ``max|u| > 1e-12``, which production always
takes), against ``T/3`` and ``Q/3`` of the **reference solver** ``participant._bem_solver`` (the prebend-carrying,
azimuth-averaged CCBlade integrals).  Taking the expectation from the reference solver, not from the solver that made the
load, is what lets a load-source defect of the L37 kind show.

Integration rules (stated, they differ and the difference is accounted for, not fitted):

* projector: ``F_k = Np_k L_k n_k`` with ``n_k`` the normal to the strip's **local undeformed tangent** (S40/D1: the
  rotor normal of the coned span turned by the prebend part of CCBlade's cone angle, ``force_projection.
  ccblade_prebend_cone``; its rotor-axis component is ``cos(precone + prebend slope)``, CCBlade's ``cos(cone)``),
  ``L_k`` CCBlade's own trapezoid weight of the station (L5 T64, ``force_projection.ccblade_strip_lengths``: half of the two
  adjacent segments of the path ``[Rhub, r_1 .. r_n, Rtip]``, the hub and tip nodes unloaded).  Until T64 it was ``dr_k = r_high - r_low``
  with interior edges at the station midpoints and the first/last strips extended by a mirrored half cell
  (``force_projection.strip_edges``): the numbers of the next paragraph.  The tangential force ``Tp_k L_k`` rides the rotor tangent (+x).
* CCBlade (``bem.f90::thrustTorque``): trapezoid over arc length ``s`` of ``[Rhub, r_1..r_n, Rtip]`` with zero end loads,
  ``T = int Np cos(cone) ds``, ``Q = int Tp z_az ds``; ``cone`` is the total cone angle (precone plus the local prebend
  slope), ``z_az`` the azimuthal-plane lever arm (``r cos(precone)`` + curvature terms).

S39 / T60 (L98-L99): the structure is **coned** (``bem.cone_structure: true``, ``bem.precone`` -4 about the hub, the mesh
rotated once by ``core/mesh/cone.cone_mesh`` in ``run_bem_fsi._build_mesh``) and the participant's span/normal rotate with
it, so the projector's rotor-plane normal is ``c x span`` of the coned blade and carries ``cos(precone)`` along the rotor
axis **by construction**: the test applies **no** hand ``cos(precone)`` factor (the T55 version removed it by hand, +0.628 %
after it, +0.872 % without, with the straight structure).  The tangential force rides ``+x`` (the cone is about ``x``), the
torque arm is ``r cos(precone)``, as CCBlade's ``z_az``.

L5 T64 (S5 S11): the remainder below is gone.  ``F_axial`` over ``T/3`` is now within the 1e-3 of the last test of this file (it was +0.061 %
before: the two errors named below, -0.19 % and +0.25 %, cancelling); the 0.5 % bound of the first test is unchanged.

S40 / T62 (L102 D1): ``F_axial`` was +0.628 % with the coned structure alone (one ``cos(precone)`` for the blade) and is
+0.061 % with ``Np`` normal to the local tangent.  The remainder is the integration rule, not the frame
(``tools/l7g_conservation_probe.py``, ``logs/l3v2/p7g/probe.out``, same BEM arrays, CCBlade's own end-point adjustment):
the midpoint strip sum with ``ds`` instead of ``dr`` is +0.253 % off T (the trapezoid-vs-midpoint rule; CCBlade's
trapezoid reproduces T to 5e-6), and using ``dr`` (the projector's strip width, unchanged by S40) instead of the arc length
``ds = dr / cos(prebend slope)`` takes -0.192 % of it back.  Torque: +0.102 % before, -0.014 % after.

Tolerance, written before the first run (AGENTS.md rule 2): **0.5 %** on both ``F_axial`` and ``Q_nodal``.  Reason: it is
(i) below the smallest defect the test exists to catch (L37: -1.1 % thrust, -1.9 % torque), (ii) about twice the cone term
that is removed, which covers what is *not* modelled in the correction -- the prebend part of ``cone`` (the reference
axis slope outboard of eta 0.5 is below 0.1 rad: cos 0.995, a weighted share of at most ~0.3 % of the load that sits there),
``ds`` vs ``dr`` along the prebent axis, and the two end-strip weights of the trapezoid vs the mirrored half cell (loads go
to zero there).  A tolerance that is exceeded is a finding, not a reason to widen the band.

Further assertions with their own justification:
* the spanwise share of each strip's net force along the strip's **local undeformed tangent** (cone + prebend slope,
  ``t_k = cos(a_k) span + sin(a_k) n0``, S40/D1) <= 1e-9 of ``|F_k|``: the load is normal to the blade axis *at the strip*.
  T55-T61 asserted ``|F . span| / |F|`` <= 5 % along the one global coned span; that premise is the frame S40 replaced
  (CCBlade's ``Np`` is normal to the local tangent, so the blade-wide share along the global span is the load-weighted
  sine of the prebend slope, 5.27 % at the rated load, printed below with its prediction from the strip rule), so the
  bound moved from a loose global proxy to the exact per-strip statement, not wider;
* ``Q_nodal > 0`` and ``F_axial > 0`` (sense: the load drives the rotor for ``Omega = +omega y``, downwind thrust);
* the production path and the reference solver agree on T and Q (rebuilt-at-reference vs reference BEM) to 1e-6 relative:
  they are the same geometry; a larger gap means the rebuild lost a station field (the L37 class itself).

Mesh: coupling mesh of the config, N20 AR 1 (``chord_divisions: 20``), a vertex subset of the N20 shell mesh; the
quantities are global integrals of the BEM load, which the projector distributes per strip; no deformation enters.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO_ROOT / "tools"))

TOL = 0.005  # relative, see the module docstring
TOL_CCBLADE = 1.0e-3  # L5 T64: nodal resultant over CCBlade's own integral, rigid blade (the task's bound, set before the first run)
# The rigid blade hides the old rule: its pure-length part (-0.19 %) and end-rule part (+0.25 %) cancel (T63 Q3), so before T64 the 1e-3 bound
# is met by luck (measured on HEAD: thrust +6.07e-4, strip torque -1.21e-4).  The rule is exact by construction now (the weights ARE CCBlade's
# trapezoid), so what is left is the azimuth sampling of the mean (36 azimuths against CCBlade's own sector average): 4.2e-6 / 4.8e-6 measured.
# TOL_RULE pins the exactness 25 x above that and 6 x / 1.2 x below the old rule's accidental cancellation.  Chosen AFTER the RED measurement (disclosed
# in logs/l5_twoway/t64/README.md); it is not a physical tolerance and is not used for any anchor.
TOL_RULE = 1.0e-4
STRIP_SPAN_SHARE_MAX = 1e-9  # per strip, along the local undeformed tangent (S40); an identity of the rule
SAME_GEOMETRY_TOL = 1e-6


@pytest.fixture(scope="module")
def production():
    import l7a_common as c
    from aeroelast.cli.run_bem_fsi import _build_mesh

    cfg = c.bp.production_cfg()
    cfg["bem"]["cone_structure"] = True  # S39: the structure carries the deck precone (the production YAMLs do not set it yet: outside the T60 edit surfaces)
    cmesh, viz, _ = _build_mesh(cfg, c.bp.FLUID_YAML)
    prod = c.make_participant(cfg, cmesh, viz, None)  # the production default: min-norm distribution
    f_cpl, results = c.mean_load(prod)
    omega_rpm = prod._current_omega * 60.0 / (2.0 * np.pi)
    ref = prod._bem_solver.compute(float(cfg["bem"]["wind_speed"]), omega_rpm, float(cfg["bem"]["pitch"]))
    return cfg, prod, f_cpl, results, ref


def _resultants(cfg, prod, f_cpl):
    axis = np.asarray(cfg["bem"]["normal_direction"], float)
    x0 = np.array([0.0, 0.0, -float(cfg["bem"]["hub_radius"])])
    F = f_cpl.sum(axis=0)
    q = float((np.cross(np.asarray(prod._ref_coords) - x0, f_cpl) @ axis).sum())
    return F, float(F @ axis), q


def test_nodal_resultants_equal_bem_integrals_at_rated_production_load(production):
    cfg, prod, f_cpl, results, ref = production
    n_blades = int(cfg["bem"]["n_blades"])
    F, f_axial, q_nodal = _resultants(cfg, prod, f_cpl)
    T, Q = float(ref.thrust) / n_blades, float(ref.torque) / n_blades
    span_share = abs(float(F @ prod._span_dir)) / float(np.linalg.norm(F))  # global coned span: printed, not asserted
    # per-strip share along the local undeformed tangent t_k (S40): exact, the rule itself
    proj = prod._projector
    f_strip = np.array([f_cpl[st.node_indices].sum(axis=0) for st in proj._strips])
    a_k = np.asarray(proj._strip_prebend_cone)
    t_k = np.cos(a_k)[:, None] * prod._span_dir + np.sin(a_k)[:, None] * proj._rotor_normal_dir
    strip_share = float(np.max(np.abs(np.einsum("ij,ij->i", f_strip, t_k)) / np.linalg.norm(f_strip, axis=1)))
    # the global-span share the strip rule predicts: sum_k (F_k . span) / |F|
    predicted_span_share = abs(float(f_strip.sum(axis=0) @ prod._span_dir)) / float(np.linalg.norm(F))

    t_cone, q_cone = f_axial / T - 1.0, q_nodal / Q - 1.0  # no hand cos(precone): the coned structure carries it
    used_T = float(np.mean([r.thrust for r in results])) / n_blades
    used_Q = float(np.mean([r.torque for r in results])) / n_blades
    print(
        f"\n[production load conservation, N20 AR 1 coupling mesh, {len(f_cpl)} nodes, {n_blades} blades]\n"
        f"  F nodal = {np.array2string(F, precision=1)} N\n"
        f"  T/{n_blades} reference solver = {T:.1f} N;  production-path solver = {used_T:.1f} N\n"
        f"  F_axial / (T/{n_blades}) - 1 = {t_cone:+.4%} (bound {TOL:.1%}, coned structure, no hand factor)\n"
        f"  Q/{n_blades} reference solver = {Q:.1f} N m;  production-path solver = {used_Q:.1f} N m\n"
        f"  Q_nodal / (Q/{n_blades}) - 1 = {q_cone:+.4%} (bound {TOL:.1%})\n"
        f"  |F . span|/|F| along the global coned span = {span_share:.3e} (strip rule predicts {predicted_span_share:.3e}; "
        f"span {np.array2string(prod._span_dir, precision=4)});  max strip |F_k . t_k|/|F_k| = {strip_share:.2e}"
    )
    # attribution of the gap (printed, not asserted): the projector's own rule on the same BEM arrays, azimuth mean
    dr = prod._projector.integration_lengths(results[0])  # T64: CCBlade's path weights (the radial strip widths until then)
    proj_T = float(np.mean([np.sum(np.asarray(r.Np) * dr) for r in results]))
    r_arm = np.asarray(results[0].r)
    proj_Q = float(np.mean([np.sum(np.asarray(r.Tp) * dr * r_arm) for r in results]))
    # the residual's owner (printed, not asserted): the projector takes ONE span for the whole blade (precone), while CCBlade's
    # cone is precone + the local prebend slope; weighting the strips by cos(local cone) of the strip-centroid line closes it
    cent = np.array([st.centroid for st in prod._projector._strips])
    tang = np.gradient(cent, axis=0)
    tang /= np.linalg.norm(tang, axis=1, keepdims=True)
    Np_mean = np.mean([np.asarray(r.Np) for r in results], axis=0)
    local = float(np.sum(Np_mean * dr * np.sqrt(1.0 - tang[:, 1] ** 2)) / T - 1.0)
    print(f"  attribution (local cone): sum Np dr cos(precone + prebend slope of the centroid line) vs T/{n_blades}: {local:+.4%}")
    print(
        f"  attribution: sum Np dr (projector rule) vs nodal axial: {f_axial / proj_T - 1.0:+.4%};  vs T/{n_blades}: "
        f"{proj_T / T - 1.0:+.4%};\n"
        f"               sum Tp dr r vs nodal torque: {q_nodal / proj_Q - 1.0:+.4%};  vs Q/{n_blades}: {proj_Q / Q - 1.0:+.4%}"
    )
    assert f_axial > 0.0 and q_nodal > 0.0, f"load sense: F_axial {f_axial:.4e} N, Q {q_nodal:.4e} N m"
    assert strip_share <= STRIP_SPAN_SHARE_MAX, f"spanwise share along the local tangent, worst strip {strip_share:.2e}"
    assert abs(used_T / T - 1.0) < SAME_GEOMETRY_TOL and abs(used_Q / Q - 1.0) < SAME_GEOMETRY_TOL, (
        f"the rebuilt solver (the production path) and the reference solver disagree: "
        f"T {used_T / T - 1.0:+.3e}, Q {used_Q / Q - 1.0:+.3e}"
    )
    assert abs(t_cone) < TOL, f"axial force {t_cone:+.4%} off T/{n_blades} (bound {TOL:.1%}, no hand cos(precone) factor)"
    assert abs(q_cone) < TOL, f"torque {q_cone:+.4%} off Q/{n_blades} (bound {TOL:.1%})"


def test_nodal_thrust_and_torque_equal_ccblades_integrals_within_1e3_rigid(production):
    """L5 T64 (S5 S11): the projector applies the load CCBlade integrates -- the 1e-3 statement the 0.5 % test above could not make.

    Same production load and fixture as above (rigid, rated, 36-azimuth mean, N20 coupling mesh).  Compared like with like against CCBlade's
    own ``T/3`` and ``Q/3`` (``prod._bem_solver``, azimuth-averaged):

    * the nodal axial force ``sum F . axis`` against ``T/3``;
    * the tangential force of each strip times CCBlade's own lever ``z_az`` (``_bem.definecurvature`` on the arrays the rotor holds) against
      ``Q/3`` -- the load the projector applies in the definition of CCBlade's ``Q``, which has no radial-force x tangential-offset lever (T63).

    Bound ``1e-3``, set by the task (L169 a) before the first run.  Before T64 the projector multiplied ``Np`` / ``Tp`` by the radial
    width ``dr`` (midpoint rule, mirrored half cells): the pure-length part (-0.19 %) and the end-rule part (+0.25 %) cancel on the rigid
    blade to +0.06 % in thrust (T63 Q3), and the strip torque missed by +0.4 %.  Printed, not asserted: the nodal tangential-force-times-radius
    ``Qt = sum (X_z - X0_z) F_x`` at the node positions, which differs from the strip statement by the lever the mesh carries (the strip
    centroid of the nodes against CCBlade's station lever), and the total nodal torque.  Those are geometry of the mesh against the BEM
    stations, not of the integration length; the number is in ``logs/l5_twoway/t64/README.md``.
    """
    from ccblade import _bem

    cfg, prod, f_cpl, results, ref = production
    n_blades = int(cfg["bem"]["n_blades"])
    axis = np.asarray(cfg["bem"]["normal_direction"], float)
    x0 = np.array([0.0, 0.0, -float(cfg["bem"]["hub_radius"])])
    T, Q = float(ref.thrust) / n_blades, float(ref.torque) / n_blades
    f_axial = float(f_cpl.sum(axis=0) @ axis)
    rotor = prod._bem_solver.rotor
    zeros = np.zeros(len(rotor.r))
    curve = zeros if rotor.precurve is None else np.asarray(rotor.precurve, float)
    sweep = zeros if rotor.presweep is None else np.asarray(rotor.presweep, float)
    r_full = np.concatenate(([rotor.Rhub], rotor.r, [rotor.Rtip]))
    z_az = np.asarray(_bem.definecurvature(r_full, np.concatenate(([0.0], curve, [rotor.precurveTip])), np.concatenate(([0.0], sweep, [rotor.presweepTip])), rotor.precone)[2])[1:-1]
    t_hat = np.asarray(prod._projector._rotor_tangential_dir, float)
    q_strip = float(sum(float((f_cpl[s.node_indices] @ t_hat).sum()) * z_az[k] for k, s in enumerate(prod._projector._strips)))
    qt = float(((np.asarray(prod._ref_coords)[:, 2] - x0[2]) * f_cpl[:, 0]).sum())
    q_total = float((np.cross(np.asarray(prod._ref_coords) - x0, f_cpl) @ axis).sum())
    print(
        f"\n[T64 rigid] F_axial/T - 1 = {f_axial / T - 1.0:+.4e};  Q_strip/Q - 1 = {q_strip / Q - 1.0:+.4e};  "
        f"(printed) Qt_nodal/Q - 1 = {qt / Q - 1.0:+.4e}, lever Qt/Q_strip - 1 = {qt / q_strip - 1.0:+.4e}, Q_total_nodal/Q - 1 = {q_total / Q - 1.0:+.4e}"
    )
    assert abs(f_axial / T - 1.0) <= TOL_CCBLADE, f"nodal axial force {f_axial / T - 1.0:+.4e} off CCBlade's T/{n_blades}"
    assert abs(q_strip / Q - 1.0) <= TOL_CCBLADE, f"strip tangential force x CCBlade lever {q_strip / Q - 1.0:+.4e} off CCBlade's Q/{n_blades}"
    # the rule itself, which the cancellation of the old rule's two errors (see TOL_RULE) could not show at 1e-3
    assert abs(f_axial / T - 1.0) <= TOL_RULE, f"nodal axial force {f_axial / T - 1.0:+.4e} off CCBlade's T/{n_blades} at the exactness bound {TOL_RULE}"
    assert abs(q_strip / Q - 1.0) <= TOL_RULE, f"strip torque {q_strip / Q - 1.0:+.4e} off CCBlade's Q/{n_blades} at the exactness bound {TOL_RULE}"
