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

* projector: ``F_k = Np_k dr_k`` along the rotor normal, ``dr_k = r_high - r_low`` with interior edges at the station
  midpoints and the first/last strips extended by a mirrored half cell (``force_projection.strip_edges``); no cone term,
  because the structure is straight.  The tangential force ``Tp_k dr_k`` rides the rotor tangent (+x).
* CCBlade (``bem.f90::thrustTorque``): trapezoid over arc length ``s`` of ``[Rhub, r_1..r_n, Rtip]`` with zero end loads,
  ``T = int Np cos(cone) ds``, ``Q = int Tp z_az ds``; ``cone`` is the total cone angle (precone plus the local prebend
  slope), ``z_az`` the azimuthal-plane lever arm (``r cos(precone)`` + curvature terms).

So the nodal sums carry the factor ``1/cos(cone)`` that the straight structure does not apply: the test removes the
**mean** cone term ``cos(precone)`` (4 deg: 0.244 %) explicitly and bounds the rest.

Tolerance, written before the first run (AGENTS.md rule 2): **0.5 %** on both ``F_axial`` and ``Q_nodal``.  Reason: it is
(i) below the smallest defect the test exists to catch (L37: -1.1 % thrust, -1.9 % torque), (ii) about twice the cone term
that is removed, which covers what is *not* modelled in the correction -- the prebend part of ``cone`` (the reference
axis slope outboard of eta 0.5 is below 0.1 rad: cos 0.995, a weighted share of at most ~0.3 % of the load that sits there),
``ds`` vs ``dr`` along the prebent axis, and the two end-strip weights of the trapezoid vs the mirrored half cell (loads go
to zero there).  A tolerance that is exceeded is a finding, not a reason to widen the band.

Further assertions with their own justification:
* the spanwise share ``|F_z| / |F|`` <= 5 % (same bound as ``test_force_projection_load_frame`` SENSE_SPAN_SHARE_MAX: the
  load rides the rotor plane);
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
SPAN_SHARE_MAX = 0.05
SAME_GEOMETRY_TOL = 1e-6


@pytest.fixture(scope="module")
def production():
    import l7a_common as c

    cfg, cmesh, viz, _ = c.load_coupling()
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
    cone = np.cos(np.radians(abs(float(cfg["bem"]["precone"]))))
    F, f_axial, q_nodal = _resultants(cfg, prod, f_cpl)
    T, Q = float(ref.thrust) / n_blades, float(ref.torque) / n_blades

    t_plain, q_plain = f_axial / T - 1.0, q_nodal / Q - 1.0
    t_cone, q_cone = f_axial * cone / T - 1.0, q_nodal * cone / Q - 1.0
    used_T = float(np.mean([r.thrust for r in results])) / n_blades
    used_Q = float(np.mean([r.torque for r in results])) / n_blades
    print(
        f"\n[production load conservation, N20 AR 1 coupling mesh, {len(f_cpl)} nodes, {n_blades} blades]\n"
        f"  F nodal = {np.array2string(F, precision=1)} N\n"
        f"  T/{n_blades} reference solver = {T:.1f} N;  production-path solver = {used_T:.1f} N\n"
        f"  F_axial / (T/{n_blades}) - 1 = {t_plain:+.4%}   with cos(precone)={cone:.5f} removed: {t_cone:+.4%} (bound {TOL:.1%})\n"
        f"  Q/{n_blades} reference solver = {Q:.1f} N m;  production-path solver = {used_Q:.1f} N m\n"
        f"  Q_nodal / (Q/{n_blades}) - 1 = {q_plain:+.4%}   with cos(precone) removed: {q_cone:+.4%} (bound {TOL:.1%})\n"
        f"  |F_z|/|F| = {abs(F[2]) / np.linalg.norm(F):.2e}"
    )
    # attribution of the gap (printed, not asserted): the projector's own rule on the same BEM arrays, azimuth mean
    dr = prod._projector.strip_widths(results[0])
    proj_T = float(np.mean([np.sum(np.asarray(r.Np) * dr) for r in results]))
    r_arm = np.asarray(results[0].r)
    proj_Q = float(np.mean([np.sum(np.asarray(r.Tp) * dr * r_arm) for r in results]))
    print(
        f"  attribution: sum Np dr (projector rule) vs nodal axial: {f_axial / proj_T - 1.0:+.4%};  vs T/{n_blades}: "
        f"{proj_T / T - 1.0:+.4%} ({proj_T * cone / T - 1.0:+.4%} with cos(precone));\n"
        f"               sum Tp dr r vs nodal torque: {q_nodal / proj_Q - 1.0:+.4%};  vs Q/{n_blades}: {proj_Q / Q - 1.0:+.4%}"
    )
    assert f_axial > 0.0 and q_nodal > 0.0, f"load sense: F_axial {f_axial:.4e} N, Q {q_nodal:.4e} N m"
    assert abs(F[2]) <= SPAN_SHARE_MAX * np.linalg.norm(F), f"spanwise share {abs(F[2]) / np.linalg.norm(F):.2e}"
    assert abs(used_T / T - 1.0) < SAME_GEOMETRY_TOL and abs(used_Q / Q - 1.0) < SAME_GEOMETRY_TOL, (
        f"the rebuilt solver (the production path) and the reference solver disagree: "
        f"T {used_T / T - 1.0:+.3e}, Q {used_Q / Q - 1.0:+.3e}"
    )
    assert abs(t_cone) < TOL, f"axial force {t_cone:+.4%} off T/{n_blades} (bound {TOL:.1%}, cos(precone) removed)"
    assert abs(q_cone) < TOL, f"torque {q_cone:+.4%} off Q/{n_blades} (bound {TOL:.1%}, cos(precone) removed)"
