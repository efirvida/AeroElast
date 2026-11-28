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

S39 / T60 (L98-L99): the structure is **coned** (``bem.cone_structure: true``, ``bem.precone`` -4 about the hub, the mesh
rotated once by ``core/mesh/cone.cone_mesh`` in ``run_bem_fsi._build_mesh``) and the participant's span/normal rotate with
it, so the projector's rotor-plane normal is ``c x span`` of the coned blade and carries ``cos(precone)`` along the rotor
axis **by construction**: the test applies **no** hand ``cos(precone)`` factor (the T55 version removed it by hand, +0.628 %
after it, +0.872 % without, with the straight structure).  The tangential force rides ``+x`` (the cone is about ``x``), the
torque arm is ``r cos(precone)``, as CCBlade's ``z_az``.

Tolerance, written before the first run (AGENTS.md rule 2): **0.5 %** on both ``F_axial`` and ``Q_nodal``.  Reason: it is
(i) below the smallest defect the test exists to catch (L37: -1.1 % thrust, -1.9 % torque), (ii) about twice the cone term
that is removed, which covers what is *not* modelled in the correction -- the prebend part of ``cone`` (the reference
axis slope outboard of eta 0.5 is below 0.1 rad: cos 0.995, a weighted share of at most ~0.3 % of the load that sits there),
``ds`` vs ``dr`` along the prebent axis, and the two end-strip weights of the trapezoid vs the mirrored half cell (loads go
to zero there).  A tolerance that is exceeded is a finding, not a reason to widen the band.

Further assertions with their own justification:
* the spanwise share ``|F . span| / |F|`` <= 5 % (same bound as ``test_force_projection_load_frame`` SENSE_SPAN_SHARE_MAX)
  along the **coned** span ``prod._span_dir``: the load is normal to the blade axis (with the cone the global-z share is
  ``sin(precone)`` = 7 %, so the global axis no longer measures it);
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
    span_share = abs(float(F @ prod._span_dir)) / float(np.linalg.norm(F))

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
        f"  |F . span|/|F| = {span_share:.2e}  (span {np.array2string(prod._span_dir, precision=4)})"
    )
    # attribution of the gap (printed, not asserted): the projector's own rule on the same BEM arrays, azimuth mean
    dr = prod._projector.strip_widths(results[0])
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
    assert span_share <= SPAN_SHARE_MAX, f"spanwise share along the coned span {span_share:.2e}"
    assert abs(used_T / T - 1.0) < SAME_GEOMETRY_TOL and abs(used_Q / Q - 1.0) < SAME_GEOMETRY_TOL, (
        f"the rebuilt solver (the production path) and the reference solver disagree: "
        f"T {used_T / T - 1.0:+.3e}, Q {used_Q / Q - 1.0:+.3e}"
    )
    assert abs(t_cone) < TOL, f"axial force {t_cone:+.4%} off T/{n_blades} (bound {TOL:.1%}, no hand cos(precone) factor)"
    assert abs(q_cone) < TOL, f"torque {q_cone:+.4%} off Q/{n_blades} (bound {TOL:.1%})"
