"""Case 3 of the FSI analytic ladder, part D: the production flow, without preCICE, against the closed form.

Chain exercised: ``SyntheticStripParticipant._compute_forces`` (production ``_compute_deformed_geometry``, ``_section_rotation``,
``_rebuild_bem_solver`` seam, ``ForceProjector.project``) -> nodal loads -> the box's own stiffness matrix (clamped root, the K
the production solver assembles from the same mesh) -> displacements -> the production twist read again, to a fixed point.  It
is the preCICE-free reference of the two-process runs (``tools/ladder_case3_run.py``) and separates the three stages:

* structure: GJ of the discrete box (interior slope of a Bredt shear-flow tip torque, converged on the mesh used) and the
  elastic axis;
* projection + twist read, one-way (no feedback);
* feedback, two-way at q/q_D = 0.2, 0.4, 0.6, 0.8, the sign check (aerodynamic centre behind the axis) and the estimator and
  load-realisation sensitivities.

Mesh: 160 span x 8 chord elements per wall (MITC4, 5152 nodes), 20 strips (21 stations), unless a test says otherwise.
References use the model's own measured GJ and elastic axis (so the flow is not confused with discretisation); the difference of
that GJ to Bredt is reported separately.  Tolerances and their budget: ``case3_helpers.py`` (TOLERANCE_*).
"""

import logging

import numpy as np
import pytest

from tests.support.assertions import assert_residual_below
from tests.validation.fsi_analytic import case3_helpers as h

N_STRIPS = 20
ALPHA0 = 1.0e-3
MESH = (160, 8)
RATIOS = [0.2, 0.4, 0.6, 0.8]


@pytest.fixture(scope="module", autouse=True)
def _quiet():
    logging.disable(logging.WARNING)
    yield
    logging.disable(logging.NOTSET)


@pytest.fixture(scope="module")
def wing():
    case = h.build_wing(*MESH)
    structure = h.WingStructure(case)
    rig = h.torsion_rigidity(structure)
    return case, structure, rig["gj_slope"]


def _divergence(gj, ac):
    return h.Divergence(gj, h.SPAN, h.CHORD, (0.5 - ac) * h.CHORD, h.LIFT_SLOPE, ALPHA0)


def _run(
    wing, ratio, two_way, ac=0.25, weights="production", wall_flow=False, twist_estimator=None
):
    case, structure, gj = wing
    div = _divergence(gj, ac)
    q = ratio * h.Divergence(gj, h.SPAN, h.CHORD, abs(div.e), h.LIFT_SLOPE, ALPHA0).q_divergence
    participant = h.wing_participant(
        case[1],
        q=q,
        alpha0=ALPHA0,
        n_strips=N_STRIPS,
        aerodynamic_center=ac,
        deformed_twist=two_way,
        section_weights=weights,
        wall_flow=wall_flow,
        twist_estimator=twist_estimator,
    )
    flow = h.static_flow(structure, participant)
    z = h.strip_stations(participant)
    return div, q, participant, flow, z


def test_gj_is_bredt_and_converged_and_the_elastic_axis_is_the_section_centre():
    """GJ (interior slope) vs Bredt-Batho, and its trend over meshes; shear centre of the doubly symmetric box at x = 0."""
    rows = []
    for mesh in [(40, 2), (80, 4), (160, 8), (240, 16)]:
        structure = h.WingStructure(h.build_wing(*mesh))
        rig = h.torsion_rigidity(structure)
        centre = h.shear_centre(structure)
        rows.append(
            (mesh, rig["gj_slope"] / h.bredt_gj(), rig["gj_tip"] / h.bredt_gj(), centre["x_sc"])
        )
    print("\nmesh (span, chord/wall): GJ_slope/Bredt, GJ_tip/Bredt, x_sc [m]")
    for mesh, s, t, x in rows:
        print(f"  {mesh}: {s:.5f}  {t:.5f}  {x:+.2e}")
    gj = [r[1] for r in rows]
    # monotone approach and the last refinement moves it by less than 0.05 %
    assert gj == sorted(gj)
    assert_residual_below(
        abs(gj[-1] - gj[-2]) / gj[-1],
        tol=5e-4,
        kind="self",
        reference_name="GJ on (240,16), the finest mesh (self-convergence of the torsion rigidity)",
        what="GJ (160,8) vs (240,16)",
    )
    assert_residual_below(
        abs(gj[2] - 1.0),
        tol=1e-2,
        kind="analytical",
        reference_name="Bredt-Batho G 4 A^2 t / p",
        what="GJ of the (160,8) box",
    )
    for _, _, _, x in rows:
        assert abs(x) < 1e-6  # m; symmetry
    assert (
        abs(rows[2][2] - rows[2][1]) < 5e-3
    )  # the two definitions of the discrete GJ agree to 0.5 % (tolerance budget)


def test_one_way_twist_vs_the_closed_form_and_its_stage_decomposition(wing):
    """Projection + twist read, no feedback: theta(z) vs (q c e a alpha0 / GJ)(l z - z^2/2) with the measured GJ.

    Reported against three references that peel the stages off: the closed form, the strip-discretised closed form (law only)
    and the exact 1-D torsion of the nodal loads that were applied (projection excluded).
    """
    _, structure, gj = wing
    div, q, participant, flow, z = _run(wing, 0.4, two_way=False)
    th = flow["twist"]
    closed = div.theta_oneway(z, q)
    disc = div.theta_at(z, q, N_STRIPS, feedback=False)
    nodal = h.nodal_load_torque_beam(structure, flow["forces"], gj, z)
    tip = -1
    print(
        f"\none-way, mesh {MESH}, {N_STRIPS} strips, q/q_D = 0.4, weights {participant.section_weights_mode}"
    )
    print(
        f"  tip: measured {th[tip]:.6e}  closed {closed[tip]:.6e} ({th[tip] / closed[tip] - 1:+.3%})  strip-law {disc[tip]:.6e} "
        f"({th[tip] / disc[tip] - 1:+.3%})  nodal-load beam {nodal[tip]:.6e} ({th[tip] / nodal[tip] - 1:+.3%})"
    )
    err = np.max(np.abs(th - closed)) / closed[tip]
    assert_residual_below(
        err,
        tol=h.TOLERANCE_ONE_WAY,
        kind="analytical",
        reference_name="(q c e a alpha0 / GJ)(l z - z^2/2), GJ of this mesh (profile max / tip)",
        what="one-way twist profile",
    )
    assert_residual_below(
        abs(th[tip] / closed[tip] - 1),
        tol=h.TOLERANCE_ONE_WAY,
        kind="analytical",
        reference_name="(q c e a alpha0 / GJ) l^2 / 2",
        what="one-way tip twist",
    )
    assert np.all(np.diff(th) > 0.0)  # monotone nose-up growth


@pytest.mark.parametrize("ratio", RATIOS)
def test_two_way_twist_profile_and_amplification_vs_the_closed_form(wing, ratio):
    """Feedback: converged theta(z) vs alpha0[cos + tan sin - 1]; amplification theta_tw / theta_ow at the tip."""
    _, structure, gj = wing
    div, q, _, flow, z = _run(wing, ratio, two_way=True)
    _, _, _, flow_ow, _ = _run(wing, ratio, two_way=False)
    th = flow["twist"]
    closed = div.theta(z, q)
    amp = th[-1] / flow_ow["twist"][-1]
    amp_ref = div.tip_amplification(q)
    tol = h.tolerance_two_way(ratio)
    err = np.max(np.abs(th - closed)) / closed[-1]
    print(
        f"\ntwo-way q/q_D={ratio}: iterations {flow['iterations']}, tip {th[-1]:.6e} vs closed {closed[-1]:.6e} "
        f"({th[-1] / closed[-1] - 1:+.3%}), profile max {err:.3%}; amplification {amp:.4f} vs {amp_ref:.4f} "
        f"({amp / amp_ref - 1:+.3%}); band {tol:.2%} (flat 2 %: {'met' if err < h.TOLERANCE_ONE_WAY else 'MISSED'})"
    )
    assert flow["converged"]
    assert_residual_below(
        err,
        tol=tol,
        kind="analytical",
        reference_name="alpha0 [cos(lam z) + tan(lam l) sin(lam z) - 1], GJ of this mesh (profile max / tip)",
        what=f"two-way twist profile at q/q_D={ratio}",
    )
    assert_residual_below(
        abs(amp / amp_ref - 1),
        tol=tol + h.TOLERANCE_ONE_WAY,
        kind="analytical",
        reference_name="(1/cos(lam l) - 1) / (lam^2 l^2 / 2)",
        what=f"tip amplification at q/q_D={ratio}",
    )
    assert amp > 1.0


def test_sign_check_aerodynamic_centre_behind_the_axis_reduces_the_load(wing):
    """e < 0: theta opposite in sign to the divergent case, |theta_tw| < |theta_ow|, closed form with cosh/tanh."""
    ratio = 0.6
    div, q, _, flow, z = _run(wing, ratio, two_way=True, ac=0.75)
    _, _, _, flow_ow, _ = _run(wing, ratio, two_way=False, ac=0.75)
    th, th_ow = flow["twist"], flow_ow["twist"]
    closed = div.theta(z, q)
    err = np.max(np.abs(th - closed)) / abs(closed[-1])
    tol = h.tolerance_two_way(ratio, behind=True)
    print(
        f"\nsign check e = {div.e:+.3f}, q/q_ref={ratio}: tip {th[-1]:.6e} vs closed {closed[-1]:.6e} ({th[-1] / closed[-1] - 1:+.3%}), "
        f"profile max {err:.3%}; amplification {th[-1] / th_ow[-1]:.4f} vs {div.tip_amplification(q):.4f}; band {tol:.2%}"
    )
    assert np.all(th[1:] < 0.0) and np.all(
        th_ow[1:] < 0.0
    )  # nose-down: the twist opposes the angle of attack
    assert np.all(np.abs(th[1:]) < np.abs(th_ow[1:]))  # and relieves the load
    assert 0.0 < th[-1] / th_ow[-1] < 1.0
    assert_residual_below(
        err,
        tol=tol,
        kind="analytical",
        reference_name="alpha0 [cosh(mu z) - tanh(mu l) sinh(mu z) - 1], GJ of this mesh",
        what="e<0 twist profile",
    )


def test_estimator_and_load_realisation_sensitivities(wing):
    """Same two-way point (q/q_D = 0.6) with equal nodal weights (the fallback estimator) and with wall-flow realisation."""
    ratio = 0.6
    results = {}
    for label, kwargs in {
        "production (skin weights, min-norm)": {},
        # ``ring`` on purpose: the row measures the ring estimator's weighting; the default flat cut takes no ring weights (T127)
        "equal nodal weights": {"weights": "equal", "twist_estimator": "ring"},
        "wall-flow realisation": {"wall_flow": True},
    }.items():
        div, q, p, flow, z = _run(wing, ratio, two_way=True, **kwargs)
        closed = div.theta(z, q)
        results[label] = (
            flow["twist"][-1] / closed[-1] - 1,
            np.max(np.abs(flow["twist"] - closed)) / closed[-1],
            p.section_weights_mode,
        )
    print(f"\nq/q_D = {ratio}: tip error vs closed form / profile max / weights mode")
    for label, (tip, prof, mode) in results.items():
        print(f"  {label:38s} {tip:+.3%}  {prof:.3%}  {mode}")
    tol = h.tolerance_two_way(ratio)
    for label, (_, prof, _) in results.items():
        assert prof < tol, label
    assert results["equal nodal weights"][2] == "equal_nodal_no_skin_edges"
    # the weighting row must measure something: bitwise the production row means the read never saw the weights (T127 D3)
    assert results["equal nodal weights"][:2] != results["production (skin weights, min-norm)"][:2]
    assert results["production (skin weights, min-norm)"][2] == "skin_arc"


@pytest.mark.parametrize("wall_flow", [False, True], ids=["min_norm", "wall_flow"])
def test_one_way_twist_is_converged_in_the_mesh_for_the_quantity_reported(wall_flow):
    """Mesh trend of the one-way tip twist, placement-corrected (the projector puts the loads dz/2 inboard: -dz/l).

    ``err + dz/l`` is what remains: the read/definition error.  Chord direction (4/8/12 elements per wall at 160 rings) and span
    direction (80/160/240 rings at 8 per wall) are refined separately.  The wall-flow realisation is converged in both; the
    minimum-norm one in span and to the second-order tail in chord (increments shrink by >3x, ~0.1 % left at 12 per wall).
    """

    def tip_error(nspan, nwall):
        case = h.build_wing(nspan, nwall)
        structure = h.WingStructure(case)
        gj = h.torsion_rigidity(structure)["gj_slope"]
        div = _divergence(gj, 0.25)
        q = 0.4 * div.q_divergence
        participant = h.wing_participant(
            case[1],
            q=q,
            alpha0=ALPHA0,
            n_strips=N_STRIPS,
            aerodynamic_center=0.25,
            deformed_twist=False,
            wall_flow=wall_flow,
        )
        flow = h.static_flow(structure, participant)
        closed = div.theta_oneway(h.strip_stations(participant), q)
        return flow["twist"][-1] / closed[-1] - 1.0 + h.SPAN / nspan / h.SPAN, gj / h.bredt_gj()

    chord = [tip_error(160, n) for n in (4, 8, 12)]
    span = [tip_error(n, 8) for n in (80, 160, 240)]
    label = "wall-flow" if wall_flow else "min-norm"
    print(
        f"\n{label}: placement-corrected one-way tip error, chord 4/8/12 per wall @160 rings: "
        f"{[f'{c[0]:+.3%}' for c in chord]}; span 80/160/240 rings @8 per wall: {[f'{c[0]:+.3%}' for c in span]}"
    )
    dc = [abs(chord[1][0] - chord[0][0]), abs(chord[2][0] - chord[1][0])]
    ds = [abs(span[1][0] - span[0][0]), abs(span[2][0] - span[1][0])]
    assert ds[1] < ds[0]
    if wall_flow:
        # converged: the chord refinement moves the quantity by ~0.01 % per step, the span one by 0.04 % at 240 rings
        assert max(dc) < 2e-4 and ds[1] < 1e-3
    else:
        # second-order tail in the chord direction (each increment >3x smaller), 0.06 % at the last span step
        assert dc[1] < dc[0] / 3.0 and dc[1] < 2e-3 and ds[1] < 1e-3
