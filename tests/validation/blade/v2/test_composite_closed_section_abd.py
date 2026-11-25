"""S30 (odd/tasks/l3-v2-closure.md, T48c): closed thin-walled composite tubes vs closed-form beam theory from the ABD.

The v2 blade results (S-1: EI_edge -7.75 %, GJ -9.5 %, EA, mass) were never checked against a case with a known answer
on a CLOSED section built with the blade's own laminate assembly and node inset.  The tubes here use exactly that
machinery (``tests/support/composite_tube.py`` -> ``v2_blade.mesh_from_raw`` = ``build_rust_properties`` + ``_inset``) and
the S-1 extractor (``v2_sectional``: ``ei_from_static_response(frame="tangent")`` and ``ea_gj_from_static_response_v2``,
tip-load / Bredt-torque static solves; stations = ring-to-ring bays, values = mean over the window 0.35-0.65 L), and
are compared with the closed form documented in ``composite_tube.py`` (membrane compliance ``a = A^-1``:
EA = 2 pi R / a11, GJ = 2 pi R^3 / a66, EI ~ pi R^3 / a11; for arcs of different thickness the smeared annular-sector
integral about the neutral axis and Bredt).  The EA(response) of a section that is not doubly symmetric is compared with
the stiffness of ITS load case (axial force at the node centroid, ``ea_at_point``; S28), not with the neutral-axis EA.

Cases (stack listed from the OML inward, like windIO; ``R_o = 1 m``; wall ``h / R_o`` 0.6-4.8 %):

* ``qi``       [0/45/-45/90] glass_uni, 4 x 7.5 mm (unsymmetric in stacking: B != 0, A16 = 0);
* ``pm30``     [+30/-30] glass_uni, 2 x 12 mm (angle ply, B16/B26 != 0);
* ``ud30``     [+30]x4 glass_uni (A16, A26 != 0: separates ``1/a11`` from ``A11 - A12^2/A22``; EA and GJ only, the bending
               of a section with A16 carries a shear-flow coupling outside a beam closed form);
* ``sandwich`` [biax 3 / foam 24 / biax 3] mm, E_core / E_face = 1e-3;
* ``step``     two arcs: a 90 deg cap (glass_uni 0, 48 mm) and the rest (glass_biax, 6 mm), ratio 8 as cap 80 mm / skin
               10 mm, OML-inward stacks, so the mid-surfaces differ by 21 mm; nodes inset by the blade's area-weighted
               rule (the step vertices move by the mean of both offsets: T45-3 / T46-1);
* ``step_control`` same arcs and materials, both 6 mm: the material contrast without any thickness step.

Written BEFORE running (AGENTS.md rules 1-3, 9):

* tolerance per quantity ``TOL_DISC + bound``: ``TOL_DISC = 2 %`` for the discretisation at the finest mesh (an inscribed
  N-gon ring has relative EI/GJ error ~ (pi/N)^2 / 3 ~ 0.1 % at N = 64, 0.3 % at 32, 1.0 % at 16, plus MITC4 and the
  finite-difference curvature / twist read-out) and ``bound`` = ``thin_wall_bound`` of the laminate, the terms of thin-wall
  theory that the closed form drops, computed from the ABD before any FE run (ply-layout bending coupling
  ``2 B~11 / (r_m A~11)`` and ``|D~11 - A~11 h^2/12| / (r_m^2 A~11)`` for EI, tilde = N_y = N_xy = kappa_y = kappa_xy = 0
  condensation; ``(h/r_m)^2`` for EA and GJ; the radial step walls ``2 dh / (2 pi r_m)`` a Bredt mid-line ignores for a
  non-uniform wall);
* convergence criterion: the change of the quantity between the two finest meshes is below 2 %.

Measured design corrections (logs/l3v2/t48c_*.log; none of them touches a tolerance):

* The first design (L = 8 R, window 0.35-0.65 L, N = 16/32/64) was a Saint-Venant assumption (">= 2.8 R from clamp and
  tip load") that holds for the uniform walls and FAILS for the non-uniform ones: with a stiff cap carrying the load through
  the soft wall's shear, the flexure transient lasts >> R.  ``step_control`` N = 32: EI_flap error -9.9 % at L = 8 R,
  -1.4 % at 32 R, +0.08 % at 64 R; ``step`` N = 32: EI_flap -2.1 / -0.10 / -0.13 %, EI_edge -16.7 / -0.9 / +0.7 % at
  L = 32 / 64 / 96 R.  The non-uniform cases therefore run at L = 64 R and ``test_step_length_converged`` shows the plateau.
* Element aspect: ``step_control`` N = 32, L = 64 R gives EI_flap +0.08 % at dz = 1 (square elements), +2.7 % at dz = 2
  and +13.2 % at dz = 4 times the circumferential size; the blade mesher's own rule (AR 1, AR 2 rejected by its quality
  gate) is the one used here (``aspect = 1``).

A case that misses its tolerance is NOT retuned: it is marked ``xfail(strict=True)`` with the measured error and
reported as a finding.
"""

from __future__ import annotations

import sys
from functools import lru_cache

import numpy as np
import pytest

pytest.importorskip("petsc4py", reason="PETSc not available")

from tests.support.assertions import assert_relative_error  # noqa: E402
from tests.support.composite_tube import (  # noqa: E402
    Arc,
    abd,
    build_tube,
    closed_form_tube,
    ea_at_point,
    extract_tube,
    thin_wall_bound,
)

R_O = 1.0
TOL_DISC = 0.02
CONVERGED = 0.02
UNIFORM_LADDER, UNIFORM_LENGTH = (16, 32, 64), 8.0
STEP_LADDER, STEP_LENGTH = (16, 24, 32), 64.0

UNI, BIAX, FOAM = "glass_uni", "glass_biax", "soft_foam"
_FULL = lambda stack: (Arc(0.0, 360.0, tuple(stack)),)  # noqa: E731
CASES = {
    "qi": _FULL([(UNI, 0.0075, 0), (UNI, 0.0075, 45), (UNI, 0.0075, -45), (UNI, 0.0075, 90)]),
    "pm30": _FULL([(UNI, 0.012, 30), (UNI, 0.012, -30)]),
    "ud30": _FULL([(UNI, 0.0075, 30)] * 4),
    "sandwich": _FULL([(BIAX, 0.003, 0), (FOAM, 0.024, 0), (BIAX, 0.003, 0)]),
    "step": (Arc(45.0, 135.0, ((UNI, 0.012, 0),) * 4), Arc(135.0, 405.0, ((BIAX, 0.003, 0),) * 2)),
    "step_control": (Arc(45.0, 135.0, ((UNI, 0.006, 0),)), Arc(135.0, 405.0, ((BIAX, 0.006, 0),))),
}
SETUP = {c: ((STEP_LADDER, STEP_LENGTH) if c.startswith("step") else (UNIFORM_LADDER, UNIFORM_LENGTH)) for c in CASES}
#: quantity -> (key of the extraction, key of the closed form, key of the bound)
QUANTITIES = {
    "ea": ("ea", "ea_load_case", "ea"), "ea_clt": ("ea_clt", "ea", "ea"), "gj": ("gj", "gj", "gj"),
    "ei_flap": ("ei_flap", "ei_flap", "ei"), "ei_edge": ("ei_edge", "ei_edge", "ei"),
}
NO_BENDING = {"ud30"}  # see the module doc
PAIRS = [(c, q) for c in CASES for q in QUANTITIES if not (c in NO_BENDING and q.startswith("ei"))]

#: (case, quantity, tolerance): the tolerance of each FE comparison as a stated number, the value of ``tolerance(case, qty)`` =
#: ``TOL_DISC`` + ``thin_wall_bound`` of the laminate, computed before any FE run (full precision, nothing rounded).  Stated
#: here so the validation store reads the bound off the parametrisation; ``test_stated_tolerances_are_the_documented_bounds``
#: ties every number to the formula.
CASE_TOLERANCES = [
    ("qi", "ea", 0.02092761988198614),
    ("qi", "ea_clt", 0.02092761988198614),
    ("qi", "gj", 0.02092761988198614),
    ("qi", "ei_flap", 0.027077202748681334),
    ("qi", "ei_edge", 0.027077202748681334),
    ("pm30", "ea", 0.02059007687390385),
    ("pm30", "ea_clt", 0.02059007687390385),
    ("pm30", "gj", 0.02059007687390385),
    ("pm30", "ei_flap", 0.020002839277212813),
    ("pm30", "ei_edge", 0.020002839277212813),
    ("ud30", "ea", 0.02092761988198614),
    ("ud30", "ea_clt", 0.02092761988198614),
    ("ud30", "gj", 0.02092761988198614),
    ("sandwich", "ea", 0.02092761988198614),
    ("sandwich", "ea_clt", 0.02092761988198614),
    ("sandwich", "gj", 0.02092761988198614),
    ("sandwich", "ei_flap", 0.02017335730114147),
    ("sandwich", "ei_edge", 0.02017335730114147),
    ("step", "ea", 0.022418704649287826),
    ("step", "ea_clt", 0.022418704649287826),
    ("step", "gj", 0.03611646614490177),
    ("step", "ei_flap", 0.020005415427543288),
    ("step", "ei_edge", 0.020005415427543288),
    ("step_control", "ea", 0.020036216975902632),
    ("step_control", "ea_clt", 0.020036216975902632),
    ("step_control", "gj", 0.020036216975902632),
    ("step_control", "ei_flap", 0.020001006027108408),
    ("step_control", "ei_edge", 0.020001006027108408),
]

#: measured findings: (case, quantity) -> reason (filled after a run, never by widening a tolerance)
XFAIL: dict = {}


@lru_cache(maxsize=None)
def ladder(case: str, length=None) -> dict:
    """{N: extraction dict} for the meshes of the case (cached for the module); ``length`` overrides the setup's."""
    mesh_ladder, default_length = SETUP[case]
    length = default_length if length is None else length
    out = {}
    for n in mesh_ladder:
        mesh, props = build_tube(CASES[case], R_O, length, n, tag=f"t48c-{case}")
        out[n] = extract_tube(mesh, props, length)
        print(f"[t48c] {case} L={length} N={n} nodes={mesh.node_count} elements={mesh.elements_count}", flush=True)
    return out


def reference(case: str, key: str, node_centroid=None) -> float:
    cf = closed_form_tube(CASES[case], R_O)
    if key == "ea_load_case":
        return ea_at_point(cf, node_centroid)
    return cf[key]


def tolerance(case: str, qty: str) -> float:
    return TOL_DISC + thin_wall_bound(CASES[case], R_O)[QUANTITIES[qty][2]]


def report(case: str, qty: str) -> str:
    ex, cf, _ = QUANTITIES[qty]
    res = ladder(case)
    ref = reference(case, cf, res[SETUP[case][0][-1]]["centroid_xy"])
    seq = [res[n][ex][0] for n in SETUP[case][0]]
    return (f"{case}.{qty}: ref={ref:.6e} " + " ".join(f"N{n}={v:.6e}({v / ref - 1:+.3%})" for n, v in zip(SETUP[case][0], seq, strict=True))
            + f" tol={tolerance(case, qty):.3%}")


def _mark(case, qty, tol):
    why = XFAIL.get((case, qty))
    return pytest.param(case, qty, tol, marks=pytest.mark.xfail(strict=True, reason=why)) if why else (case, qty, tol)


# --------------------------------------------------------------------------- no-FE checks of the reference itself
def test_closed_form_reduces_to_the_isotropic_thick_wall_tube():
    """The reference against exact elasticity: E = 70 GPa isotropic tube, EA, EI = E pi (Ro^4-Ri^4)/4, GJ = G pi (Ro^4-Ri^4)/2."""
    from tests.support import composite_tube as ct

    ct.MATERIALS["iso_test"] = {"E": 70e9, "nu": 0.3, "G": None, "rho": 2700.0}
    try:
        h = 0.03
        cf = closed_form_tube(_FULL([("iso_test", h, 0)]), R_O)
        r_i, e, g = R_O - h, 70e9, 70e9 / 2.6
        assert cf["ea"] == pytest.approx(e * np.pi * (R_O**2 - r_i**2), rel=1e-12)
        assert cf["ei_flap"] == pytest.approx(e * np.pi * (R_O**4 - r_i**4) / 4, rel=1e-12)
        assert cf["gj"] == pytest.approx(g * np.pi * (R_O**4 - r_i**4) / 2, rel=(h / R_O) ** 2)
    finally:
        del ct.MATERIALS["iso_test"]


def test_ud30_membrane_compliance_differs_from_the_hoop_constrained_forms():
    """For A16 != 0 the axial stiffnesses 1/a11 and A11 - A12^2/A22 differ, so the ud30 EA tests the full compliance form."""
    a = abd([(UNI, 0.0075, 30)] * 4)[0]
    a11_full = 1.0 / np.linalg.inv(a)[0, 0]
    a11_hoop_free_no_shear = a[0, 0] - a[0, 1] ** 2 / a[1, 1]
    assert abs(a11_full / a11_hoop_free_no_shear - 1) > 0.05


def test_ea_load_case_reduces_to_neutral_axis_ea_for_a_symmetric_section():
    cf = closed_form_tube(CASES["qi"], R_O)
    assert ea_at_point(cf, (0.0, 0.0)) == pytest.approx(cf["ea"], rel=1e-12)
    cf = closed_form_tube(CASES["step"], R_O)
    assert ea_at_point(cf, (0.0, cf["yc"])) == pytest.approx(cf["ea"], rel=1e-12)
    assert ea_at_point(cf, (0.0, 0.0)) < 0.5 * cf["ea"]  # the S-1 reading is a different stiffness (S28)


def test_stated_tolerances_are_the_documented_bounds():
    """``CASE_TOLERANCES`` covers exactly ``PAIRS`` and every stated number is ``TOL_DISC + thin_wall_bound`` (no FE)."""
    assert [(c, q) for c, q, _ in CASE_TOLERANCES] == PAIRS
    for case, qty, tol in CASE_TOLERANCES:
        assert tol == pytest.approx(tolerance(case, qty), rel=1e-12, abs=0.0), (case, qty)


# --------------------------------------------------------------------------- the FE tests (S-1 extractor)
@pytest.mark.slow
@pytest.mark.parametrize("case,qty,tol", [_mark(c, q, t) for c, q, t in CASE_TOLERANCES])
def test_s1_extraction_vs_closed_form_abd(case, qty, tol):
    """Finest-mesh value within ``TOL_DISC + thin-wall bound`` of the closed form, and converged (last change < 2 %)."""
    mesh_ladder, _ = SETUP[case]
    ex, cf, _ = QUANTITIES[qty]
    res = ladder(case)
    ref = reference(case, cf, res[mesh_ladder[-1]]["centroid_xy"])
    seq = [res[n][ex][0] for n in mesh_ladder]
    print(report(case, qty), file=sys.stderr)
    assert abs(seq[-1] / seq[-2] - 1) <= CONVERGED, f"not converged: {report(case, qty)}"
    # Same bound as before (TOL_DISC + thin-wall bound, stated in CASE_TOLERANCES); the helper prints the residual in the form the store reads.
    assert_relative_error(
        seq[-1],
        ref,
        tol=tol,
        reference_name="closed-form thin-wall beam theory from the laminate ABD (Jones 2nd ed. Sec. 4.3, Reddy 2nd ed. Sec. 3.3, Bredt)",
        kind="analytical",
        what=f"{case}.{qty} finest mesh N={mesh_ladder[-1]}",
    )


@pytest.mark.slow
def test_step_length_converged():
    """The non-uniform cases are read on a tube long enough: L = 64 R and 96 R (N = 32) agree within ``CONVERGED`` (2 %) in EI and GJ.

    Measured 2026-11-25: EI_flap -0.03 %, GJ ~0, EI_edge +1.67 % (the edge reading of ``step`` moves by ~ +-1 % with the tube
    length, so its -0.9 % at L = 64 R is not distinguishable from the length noise).
    """
    from tests.support.composite_tube import build_tube as bt

    vals = {}
    for length in (STEP_LENGTH, 1.5 * STEP_LENGTH):
        mesh, props = bt(CASES["step"], R_O, length, 32, tag="t48c-step-len")
        vals[length] = extract_tube(mesh, props, length)
    for q in ("ei_flap", "ei_edge", "gj"):
        a, b = (vals[L][q][0] for L in vals)
        print(f"[t48c] step N=32 L-ladder {q}: {a:.6e} {b:.6e} ({b / a - 1:+.3%})", file=sys.stderr)
        assert abs(b / a - 1) <= CONVERGED, q


@pytest.mark.slow
def test_step_detects_a_missing_inset():
    """Sensitivity of the ``step`` reference: the same tube on the OML (no inset, laminates centred on the OML nodes, the
    state the blade had before the inset) misses the closed form in EI_flap by more than the tolerance, so the passing
    ``step`` result above is not a case the test cannot tell from a wrong reference surface."""
    mesh, props = build_tube(CASES["step"], R_O, STEP_LENGTH, 16, tag="t48c-step-oml", skin_reference="oml")
    ex = extract_tube(mesh, props, STEP_LENGTH)
    ref = closed_form_tube(CASES["step"], R_O)["ei_flap"]
    err = ex["ei_flap"][0] / ref - 1
    print(f"[t48c] step N=16 skin_reference=oml EI_flap {ex['ei_flap'][0]:.6e} ref {ref:.6e} ({err:+.3%})", file=sys.stderr)
    assert abs(err) > tolerance("step", "ei_flap")
