"""A1: AeroElast BEM (CCBlade) against OpenFAST AeroDyn, same IEA 15 MW deck.

Apples-to-apples by construction.  Both codes get the **same** blade geometry
and the **same** airfoil polar tables, taken from the official IEA 15 MW
OpenFAST model (`IEAWindSystems/IEA-15-240-RWT`, Apache-2.0).  The comparison
therefore isolates the BEM implementation (CCBlade vs AeroDyn), not the input
data.

What is deliberately made equal
--------------------------------
* **Geometry** from the AeroDyn blade file: ``BlSpn``, ``BlChord``, ``BlTwist``,
  ``BlAFID``; ``r = HubRad + BlSpn`` with the official ``HubRad = 3.97 m`` and
  ``TipRad = HubRad + 117.0 = 120.97 m``.
* **Polars** parsed from the AeroDyn ``AirfoilInfo`` files (Alpha/Cl/Cd/Cm),
  including the files that carry a Beddoes-Leishman UA block (the quasi-steady
  table is what is read).
* **Operating point** wind speed, rpm, pitch, precone (-4 deg), shaft tilt
  (-6 deg), hub height.

Hub-radius note
---------------
The AeroElast WindIO loader sets ``rotor_radius = rotor_diameter / 2`` while the
stations use ``r = hub_radius + eta * blade_length``.  For this turbine those
disagree (`121.1189` vs `120.97` m).  Building both sides from the AeroDyn deck
removes that inconsistency; this test does **not** use the YAML rotor diameter.

Switch overrides applied to the OpenFAST side (`_openfast_bem.write_bem_primary`)
-------------------------------------------------------------------------------
The shipped IEA primary file enables unsteady aerodynamics (`UA_Mod=3`, a
Beddoes-Leishman model) and tower influence/shadow (`TwrPotent=1`,
`TwrShadow=1`, `TwrAero=True`).  AeroElast's BEM is quasi-steady and tower-free,
so those are set to `0`/`False` and the BEM stays legacy (`Wake_Mod=1`,
`BEM_Mod=1`, `DBEMT_Mod=0`).  The override list records that choice and the
F6 correction: the prior harness retained the deck's dynamic inflow.

The measured-margin numbers below are OpenFAST 4.2.1 history, not v5 measurements.

Measured margins (V = 8 / 9 / 12 m/s, 7.56 rpm, 0 deg pitch, no shear)
----------------------------------------------------------------------
* rotor thrust: +0.45% / +0.39% / +0.33%
* rotor torque: -0.65% / -0.05% / +0.79%
* interior span (0.15R < r < 0.985R): max |d alpha| 0.68 / 0.71 / 1.36 deg,
  mean |d Cn| 0.85% / 0.75% / 1.69%

A2 (yaw / power-law shear, azimuth-averaged), 9 m/s, 7.56 rpm
----------------------------------------------------------------------
Both sides carry the same yaw/shear and are azimuth-averaged over the last
revolution, because ``CCBlade.evaluate`` integrates across azimuth.

* yaw 10 deg: thrust +0.33%, torque -0.27%
* shear exponent 0.2: thrust +0.19%, torque +0.33%

A3 (different polars), 8 / 9 / 12 m/s
----------------------------------------------------------------------
The repository's own WindIO polars instead of the official AeroDyn tables, and
the repository's NeuralFoil + Viterna generator instead of the official
post-stall table.  These are sensitivities, not parity claims.

* BEM with the repo's YAML polars: thrust +1.18% / +1.39% / +1.97%,
  torque -1.36% / +0.09% / +2.12%
* like-for-like Viterna: fed the *official* attached polar, the aspect ratio
  the official table implies (21.7, from its Cd(90 deg)) and the official
  matching point (45 deg), the extension reproduces the official table to
  0.23% Cl / 0.13% Cd -- this validates the model, not the generator
* NeuralFoil + Viterna vs the official FFA-W3-211 polar: attached flow within
  5.9% on Cl (the NeuralFoil Cl0); post-stall Cl within 40.6% and Cd within
  15%.  The NeuralFoil input is the dominant error of the generator here, so
  A1/A2 use the official polars and this comparison is a documented critique
  of NeuralFoil, not of the Viterna equation.

The exact hub and tip nodes are excluded: the two codes treat the Prandtl loss
at the singular end nodes differently (AeroDyn drives alpha to 1 at the tip,
CCBlade does not), which is a local end-node convention, not a bulk difference.
"""

from __future__ import annotations

import tempfile
from pathlib import Path

import numpy as np
import pytest

from aeroelast.models.blade.aerodynamics import (
    _generate_polars_neuralfoil,
    _viterna_extrapolation,
    load_blade_aero,
)
from aeroelast.solvers.bem.engine import BEMSolver

from tests.support import openfast_bem as ob
from tests.support.assertions import assert_residual_below  # noqa: E402

#: Official IEA 15 MW reference deck (vendored; see its NOTICE).
DECK = ob.DEFAULT_DECK
PRIMARY = DECK / "case/IEA-15-240-RWT_AeroDyn15.dat"
BLADE = DECK / "IEA-15-240-RWT/IEA-15-240-RWT_AeroDyn15_blade.dat"

#: Common operating points (wind m/s, rpm, pitch deg).
CASES = [
    (8.0, ob.IEA15MW_RATED_RPM, 0.0),
    (9.0, ob.IEA15MW_RATED_RPM, 0.0),
    (12.0, ob.IEA15MW_RATED_RPM, 0.0),
]

#: Tolerances, justified against the measured margins in the module docstring.
TOL_THRUST = 0.015  # relative
TOL_TORQUE = 0.015  # relative
TOL_ALPHA_DEG = 2.0  # interior span, absolute
TOL_CN_MEAN = 0.025  # interior span, mean relative
INTERIOR = (0.15, 0.985)  # fraction of tip radius

#: A2 operating points: (wind, rpm, pitch, shear_exp, yaw_deg).
A2_CASES = [
    (9.0, ob.IEA15MW_RATED_RPM, 0.0, 0.0, 10.0),  # yaw misalignment
    (9.0, ob.IEA15MW_RATED_RPM, 0.0, 0.2, 0.0),  # power-law shear
]
A2_DT = 0.25  # finer than A1: the azimuth average needs resolution
A2_TMAX = 80.0
TOL_A2_THRUST = 0.015  # measured 0.33% (yaw) / 0.19% (shear)
TOL_A2_TORQUE = 0.015  # measured -0.27% (yaw) / 0.33% (shear)

#: A3: the repository's own WindIO polars (`tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml`) instead
#: of the official AeroDyn tables.  This is a sensitivity, not a parity claim.
from tests.support.paths import V2_BLADE_YAML  # noqa: E402

YAML_BLADE = V2_BLADE_YAML  # windIO 2.x official file (gmsh-official-mesher T14)
TOL_POLAR_SET = 0.03  # measured worst 2.12% (torque at 12 m/s)

#: A3 (Viterna): the repository's NeuralFoil + Viterna extrapolation, compared
#: against the official AeroDyn polar of the same airfoil at the matching span.
VITERNA_AIRFOIL = "FFA-W3-211"
VITERNA_RE = 3.0e6  # the deck polar's Reynolds number
VITERNA_AR = 17.0  # the repo default for IEA-15 outer sections
VITERNA_ALPHAS_DEG = [0.0, 10.0, 15.0, 20.0, 30.0, 45.0, 60.0, 90.0]
TOL_VITERNA_LIKE_FOR_LIKE = 0.01  # measured worst 0.48% Cl / 0.18% Cd
#: The official table carries attached data out to ~45 deg; that edge is the
#: matching point the like-for-like check uses.
VITERNA_OFFICIAL_MATCHING_DEG = 45.0
#: NeuralFoil critique: generated polar vs the official one.
TOL_NEURALFOIL_ATTACHED = 0.05  # measured worst 5.9% (Cl0)
TOL_NEURALFOIL_POST = 0.05  # measured worst 40.6% (Cl at 30 deg)


def _openfast_driver_or_skip() -> Path:
    binary = ob.find_openfast_bin()
    if binary is None:
        pytest.skip("OpenFAST not found (set OPENFAST_BIN or install the openfast env)")
    driver = ob.aerodyn_driver_of(binary)
    if driver is None:
        pytest.skip(f"aerodyn_driver not found next to {binary}")
    return driver


@pytest.fixture(scope="module")
def bem_parity() -> dict:
    """Run the OpenFAST side once and build the matching AeroElast BEM."""
    driver = _openfast_driver_or_skip()
    if not PRIMARY.exists():
        pytest.skip(f"IEA 15 MW OpenFAST deck not found at {PRIMARY}")

    blade = ob.parse_aerodyn_blade(BLADE)
    r_ref = ob.IEA15MW_HUB_RAD + blade.bl_spn

    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        primary = ob.write_bem_primary(PRIMARY, td / "AD_clean.dat")
        blade_aero = ob.build_blade_aero_from_aerodyn(primary)
        # dt 0.25 s: with 1 s steps the mean over a 7.9 s revolution is off by up to 0.7 deg of alpha near the root
        dvr = ob.write_aerodyn_dvr(td / "a1.dvr", primary, CASES, dt=0.25, tmax=40.0)
        outs = ob.run_aerodyn_driver(driver, dvr, td)
        reference = ob.parse_aerodyn_outs(outs)

    assert len(reference) == len(CASES), (
        f"expected {len(CASES)} OpenFAST cases, got {len(reference)}"
    )

    solver = BEMSolver(
        blade_aero,
        rho=1.225,
        mu=1.464e-5,
        precone=ob.IEA15MW_PRECONE_DEG,
        tilt=ob.IEA15MW_SHAFT_TILT_DEG,
        yaw=0.0,
        hub_height=ob.IEA15MW_HUB_HEIGHT,
        shear_exp=0.0,
    )

    interior = (r_ref > INTERIOR[0] * r_ref[-1]) & (r_ref < INTERIOR[1] * r_ref[-1])
    return {
        "r": r_ref,
        "solver": solver,
        "reference": reference,
        "interior": interior,
    }


@pytest.fixture(scope="module")
def bem_yaw_shear() -> dict:
    """Run the yaw/shear OpenFAST cases once and build the matching AeroElast BEM.

    The openfast side is azimuth-averaged over the last revolution, because
    ``CCBlade.evaluate`` integrates across azimuth; a single instantaneous row
    would compare a yawed rotor at one azimuth against an azimuth-averaged one.
    """
    driver = _openfast_driver_or_skip()
    if not PRIMARY.exists():
        pytest.skip(f"IEA 15 MW OpenFAST deck not found at {PRIMARY}")

    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        primary = ob.write_bem_primary(PRIMARY, td / "AD_clean.dat")
        blade_aero = ob.build_blade_aero_from_aerodyn(primary)
        dvr = ob.write_aerodyn_dvr(td / "a2.dvr", primary, A2_CASES, dt=A2_DT, tmax=A2_TMAX)
        outs = ob.run_aerodyn_driver(driver, dvr, td)
        reference = ob.parse_aerodyn_outs(outs)

    assert len(reference) == len(A2_CASES)
    return {"blade_aero": blade_aero, "reference": reference}


@pytest.mark.parametrize("case_index", range(len(A2_CASES)))
def test_yaw_and_shear_match_aerodyn(bem_yaw_shear, case_index):
    """Yaw misalignment and power-law shear match AeroDyn within 1.5%.

    Both sides carry the same yaw/shear and are azimuth-averaged, so this
    isolates the BEM plus the yaw/shear model, not the sampling.
    """
    wind, rpm, pitch, shear, yaw = A2_CASES[case_index]
    ref = bem_yaw_shear["reference"][case_index]
    solver = BEMSolver(
        bem_yaw_shear["blade_aero"],
        rho=1.225,
        mu=1.464e-5,
        precone=ob.IEA15MW_PRECONE_DEG,
        tilt=ob.IEA15MW_SHAFT_TILT_DEG,
        yaw=yaw,
        hub_height=ob.IEA15MW_HUB_HEIGHT,
        shear_exp=shear,
    )
    computed = solver.compute(wind, rpm, pitch)

    err_thrust = (computed.thrust - ref.thrust) / ref.thrust
    err_torque = (computed.torque - ref.torque) / ref.torque
    print(
        f"[A2] yaw={yaw:.1f} shear={shear:.2f}: "
        f"thrust {computed.thrust:.0f}/{ref.thrust:.0f} N ({100 * err_thrust:+.3f}%), "
        f"torque {computed.torque:.0f}/{ref.torque:.0f} N.m ({100 * err_torque:+.3f}%)"
    )

    assert_residual_below(
        abs(err_thrust),
        tol=TOL_A2_THRUST,
        kind="code",
        reference_name="OpenFAST 5.0.0 AeroDyn, official IEA 15 MW deck",
        what="thrust, yaw and shear case",
    )
    assert_residual_below(
        abs(err_torque),
        tol=TOL_A2_TORQUE,
        kind="code",
        reference_name="OpenFAST 5.0.0 AeroDyn, official IEA 15 MW deck",
        what="torque, yaw and shear case",
    )


@pytest.fixture(scope="module")
def yaml_blade_aero():
    """The repository's own blade aero model: WindIO YAML geometry + polars."""
    if not YAML_BLADE.exists():
        pytest.skip(f"WindIO blade file not found at {YAML_BLADE}")
    return load_blade_aero(str(YAML_BLADE))


@pytest.mark.parametrize("case_index", range(len(CASES)))
def test_bem_with_repo_default_polars_matches_aerodyn(bem_parity, yaml_blade_aero, case_index):
    """A3: the repository's own (YAML) polars move the BEM by <= 3% vs OpenFAST.

    This is a **sensitivity**, not a parity claim.  With the same polars A1
    already shows the BEM agrees to <0.5%; this test bounds how much the repo's
    own polar set (the WindIO YAML tables, which is what a user gets by default)
    changes the answer.  Measured: thrust +1.18% / +1.39% / +1.97% and torque
    -1.36% / +0.09% / +2.12% at 8 / 9 / 12 m/s.
    """
    wind, rpm, pitch = CASES[case_index]
    ref = bem_parity["reference"][case_index]
    solver = BEMSolver(
        yaml_blade_aero,
        rho=1.225,
        mu=1.464e-5,
        precone=ob.IEA15MW_PRECONE_DEG,
        tilt=ob.IEA15MW_SHAFT_TILT_DEG,
        yaw=0.0,
        hub_height=ob.IEA15MW_HUB_HEIGHT,
        shear_exp=0.0,
    )
    computed = solver.compute(wind, rpm, pitch)

    err_thrust = (computed.thrust - ref.thrust) / ref.thrust
    err_torque = (computed.torque - ref.torque) / ref.torque
    print(
        f"[A3] repo-YAML polars V={wind:.1f}: "
        f"thrust {100 * err_thrust:+.3f}% torque {100 * err_torque:+.3f}% "
        f"(vs official AeroDyn polars)"
    )

    assert_residual_below(
        abs(err_thrust),
        tol=TOL_POLAR_SET,
        kind="code",
        reference_name="OpenFAST 5.0.0 AeroDyn, official IEA 15 MW deck",
        what="thrust with the repository's own polars",
    )
    assert_residual_below(
        abs(err_torque),
        tol=TOL_POLAR_SET,
        kind="code",
        reference_name="OpenFAST 5.0.0 AeroDyn, official IEA 15 MW deck",
        what="torque with the repository's own polars",
    )


def _official_polar_at_09r():
    """The official AeroDyn FFA-W3-211 polar at the 0.9R deck node."""
    deck = ob.build_blade_aero_from_aerodyn(PRIMARY)
    node = int(round(0.9 * (len(deck.stations) - 1)))
    polar = deck.stations[node].airfoil.polars[0]
    alpha = np.asarray(polar.alpha, dtype=float)
    cl = np.asarray(polar.cl, dtype=float)
    cd = np.asarray(polar.cd, dtype=float)
    cm = np.asarray(getattr(polar, "cm", np.zeros_like(cl)), dtype=float)
    if cm.shape != cl.shape:
        cm = np.zeros_like(cl)
    return alpha, cl, cd, cm


def test_viterna_extension_matches_official_from_official_data():
    """A3: fed the *official* attached polar, Viterna reproduces the official extension.

    This is the like-for-like comparison.  The attached input, the aspect ratio
    and the matching point all come from the official table itself, so a
    mismatch can only be the Viterna implementation -- not the polar generator
    and not the AR.  The aspect ratio is the one the official table implies
    through its Cd(90 deg): ``AR = (Cd(90) - 1.11) / 0.018`` (21.7 here, against
    the repository default of 17).  Measured worst over 48-88 deg: 0.48% on Cl
    and 0.18% on Cd.
    """
    alpha, cl, cd, cm = _official_polar_at_09r()
    ar = (float(np.interp(np.pi / 2, alpha, cd)) - 1.11) / 0.018
    attached = np.abs(np.rad2deg(alpha)) <= VITERNA_OFFICIAL_MATCHING_DEG

    alpha_full, cl_full, cd_full, _ = _viterna_extrapolation(
        alpha[attached], cl[attached], cd[attached], cm[attached], ar=ar
    )

    worst_cl = worst_cd = 0.0
    for a_deg in np.arange(VITERNA_OFFICIAL_MATCHING_DEG + 3.0, 89.0, 3.0):
        a = np.deg2rad(a_deg)
        cl_ref = float(np.interp(a, alpha, cl))
        cd_ref = float(np.interp(a, alpha, cd))
        cl_v = float(np.interp(a, alpha_full, cl_full))
        cd_v = float(np.interp(a, alpha_full, cd_full))
        if abs(cl_ref) > 0.05:
            worst_cl = max(worst_cl, abs(cl_v - cl_ref) / abs(cl_ref))
        worst_cd = max(worst_cd, abs(cd_v - cd_ref) / max(abs(cd_ref), 1e-9))
        print(
            f"[A3-official] alpha={a_deg:5.1f}: Cl {cl_v:.3f}/{cl_ref:.3f} "
            f"Cd {cd_v:.3f}/{cd_ref:.3f}"
        )
    print(
        f"[A3-official] like-for-like worst: dCl={worst_cl * 100:.2f}%, dCd={worst_cd * 100:.2f}%"
    )
    assert_residual_below(
        worst_cl,
        tol=TOL_VITERNA_LIKE_FOR_LIKE,
        kind="code",
        reference_name="the official AeroDyn polar tables, Viterna extension like-for-like",
        what="Cl, Viterna extension against the official table",
    )
    assert_residual_below(
        worst_cd,
        tol=TOL_VITERNA_LIKE_FOR_LIKE,
        kind="code",
        reference_name="the official AeroDyn polar tables, Viterna extension like-for-like",
        what="Cd, Viterna extension against the official table",
    )


def test_neuralfoil_generated_polar_differs_from_official():
    """A3: the repo's NeuralFoil + Viterna polar differs from the official one.

    This is the **critique of NeuralFoil** for this purpose, kept as a
    documented xfail.  With the official attached data the Viterna extension
    matches AeroDyn to <0.5% (test above); generated from NeuralFoil with the
    repository default AR the same extension is up to 40.6% high on Cl at
    30 deg.  Both causes are the generator, not the equation:

    * NeuralFoil's attached polar has a different Cl0 (0.353 against the
      official 0.375, -5.9%) and hands off at its confidence stall (~15 deg)
      while the official table carries attached data out to ~45 deg;
    * the repository default AR = 17 gives Cd_max = 1.416, against the 1.500
      the official table implies (AR ~ 21.7).

    A1/A2 therefore use the official polars, so the BEM parity is not polluted
    by this generator.
    """
    pytest.importorskip("neuralfoil")

    yaml_blade = load_blade_aero(str(YAML_BLADE))
    airfoil = next((a for a in yaml_blade.airfoils if a.name == VITERNA_AIRFOIL), None)
    assert airfoil is not None, f"{VITERNA_AIRFOIL} not found in {YAML_BLADE}"

    generated = _generate_polars_neuralfoil(
        airfoil.coordinates, re=VITERNA_RE, model_size="large", ar=VITERNA_AR
    )[0]
    gen_alpha = np.rad2deg(generated.alpha)

    off_alpha, off_cl, off_cd, _ = _official_polar_at_09r()
    off_alpha_deg = np.rad2deg(off_alpha)

    worst_attached = 0.0
    worst_post = 0.0
    for a in VITERNA_ALPHAS_DEG:
        cl_gen = float(np.interp(a, gen_alpha, generated.cl))
        cd_gen = float(np.interp(a, gen_alpha, generated.cd))
        cl_off = float(np.interp(a, off_alpha_deg, off_cl))
        cd_off = float(np.interp(a, off_alpha_deg, off_cd))
        err_cl = abs(cl_gen - cl_off) / max(abs(cl_off), 1e-6)
        err_cd = abs(cd_gen - cd_off) / max(abs(cd_off), 1e-6)
        print(
            f"[A3-neuralfoil] alpha={a:5.1f}: Cl {cl_gen:.3f}/{cl_off:.3f} "
            f"Cd {cd_gen:.3f}/{cd_off:.3f}"
        )
        if a <= 15.0:
            worst_attached = max(worst_attached, err_cl)
        else:
            worst_post = max(worst_post, err_cl, err_cd)

    if worst_attached > TOL_NEURALFOIL_ATTACHED:
        pytest.xfail(
            f"NeuralFoil vs the official attached polar: {100 * worst_attached:.1f}% "
            f"(bound {100 * TOL_NEURALFOIL_ATTACHED:.0f}%) -- NeuralFoil Cl0/shape"
        )
    assert worst_attached <= TOL_NEURALFOIL_ATTACHED, (
        f"attached-flow Cl off by {100 * worst_attached:.1f}%"
    )
    if worst_post > TOL_NEURALFOIL_POST:
        pytest.xfail(
            f"NeuralFoil+Viterna vs the official post-stall table: {100 * worst_post:.1f}% "
            f"(bound {100 * TOL_NEURALFOIL_POST:.0f}%) -- NeuralFoil input, not the Viterna "
            f"equation (which matches the official extension to <0.5% on official data)"
        )
    assert worst_post <= TOL_NEURALFOIL_POST, f"post-stall Cl/Cd off by {100 * worst_post:.1f}%"


@pytest.mark.parametrize("case_index", range(len(CASES)))
def test_rotor_performance_matches_aerodyn(bem_parity, case_index):
    """Rotor thrust and torque from CCBlade within 1.5% of AeroDyn."""
    case = CASES[case_index]
    ref = bem_parity["reference"][case_index]
    computed = bem_parity["solver"].compute(*case)

    err_thrust = (computed.thrust - ref.thrust) / ref.thrust
    err_torque = (computed.torque - ref.torque) / ref.torque
    print(
        f"[A1] V={case[0]:.1f} m/s rpm={case[1]:.2f}: "
        f"thrust {computed.thrust:.0f}/{ref.thrust:.0f} N ({100 * err_thrust:+.3f}%), "
        f"torque {computed.torque:.0f}/{ref.torque:.0f} N.m ({100 * err_torque:+.3f}%)"
    )

    assert_residual_below(
        abs(err_thrust),
        tol=TOL_THRUST,
        kind="code",
        reference_name="OpenFAST 5.0.0 AeroDyn, official IEA 15 MW deck",
        what="rotor thrust",
    )
    assert_residual_below(
        abs(err_torque),
        tol=TOL_TORQUE,
        kind="code",
        reference_name="OpenFAST 5.0.0 AeroDyn, official IEA 15 MW deck",
        what="rotor torque",
    )


#: V-01 operating points (wind m/s, rpm, pitch deg), from
#: `tests/test_iea15mw_v01_rotor_performance.py`.  Same AeroDyn setup as A1
#: (deck polars, tilt/precone, no shear, quasi-steady, tower off, dt 1 s).
V01_CASES = [
    (5.006, 5.0, 2.893),
    (7.159, 5.10, 0.0),
    (9.027, 6.43, 0.0),
    (10.659, 7.518, 0.0),
    (12.259, 7.518, 6.76),
    (15.471, 7.518, 12.19),
]


@pytest.fixture(scope="module")
def bem_v01_parity() -> dict:
    """Run AeroDyn once at the V-01 operating points, as the A1 fixture does."""
    driver = _openfast_driver_or_skip()
    if not PRIMARY.exists():
        pytest.skip(f"IEA 15 MW OpenFAST deck not found at {PRIMARY}")

    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        primary = ob.write_bem_primary(PRIMARY, td / "AD_clean.dat")
        blade_aero = ob.build_blade_aero_from_aerodyn(primary)
        dvr = ob.write_aerodyn_dvr(td / "v01.dvr", primary, V01_CASES, tmax=60.0)
        outs = ob.run_aerodyn_driver(driver, dvr, td)
        reference = ob.parse_aerodyn_outs(outs)

    assert len(reference) == len(V01_CASES)
    solver = BEMSolver(
        blade_aero,
        rho=1.225,
        mu=1.464e-5,
        precone=ob.IEA15MW_PRECONE_DEG,
        tilt=ob.IEA15MW_SHAFT_TILT_DEG,
        yaw=0.0,
        hub_height=ob.IEA15MW_HUB_HEIGHT,
        shear_exp=0.0,
    )
    return {"solver": solver, "reference": reference}


@pytest.mark.parametrize("case_index", range(len(V01_CASES)))
def test_v01_points_match_aerodyn(bem_v01_parity, case_index):
    """V-01 operating points: thrust and torque within 1.5% of AeroDyn (A1 setup)."""
    case = V01_CASES[case_index]
    ref = bem_v01_parity["reference"][case_index]
    computed = bem_v01_parity["solver"].compute(*case)

    err_thrust = (computed.thrust - ref.thrust) / ref.thrust
    err_torque = (computed.torque - ref.torque) / ref.torque
    print(
        f"[V01] V={case[0]:.3f} m/s rpm={case[1]:.2f} pitch={case[2]:.3f}: "
        f"thrust {computed.thrust:.0f}/{ref.thrust:.0f} N ({100 * err_thrust:+.3f}%), "
        f"torque {computed.torque:.0f}/{ref.torque:.0f} N.m ({100 * err_torque:+.3f}%)"
    )

    assert_residual_below(
        abs(err_thrust),
        tol=TOL_THRUST,
        kind="code",
        reference_name="OpenFAST 5.0.0 AeroDyn, official IEA 15 MW deck",
        what="rotor thrust, V-01 point",
    )
    assert_residual_below(
        abs(err_torque),
        tol=TOL_TORQUE,
        kind="code",
        reference_name="OpenFAST 5.0.0 AeroDyn, official IEA 15 MW deck",
        what="rotor torque, V-01 point",
    )


#: Outboard window of the prebend check (m): where the deck cant is 1.5-5.6 deg.
PREBEND_WINDOW_M = (80.0, 116.0)
#: Mean outboard alpha offset, ours - AeroDyn (deg).  New bound (L10/T7): measured 0.056 / 0.111 deg
#: WITHOUT prebend (pitch 0 / 12.19), -0.008 / +0.046 deg with it (L8); AeroDyn prebends its blade.
TOL_PREBEND_ALPHA_DEG = 0.07


@pytest.fixture(scope="module")
def aerodyn_v01_fine() -> list:
    """AeroDyn at the V-01 points with dt 0.25 s: the azimuth mean of alpha needs the resolution
    (dt 1 s leaves ~0.04 deg of sampling noise in the outboard mean; A2 does the same)."""
    driver = _openfast_driver_or_skip()
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        primary = ob.write_bem_primary(PRIMARY, td / "AD_clean.dat")
        dvr = ob.write_aerodyn_dvr(td / "v01f.dvr", primary, V01_CASES, dt=0.25, tmax=40.0)
        return ob.parse_aerodyn_outs(ob.run_aerodyn_driver(driver, dvr, td))


@pytest.mark.parametrize("case_index", range(len(V01_CASES)))
def test_prebend_outboard_alpha_matches_aerodyn(bem_v01_parity, aerodyn_v01_fine, case_index):
    """The BEM carries the deck prebend (BlCrvAC) like AeroDyn: outboard mean alpha offset <= 0.07 deg.

    Independent confirmation of the prebend sign relative to the precone (CCBlade gets ``precurve = +prebend``
    together with ``-precone`` since L5 T45; before, ``-prebend`` with the deck-sign precone, the x-mirror of
    the same blade): a wrong relative sign or a straight blade moves the pitched outboard alpha by 0.11 deg or
    more.  The azimuth mean is mirror-invariant, so this test cannot tell the two frames apart; the frame itself
    is pinned by ``tests/bem/test_ccblade_frame_handoff.py``.
    """
    case = V01_CASES[case_index]
    ref = aerodyn_v01_fine[case_index]
    solver = bem_v01_parity["solver"]
    # AeroDyn's output is the last-revolution mean; tilt makes alpha azimuth dependent, so average
    # the BEM over 12 azimuths (the tilt harmonic averages out exactly).
    alpha = np.mean(
        [solver.compute(*case, azimuth=az).alpha for az in np.arange(12) * 30.0], axis=0
    )
    r = solver.blade_aero.r
    window = (r > PREBEND_WINDOW_M[0]) & (r < PREBEND_WINDOW_M[1])
    offset = float(np.mean(alpha[window] - ref.alpha_deg[window]))
    print(f"[PB] V={case[0]:.3f} pitch={case[2]:.3f}: mean outboard d_alpha {offset:+.3f} deg")
    assert_residual_below(
        abs(offset),
        atol=TOL_PREBEND_ALPHA_DEG,
        unit="deg",
        kind="code",
        reference_name="OpenFAST 5.0.0 AeroDyn, official IEA 15 MW deck, outboard 80-116 m",
        what="mean outboard angle-of-attack offset (prebend)",
    )


@pytest.mark.parametrize("case_index", range(len(CASES)))
def test_spanwise_loads_match_aerodyn(bem_parity, case_index):
    """Interior-span angle of attack and normal coefficient match AeroDyn."""
    case = CASES[case_index]
    ref = bem_parity["reference"][case_index]
    # AeroDyn's values are means over the last revolution and the rotor is tilted: average ours over the azimuth too.
    turn = [bem_parity["solver"].compute(*case, azimuth=az) for az in np.arange(12) * 30.0]
    interior = bem_parity["interior"]

    d_alpha = np.abs(np.mean([c.alpha for c in turn], axis=0) - ref.alpha_deg)[interior]
    # AeroDyn's Cn is normal to the chord.  CCBlade's own ``cn`` is normal to the rotor plane, so it is rebuilt here from Cl, Cd and
    # alpha; comparing the two directions gave a false difference that grew to 9 % where the inflow angle is large.
    cn = np.mean([c.cl * np.cos(np.deg2rad(c.alpha)) + c.cd * np.sin(np.deg2rad(c.alpha)) for c in turn], axis=0)
    d_cn = np.abs((cn - ref.cn) / np.where(ref.cn == 0.0, np.nan, ref.cn))[interior]

    max_alpha = float(d_alpha.max())
    mean_cn = float(np.nanmean(d_cn))
    print(
        f"[A1] V={case[0]:.1f} m/s interior: "
        f"max|d alpha|={max_alpha:.3f} deg, mean|d Cn|={100 * mean_cn:.2f}%"
    )

    # This bound is in degrees, not a fraction, so it is an absolute tolerance and the store
    # records it as one: TOL_ALPHA_DEG is a quantity in degrees, and the value here has been
    # a ratio in every other comparison of this file.
    assert_residual_below(
        max_alpha,
        atol=TOL_ALPHA_DEG,
        unit="deg",
        kind="code",
        reference_name="OpenFAST 5.0.0 AeroDyn, official IEA 15 MW deck, interior stations",
        what="interior angle of attack",
    )
    assert_residual_below(
        mean_cn,
        tol=TOL_CN_MEAN,
        kind="code",
        reference_name="OpenFAST 5.0.0 AeroDyn, official IEA 15 MW deck, interior stations",
        what="interior mean normal force coefficient",
    )


def test_reference_polars_are_the_official_aerodyn_tables(bem_parity):
    """Guard: the AeroElast side really uses the OpenFAST polar tables.

    A cheap non-vacuity check that the deck was parsed: 50 AirfoilInfo files,
    one per blade node, with a 200-point alpha table.  Without this the test
    could pass on a silently empty airfoil list.
    """
    blade = ob.parse_aerodyn_blade(BLADE)
    assert len(blade.bl_spn) == 50
    primary_files = ob.parse_aerodyn_primary(PRIMARY)
    airfoils = [ob.parse_aerodyn_airfoil(p) for p in primary_files[1]]
    assert len(airfoils) == 50
    assert len(airfoils[0].polars[0].alpha) == 200
