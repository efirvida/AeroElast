"""FSI analytic ladder, case 2: the rotating-frame operator of the production rotor stepper (S3.2, S6).

Run (needs an extension built from this tree; see ``crates/aeroelast-py/src/fsi.rs``):
    scripts/aeroenv.sh python -m pytest -q tests/validation/fsi_analytic/test_case2_rotating_operator.py -s
The mesh-study tests are ``slow``; ``scripts/slurm/ladder_case2.sbatch`` runs the whole file.

System: the closed isotropic box cantilever of ``analytic_beam_helpers.build_box`` (30 m, 0.6 x 1.0 m,
t = 0.05 m, aluminium, MITC3 triangles), clamped root at z = 0, rotation axis +y through the root (hub offset
0, as ``rotating_beam_ritz`` assumes), so flap = y (along the axis, no spin softening) and lag = x (in the
rotation plane). The stepper is ``run_newmark_reduced_response(..., assembler=...)``: K, the CONSISTENT M, the
reduction, the lumped mass and the Newmark stepper as case 1, and the rotating operator installed by the same
Rust code as ``run_rotor_fsi_solver`` (``install_rotating_operator``). What the production loop puts in the
operator and in the load is tabulated in ``odd/tasks/fsi-analytic-ladder.md`` (L5); this file tests the
operator, free vibration, no load (the centrifugal, Euler and gravity loads are not applied here).

Mesh: (a) and the Coriolis report use (span, wall) = (40, 2) (328 nodes): they compare the stepper with the
DISCRETE rotating model of the same mesh (same K, same lumped M, K_G, K_SP), not with a beam, so they do not
depend on mesh convergence (case 1 (a) argument). (b) and (c) compare with the beam reference and run the mesh
study (40,2), (80,4), (160,8), (240,12); case 1 found the parked box frequency +19.99 % / +5.43 % / +1.44 %
from Timoshenko at the first three, so the absolute frequencies are only in bound at the fine meshes.

Metrics, references and tolerances, written BEFORE the first run of this file (a miss is a finding, not a
band to move):

(a) Stepper vs discrete rotating model, Omega = k * omega_0 with omega_0 = 2 pi f_EB(flap 1) of
   ``parked_reference`` and k in {0, 0.4, 0.8, 1.2}; first flap (y) and first lag (x) mode, axis +y.
   Reference: eigenpair of (K + K_G + K_SP, M_lump) from scipy, K_G from the Python path
   ``assemble_geometric_stiffness``, K_SP written out in scipy; the stepper builds its own K_G (Rust
   CentrifugalPrestress) and K_SP (build_ksp_vals). Coriolis switched OFF (G_cor breaks the symmetric eigenproblem;
   its effect is reported in (g)). Started on the eigenvector, the stepper must reproduce the discrete mode:
   metric T_meas / T_eig - 1 against (omega dt)^2 / 12, tolerance 1 % of the prediction (the next term is -(omega dt)^2/15
   relative to the leading one: 0.5 % at N = 32 steps per period, 0.13 % at N = 64), N = 32 and 64, ratio of the
   two elongations equal to (dt_32 / dt_64)^2 within 3 %; and the whole tip history against u_0 cos(2 pi n / N)
   (exact for the recursion, dt chosen with theta = 2 pi / N) to 1e-6 of u_0 (eigsh precision; an operator that
   differs from the reference in K_G or K_SP by 1e-6 would show). dt and omega dt are printed.
   K_SP of the reference is built from the FULL-space row sum of |M| (what the production ``build_ksp_vals`` receives as
   ``m_lumped_full``), not from the stepper's reduced lumped mass: the first run of this file used the reduced mass in
   the reference and the stepper tip history missed u_0 cos(2 pi n / N) by 1.0e-6 (k = 0.8 lag) and 2.8e-6 (k = 1.2 lag,
   grows with Omega^2), above the 1e-6 bound; with the full-space mass it is <= 2.3e-8. The two masses differ on the
   rows next to the clamped root (the columns of the clamped DOFs are dropped from the stepper's M but not from
   K_SP's); ``test_a_report_ksp_lumped_mass_full_space_vs_reduced`` prints the effect (frequency 6e-8, lag).
   RED: the same stepper without K_G, without K_SP, without both, started on the FULL rotating mode, at k = 0.4
   (at k = 0.8 the lag mode without K_G sits at omega^2 ~ 0 and does not oscillate), must lie OUTSIDE the tolerance by
   a factor 10 (the elongation statistic cannot absorb a missing term). The flap has no K_SP entry (axis +y):
   dropping K_SP must move the flap frequency by < 1e-3 (``test_a_flap_is_blind_to_spin_softening``), the frame check.
(b) Discrete rotating model vs beam reference, Omega = 0.4 omega_0 (the benchmark's speed), axis +y, mesh study.
   Metric 1, Southwell coefficient K = (omega_rot^2 - omega_park^2) / Omega^2 with both frequencies measured on
   the stepper (N = 64, Newmark-elongation undone with omega = 2 tan(omega_d dt / 2) / dt) on the same mesh;
   reference ``rotating_beam_ritz(Omega / omega_EB)[0]`` (flap) and the same minus 1 (lag; ratio with the EB parked
   edge frequency), the finite-speed coefficient (low-speed limit 1.193, Wright, Smith, Thresher, Wang 1982,
   J. Appl. Mech. 49, 197-202, asserted in test_analytic_beam_closed_section.py to 0.0005); tolerance 3 %, the pre-set bound of
   ``test_rotating_southwell_same_s4_path``. Convergence: |K(240,12) - K(160,8)| < 0.005, that test's bound.
   Metric 2, absolute rotating frequency vs sqrt(f_T^2 + K_ref (Omega / 2 pi)^2) with f_T the Timoshenko parked
   frequency of the family (the EB-rotating increment on the shear/rotary corrected parked value: mixed, stated);
   tolerance 2 %, the pre-set bound of ``test_parked_closed_section_modes``. Both asserted at the finest mesh;
   every mesh is printed with its in/out-of-bound verdict. Also printed: K from the scipy eigen-solve of the same
   discrete model (stepper vs model, same K to the Newmark correction).
   RED: K_G dropped, K_SP dropped, both dropped (stepper and eigenproblem both without the term) give K outside
   the bound.
(c) Sign and frame, Omega = 0.4 omega_0, meshes (80,4) and the finest. For axis +y the x mode is in-plane (lag)
   and the y mode out of plane (flap); for axis +x the roles swap. Metric: K of each mode in each role against the
   same reference as (b) (lag: Ritz - 1 with the ratio of that mode's parked EB frequency; flap: Ritz). Tolerance 3 %.
   Sum rule: K(y mode, axis y) - K(y mode, axis x) = 1 (spin softening removes exactly Omega^2 of the in-plane
   Rayleigh quotient up to the lateral kinetic-energy fraction f_lat of the mode, printed); tolerance 2 % of 1,
   asserted at the finest mesh.
(g) Coriolis switch, Omega = k omega_0, k in {0.4, 0.8, 1.2}, mesh (40,2), same start on the K_G + K_SP eigenvector
   with and without the Coriolis matrix; the shift of the measured (Newmark-corrected) frequency is reported.
   Prediction written before the first run: |f_on / f_off - 1| < 1e-3 for both families, argued from "G couples only
   x-z, the mode's axial content is antisymmetric, so second order". The first run MISSED it for the lag mode at k = 1.2
   (-2.19e-3; -9.7e-4 at k = 0.8, -2.4e-4 at k = 0.4, scaling as Omega^2): the shift is first order in (Omega/omega_axial)^2
   (the lag motion drives the axial DOFs through G, a quasi-static axial response adds mass 4 m^2 Omega^2 / K_zz to the
   lag motion), not second order. The second check was added AFTER that result: the reference is the root of
   det(lambda^2 M + lambda G + K) = 0 near the symmetric mode (independent scipy G = 2 m Omega~ with the full-space mass,
   nonlinear inverse iteration), tolerance 5 % of the shift or 1e-6 absolute (fit resolution), whichever is larger; at
   Omega = 0 the histories are identical (G_cor empty).
"""

import functools

import numpy as np
import pytest

pytest.importorskip("petsc4py", reason="PETSc not available")
_aeroelast = pytest.importorskip("_aeroelast", reason="Rust backend not available")
_sig = getattr(_aeroelast.run_newmark_reduced_response, "__text_signature__", "") or ""
if "assembler" not in _sig:
    pytest.skip("_aeroelast was built without the rotating run_newmark_reduced_response (rebuild required)",
                allow_module_level=True)

from tests.support.assertions import assert_residual_below  # noqa: E402
from tests.validation.benchmarks.analytic_beam_helpers import (  # noqa: E402
    parked_reference, rotating_beam_ritz, timoshenko_reference,
)
from tests.validation.fsi_analytic.case2_helpers import (  # noqa: E402
    AXIS_X, AXIS_Y, component_fraction, first_mode, free_vibration, gyroscopic_frequency,
    newmark_exact_frequency, reduced_gyroscopic, rotating_modes,
)
from tests.validation.fsi_analytic.ladder_helpers import production_inputs  # noqa: E402

MESH = (40, 2)
STUDY = [(40, 2), (80, 4), (160, 8), (240, 12)]
N_MODES = 12
PERIODS = 8
RATIO = 0.4  # Omega / omega_0 of the benchmark
FLAP_EB_HZ = parked_reference()["flap"][0]
OMEGA0 = 2.0 * np.pi * FLAP_EB_HZ
COMPONENT = {"x": 0, "y": 1}
FAMILY = {"y": "flap", "x": "edge"}  # family of the parked mode that moves along that component

_CASES = {}


def case(mesh):
    """Box inputs, parked modes (the Omega = 0 eigen-solve) cached per mesh."""
    if mesh not in _CASES:
        inp = production_inputs(*mesh)
        omegas, vectors, _, m_lump = rotating_modes(inp, 0.0, AXIS_Y, N_MODES)
        _CASES[mesh] = (inp, m_lump, omegas, vectors)
    return _CASES[mesh]


def family_mode(inp, omegas, vectors, comp):
    """(omega, shape) of the lowest mode that is mostly rigid-section motion along ``comp`` ('x' or 'y')."""
    i = first_mode(inp, omegas, vectors, COMPONENT[comp])
    return omegas[i], vectors[:, i]


@functools.lru_cache(maxsize=None)
def rotating_mode_set(mesh, omega, axis, include_kg=True, include_ksp=True, ksp_mass="full"):
    """(omegas, shapes, operator) of the discrete rotating model (scipy reference), cached."""
    inp, m_lump, _, _ = case(mesh)
    omegas, vectors, kt, _ = rotating_modes(inp, omega, axis, N_MODES, include_kg=include_kg,
                                            include_ksp=include_ksp, m_lump=m_lump, ksp_mass=ksp_mass)
    return omegas, vectors, kt


# ───────────────────────────── (a) stepper vs the discrete rotating model ─────────────────────────────

@pytest.mark.parametrize("comp", ["y", "x"])
@pytest.mark.parametrize("k", [0.0, 0.4, 0.8, 1.2])
def test_a_stepper_period_elongation_is_newmark_on_the_discrete_rotating_model(k, comp):
    """(a): Coriolis off; T_meas/T_eig - 1 = (omega dt)^2/12 and the history is the discrete mode."""
    inp, _, _, _ = case(MESH)
    omega = k * OMEGA0
    omegas, vectors, _kt = rotating_mode_set(MESH, omega, AXIS_Y)
    w_eig, mode = family_mode(inp, omegas, vectors, comp)
    elong, predicted, worst = {}, {}, {}
    for n_per in (32, 64):
        w_meas, dt, tip, t = free_vibration(inp, omega, AXIS_Y, mode, COMPONENT[comp], w_eig, n_per,
                                            PERIODS, include_coriolis=False)
        elong[n_per] = w_eig / w_meas - 1.0  # T_meas / T_eig - 1
        predicted[n_per] = (w_eig * dt) ** 2 / 12.0
        worst[n_per] = np.max(np.abs(tip - tip[0] * np.cos(2 * np.pi * np.arange(len(tip)) / n_per))) / abs(tip[0])
        print(f"\n(a) mesh {MESH} k={k} {comp}-mode f_eig={w_eig / 2 / np.pi:.6f} Hz N={n_per}: dt={dt:.6g} s "
              f"omega*dt={w_eig * dt:.5f}; T_meas/T_eig-1={elong[n_per]:.6e} vs (omega dt)^2/12="
              f"{predicted[n_per]:.6e} (ratio {elong[n_per] / predicted[n_per]:.5f}); "
              f"max|tip_n - tip_0 cos|/tip_0 = {worst[n_per]:.3e}")
        assert_residual_below(abs(elong[n_per] / predicted[n_per] - 1.0), tol=0.01,
                              reference_name="average-acceleration Newmark elongation (omega dt)^2/12 on the "
                                             "scipy eigenpair of K + K_G + K_SP",
                              kind="analytical", what=f"stepper period elongation, k={k} {comp}, N={n_per}")
        assert_residual_below(worst[n_per], tol=1e-6,
                              reference_name="exact Newmark recursion u_0 cos(2 pi n / N) of the discrete mode",
                              kind="analytical", what=f"stepper tip history, k={k} {comp}, N={n_per}")
    dt32, dt64 = 2 * np.tan(np.pi / 32) / w_eig, 2 * np.tan(np.pi / 64) / w_eig
    assert_residual_below(abs(elong[32] / elong[64] / (dt32 / dt64) ** 2 - 1.0), tol=0.03,
                          reference_name="elongation ratio (dt_32 / dt_64)^2", kind="analytical",
                          what=f"period elongation trend, k={k} {comp}")


@pytest.mark.parametrize("comp", ["y", "x"])
def test_a_report_ksp_lumped_mass_full_space_vs_reduced(comp):
    """Report: K_SP lumps the FULL-space row sum, the stepper mass the REDUCED one; both models vs the stepper."""
    inp, _, _, _ = case(MESH)
    omega = 1.2 * OMEGA0
    out = {}
    for label in ("full", "reduced"):
        omegas, vectors, _kt = rotating_mode_set(MESH, omega, AXIS_Y, True, True, label)
        w_eig, mode = family_mode(inp, omegas, vectors, comp)
        _, _, tip, _ = free_vibration(inp, omega, AXIS_Y, mode, COMPONENT[comp], w_eig, 32, PERIODS,
                                      include_coriolis=False)
        dev = np.max(np.abs(tip - tip[0] * np.cos(2 * np.pi * np.arange(len(tip)) / 32))) / abs(tip[0])
        out[label] = (w_eig, dev)
    print(f"\n(a) K_SP mass at k=1.2 {comp}-mode mesh {MESH}: f_model(full)={out['full'][0] / 2 / np.pi:.8f} Hz, "
          f"f_model(reduced)={out['reduced'][0] / 2 / np.pi:.8f} Hz (relative {out['reduced'][0] / out['full'][0] - 1:.3e}); "
          f"stepper tip history vs the full-mass model {out['full'][1]:.3e}, vs the reduced-mass model {out['reduced'][1]:.3e}")


@pytest.mark.parametrize("comp,dropped", [("y", "kg"), ("y", "both"), ("x", "kg"), ("x", "ksp"), ("x", "both")])
def test_a_red_a_stepper_missing_a_term_is_outside_the_tolerance(comp, dropped):
    """RED for (a): start on the FULL rotating mode, run a stepper without K_G / K_SP: the statistic must fail.

    (y, ksp) is not a RED case: with the axis along y the spin-softening matrix has no y entry, so the flap mode
    must NOT notice K_SP (see test_a_flap_is_blind_to_spin_softening).
    """
    inp, _, _, _ = case(MESH)
    k = 0.4  # at k = 0.8 the lag mode without K_G is at omega^2 ~ 0 (spin softening cancels the parked stiffness)
    omega = k * OMEGA0
    omegas, vectors, _kt = rotating_mode_set(MESH, omega, AXIS_Y)
    w_eig, mode = family_mode(inp, omegas, vectors, comp)
    w_meas, dt, _, _ = free_vibration(inp, omega, AXIS_Y, mode, COMPONENT[comp], w_eig, 64, PERIODS,
                                      include_coriolis=False, include_kg=dropped == "ksp",
                                      include_ksp=dropped == "kg")
    deviation = abs(w_eig / w_meas - 1.0) / ((w_eig * dt) ** 2 / 12.0)
    print(f"\n(a) RED mesh {MESH} k={k} {comp}: stepper without {dropped}: T_meas/T_eig-1 = "
          f"{w_eig / w_meas - 1.0:.4e}, {deviation:.1f} x the Newmark prediction (tolerance 1.01 x)")
    assert deviation > 10.0, "the elongation check would not notice the missing term"


def test_a_flap_is_blind_to_spin_softening():
    """Frame check inside (a): axis +y, so K_SP has no y row; dropping it moves the flap frequency < 1e-3."""
    inp, _, _, _ = case(MESH)
    omega = 0.8 * OMEGA0
    omegas, vectors, _kt = rotating_mode_set(MESH, omega, AXIS_Y)
    w_eig, mode = family_mode(inp, omegas, vectors, "y")
    w_full, _, _, _ = free_vibration(inp, omega, AXIS_Y, mode, 1, w_eig, 64, PERIODS, include_coriolis=False)
    w_off, _, _, _ = free_vibration(inp, omega, AXIS_Y, mode, 1, w_eig, 64, PERIODS, include_coriolis=False,
                                    include_ksp=False)
    print(f"\n(a) flap mesh {MESH} k=0.8: f with K_SP {w_full / 2 / np.pi:.8f} Hz, without {w_off / 2 / np.pi:.8f} Hz, "
          f"relative {w_off / w_full - 1.0:.3e}")
    assert_residual_below(abs(w_off / w_full - 1.0), tol=1e-3,
                          reference_name="K_SP = -Omega^2 m (I - n n^T) has no entry along the axis (flap)",
                          kind="analytical", what="flap frequency without spin softening")


# ───────────────────────────── (b), (c): beam reference ─────────────────────────────

def _flags(include_kg=True, include_ksp=True):
    return {"include_kg": include_kg, "include_ksp": include_ksp}


@functools.lru_cache(maxsize=None)
def parked_stepper(mesh, comp, n_per=64):
    """Newmark-corrected parked frequency of the lowest ``comp`` mode on the stepper (Omega = 0), and the eigen one."""
    inp, _, omegas0, vectors0 = case(mesh)
    w0_eig, mode0 = family_mode(inp, omegas0, vectors0, comp)
    w0, dt0, _, _ = free_vibration(inp, 0.0, AXIS_Y, mode0, COMPONENT[comp], w0_eig, n_per, PERIODS,
                                   include_coriolis=False)
    return newmark_exact_frequency(w0, dt0), w0_eig


@functools.lru_cache(maxsize=None)
def southwell(mesh, axis, comp, ratio=RATIO, include_kg=True, include_ksp=True):
    """Stepper-measured Southwell coefficient of the lowest ``comp`` mode (parked Omega=0 vs rotating)."""
    inp = case(mesh)[0]
    omega = ratio * OMEGA0
    w0c, w0_eig = parked_stepper(mesh, comp)
    omegas, vectors, _kt = rotating_mode_set(mesh, omega, axis, include_kg, include_ksp)
    w_eig, mode = family_mode(inp, omegas, vectors, comp)
    w, dt, _, _ = free_vibration(inp, omega, axis, mode, COMPONENT[comp], w_eig, 64, PERIODS,
                                 include_coriolis=False, **_flags(include_kg, include_ksp))
    wc = newmark_exact_frequency(w, dt)
    return {"omega": omega, "f_park": w0c / 2 / np.pi, "f_rot": wc / 2 / np.pi,
            "K": (wc**2 - w0c**2) / omega**2, "K_eig": (w_eig**2 - w0_eig**2) / omega**2,
            "f_park_eig": w0_eig / 2 / np.pi, "f_rot_eig": w_eig / 2 / np.pi, "dt": dt}


def beam_reference(axis, comp, omega):
    """(K_ref, f_rot_ref, f_T) for the lowest ``comp`` mode when rotating about ``axis``."""
    in_plane = (np.argmax(np.abs(axis)) != COMPONENT[comp])
    family = FAMILY[comp]
    ratio = omega / (2 * np.pi * parked_reference()[family][0])
    k1, _ = rotating_beam_ritz(ratio)
    k_ref = k1 - (1.0 if in_plane else 0.0)
    f_t = timoshenko_reference()[family][0]
    return k_ref, float(np.sqrt(f_t**2 + k_ref * (omega / 2 / np.pi) ** 2)), f_t


def _report(mesh, axis, comp, **kw):
    r = southwell(mesh, axis, comp, **kw)
    k_ref, f_ref, f_t = beam_reference(axis, comp, r["omega"])
    row = {"mesh": mesh, **r, "K_ref": k_ref, "f_ref": f_ref, "f_T": f_t,
           "err_K": abs(r["K"] / k_ref - 1.0), "err_f": abs(r["f_rot"] / f_ref - 1.0),
           "err_f_park": abs(r["f_park"] / f_t - 1.0)}
    print(f"\n(b) mesh {mesh} axis {axis} {comp}-mode Omega={r['omega']:.5f} rad/s (k={r['omega'] / OMEGA0:.2f}) dt={r['dt']:.4g}: "
          f"f_park={r['f_park']:.6f} (Timoshenko {f_t:.6f}, {row['err_f_park']:.3%}); f_rot={r['f_rot']:.6f} "
          f"(ref {f_ref:.6f}, {row['err_f']:.3%} {'IN' if row['err_f'] < 0.02 else 'OUT'} 2 %); "
          f"K={r['K']:.5f} (eig {r['K_eig']:.5f}) vs Ritz {k_ref:.5f}: {row['err_K']:.3%} "
          f"{'IN' if row['err_K'] < 0.03 else 'OUT'} 3 %", flush=True)
    return row


@pytest.mark.slow
@pytest.mark.parametrize("comp", ["y", "x"])
def test_b_southwell_and_frequency_mesh_trend_vs_beam(comp):
    """(b): the production stepper's rotating frequency against Wright et al. / the rotating Ritz beam."""
    rows = [_report(mesh, AXIS_Y, comp) for mesh in STUDY]
    last, prev = rows[-1], rows[-2]
    print(f"\n(b) {comp}-mode K by mesh: {[round(r['K'], 5) for r in rows]}; Ritz {last['K_ref']:.5f}; "
          f"|K(240,12) - K(160,8)| = {abs(last['K'] - prev['K']):.5f} (bound 0.005)", flush=True)
    assert abs(last["K"] - prev["K"]) < 0.005, "Southwell coefficient not mesh converged"
    assert_residual_below(last["err_K"], tol=0.03,
                          reference_name="rotating Euler-Bernoulli ODE finite-speed Southwell coefficient "
                                         "(rotating_beam_ritz); Wright et al. 1982 low-speed limit",
                          kind="analytical", what=f"stepper Southwell coefficient, {comp} mode, mesh {STUDY[-1]}")
    assert_residual_below(last["err_f"], tol=0.02,
                          reference_name="sqrt(f_Timoshenko^2 + K_Ritz (Omega/2pi)^2)", kind="analytical",
                          what=f"stepper rotating frequency, {comp} mode, mesh {STUDY[-1]}")


@pytest.mark.parametrize("comp,dropped", [("y", "kg"), ("y", "both"), ("x", "kg"), ("x", "ksp"), ("x", "both")])
def test_b_red_a_missing_term_puts_the_coefficient_outside_the_bound(comp, dropped):
    """RED for (b): stepper and eigenproblem without K_G / K_SP give K far outside 3 % (mesh (80,4))."""
    mesh = (80, 4)
    kw = {"include_kg": dropped == "ksp", "include_ksp": dropped == "kg"}
    r = southwell(mesh, AXIS_Y, comp, **kw)
    k_ref, _, _ = beam_reference(AXIS_Y, comp, r["omega"])
    err = abs(r["K"] / k_ref - 1.0) if k_ref != 0 else np.inf
    print(f"\n(b) RED mesh {mesh} {comp}-mode without {dropped}: K = {r['K']:.5f} vs Ritz {k_ref:.5f}: {err:.1%} "
          f"(bound 3 %)")
    assert err > 0.09, "the Southwell check would not notice the missing term"


def test_c_axis_swap_moves_the_spin_softening_from_one_mode_to_the_other():
    """(c) at (80,4): each mode softens (K - 1) when it lies in the rotation plane and not when out of it."""
    mesh = (80, 4)
    out = {}
    for axis, name in ((AXIS_Y, "axis y"), (AXIS_X, "axis x")):
        for comp in ("y", "x"):
            out[(name, comp)] = _report(mesh, axis, comp)
    for key, row in out.items():
        print(f"(c) mesh {mesh} {key}: K={row['K']:.5f} Ritz {row['K_ref']:.5f} err {row['err_K']:.3%}")
    d_y = out[("axis y", "y")]["K"] - out[("axis x", "y")]["K"]
    d_x = out[("axis x", "x")]["K"] - out[("axis y", "x")]["K"]
    print(f"(c) sum rule at {mesh}: K(y, axis y) - K(y, axis x) = {d_y:.5f}; K(x, axis x) - K(x, axis y) = {d_x:.5f} "
          f"(theory 1; 1 - f_lat in general)")
    # the in-plane mode of each axis is the one that loses K by about 1
    assert out[("axis y", "x")]["K"] < out[("axis y", "y")]["K"] - 0.5
    assert out[("axis x", "y")]["K"] < out[("axis x", "x")]["K"] - 0.5


@pytest.mark.slow
def test_c_frame_and_sum_rule_at_the_finest_mesh():
    """(c) at the finest mesh: K of every (axis, mode) vs Ritz (3 %) and the sum rule (2 %)."""
    mesh = STUDY[-1]
    out = {}
    for axis, name in ((AXIS_Y, "axis y"), (AXIS_X, "axis x")):
        for comp in ("y", "x"):
            out[(name, comp)] = _report(mesh, axis, comp)
    d_y = out[("axis y", "y")]["K"] - out[("axis x", "y")]["K"]
    d_x = out[("axis x", "x")]["K"] - out[("axis y", "x")]["K"]
    inp = case(mesh)[0]
    omegas, vectors, _kt = rotating_mode_set(mesh, RATIO * OMEGA0, AXIS_Y)
    f_lat = {c: component_fraction(inp, family_mode(inp, omegas, vectors, c)[1], COMPONENT[c]) for c in "xy"}
    print(f"(c) finest mesh {mesh}: sum rule y {d_y:.5f}, x {d_x:.5f} (theory 1); lateral energy fraction {f_lat}")
    for key, row in out.items():
        assert_residual_below(row["err_K"], tol=0.03,
                              reference_name="rotating_beam_ritz finite-speed coefficient (minus 1 in the "
                                             "rotation plane)", kind="analytical",
                              what=f"Southwell coefficient {key} at {mesh}")
    assert_residual_below(abs(d_y - 1.0), tol=0.02, reference_name="spin-softening sum rule, K difference = 1",
                          kind="analytical", what="y mode, axis y minus axis x")
    assert_residual_below(abs(d_x - 1.0), tol=0.02, reference_name="spin-softening sum rule, K difference = 1",
                          kind="analytical", what="x mode, axis x minus axis y")


# ───────────────────────────── (g) the Coriolis switch ─────────────────────────────

@pytest.mark.parametrize("comp", ["y", "x"])
@pytest.mark.parametrize("k", [0.0, 0.4, 0.8, 1.2])
def test_g_coriolis_switch_effect_on_the_measured_frequencies(k, comp):
    """(g): same start, G_cor on vs off. Measured shift vs the gyroscopic eigenvalue of the discrete model."""
    inp, m_lump, _, _ = case(MESH)
    omega = k * OMEGA0
    omegas, vectors, kt = rotating_mode_set(MESH, omega, AXIS_Y)
    w_eig, mode = family_mode(inp, omegas, vectors, comp)
    w_off, dt, tip_off, _ = free_vibration(inp, omega, AXIS_Y, mode, COMPONENT[comp], w_eig, 64, PERIODS,
                                           include_coriolis=False)
    w_on, _, tip_on, _ = free_vibration(inp, omega, AXIS_Y, mode, COMPONENT[comp], w_eig, 64, PERIODS,
                                        include_coriolis=True)
    shift = newmark_exact_frequency(w_on, dt) / newmark_exact_frequency(w_off, dt) - 1.0
    print(f"\n(g) mesh {MESH} k={k} {comp}-mode N=64 dt={dt:.5g}: f_off={w_off / 2 / np.pi:.8f} Hz f_on="
          f"{w_on / 2 / np.pi:.8f} Hz, f_on/f_off-1 = {shift:.4e}; max|tip_on-tip_off|/tip_0 = "
          f"{np.max(np.abs(tip_on - tip_off)) / abs(tip_off[0]):.3e}")
    if k == 0.0:
        assert np.array_equal(tip_on, tip_off), "at Omega = 0 the Coriolis matrix is empty: identical histories"
        return
    g = reduced_gyroscopic(inp, omega, AXIS_Y)
    w_qep = gyroscopic_frequency(kt, m_lump, g, w_eig, mode)
    reference = w_qep / w_eig - 1.0
    print(f"(g) gyroscopic eigenvalue of (lambda^2 M + lambda G + K): f={w_qep / 2 / np.pi:.8f} Hz, shift vs the "
          f"symmetric model {reference:.4e}; measured {shift:.4e}; |difference| {abs(shift - reference):.2e}")
    assert abs(shift - reference) < max(0.05 * abs(reference), 1e-6), (
        f"stepper Coriolis shift {shift:.4e} vs gyroscopic eigenvalue {reference:.4e}")
