"""FSI analytic ladder, case 1: the production Newmark stepper and its lumped mass (S3.1, S4, S6).

Run (needs an extension that has ``run_newmark_reduced_response``):
    scripts/aeroenv.sh python -m pytest -q tests/validation/fsi_analytic/test_case1_integrator_mass.py -s

System: the closed isotropic box cantilever of ``analytic_beam_helpers.build_box`` (30 m, 0.6 x 1.0 m,
t = 0.05 m, aluminium, MITC3), clamped root, flap = y. K and the CONSISTENT M are assembled and passed
exactly as ``rotor.py:1956-1957`` does; the stepper lumps M itself (row sum of |M| by reduced row).

Mesh: every stepper number below is on (span, wall) = (40, 2) (328 nodes, 1968 DOFs, 8 nodes per ring).
That is a deliberate coarse mesh for case 1: the stepper checks (a), mass and step load compare the
stepper with the DISCRETE model on the same mesh (same K, same lumped M), so they do not depend on mesh
convergence. The only mesh-dependent comparison is (b), which carries its own mesh study against the beam
reference. The first run of (b) used the two meshes planned for the login node, (40, 2) and (80, 4):
+19.99 % and +5.43 % against Timoshenko, i.e. NOT within the 2 % bound (a finding about those meshes, not
about the stepper); (160, 8) (5152 nodes, eigen-solve only, 3 s) was added as the third level of the study.

Metrics, references and tolerances, written BEFORE the first run (a miss is a finding, not a band to move):

M1 mass, all DOFs free, n_steps=0. Metric: sum of the stepper's m_diag over the x, y and z DOFs, each
   direction. Reference: rho * perimeter * t * L = 12960 kg (analytic, exact polynomial integral). Tolerance
   1e-10 relative, the bound the existing ``test_exact_closed_section_mass`` uses for the same box.
P  Preserved behaviour: a caller that hands the stepper a diagonal M (``assemble_mass_matrix_lumped``; the removed
   inertial rotor solver was one, 2026-12-09). For that input the row-sum-by-reduced-row rule must coincide with the positional
   rule of the pre-fix code: the reduced COO is an ordered diagonal of n_free entries (rows == 0..n_free-1)
   and the row sums equal the entries' absolute values, exactly.
M2 mass, clamped. Metric: the stepper's m_diag per reduced DOF. Reference: scipy row sum of |M| on the
   reduced rows, built independently of Rust. Tolerance 1e-12 relative (same f64 terms, different order).
   Also reported: signed row sums (negative before abs), smallest rotational entry.
(a) Metric: elongation of the tip-history period of the stepper started on the discrete first flap mode,
   T_meas / T_eig - 1, T_eig from eigsh(K, M_lump) of the SAME reduced K and the SAME lumped M, T_meas from
   a least-squares sinusoid fit over 8 periods. Reference: average-acceleration (beta 1/4, gamma 1/2) Newmark
   elongation (omega dt)^2 / 12. Tolerance 1 % of the prediction: the next term of the exact relation
   omega_d dt = 2 atan(omega dt / 2) is -(omega dt)^2/15 relative to the leading one, i.e. 0.5 % at
   N = 32 steps per period and 0.13 % at N = 64; the fit adds < 1e-6. Trend: both N, and the ratio of the
   two elongations equals (dt_32 / dt_64)^2 within 3 %.
(b) Metric: first flap frequency of the discrete model (K, M_lump) vs ``timoshenko_reference`` flap 1.
   Bound 2 % on the finest mesh (the pre-set bound of ``test_parked_closed_section_modes`` for this box);
   trend over the study (40, 2), (80, 4), (160, 8): errors strictly decrease and the observed order of the
   last step, log2(e_(80,4) / e_(160,8)), is at least 1.5 (the benchmark documents quadratic convergence).
S  Step load: constant y tip load of 1e4 N spread uniformly over the tip ring, applied at t = 0 from rest,
   zero damping, 8 first-mode periods at N = 64 steps per period. Tip = mean y of the tip ring, which is the
   work-conjugate displacement, so the modal participations c_i = (phi_i.f)^2 / (omega_i^2 f.u_s) are all
   >= 0 and sum to 1, and u_tip(t) = u_s (1 - sum_i c_i cos(n theta_i)) exactly for the Newmark recursion.
   Peak: u_s (1 + c_1) <= ... <= 2 u_s, and >= 2 c_1 u_s, so the tolerance on |peak/u_s - 2| is
   2 (1 - c_1) plus the sampling loss (pi/N)^2/2. Upper bound 2 (1 + 1e-9) is hard (all c_i >= 0).
   Mean over whole periods (N samples each, exactly, because dt is chosen with theta_1 = 2 pi / N): mode 1
   drops out; mode i leaves at most sqrt(1 + x_i^2) / (x_i n N), x_i = omega_i dt / 2 (geometric sum);
   tolerance = sum_{i>=2} c_i bound_i + (1 - sum c_i) bound_K for the unresolved quasi-static rest.
   The peak ratio itself does not depend on the mass; the mean does, because the window is a whole number of
   periods only if the stepper's frequency is the discrete model's.
   Pointwise: every sample equals u_s (1 - sum_i c_i cos(n theta_i)), theta_i = 2 atan(omega_i dt / 2), up to the
   unresolved modes, which contribute at most (1 - sum c_i) in magnitude; tolerance (1 - sum c_i) + 1e-9.
(a) also asserts the whole history of the first-mode start against u_n = u_0 cos(2 pi n / N) (exact for the
   recursion because dt is chosen with theta_1 = 2 pi / N) to 1e-6 of u_0: eigsh precision and nothing else.
"""

import numpy as np
import pytest

pytest.importorskip("petsc4py", reason="PETSc not available")
_aeroelast = pytest.importorskip("_aeroelast", reason="Rust backend not available")
if not hasattr(_aeroelast, "run_newmark_reduced_response"):
    pytest.skip("_aeroelast was built without run_newmark_reduced_response (rebuild required)",
                allow_module_level=True)

from tests.support.assertions import assert_residual_below  # noqa: E402
from tests.validation.benchmarks.analytic_beam_helpers import (  # noqa: E402
    parked_reference, timoshenko_reference,
)
from tests.validation.fsi_analytic.ladder_helpers import (  # noqa: E402
    EXPECTED_MASS, fit_angular_frequency, first_flap_mode, flap_fraction, lumped_mass_reference,
    lumped_modes, newmark_dt, production_inputs, reduced_k, reduced_m_consistent, run_stepper,
    static_tip, tip_load,
)
from scipy.sparse.linalg import eigsh  # noqa: E402

MESH = (40, 2)
FREQUENCY_MESHES = [(40, 2), (80, 4), (160, 8)]
N_MODES = 20
PERIODS = 8


@pytest.fixture(scope="module")
def clamped():
    inp = production_inputs(*MESH)
    omegas, vectors, m_lump = lumped_modes(inp, N_MODES)
    return inp, omegas, vectors, m_lump


def test_stepper_total_mass_is_rho_volume_each_direction():
    """M1: with nothing constrained the stepper's lumped mass sums to rho * volume in x, y and z."""
    inp = production_inputs(*MESH, clamp_root=False)
    _, _, m_diag = run_stepper(inp, dt=0.01, n_steps=0)
    totals = np.array([m_diag[d::6].sum() for d in range(3)])
    print(f"\nstepper total mass (x,y,z) = {totals.tolist()} kg; analytic {EXPECTED_MASS} kg")
    assert_residual_below(np.max(np.abs(totals / EXPECTED_MASS - 1.0)), tol=1e-10,
                          reference_name="exact thin-wall mass rho * perimeter * t * L",
                          kind="analytical", what="stepper lumped mass, per-direction total")


def test_stepper_lumped_mass_is_row_sum_by_reduced_row(clamped):
    """M2: the stepper's m_diag equals the independent row sum of |M| on the reduced rows."""
    inp, _, _, _ = clamped
    _, _, m_diag = run_stepper(inp, dt=0.01, n_steps=0)
    reference, signed = lumped_mass_reference(inp)
    rot = (inp.free_dofs % 6) >= 3
    print(f"\nreduced DOFs {inp.n_free}; translational m_diag in [{m_diag[~rot].min():.6g}, "
          f"{m_diag[~rot].max():.6g}] kg; rotational in [{m_diag[rot].min():.6g}, {m_diag[rot].max():.6g}]"
          f" kg m^2 (ratio rot/trans max {m_diag[rot].max() / m_diag[~rot].max():.3e})")
    print(f"signed row sums <= 0: {int(np.sum(signed <= 0))} of {inp.n_free}; smallest signed "
          f"rotational row sum {signed[rot].min():.6g}; smallest m_diag {m_diag.min():.6g}")
    assert m_diag.shape == reference.shape
    assert m_diag.min() > 0.0, "a zero lumped mass makes the consistent initial acceleration undefined"
    assert_residual_below(np.max(np.abs(m_diag / reference - 1.0)), tol=1e-12,
                          reference_name="scipy row sum of |M| by reduced row", kind="analytical",
                          what="stepper m_diag per reduced DOF")


@pytest.mark.parametrize("steps_per_period", [32, 64])
def test_free_vibration_period_elongation(clamped, steps_per_period):
    """(a): measured period of the stepper vs its own discrete model: Newmark elongation (omega dt)^2/12."""
    inp, omegas, vectors, _ = clamped
    i = first_flap_mode(inp, omegas, vectors)
    omega = omegas[i]
    mode = vectors[:, i]
    tip = inp.tip_dofs(1)
    amplitude = 1.0e-3 / np.abs(mode[tip].mean())
    dt = newmark_dt(omega, steps_per_period)
    n_steps = PERIODS * steps_per_period
    t, history, _ = run_stepper(inp, dt, n_steps, u0=amplitude * mode, v0=np.zeros(inp.n_free),
                                record=tip)
    y = history.mean(axis=1)
    w_meas = fit_angular_frequency(t, y)
    elongation = omega / w_meas - 1.0
    predicted = (omega * dt) ** 2 / 12.0
    exact = y[0] * np.cos(2.0 * np.pi * np.arange(n_steps + 1) / steps_per_period)
    purity = np.max(np.abs(y - exact)) / abs(y[0])
    print(f"\nN={steps_per_period}: f_eig={omega / 2 / np.pi:.6f} Hz, dt={dt:.6g} s, omega*dt={omega * dt:.5f}, "
          f"T_meas/T_eig-1={elongation:.6e}, (omega dt)^2/12={predicted:.6e}, "
          f"ratio={elongation / predicted:.5f}")
    print(f"max |tip_n - tip_0 cos(2 pi n / N)| / tip_0 = {purity:.3e}")
    assert_residual_below(purity, tol=1e-6,
                          reference_name="exact Newmark recursion of the discrete first mode",
                          kind="analytical", what=f"stepper tip history, N={steps_per_period}")
    assert_residual_below(abs(elongation / predicted - 1.0), tol=0.01,
                          reference_name="average-acceleration Newmark elongation (omega dt)^2/12",
                          kind="analytical", what=f"stepper period elongation, N={steps_per_period}")


def test_free_vibration_elongation_trend(clamped):
    """(a) trend: halving dt divides the elongation by 4."""
    inp, omegas, vectors, _ = clamped
    i = first_flap_mode(inp, omegas, vectors)
    omega, mode, tip = omegas[i], vectors[:, i], inp.tip_dofs(1)
    result = {}
    for n in (32, 64):
        dt = newmark_dt(omega, n)
        t, h, _ = run_stepper(inp, dt, PERIODS * n, u0=1e-3 / abs(mode[tip].mean()) * mode,
                              v0=np.zeros(inp.n_free), record=tip)
        result[n] = (omega / fit_angular_frequency(t, h.mean(axis=1)) - 1.0, dt)
    ratio = result[32][0] / result[64][0]
    expected = (result[32][1] / result[64][1]) ** 2
    print(f"\nelongation N=32 {result[32][0]:.4e}, N=64 {result[64][0]:.4e}; ratio {ratio:.4f} "
          f"vs (dt32/dt64)^2 = {expected:.4f}")
    assert_residual_below(abs(ratio / expected - 1.0), tol=0.03,
                          reference_name="(dt_32/dt_64)^2 from the O(dt^2) elongation",
                          kind="analytical", what="elongation trend between the two dt")


def test_discrete_flap_frequency_vs_beam_reference():
    """(b): discrete (K, M_lump) first flap frequency vs the Timoshenko reference, two meshes."""
    reference = timoshenko_reference()["flap"][0]
    eb = parked_reference()["flap"][0]
    errors = []
    for span, wall in FREQUENCY_MESHES:
        inp = production_inputs(span, wall)
        omegas, vectors, _ = lumped_modes(inp, 10)
        i = first_flap_mode(inp, omegas, vectors)
        f_lumped = omegas[i] / 2 / np.pi
        consistent = eigsh(reduced_k(inp), k=10, M=reduced_m_consistent(inp), sigma=0.0, which="LM")[0]
        f_consistent = np.sqrt(np.sort(consistent)[i]) / 2 / np.pi
        errors.append(f_lumped / reference - 1.0)
        print(f"\nmesh {span}x{wall} ({(span + 1) * 4 * wall} nodes): flap-1 mode index {i}, "
              f"flap fraction {flap_fraction(inp, vectors[:, i]):.3f}; lumped {f_lumped:.6f} Hz, "
              f"consistent {f_consistent:.6f} Hz; Timoshenko {reference:.6f} Hz, EB {eb:.6f} Hz; "
              f"error vs Timoshenko {errors[-1]:+.4%}")
    magnitude = np.abs(errors)
    assert np.all(np.diff(magnitude) < 0), f"error did not decrease with refinement: {errors}"
    order = np.log2(magnitude[-2] / magnitude[-1])
    print(f"observed order of the last refinement: {order:.3f}")
    assert order >= 1.5, f"observed order {order:.3f} < 1.5 over the last refinement: {errors}"
    assert_residual_below(errors[-1], tol=0.02,
                          reference_name="cantilever Timoshenko shear/rotary bending (bound of the "
                                         "parked closed-section benchmark)",
                          kind="analytical", what="discrete lumped first flap frequency, finest mesh")


def test_step_load_peak_and_mean(clamped):
    """S: constant tip load from rest, zero damping: peak 2 u_s, mean over whole periods u_s."""
    inp, omegas, vectors, _ = clamped
    n_per = 64
    i = first_flap_mode(inp, omegas, vectors)
    f = tip_load(inp)
    u_s_tip, u_s = static_tip(inp, f)
    dt = newmark_dt(omegas[i], n_per)
    n_steps = PERIODS * n_per
    t, history, _ = run_stepper(inp, dt, n_steps, f=f, record=inp.tip_dofs(1))
    tip = history.mean(axis=1)

    # modal content of the same discrete model (lowest N_MODES lumped modes)
    c = (vectors.T @ f) ** 2 / (omegas**2 * (f @ u_s))
    rest = max(0.0, 1.0 - c.sum())
    x = omegas * dt / 2.0
    bound = np.sqrt(1.0 + x**2) / (x * n_steps)
    tol_mean = float(np.sum(np.delete(c, i) * np.delete(bound, i)) + rest * bound[-1])
    tol_peak = 2.0 * (1.0 - c[i]) + 0.5 * (np.pi / n_per) ** 2
    theta = 2.0 * np.arctan(x)
    modal = 1.0 - (c[:, None] * np.cos(np.outer(theta, np.arange(n_steps + 1)))).sum(axis=0)
    pointwise = np.max(np.abs(tip / u_s_tip - modal))
    peak = tip.max() / u_s_tip
    mean = tip[:n_steps].mean() / u_s_tip  # whole periods: samples 0 .. n_steps-1
    print(f"\nstatic tip {u_s_tip:.6e} m; c_1={c[i]:.5f} (sum of {N_MODES} modes {c.sum():.5f}); "
          f"peak/static={peak:.6f} (tol {tol_peak:.5f}); mean/static={mean:.8f} (tol {tol_mean:.3e}); "
          f"t_peak/T_1={t[np.argmax(tip)] / (n_per * dt):.4f}")
    print(f"max pointwise |tip_n/u_s - modal sum| = {pointwise:.3e} (unresolved modes <= {rest:.3e})")
    assert_residual_below(pointwise, atol=rest + 1e-9, unit="x static",
                          reference_name="exact Newmark modal sum u_s (1 - sum c_i cos(n theta_i))",
                          kind="analytical", what="step-load tip history, pointwise")
    assert peak <= 2.0 * (1.0 + 1e-9), f"peak {peak} exceeds the hard bound 2 u_static"
    assert_residual_below(abs(peak - 2.0), atol=tol_peak, unit="x static",
                          reference_name="dynamic peak = 2 x static (single-mode limit), tolerance from modal content",
                          kind="analytical", what="step-load tip peak")
    assert_residual_below(abs(mean - 1.0), atol=tol_mean, unit="x static",
                          reference_name="mean over whole periods = static deflection of the same K",
                          kind="analytical", what="step-load tip mean")


def test_inertial_caller_lumped_mass_is_ordered_diagonal():
    """P: for the diagonal M of the inertial rotor caller the new rule equals the old positional one."""
    from petsc4py import PETSc

    from aeroelast.core.bc import BoundaryConditionManager, DirichletCondition
    from aeroelast.solvers.fsi.linear_dynamic import LinearDynamicFSISolver

    inp = production_inputs(*MESH)
    asm = inp.asm
    k = asm.assemble_stiffness_matrix()
    m = asm.assemble_mass_matrix_lumped()  # a diagonal M, as the removed inertial caller handed it
    force = PETSc.Vec().createMPI(inp.n_dof, comm=asm.comm)
    force.set(0.0)
    manager = BoundaryConditionManager(k, force, m, asm.dofs_per_node)
    root = (inp.indices[0, :, None] * 6 + np.arange(6)).ravel()
    manager.apply_dirichlet([DirichletCondition(root.tolist(), 0.0)])
    free = manager.free_dofs
    rows, cols, vals = LinearDynamicFSISolver._petsc_to_coo(m)
    reduced = -np.ones(inp.n_dof, dtype=np.int64)
    reduced[free] = np.arange(len(free))
    keep = (reduced[rows] >= 0) & (reduced[cols] >= 0)
    r, v = reduced[rows[keep]], vals[keep]
    assert np.array_equal(r, np.arange(len(free))), "reduced lumped M is not an ordered diagonal"
    by_row = np.zeros(len(free))
    np.add.at(by_row, r, np.abs(v))
    positional = np.abs(v[: len(free)])
    assert np.array_equal(by_row, positional)
    print(f"\ninertial-caller diagonal M: {len(free)} ordered entries; row-sum rule == positional rule, exactly")
