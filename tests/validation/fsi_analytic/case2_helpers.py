"""Case 2 of the FSI analytic ladder: the rotating-frame operator of the production rotor stepper.

The stepper is driven through ``_aeroelast.run_newmark_reduced_response(..., assembler=...)``, which
installs the operator the way ``run_rotor_fsi_solver`` does (``RotorFsiSolver::install_rotating_operator``:
``apply_ksp`` = K_SP and the Coriolis matrix, ``update_kg_if_needed`` = K_G from the centrifugal static
solve), see crates/aeroelast-py/src/fsi.rs.

REFERENCES HERE NEVER TOUCH THE RUST OPERATOR CONSTRUCTION:
* K_G is assembled through the Python path ``MeshAssembler.assemble_geometric_stiffness(omega, axis, center,
  free_dofs)`` (what ``rotor.py:_assemble_system_matrices`` does at start-up; the Rust loop rebuilds the same
  matrix with ``CentrifugalPrestress``);
* K_SP is written out in scipy as ``-Omega^2 m (I - n n^T)`` per node on the translational block, with the
  scipy lumped mass of ``ladder_helpers.lumped_mass_reference``;
* eigenpairs come from ``scipy.sparse.linalg.eigsh``.

The per-node mass handed to the Rust binding is produced by the production function
``rotor._per_node_translational_masses`` from ``assembler._rust.assemble_m()``, exactly as
``rotor.py:1983-1987`` does.
"""

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix, diags
from scipy.sparse.linalg import eigsh

from tests.validation.fsi_analytic.ladder_helpers import (
    BETA, GAMMA, lumped_mass_reference, reduced_k,
)

AXIS_Y = (0.0, 1.0, 0.0)  # build_box convention: span +z, flap = y (out of plane), lag = x
AXIS_X = (1.0, 0.0, 0.0)
CENTER = (0.0, 0.0, 0.0)  # the clamped root is at z = 0 on the axis: hub offset 0


def _normalised(axis):
    axis = np.asarray(axis, dtype=float)
    return axis / np.linalg.norm(axis)


def node_masses(inp):
    """Per-node translational mass as ``rotor.py`` hands it to Rust (production function)."""
    from aeroelast.solvers.fsi.rotor import _per_node_translational_masses

    asm = inp.asm
    mr, _, mv = asm._rust.assemble_m()
    return _per_node_translational_masses(
        np.asarray(mr), np.asarray(mv), asm.dofs_per_node, len(asm.nodes), asm.dofs_count)


def run_rotating_stepper(inp, omega, axis, dt, n_steps, u0=None, v0=None, record=None, *,
                         include_kg=True, include_ksp=True, include_coriolis=True, f=None,
                         eta_k=0.0, eta_m=0.0):
    """Production-built stepper with the rotating operator; returns (times, history, m_diag)."""
    import _aeroelast

    record = None if record is None else np.ascontiguousarray(record, dtype=np.uintp)
    return _aeroelast.run_newmark_reduced_response(
        inp.k_rows, inp.k_cols, inp.k_vals, inp.m_rows, inp.m_cols, inp.m_vals, inp.free_dofs,
        eta_k, eta_m, BETA, GAMMA, dt, n_steps, u0, v0, f, record,
        assembler=inp.asm._rust, omega=float(omega), rotation_axis=list(_normalised(axis)),
        rotation_center=list(CENTER), all_node_masses=node_masses(inp), include_kg=include_kg,
        include_ksp=include_ksp, include_coriolis=include_coriolis,
        dofs_per_node=inp.asm.dofs_per_node)


def reduced_kg(inp, omega, axis):
    """K_G of the centrifugal prestress at ``omega``, Python path, on the free DOFs (csr)."""
    kg = inp.asm.assemble_geometric_stiffness(
        omega=float(omega), rotation_axis=_normalised(axis), rotation_center=np.asarray(CENTER),
        free_dofs=inp.free_dofs.astype(np.int64))
    ai, aj, av = kg.getValuesCSR()
    full = csr_matrix((av, aj, ai), shape=(inp.n_dof, inp.n_dof))
    free = inp.free_dofs.astype(np.int64)
    return full[free][:, free].tocsr()


def reduced_ksp(inp, omega, axis, m_lump):
    """K_SP = -Omega^2 m (I - n n^T) on each node's translational block, independent scipy build."""
    n = _normalised(axis)
    projector = np.eye(3) - np.outer(n, n)
    free = inp.free_dofs.astype(np.int64)
    red = inp.reduced_index()
    rows, cols, vals = [], [], []
    for node in np.unique(free // 6):
        dofs = red[node * 6 + np.arange(3)]
        if np.any(dofs < 0):
            continue  # clamped node: no row in the reduced system
        for a in range(3):
            for b in range(3):
                if projector[a, b] != 0.0:
                    rows.append(dofs[a])
                    cols.append(dofs[b])
                    vals.append(-omega**2 * m_lump[dofs[a]] * projector[a, b])
    return coo_matrix((vals, (rows, cols)), shape=(inp.n_free,) * 2).tocsr()


def full_space_row_sums(inp):
    """Row sum of |M| over the FULL DOF space, restricted to the free rows (what ``build_ksp_vals`` lumps).

    The stepper's own lumped mass is the row sum over the REDUCED matrix (columns of clamped DOFs dropped);
    the two differ on the rows next to the clamped root.
    """
    m = coo_matrix((np.abs(inp.m_vals), (inp.m_rows, inp.m_cols)), shape=(inp.n_dof,) * 2).tocsr()
    return np.asarray(m.sum(axis=1)).ravel()[inp.free_dofs]


def rotating_modes(inp, omega, axis, n_modes, *, include_kg=True, include_ksp=True, m_lump=None,
                   ksp_mass="full"):
    """Lowest (omega_i, shapes) of (K + K_G + K_SP) phi = w^2 M_lump phi on the free DOFs.

    ``include_*`` drop a term (the RED runs). K_SP is built from the full-space row-sum mass (``ksp_mass="full"``,
    what the production ``build_ksp_vals`` receives) or from the stepper's reduced lumped mass
    (``ksp_mass="reduced"``). Returns (omegas, shapes, operator, lumped mass).
    """
    if m_lump is None:
        m_lump = lumped_mass_reference(inp)[0]
    kt = reduced_k(inp).tocsr()
    if omega > 0.0 and include_kg:
        kg = reduced_kg(inp, omega, axis)
        kt = kt + 0.5 * (kg + kg.T)
    if omega > 0.0 and include_ksp:
        m_ksp = full_space_row_sums(inp) if ksp_mass == "full" else m_lump
        kt = kt + reduced_ksp(inp, omega, axis, m_ksp)
    kt = kt.tocsc()
    values, vectors = eigsh(kt, k=n_modes, M=diags(m_lump), sigma=0.0, which="LM")
    order = np.argsort(values)
    assert values.min() > 0.0, f"operator not positive definite at Omega={omega}: {values.min():.3e}"
    return np.sqrt(values[order]), vectors[:, order], kt, m_lump


def component_fraction(inp, mode, component):
    """Share of the translational energy that is rigid-section motion along ``component`` (0=x, 1=y, 2=z)."""
    full = np.zeros(inp.n_dof)
    full[inp.free_dofs] = mode
    u = full.reshape(-1, 6)[inp.indices, :3]
    return float(np.sum(u.mean(axis=1)[:, component] ** 2) * inp.indices.shape[1] / np.sum(u**2))


def first_mode(inp, omegas, vectors, component, min_fraction=0.8):
    """Index of the lowest mode that is mostly rigid-section motion along ``component``."""
    for i in range(len(omegas)):
        if component_fraction(inp, vectors[:, i], component) >= min_fraction:
            return i
    raise AssertionError(f"no mode with >= {min_fraction:.0%} of its energy along component {component}")


def newmark_exact_frequency(omega_measured, dt):
    """Undo the average-acceleration period elongation: omega_d dt = 2 atan(omega dt / 2) exactly."""
    return 2.0 * np.tan(omega_measured * dt / 2.0) / dt


def free_vibration(inp, omega_op, axis, mode, component, omega_start, steps_per_period, periods=8,
                   **flags):
    """Start the production stepper on ``mode`` (zero velocity) and fit the tip frequency.

    ``omega_op`` is the rotor speed installed in the stepper, ``omega_start`` the mode's own angular
    frequency (it only sets dt so that the discrete period is ``steps_per_period`` steps, as case 1 does).
    The recorded tip is the mean of ``component`` over the tip ring (work-conjugate displacement).
    Returns (fitted angular frequency, dt, tip history, times).
    """
    from tests.validation.fsi_analytic.ladder_helpers import fit_angular_frequency, newmark_dt

    tip = inp.tip_dofs(component)
    u0 = mode / np.mean(mode[tip])
    dt = newmark_dt(omega_start, steps_per_period)
    t, hist, _ = run_rotating_stepper(inp, omega_op, axis, dt, periods * steps_per_period, u0=u0,
                                      record=tip, **flags)
    tip_u = hist.mean(axis=1)
    return fit_angular_frequency(t, tip_u), dt, tip_u, t


def reduced_gyroscopic(inp, omega, axis):
    """G_cor in its LHS form (M u'' + G u' + K u = 0), ``2 m Omega~`` per node, independent scipy build.

    ``Omega~`` is the cross-product matrix of omega * axis; the node mass is the full-space |M| row sum of the node's
    first translational DOF.
    """
    wx, wy, wz = omega * _normalised(axis)
    cross = np.array([[0.0, -wz, wy], [wz, 0.0, -wx], [-wy, wx, 0.0]])
    m_free = full_space_row_sums(inp)
    free = inp.free_dofs.astype(np.int64)
    red = inp.reduced_index()
    rows, cols, vals = [], [], []
    for node in np.unique(free // 6):
        dofs = red[node * 6 + np.arange(3)]
        if np.any(dofs < 0):
            continue
        for a in range(3):
            for b in range(3):
                if cross[a, b] != 0.0:
                    rows.append(dofs[a])
                    cols.append(dofs[b])
                    vals.append(2.0 * m_free[dofs[a]] * cross[a, b])
    return coo_matrix((vals, (rows, cols)), shape=(inp.n_free,) * 2).tocsr()


def gyroscopic_frequency(kt, m_lump, g, omega_start, mode, iterations=50):
    """Angular frequency Im(lambda) of the root of det(lambda^2 M + lambda G + K) = 0 near i * omega_start.

    Nonlinear inverse iteration (fixed LU of T(sigma), sigma = i omega_start): x <- T(sigma)^-1 T'(lambda) x,
    then lambda from the scalar quadratic x^H T(lambda) x = 0, the root nearest the previous one. Started on the
    symmetric model's ``mode``; the root is isolated (the Coriolis term is a small perturbation of it).
    """
    from scipy.sparse.linalg import splu

    mass = diags(m_lump)
    lam = 1j * omega_start
    lu = splu((lam**2 * mass + lam * g + kt).tocsc().astype(complex))
    x = np.asarray(mode, dtype=complex)
    x = x / np.linalg.norm(x)
    for _ in range(iterations):
        x = lu.solve((2.0 * lam * mass + g) @ x)
        x = x / np.linalg.norm(x)
        a = np.vdot(x, mass @ x)
        b = np.vdot(x, g @ x)
        c = np.vdot(x, kt @ x)
        roots = np.roots([a, b, c])
        new = roots[np.argmin(np.abs(roots - lam))]
        converged = abs(new - lam) < 1e-14 * abs(new)
        lam = new
        if converged:
            break
    return float(lam.imag)
