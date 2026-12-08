"""Case 1 of the FSI analytic ladder: inputs and references for the production Newmark stepper.

The stepper is driven through ``_aeroelast.run_newmark_reduced_response``, which reduces, lumps and
builds the stepper with the same Rust code as ``run_rotor_fsi_solver`` (``setup::reduce_system``,
``setup::build_newmark_stepper``). The inputs are produced exactly as ``rotor.py`` does at lines
1956-1957: PETSc K and consistent M from the assembler, ``BoundaryConditionManager`` for the clamped
root, ``LinearDynamicFSISolver._petsc_to_coo`` for the CSR-ordered COO, ``bc_manager.free_dofs``.

References here never touch the Rust reduction: the lumped mass is rebuilt with scipy (row sum of |M|
by reduced row) and the eigenproblem is solved with ``scipy.sparse.linalg.eigsh``.
"""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.sparse import coo_matrix, diags
from scipy.sparse.linalg import eigsh, spsolve

from tests.validation.benchmarks.analytic_beam_helpers import (
    HEIGHT, LENGTH, RHO, THICKNESS, WIDTH, build_box,
)

BETA, GAMMA = 0.25, 0.5  # average-acceleration Newmark, as the production cases use
EXPECTED_MASS = RHO * 2 * (WIDTH + HEIGHT) * THICKNESS * LENGTH  # rho * perimeter * t * L, kg


@dataclass
class StepperInputs:
    """Global COO as ``rotor.py`` hands it to Rust, plus what the references need."""

    asm: object
    mesh: object
    indices: np.ndarray  # (n_sections, n_ring) node index grid from build_box
    ring: np.ndarray
    k_rows: np.ndarray
    k_cols: np.ndarray
    k_vals: np.ndarray
    m_rows: np.ndarray
    m_cols: np.ndarray
    m_vals: np.ndarray
    free_dofs: np.ndarray  # int32, sorted
    n_dof: int

    @property
    def n_free(self):
        return len(self.free_dofs)

    def reduced_index(self):
        red = -np.ones(self.n_dof, dtype=np.int64)
        red[self.free_dofs] = np.arange(self.n_free)
        return red

    def tip_dofs(self, component):
        """Reduced indices of one translational component on every tip-ring node (None if clamped)."""
        return self.reduced_index()[self.indices[-1] * 6 + component]


def production_inputs(nspan, nwall, clamp_root=True, triangles=True):
    """Box cantilever (span +z, flap = y) assembled and reduced like rotor.py."""
    from petsc4py import PETSc

    from aeroelast.core.bc import BoundaryConditionManager, DirichletCondition
    from aeroelast.solvers.fsi.linear_dynamic import LinearDynamicFSISolver

    asm, mesh, indices, ring = build_box(nspan, nwall, triangles=triangles)
    k = asm.assemble_stiffness_matrix()
    m = asm.assemble_mass_matrix()  # consistent, as rotor.py:1488
    n_dof = asm.dofs_count
    if clamp_root:
        force = PETSc.Vec().createMPI(n_dof, comm=asm.comm)
        force.set(0.0)
        manager = BoundaryConditionManager(k, force, m, asm.dofs_per_node)
        root = (indices[0, :, None] * 6 + np.arange(6)).ravel()
        manager.apply_dirichlet([DirichletCondition(root.tolist(), 0.0)])
        free = manager.free_dofs.astype(np.int32)
    else:
        free = np.arange(n_dof, dtype=np.int32)
    k_rows, k_cols, k_vals = LinearDynamicFSISolver._petsc_to_coo(k)
    m_rows, m_cols, m_vals = LinearDynamicFSISolver._petsc_to_coo(m)
    return StepperInputs(asm, mesh, indices, ring, k_rows, k_cols, k_vals, m_rows, m_cols, m_vals,
                         free, n_dof)


def _reduced_coo(rows, cols, vals, inp):
    red = inp.reduced_index()
    r, c = red[rows], red[cols]
    keep = (r >= 0) & (c >= 0)
    return r[keep], c[keep], vals[keep]


def reduced_k(inp):
    r, c, v = _reduced_coo(inp.k_rows, inp.k_cols, inp.k_vals, inp)
    return coo_matrix((v, (r, c)), shape=(inp.n_free,) * 2).tocsc()


def reduced_m_consistent(inp):
    r, c, v = _reduced_coo(inp.m_rows, inp.m_cols, inp.m_vals, inp)
    return coo_matrix((v, (r, c)), shape=(inp.n_free,) * 2).tocsc()


def lumped_mass_reference(inp):
    """Independent (scipy) row sum of |M| by reduced row; signed row sums returned for the report."""
    m = reduced_m_consistent(inp)
    return np.asarray(abs(m).sum(axis=1)).ravel(), np.asarray(m.sum(axis=1)).ravel()


def lumped_modes(inp, n_modes):
    """Lowest (omega, mode shapes) of K phi = omega^2 M_lump phi on the free DOFs."""
    k = reduced_k(inp)
    m_lump = lumped_mass_reference(inp)[0]
    values, vectors = eigsh(k, k=n_modes, M=diags(m_lump), sigma=0.0, which="LM")
    order = np.argsort(values)
    return np.sqrt(values[order]), vectors[:, order], m_lump


def flap_fraction(inp, mode):
    """Share of the translational energy that is rigid-section motion in y (the flap direction)."""
    full = np.zeros(inp.n_dof)
    full[inp.free_dofs] = mode
    u = full.reshape(-1, 6)[inp.indices, :3]
    return float(np.sum(u.mean(axis=1)[:, 1] ** 2) * inp.indices.shape[1] / np.sum(u**2))


def first_flap_mode(inp, omegas, vectors, min_fraction=0.8):
    """Lowest mode that is mostly y-flap; same 80 % rigid-section test as modal_families()."""
    for i in range(len(omegas)):
        if flap_fraction(inp, vectors[:, i]) >= min_fraction:
            return i
    raise AssertionError("no flap mode among the computed modes")


def run_stepper(inp, dt, n_steps, u0=None, v0=None, f=None, record=None, eta_k=0.0, eta_m=0.0):
    """Call the production-built stepper; returns (times, history[n_steps+1, n_rec], m_diag)."""
    import _aeroelast

    record = None if record is None else np.ascontiguousarray(record, dtype=np.uintp)
    return _aeroelast.run_newmark_reduced_response(
        inp.k_rows, inp.k_cols, inp.k_vals, inp.m_rows, inp.m_cols, inp.m_vals, inp.free_dofs,
        eta_k, eta_m, BETA, GAMMA, dt, n_steps, u0, v0, f, record)


def newmark_dt(omega, steps_per_period):
    """dt for which the average-acceleration discrete period is EXACTLY ``steps_per_period`` steps.

    A single mode integrates as u_n = A cos(n theta), tan(theta/2) = omega dt / 2; theta = 2 pi / N.
    """
    return 2.0 * np.tan(np.pi / steps_per_period) / omega


def fit_angular_frequency(t, y):
    """Angular frequency of y(t) = a cos(w t) + b sin(w t): zero-crossing seed, then least squares."""
    sign = np.signbit(y)
    crossings = np.nonzero(sign[1:] != sign[:-1])[0]
    assert len(crossings) >= 4, (
        f"tip history crosses zero {len(crossings)} times in {t[-1]:.4g} s: no oscillation at the "
        "expected scale")
    # linear interpolation of the crossing instants; half period = mean spacing
    tc = t[crossings] - y[crossings] * (t[crossings + 1] - t[crossings]) / (y[crossings + 1] - y[crossings])
    w0 = np.pi / np.mean(np.diff(tc))

    def residual(w):
        basis = np.column_stack([np.cos(w * t), np.sin(w * t)])
        coef, *_ = np.linalg.lstsq(basis, y, rcond=None)
        return float(np.sum((y - basis @ coef) ** 2))

    best = minimize_scalar(residual, bounds=(0.9 * w0, 1.1 * w0), method="bounded",
                           options={"xatol": 1e-12 * w0})
    return float(best.x)


def tip_load(inp, total=1.0e4):
    """Uniform y-load over the tip ring (reduced space), total ``total`` N; work-conjugate tip = mean y."""
    f = np.zeros(inp.n_free)
    tip = inp.tip_dofs(1)
    f[tip] = total / len(tip)
    return f


def static_tip(inp, f):
    """Static tip deflection of the same reduced K (mean of the tip-ring y DOFs) and the full u."""
    u = spsolve(reduced_k(inp), f)
    return float(u[inp.tip_dofs(1)].mean()), u
