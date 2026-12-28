"""Linear static solver — PETSc KSP CG + GAMG via Rust assembler."""

import logging
from typing import Dict, Optional

import numpy as np

from aeroelast.core.mesh import MeshModel
from aeroelast.solvers.solver import Solver

_log = logging.getLogger(__name__)


class StaticLinearSolver(Solver):
    """
    Linear static solver using PETSc KSP (CG + GAMG) via Rust.

    Solves K·u = F. Assembly and the KSP solve run entirely in Rust/PETSc.
    The Python layer only orchestrates BCs and forwards COO triplets to
    _aeroelast.linear_static_solve_coo.
    """

    applies_prescribed_displacements = True

    def __init__(self, mesh: MeshModel, fem_model_properties: dict):
        super().__init__(mesh, fem_model_properties)
        self.u: Optional[np.ndarray] = None

    def solve(self) -> np.ndarray:
        """
        Run the linear static solve via KSP.

        Returns
        -------
        np.ndarray
            Full displacement vector (n_dofs,).

        Raises
        ------
        RuntimeError
            If the Rust assembler is not available or KSP does not converge.
        """
        import _aeroelast  # noqa: PLC0415 — optional Rust extension

        if self.domain._rust is None:
            raise RuntimeError(
                "StaticLinearSolver requires the Rust assembler. "
                "Make sure _aeroelast is built and the mesh is assembled."
            )

        k_rows, k_cols, k_vals = self.domain._rust.assemble_k()
        n_dof = self.domain.dofs_count

        f = self._build_f_ext()
        prescribed = self._prescribed_displacements()
        free_dofs = np.setdiff1d(np.arange(n_dof, dtype=np.int64), np.fromiter(prescribed, np.int64, len(prescribed)))
        u_fixed = np.zeros(n_dof, dtype=np.float64)
        u_fixed[list(prescribed)] = list(prescribed.values())
        moved = bool(u_fixed.any())
        if moved:  # K_ff u_f = f_f - K_fc u_c
            np.subtract.at(f, k_rows, k_vals * u_fixed[k_cols])

        self.u = np.asarray(
            _aeroelast.linear_static_solve_coo(
                k_rows.astype(np.int64),
                k_cols.astype(np.int64),
                k_vals.astype(np.float64),
                f,
                n_dof,
                free_dofs,
            ),
            dtype=np.float64,
        )

        if moved:
            self.u[list(prescribed)] = list(prescribed.values())

        _log.info("KSP converged — n_free=%d", len(free_dofs))
        return self.u

    def print_solver_info(self, plot_residuals: bool = True) -> None:
        """Print linear solver status to stdout."""
        print("\n--- Linear Solver (KSP / CG + GAMG) ---")
        if self.u is not None:
            print(f"  Solution DOFs  : {self.u.shape[0]}")
            print(f"  Max |u|        : {np.abs(self.u).max():.3e}")
        else:
            print("  (not solved yet)")

    def _prescribed_displacements(self) -> Dict[int, float]:
        """Constrained DOF index -> prescribed value; two different values for one DOF are an error."""
        prescribed: Dict[int, float] = {}
        for bc in self.dirichlet_conditions:
            for dof in bc.dofs:
                if not np.isclose(prescribed.setdefault(dof, bc.value), bc.value):
                    raise ValueError(f"Conflicting values for DOF {dof}: {prescribed[dof]} vs {bc.value}")
        return prescribed
