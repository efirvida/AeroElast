"""Dynamic solver — Newmark-β time integration with PETSc KSP."""

import os
from typing import Dict, Optional, Tuple

import meshio
import numpy as np
from mpi4py import MPI
from petsc4py import PETSc
from rich.progress import track
from slepc4py import SLEPc

from aeroelast.core.bc import BoundaryConditionManager
from aeroelast.core.mesh import MeshModel
from aeroelast.solvers.checkpoint import CheckpointManager
from aeroelast.solvers.solver import Solver


class DynamicNewmarkSolver(Solver):
    """
    Transient structural solver using the Newmark-β scheme with PETSc KSP.

    Integrates  M·ü + C·u̇ + K·u = F  in time using the implicit
    constant-average-acceleration method (β=0.25, γ=0.5 by default).

    The body forces and nodal loads are applied suddenly at the start and stay
    constant.  The structure starts at rest, or from the last checkpoint with
    ``start_from: latestTime``.  ``total_time`` is the end time, also after a
    restart.  The damping is C = η_k·K + η_m·M with the coefficients of the
    ``damping`` block, or ``eta_k`` and ``eta_m`` given directly; none by default.

    Parameters
    ----------
    mesh : MeshModel
        The computational mesh model.
    fem_model_properties : dict
        Dictionary with material and element properties. Required ``solver``
        sub-keys: ``total_time``, and either ``time_step`` or
        ``use_critical_dt: true``.

    Attributes
    ----------
    u, v, a : np.ndarray
        Displacement, velocity and acceleration of all DOFs at the end time.
    time_history : dict
        Time -> displacement of all DOFs, for every step (``save_history``).
    """

    def __init__(self, mesh: MeshModel, fem_model_properties: Dict):
        super().__init__(mesh, fem_model_properties)
        self._validate_params(self.solver_params)
        self.time_history: Dict[float, np.ndarray] = {}
        self.critical_dt: float = 0.0
        self.free_dofs = []
        self.comm = MPI.COMM_WORLD
        self._checkpoint_manager: Optional[CheckpointManager] = None
        self._init_checkpoint_manager()

    def _validate_params(self, params: Dict) -> Dict:
        """Validate and set default solver parameters."""
        defaults = {
            "beta": 0.25,
            "gamma": 0.5,
            "eta_m": 1e-4,
            "eta_k": 1e-4,
            "save_history": True,
            "use_critical_dt": False,
            "safety_factor": 0.8,
            "output_folder": "results",
            "write_interval": 0.0,
            "start_from": "startTime",
            "save_deformed_mesh": True,
            "deformed_mesh_scale": 1.0,
            "reset_state_on_restart": False,
            "start_time": 0.0,
            "write_initial_state": True,
        }

        params = dict(self.solver_params)
        self._stated_eta = {key: params[key] for key in ("eta_m", "eta_k") if params.get(key) is not None}
        if "startFrom" in params and "start_from" not in params:
            params["start_from"] = params["startFrom"]
        if "startTime" in params and "start_time" not in params:
            params["start_time"] = params["startTime"]

        validated = {**defaults, **params}

        numeric_params = [
            "beta",
            "gamma",
            "eta_m",
            "eta_k",
            "safety_factor",
            "total_time",
            "time_step",
            "force_max_cap",
            "force_ramp_time",
            "write_interval",
        ]
        for param in numeric_params:
            if param in validated and validated[param] is not None:
                validated[param] = float(validated[param])

        if "total_time" not in validated:
            raise KeyError("'total_time' is a required parameter")

        if not validated["use_critical_dt"] and "time_step" not in validated:
            raise ValueError(
                "Either 'use_critical_dt' must be True or 'time_step' must be provided"
            )

        if validated["safety_factor"] <= 0 or validated["safety_factor"] > 1:
            raise ValueError("Safety factor must be in (0, 1]")

        if validated["write_interval"] < 0:
            raise ValueError("write_interval must be >= 0")

        if validated["start_from"] not in ("startTime", "latestTime", "firstTime"):
            raise ValueError("start_from must be 'startTime', 'latestTime', or 'firstTime'")

        if not isinstance(validated.get("start_time", 0.0), (int, float)):
            raise ValueError("start_time must be numeric")

        if not isinstance(validated.get("write_initial_state", True), bool):
            raise ValueError("write_initial_state must be a boolean")

        self.solver_params = validated

    def _init_checkpoint_manager(self) -> None:
        """Initialize checkpoint manager if write_interval > 0 or start_from == 'latestTime'."""
        write_interval = self.solver_params.get("write_interval", 0)
        start_from = self.solver_params.get("start_from", "startTime")
        write_initial_state = self.solver_params.get("write_initial_state", True)

        if write_interval > 0 or start_from in ("latestTime", "firstTime") or write_initial_state:
            self._checkpoint_manager = CheckpointManager(
                output_folder=self.solver_params["output_folder"],
                write_interval=write_interval,
                mesh_obj=self.mesh_obj,
                vector_form=self.vector_form,
                dofs_per_node=self.domain.dofs_per_node,
                save_deformed_mesh=self.solver_params.get("save_deformed_mesh", True),
                deformed_mesh_scale=self.solver_params.get("deformed_mesh_scale", 1.0),
                write_initial_state=write_initial_state,
            )

    def close(self) -> None:
        """Stop the checkpoint writer; while it runs the Python process does not end, not even after an error."""
        writer = self._checkpoint_manager._async_writer if self._checkpoint_manager is not None else None
        if writer is not None:
            writer.shutdown()

    def _try_restore_checkpoint(self) -> Optional[Dict]:
        """Attempt to restore from latest checkpoint if start_from == 'latestTime'."""
        start_from = self.solver_params.get("start_from", "startTime")

        if start_from not in ("latestTime", "firstTime"):
            return None
        if self._checkpoint_manager is None:
            return None

        if start_from == "firstTime":
            checkpoint_info = self._checkpoint_manager.find_first()
        else:
            checkpoint_info = self._checkpoint_manager.find_latest()

        if checkpoint_info is None:
            print("  ⚠️  No checkpoint found, starting from t=0", flush=True)
            return None

        print(f"  🔄 Restarting from checkpoint: t={checkpoint_info.time:.6f} s", flush=True)

        checkpoint_data = self._checkpoint_manager.load(checkpoint_info.path)
        self._checkpoint_manager.rebuild_pvd_from_disk()

        if start_from == "firstTime":
            return {
                "t": checkpoint_info.time,
                "time_step": checkpoint_info.time_step,
                "dt": checkpoint_data.get("dt", None),
            }

        return checkpoint_data

    def _handle_checkpoint(
        self,
        t: float,
        time_step: int,
        dt: float,
        u_red: np.ndarray,
        v_red: np.ndarray,
        a_red: np.ndarray,
        u_full: np.ndarray,
        v_full: Optional[np.ndarray] = None,
        a_full: Optional[np.ndarray] = None,
        extra_fields: Optional[Dict[str, np.ndarray]] = None,
        **kwargs,
    ) -> None:
        """Handle checkpoint writing if conditions are met."""
        if self._checkpoint_manager is None:
            return
        if not self._checkpoint_manager.should_write(t):
            return

        state = {"u_red": u_red, "v_red": v_red, "a_red": a_red, **kwargs}
        self._checkpoint_manager.write(
            t=t,
            time_step=time_step,
            dt=dt,
            state=state,
            u_full=u_full,
            v_full=v_full,
            a_full=a_full,
            extra_fields=extra_fields,
        )

    def _compute_critical_timestep(self, K: PETSc.Mat, M: PETSc.Mat) -> float:
        """Compute critical time step using SLEPc (largest eigenvalue)."""
        eps = SLEPc.EPS().create(self.comm)
        eps.setOperators(K, M)
        eps.setProblemType(SLEPc.EPS.ProblemType.GHEP)
        eps.setWhichEigenpairs(SLEPc.EPS.Which.LARGEST_MAGNITUDE)
        eps.setDimensions(nev=1)
        eps.solve()

        nconv = eps.getConverged()
        if nconv < 1:
            raise RuntimeError("No se encontraron valores propios")

        eigval = eps.getEigenvalue(0)
        omega_max = np.sqrt(eigval.real)
        return self.solver_params["safety_factor"] * 2.0 / omega_max

    def solve(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Run the Newmark-β time integration loop.

        Returns
        -------
        tuple of np.ndarray
            Displacement, velocity and acceleration of all DOFs at the end time.
        """
        total_time = self.solver_params.get("total_time")
        if total_time is None:
            raise ValueError("solver.total_time is required: the end time of the transient analysis, in s")
        if not self.solver_params["use_critical_dt"] and self.solver_params.get("time_step") is None:
            raise ValueError("solver.time_step is required (in s) unless solver.use_critical_dt is true")

        K = self.domain.assemble_stiffness_matrix()
        M = self.domain.assemble_mass_matrix()
        F = K.createVecRight()
        F.setArray(self._build_f_ext())
        bc_manager = BoundaryConditionManager(K, F, M, self.domain.dofs_per_node)
        bc_manager.apply_dirichlet(self.dirichlet_conditions)
        K, F, M = bc_manager.reduced_system
        self.free_dofs = bc_manager.free_dofs
        C = self._create_damping_matrix(K, M)

        if self.solver_params["use_critical_dt"]:
            dt = self._compute_critical_timestep(K, M)
        else:
            dt = self.solver_params["time_step"]

        u, v, a, t0, step0 = self._initial_state(K, C, M, F)
        n_steps = int(np.ceil((total_time - t0) / dt - 1e-6))
        if n_steps < 1:
            raise ValueError(
                f"solver.total_time = {total_time:g} s is the end time and the run starts at t = {t0:g} s: nothing to compute"
            )

        beta = self.solver_params["beta"]
        gamma = self.solver_params["gamma"]
        a0 = 1.0 / (beta * dt**2)
        a1 = gamma / (beta * dt)

        K_eff = K.copy()
        K_eff.axpy(a0, M)
        K_eff.axpy(a1, C)
        ksp = self._direct_solver(K_eff)

        self._record(t0, step0, dt, u, v, a, checkpoint=step0 == 0)
        u_new, rhs, history, product = (K.createVecRight() for _ in range(4))
        for k in track(range(1, n_steps + 1), description="Processing..."):
            F.copy(rhs)
            # M·(a0·u + v/(β·dt) + (1/(2β) - 1)·a)
            history.set(0.0)
            history.maxpy([a0, 1.0 / (beta * dt), 0.5 / beta - 1.0], [u, v, a])
            M.mult(history, product)
            rhs.axpy(1.0, product)
            # C·(a1·u + (γ/β - 1)·v + dt/2·(γ/β - 2)·a)
            history.set(0.0)
            history.maxpy([a1, gamma / beta - 1.0, 0.5 * dt * (gamma / beta - 2.0)], [u, v, a])
            C.mult(history, product)
            rhs.axpy(1.0, product)
            ksp.solve(rhs, u_new)

            # a_new = a0·(u_new - u) - v/(β·dt) - (1/(2β) - 1)·a
            u_new.copy(history)
            history.axpy(-1.0, u)
            history.scale(a0)
            history.maxpy([-1.0 / (beta * dt), 1.0 - 0.5 / beta], [v, a])
            # v_new = v + dt·((1 - γ)·a + γ·a_new)
            v.maxpy([dt * (1.0 - gamma), dt * gamma], [a, history])
            history.copy(a)
            u_new.copy(u)
            self._record(t0 + k * dt, step0 + k, dt, u, v, a, checkpoint=True)

        if self._checkpoint_manager is not None:
            self._checkpoint_manager.finalize(timeout=60.0)

        return self.u, self.v, self.a

    def _initial_state(
        self, K: PETSc.Mat, C: PETSc.Mat, M: PETSc.Mat, F: PETSc.Vec
    ) -> Tuple[PETSc.Vec, PETSc.Vec, PETSc.Vec, float, int]:
        """``(u, v, a, time, step)`` at the start: at rest under the load, or the state of the checkpoint."""
        u, v, a = (K.createVecRight() for _ in range(3))
        restart = self._try_restore_checkpoint()
        if restart is not None and "u_red" in restart:
            if len(restart["u_red"]) != u.getSize():
                raise ValueError(
                    f"The checkpoint holds {len(restart['u_red'])} free degrees of freedom and this case has {u.getSize()}: "
                    "mesh or supports changed since it was written"
                )
            for vec, name in ((u, "u_red"), (v, "v_red"), (a, "a_red")):
                vec.setArray(restart[name])
            return u, v, a, float(restart["t"]), int(restart["time_step"])
        u.set(0.0)
        v.set(0.0)
        self._direct_solver(M).solve(F, a)  # M·a = F at u = v = 0
        t0 = self.solver_params["start_time"] if restart is None else restart["t"]
        return u, v, a, float(t0), 0

    def _direct_solver(self, matrix: PETSc.Mat) -> PETSc.KSP:
        """A factorisation of ``matrix``, reused by every ``solve``."""
        ksp = PETSc.KSP().create(self.comm)
        ksp.setType("preonly")
        ksp.getPC().setType("lu")
        ksp.setOperators(matrix)
        ksp.setErrorIfNotConverged(True)
        return ksp

    def _record(
        self, t: float, step: int, dt: float, u: PETSc.Vec, v: PETSc.Vec, a: PETSc.Vec, checkpoint: bool
    ) -> None:
        """Expand the state to all DOFs, keep it, and write a checkpoint when one is due."""
        reduced = [np.array(vec.getArray(readonly=True)) for vec in (u, v, a)]
        full = []
        for values in reduced:
            array = np.zeros(self.domain.dofs_count, dtype=np.float64)
            array[self.free_dofs] = values
            full.append(array)
        self.u, self.v, self.a = full
        if self.solver_params["save_history"]:
            self.time_history[t] = self.u
        if checkpoint:
            self._handle_checkpoint(t, step, dt, *reduced, *full)

    def _rayleigh_coefficients(self, K: PETSc.Mat, M: PETSc.Mat) -> Tuple[float, float]:
        """``(eta_k, eta_m)`` of the ``damping`` block, of the two keys given directly, or zero."""
        cfg = self.solver_params.get("damping") or {}
        if not cfg.get("enabled", True):
            return 0.0, 0.0
        stated = {key: cfg[key] for key in ("eta_k", "eta_m") if cfg.get(key) is not None} or self._stated_eta
        if stated or not cfg:
            return float(stated.get("eta_k", 0.0)), float(stated.get("eta_m", 0.0))

        import _aeroelast  # noqa: PLC0415

        def coo(matrix):
            indptr, cols, values = matrix.getValuesCSR()
            rows = np.repeat(np.arange(len(indptr) - 1, dtype=np.int32), np.diff(indptr))
            return rows, cols.astype(np.int32), values.astype(np.float64)

        zeta = cfg.get("zeta", 0.02)
        mode_i, mode_j = int(cfg.get("mode_i", 1)), int(cfg.get("mode_j", 2))
        eta_k, eta_m = _aeroelast.compute_rayleigh_auto(
            *coo(K),
            *coo(M),
            np.arange(K.getSize()[0], dtype=np.int32),
            int(cfg.get("num_modes", max(mode_j + 2, 6))),
            mode_i,
            mode_j,
            float(zeta if cfg.get("zeta_1") is None else cfg["zeta_1"]),
            float(zeta if cfg.get("zeta_2") is None else cfg["zeta_2"]),
        )
        return eta_k, eta_m

    def _create_damping_matrix(self, K: PETSc.Mat, M: PETSc.Mat) -> PETSc.Mat:
        """Build Rayleigh damping matrix C = η_k·K + η_m·M."""
        eta_k, eta_m = self._rayleigh_coefficients(K, M)
        C = K.copy()
        C.scale(eta_k)
        C.axpy(eta_m, M)
        return C

    def write_results(self, output_file: str | None = None) -> None:
        """Write time-history results to VTK/PVD files."""
        if output_file is None:
            output_file = os.path.join(self.solver_params["output_folder"], "results.vtk")
        output_dir = os.path.dirname(output_file)
        if output_dir and not os.path.exists(output_dir):
            os.makedirs(output_dir)

        vector_form = self.vector_form
        vector_components = [comp for vec in vector_form.values() for comp in vec]

        if not hasattr(self, "u"):
            raise AttributeError("self.u no está definido. Ejecute el solucionador primero.")

        multi_step = bool(self.time_history)

        cells_dict = {}
        node_index = self.mesh_obj.node_id_to_index
        for element in self.mesh_obj.elements:
            cells_dict.setdefault(element.element_type.name, []).append(
                [node_index[node_id] for node_id in element.node_ids]
            )
        cells = [(ctype, np.array(conns)) for ctype, conns in cells_dict.items()]

        base, _ = os.path.splitext(output_file)

        if multi_step:
            sorted_times = sorted(self.time_history.keys())
            vtk_files = []
            for t in sorted_times:
                U_current = self.time_history[t].reshape(-1, len(vector_components))
                self._validate_components(U_current, vector_components)
                point_data = self._generate_point_data(U_current, vector_form, vector_components)
                mesh = meshio.Mesh(self.mesh_obj.coords_array, cells, point_data=point_data)
                time_str = f"{t:.6f}".replace(".", "_")
                vtk_filename = f"{base}_{time_str}.vtu"
                mesh.write(vtk_filename, file_format="vtu")
                vtk_files.append(vtk_filename)
            self._write_pvd_file(base, sorted_times, vtk_files)
        else:
            U = self.u.reshape(-1, len(vector_components))
            self._validate_components(U, vector_components)
            point_data = self._generate_point_data(U, vector_form, vector_components)
            mesh = meshio.Mesh(self.mesh_obj.coords_array, cells, point_data=point_data)
            mesh.write(output_file)

    def _validate_components(self, data: np.ndarray, components: list) -> None:
        if data.shape[1] != len(components):
            raise ValueError(
                f"Número de componentes en datos ({data.shape[1]}) "
                f"no coincide con {len(components)} componentes definidas."
            )

    def _generate_point_data(
        self, solution: np.ndarray, vector_form: dict, components: list
    ) -> Dict[str, np.ndarray]:
        point_data = {}
        for i, comp in enumerate(components):
            point_data[comp] = solution[:, i]
        for vec_name, vec_comps in vector_form.items():
            vec_data = np.column_stack([solution[:, components.index(c)] for c in vec_comps])
            if vec_data.shape[1] == 2:
                vec_data = np.hstack([vec_data, np.zeros((vec_data.shape[0], 1))])
            point_data[vec_name] = vec_data
            point_data[f"{vec_name}_magnitude"] = np.linalg.norm(vec_data, axis=1)
        return point_data

    def _write_pvd_file(self, base: str, times: list, vtk_files: list) -> None:
        pvd_path = f"{base}.pvd"
        with open(pvd_path, "w") as f:
            f.write('<?xml version="1.0"?>\n')
            f.write('<VTKFile type="Collection" version="1.0">\n')
            f.write("  <Collection>\n")
            for t, vtk_file in zip(times, vtk_files, strict=False):
                rel_path = os.path.basename(vtk_file)
                f.write(f'    <DataSet timestep="{t}" part="0" file="{rel_path}"/>\n')
            f.write("  </Collection>\n")
            f.write("</VTKFile>\n")
