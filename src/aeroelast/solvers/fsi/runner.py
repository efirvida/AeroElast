"""
Generic FSI Simulation Runner.

This module provides a generic runner that executes FSI simulations
based on YAML configuration files, without requiring any Python code editing.

Example usage:
    from aeroelast.solvers.fsi import FSIRunner

    runner = FSIRunner("simulation.yaml")
    runner.run()

Or from command line:
    python -m aeroelast.cli.run_fsi simulation.yaml
"""

import logging
import os
import time
from pathlib import Path
from typing import TYPE_CHECKING, Any, Dict, Optional, Union

import numpy as np
from rich.console import Console
from rich.panel import Panel
from rich.table import Table
from rich.text import Text

from ...core.config import (
    ElementFamily,
    FSISimulationConfig,
    MaterialType,
    MeshGeneratorType,
    MeshSource,
    SolverType,
    require_wind_speed,
)
from ...core.material import IsotropicMaterial, OrthotropicMaterial
from ...core.mesh import (
    BladeMesh,
    BoxSurfaceMesh,
    MeshModel,
    MultiFlapMesh,
    RotorMesh,
    SquareShapeMesh,
)
from ...core.mesh.cone import (
    check_cone_generator,
    cone_directions,
    cone_mesh,
    cone_pivot,
    structure_precone,
)
from ...core.mesh.generators import reject_excel_file
from ...core.mesh.entities import ElementType
from ...core.mesh.gmsh_blade import GmshBladeMesh
from ...elements import ElementFamily as ElemFamily

if TYPE_CHECKING:
    from ...core.bc import DirichletCondition

logger = logging.getLogger(__name__)


# GmshBladeMesh sizing keys a case YAML may set; forwarded only when present (absent keys keep the generator default).
_GMSH_SIZING_KEYS = ("chord_divisions", "span_aspect", "h_range", "min_band_elements", "min_band_fraction", "tip_cap")
# keys forwarded verbatim to BladeMesh / RotorMesh *only when the config gives them* (T6c): an absent size is the S7c reference mesh,
# and a NuMAD-only key a config still carries reaches BladeMesh so that it raises the S7b error instead of being dropped here.
_BLADE_MESH_FORWARD_KEYS = (
    "element_size", "n_samples", "span_grading", "airfoil_spacing", "refine_tip", "max_bay_length", "laminate_per_row",
    "include_webs", *_GMSH_SIZING_KEYS,
)
_ROTOR_MESH_FORWARD_KEYS = ("element_size", "n_samples", "airfoil_spacing", "include_webs", "chord_divisions", "span_aspect")


def _blade_skin_reference(params: Dict[str, Any]) -> str:
    """Surface of the blade shell: the generator key ``skin_reference``, ``"mid"`` when absent.

    ``"mid"`` is the configuration every L3 structural anchor is measured on (``BladeMesh`` itself defaults to ``"oml"``, which at
    rated load makes the IEA-15 tip 15 % stiffer in flap).  windIO 2.0 geometry-only meshes need ``skin_reference: oml``.
    """
    value = params.get("skin_reference", "mid")
    if value not in ("oml", "mid"):
        raise ValueError(f"skin_reference must be 'oml' or 'mid', got {value!r}")
    return value


class FSIRunner:
    """
    Generic FSI simulation runner that executes simulations from YAML configuration.

    This class handles:
    - Loading mesh from H5 files or generating via mesh generators
    - Creating materials and element configurations
    - Setting up boundary conditions
    - Running the appropriate solver
    - Post-processing results

    Parameters
    ----------
    config : FSISimulationConfig or str or Path
        Configuration object or path to YAML configuration file.
    working_dir : str or Path, optional
        Working directory for the simulation. If None, uses current directory.

    Attributes
    ----------
    config : FSISimulationConfig
        The validated simulation configuration.
    mesh : MeshModel
        The loaded or generated mesh.
    solver : Solver
        The solver instance after setup.

    Examples
    --------
    >>> runner = FSIRunner("simulation.yaml")
    >>> runner.run()

    >>> # Or with configuration object
    >>> config = FSISimulationConfig.from_yaml("simulation.yaml")
    >>> runner = FSIRunner(config)
    >>> runner.run()
    """

    def __init__(
        self,
        config: Union[FSISimulationConfig, str, Path],
        working_dir: Optional[Union[str, Path]] = None,
    ):
        # Load configuration if path provided
        if isinstance(config, (str, Path)):
            self.config_path = Path(config)
            self.config = FSISimulationConfig.from_yaml(config)
        else:
            self.config_path = None
            self.config = config

        self.working_dir = Path(working_dir) if working_dir else Path.cwd()
        self.mesh: Optional[MeshModel] = None
        self.solver = None
        self._console = Console()
        self._material = None
        self._blade_properties = None  # Composite properties from blade YAML
        self._mesh_generator = None  # Stored for property extraction
        self._precice_info = None

        # Auto-complete configuration from preCICE XML if available
        # This fills in total_time, time_step, and watchpoint_files
        fsi_types = (
            SolverType.LINEAR_DYNAMIC_FSI.value,
            SolverType.LINEAR_DYNAMIC_FSI_ROTOR.value,
            SolverType.LINEAR_DYNAMIC_FSI_ROTOR_COROTATIONAL.value,
        )
        if self.config.solver.type in fsi_types:
            self._precice_info = self.config.load_precice_config()
            self.config.auto_complete_from_precice()

    @property
    def _is_modal(self) -> bool:
        return self.config.solver.type == SolverType.MODAL.value

    @property
    def _is_bem(self) -> bool:
        return self.config.solver.type == SolverType.BEM_STANDALONE.value

    @property
    def _uses_generator_composite_materials(self) -> bool:
        gen_config = self.config.mesh.generator
        return (
            self.config.material is None
            and self.config.mesh.source == MeshSource.GENERATOR.value
            and gen_config is not None
            and gen_config.type
            in (MeshGeneratorType.BLADE.value, MeshGeneratorType.GMSH_BLADE.value, MeshGeneratorType.ROTOR.value)
        )

    def run(self) -> Any:
        """
        Execute the complete FSI simulation pipeline.

        Returns
        -------
        Any
            The solver instance after running (for accessing results).

        Raises
        ------
        RuntimeError
            If simulation fails.
        """
        self._print_header()
        self._validate_config()

        _t0 = time.perf_counter()
        logger.info("[runner] START run() — solver_type=%s", self.config.solver.type)

        # Step 1: Load or generate mesh
        logger.info("[runner] Step 1: _setup_mesh...")
        _t = time.perf_counter()
        self.mesh = self._setup_mesh()
        logger.info(
            "[runner] Step 1 done in %.2fs — nodes=%s elements=%s",
            time.perf_counter() - _t,
            getattr(self.mesh, "node_count", "?"),
            getattr(self.mesh, "element_count", len(getattr(self.mesh, "elements", []))),
        )

        # Step 2: Create material
        logger.info("[runner] Step 2: _create_material...")
        _t = time.perf_counter()
        self._material = self._create_material()
        logger.info(
            "[runner] Step 2 done in %.2fs — material=%s",
            time.perf_counter() - _t,
            type(self._material).__name__,
        )

        # Step 3: Build model configuration
        logger.info("[runner] Step 3: _build_model_config...")
        _t = time.perf_counter()
        model_config = self._build_model_config()
        logger.info("[runner] Step 3 done in %.2fs", time.perf_counter() - _t)

        # Step 4: Create and setup solver (this is where MeshAssembler is built)
        logger.info("[runner] Step 4: _create_solver... (this builds MeshAssembler)")
        _t = time.perf_counter()
        self.solver = self._create_solver(model_config)
        logger.info(
            "[runner] Step 4 done in %.2fs — solver=%s",
            time.perf_counter() - _t,
            type(self.solver).__name__,
        )

        try:
            result = self._constrain_and_solve()
        except BaseException:
            close = getattr(self.solver, "close", None)  # else the checkpoint writer keeps the failed process alive
            if close is not None:
                close()
            raise

        # Step 7: Post-processing
        if self._is_modal:
            self._print_modal_results(result)
        elif self._is_bem:
            self._print_bem_results(result)
        elif self.config.solver.type in ("LinearStatic", "NonlinearStatic"):
            self._print_static_tip_results(result)
            self._run_postprocessing()
        else:
            self._run_postprocessing()

        self._console.print("\n[bold green]Simulation completed successfully.[/bold green]")
        return self.solver

    def _constrain_and_solve(self) -> Any:
        """Steps 5 and 6 of :meth:`run`; returns what the solver returns."""
        # Step 5: Apply boundary conditions (skip for BEM standalone)
        if not self._is_bem:
            logger.info("[runner] Step 5: _apply_boundary_conditions...")
            _t = time.perf_counter()
            self._apply_boundary_conditions()
            logger.info("[runner] Step 5 done in %.2fs", time.perf_counter() - _t)

        # Step 6: Run simulation
        self._console.print("\n[bold cyan]\\[6/6] Running solver...[/bold cyan]")
        logger.info("[runner] Step 6: solver.solve()...")
        _t = time.perf_counter()
        try:
            result = self.solver.solve()
        except RuntimeError as exc:
            if not (self._is_modal or self._is_bem) and self._is_precice_peer_disconnect(exc):
                self._print_precice_disconnect_help(exc)
                raise
            raise
        logger.info("[runner] Step 6 done in %.2fs", time.perf_counter() - _t)
        return result

    def export_calculix(
        self,
        output_path: str,
        num_modes: int = 10,
        span_direction: Optional[tuple] = None,
        quadratic: bool = False,
    ) -> None:
        """Export mesh with composite materials to CalculiX .inp format.

        Must be called after ``_setup_mesh()`` and ``_create_material()``
        (or after ``run()``).

        Parameters
        ----------
        output_path : str
            Path to the output .inp file.
        num_modes : int, optional
            Number of eigenvalues for the *FREQUENCY step. Default 10.
        span_direction : tuple of 3 floats, optional
            Global span axis of the structure.  For a wind turbine blade
            along Z pass ``(0., 0., 1.)``.  When given, all ply angles are
            referenced to this axis so that 0-degree plies align with the
            span rather than the (chordwise) first element edge.
        quadratic : bool, optional
            When True, upgrade to S8R/S6 second-order elements and use
            ``*SHELL SECTION, COMPOSITE``.  Default False (S4/S3 with
            orthotropic equivalent material).
        """
        from aeroelast.core.mesh.io.writers import write_ccx_mesh

        if self.mesh is None:
            self.mesh = self._setup_mesh()
        # Always refresh material/properties from the current config to avoid
        # stale state when exporting multiple variants in one process.
        self._material = self._create_material()

        # Determine boundary node set for clamping
        boundary_nodeset = None
        if self.config.boundary_conditions and self.config.boundary_conditions.dirichlet:
            supports = self.config.boundary_conditions.dirichlet
            boundary_nodeset = supports[0].nodeset
            if len(supports) > 1 or supports[0].components is not None or supports[0].value != 0.0:
                logger.warning(
                    "The CalculiX file clamps every degree of freedom of node set '%s' and holds no other support: "
                    "edit it if the case says otherwise", boundary_nodeset
                )

        # Determine solver type for CalculiX step generation
        solver_type = self.config.solver.type  # e.g. "Modal", "LinearStatic", "LinearDynamic"

        # Build nodal load parameters for CCX export from parsed config
        # Only the first nodal load entry is forwarded to the CCX writer (scalar CCX CLOAD)
        ccx_load_nodeset: str | None = None
        ccx_load_vector: list[float] | None = None
        _nodal_cfg = self.config.loads.nodal
        if _nodal_cfg:
            first = _nodal_cfg[0]
            ccx_load_nodeset = first.nodeset
            ccx_load_vector = first.value  # e.g. [0.0, 0.0, 100000.0]

        # Time parameters for dynamic analysis
        dt = self.config.solver.time_step if self.config.solver.time_step is not None else 0.01
        t_end = self.config.solver.total_time if self.config.solver.total_time is not None else 1.0

        # Choose properties passed to CCX writer.
        # Composite path: blade-derived per-set properties.
        # Isotropic path: synthesize uniform per-set shell properties from
        # explicit material + shell thickness.
        export_properties = self._blade_properties
        if export_properties is None and self._material is not None:
            if self.config.elements.family == ElementFamily.SHELL.value:
                t = self.config.elements.thickness
                if t is not None:
                    shear_correction = (
                        float(self.config.elements.shear_correction)
                        if self.config.elements.shear_correction is not None
                        else 5.0 / 6.0
                    )
                    drilling_scale = (
                        float(self.config.elements.drilling_scale)
                        if self.config.elements.drilling_scale is not None
                        else 1.0
                    )
                    export_properties = {
                        set_name: {
                            "type": "isotropic",
                            "name": self._material.name,
                            "e": float(self._material.E),
                            "nu": float(self._material.nu),
                            "rho": float(self._material.rho),
                            "thickness": float(t),
                            "shear_correction": shear_correction,
                            "drilling_scale": drilling_scale,
                        }
                        for set_name in self.mesh.element_sets
                    }

        write_ccx_mesh(
            self.mesh,
            output_path,
            properties=export_properties,
            boundary_nodeset=boundary_nodeset,
            num_modes=num_modes,
            span_direction=span_direction,
            solver_type=solver_type,
            load_nodeset=ccx_load_nodeset,
            load_vector=ccx_load_vector,
            dt=dt,
            t_end=t_end,
            quadratic=quadratic,
            nl_initial_increment=self.config.solver.nl_initial_increment,
            nl_min_increment=self.config.solver.nl_min_increment,
            nl_max_increment=self.config.solver.nl_max_increment,
            nl_max_increments=self.config.solver.nl_max_increments,
        )

    def _print_header(self) -> None:
        """Print simulation header."""
        content = Text()
        content.append("Working Directory: ", style="bold")
        content.append(f"{os.getcwd()}\n", style="bold")
        content.append("Configuration: ", style="bold")
        content.append(f"{self.config_path or 'Provided object'}\n")
        content.append("Solver:        ", style="bold")
        content.append(f"{self.config.solver.type}\n")
        content.append("Mesh source:   ", style="bold")
        content.append(f"{self.config.mesh.source}")
        self._console.print()
        self._console.print(Panel(content, title="AeroElast", border_style="cyan", expand=False))

    def _validate_config(self) -> None:
        """Validate configuration before running."""
        warnings = self.config.validate()
        if warnings:
            for warning in warnings:
                logger.warning("Configuration warning: %s", warning)

        # Validate time parameters against preCICE XML
        self._validate_precice_time()

    def _validate_precice_time(self) -> None:
        """Check that YAML time params match preCICE XML values."""
        if not self._precice_info:
            return

        precice_time = self._precice_info.time
        solver_cfg = self.config.solver

        mismatches = []

        if precice_time.time_window_size and solver_cfg.time_step:
            yaml_dt = solver_cfg.time_step
            xml_dt = precice_time.time_window_size
            if abs(yaml_dt - xml_dt) / max(abs(xml_dt), 1e-30) > 1e-6:
                mismatches.append(f"time_step: YAML={yaml_dt:.2e} vs preCICE={xml_dt:.2e}")

        if precice_time.max_time and solver_cfg.total_time:
            yaml_t = solver_cfg.total_time
            xml_t = precice_time.max_time
            if abs(yaml_t - xml_t) / max(abs(xml_t), 1e-30) > 1e-6:
                mismatches.append(f"total_time: YAML={yaml_t:.2e} vs preCICE={xml_t:.2e}")

        if mismatches:
            lines = "\n".join(f"⚠ {m}" for m in mismatches)
            lines += "\n\nThe preCICE XML defines the coupling time window."
            lines += "\nMismatched values may cause unexpected behavior."
            self._console.print()
            self._console.print(
                Panel(
                    lines,
                    title="YAML ↔ preCICE time mismatch",
                    border_style="bold yellow",
                    expand=False,
                )
            )
            self._console.print()

    @staticmethod
    def _is_precice_peer_disconnect(exc: BaseException) -> bool:
        """Detect common preCICE socket EOF when the peer participant crashes."""
        msg = str(exc)
        patterns = (
            "Receiving data from another participant",
            "End of file [asio.misc:2]",
            "other participant exited with an error",
        )
        return any(p in msg for p in patterns)

    @staticmethod
    def _print_precice_disconnect_help(exc: BaseException) -> None:
        """Print a user-friendly message for preCICE peer disconnects."""
        import os

        console = Console()
        lines = (
            "Solid participant received EOF from preCICE socket.\n"
            "This usually means the fluid participant crashed or exited first.\n\n"
            "[bold]Next checks:[/bold]\n"
            "  1) Inspect the fluid participant log around the same timestamp\n"
            "  2) Check preCICE adapter messages on the fluid side\n"
            "  3) Verify both participants use matching preCICE XML and data names"
        )
        if os.environ.get("FEM_SHELL_DEBUG_TRACEBACK") == "1":
            lines += f"\n\nOriginal error: {exc}"
        console.print()
        console.print(
            Panel(
                lines,
                title="PRECICE COUPLING STOPPED (PEER DISCONNECTED)",
                border_style="bold red",
                expand=False,
            )
        )

    def _setup_mesh(self) -> MeshModel:
        """Load or generate the mesh based on configuration."""
        self._console.print("\n[bold cyan]\\[1/6] Setting up mesh...[/bold cyan]")

        # A restart builds the same undeformed mesh as the first run: the displacement of the checkpoint is measured from it.
        if self.config.mesh.source == MeshSource.FILE.value:
            mesh = self._load_mesh_from_file()
        else:
            mesh = self._generate_mesh()
        # S39: the coned structure, once, after generation and before every consumer.  Same helper and same
        # source (``bem.precone`` + ``bem.cone_structure``) as the BEM-FSI fluid participant
        # (``run_bem_fsi._build_mesh``); the hub is the rotor's rotation centre.  No-op for precone 0 / flag off.
        self._apply_cone(mesh)

        # Renumber mesh if configured
        if self.config.mesh.renumber:
            self._console.print(
                f"      Renumbering mesh (algorithm={self.config.mesh.renumber})..."
            )
            mesh.renumber_mesh(algorithm=self.config.mesh.renumber, verbose=True)

        # Create node sets from geometric criteria
        if self.config.mesh.node_sets:
            self._create_node_sets(mesh)

        # Write VTK if configured
        if self.config.mesh.output_file:
            mesh.write_mesh(self.config.mesh.output_file)
            self._console.print(f"      Written: {self.config.mesh.output_file}")

        self._export_mesh_parts(mesh)

        # Print mesh statistics
        self._print_mesh_statistics(mesh)

        # Mesh analysis for FSI coupling (RBF support-radius guidance)
        if self.config.coupling:
            self._log_mesh_analysis(mesh)

        return mesh

    def _structure_precone(self) -> float:
        """Precone [deg] of the structure: ``bem.precone`` unless ``bem.cone_structure`` is false, then 0."""
        bem = self.config.bem
        if bem is None:
            return 0.0
        params = (self.config.mesh.generator.params if self.config.mesh.generator else None) or {}
        cone_deg = structure_precone(
            {"precone": bem.precone, "cone_structure": bem.cone_structure}, params.get("precone")
        )
        check_cone_generator(cone_deg, self.config.mesh.generator.type if self.config.mesh.generator else None)
        return cone_deg

    def _apply_cone(self, mesh: MeshModel) -> None:
        cone_deg = self._structure_precone()
        if cone_deg == 0.0:
            return
        rotor = self.config.solver.rotor
        center = cone_pivot(self.config.bem.hub_radius, rotor.rotation_center if rotor is not None else None)
        cone_mesh(mesh, cone_deg, center)
        self._console.print(f"      Blade coned by bem.precone = {cone_deg:g} deg about {list(center)}")

    def _export_mesh_parts(self, mesh: MeshModel) -> None:
        """Export configured mesh parts into separate files."""
        export_cfg = self.config.mesh.export_parts
        if export_cfg is None or not export_cfg.enabled:
            return

        set_names = sorted(
            name
            for name in mesh.element_sets_names
            if name.startswith(RotorMesh.BLADE_PART_SET_PREFIX)
        )
        if not set_names:
            raise ValueError(
                "mesh.export_parts is enabled, but no rotor blade element sets were found. "
                "This option currently supports RotorMesh blade exports."
            )

        written_files = mesh.write_element_sets(
            export_cfg.output_dir,
            set_names,
            export_cfg.format,
        )
        self._console.print(
            f"      Written {len(written_files)} mesh parts to: {export_cfg.output_dir}"
        )

    def _print_mesh_statistics(self, mesh: MeshModel) -> None:
        """Print mesh topology and element size statistics."""
        from collections import Counter
        from itertools import combinations

        # --- Topology overview ---
        topo = Table(
            title="Mesh Topology",
            title_style="bold cyan",
            show_lines=False,
            pad_edge=True,
            expand=False,
        )
        topo.add_column("Property", style="bold")
        topo.add_column("Value", justify="right")
        topo.add_row("Nodes", f"{len(mesh.nodes):,}")
        topo.add_row("Elements", f"{len(mesh.elements):,}")
        topo.add_row("Node sets", ", ".join(mesh.node_sets.keys()) or "—")

        # Count element types
        type_counts = Counter(e.element_type.name for e in mesh.elements)
        for etype, cnt in sorted(type_counts.items()):
            topo.add_row(f"  {etype}", f"{cnt:,}")

        self._console.print()
        self._console.print(topo)

        # --- Element size statistics ---
        all_edge_lengths = []
        elem_max_sizes = []
        elem_min_sizes = []

        for elem in mesh.elements:
            coords = elem.node_coords
            n_corner = {3: 3, 4: 4, 6: 3, 8: 4, 9: 4, 16: 4, 10: 4, 20: 8}.get(
                len(coords), len(coords)
            )
            corners = coords[:n_corner]
            edges = []
            for i, j in combinations(range(n_corner), 2):
                edges.append(np.linalg.norm(corners[i] - corners[j]))
            if edges:
                all_edge_lengths.extend(edges)
                elem_max_sizes.append(max(edges))
                elem_min_sizes.append(min(edges))

        if not all_edge_lengths:
            return

        all_edge_lengths = np.array(all_edge_lengths)
        elem_max_sizes = np.array(elem_max_sizes)
        elem_min_sizes = np.array(elem_min_sizes)

        stats = Table(
            title="Element Size Statistics",
            title_style="bold cyan",
            show_lines=False,
            pad_edge=True,
            expand=False,
        )
        stats.add_column("Metric", style="bold")
        stats.add_column("Min", justify="right")
        stats.add_column("Mean", justify="right")
        stats.add_column("Max", justify="right")

        stats.add_row(
            "Edge length [m]",
            f"{all_edge_lengths.min():.4f}",
            f"{all_edge_lengths.mean():.4f}",
            f"{all_edge_lengths.max():.4f}",
        )
        stats.add_row(
            "Element max edge [m]",
            f"{elem_max_sizes.min():.4f}",
            f"{elem_max_sizes.mean():.4f}",
            f"{elem_max_sizes.max():.4f}",
        )
        stats.add_row(
            "Element min edge [m]",
            f"{elem_min_sizes.min():.4f}",
            f"{elem_min_sizes.mean():.4f}",
            f"{elem_min_sizes.max():.4f}",
        )

        # Aspect ratio (max_edge / min_edge per element)
        with np.errstate(divide="ignore", invalid="ignore"):
            aspect = np.where(elem_min_sizes > 0, elem_max_sizes / elem_min_sizes, 0.0)
        if aspect.any():
            stats.add_row(
                "Aspect ratio",
                f"{aspect[aspect > 0].min():.2f}" if (aspect > 0).any() else "—",
                f"{aspect[aspect > 0].mean():.2f}" if (aspect > 0).any() else "—",
                f"{aspect.max():.2f}",
            )

        # Bounding box
        all_coords = np.array([n.coords for n in mesh.nodes])
        bb_min = all_coords.min(axis=0)
        bb_max = all_coords.max(axis=0)
        bb_size = bb_max - bb_min

        stats.add_section()
        stats.add_row(
            "Bounding box [m]",
            f"({bb_min[0]:.3f}, {bb_min[1]:.3f}, {bb_min[2]:.3f})",
            "",
            f"({bb_max[0]:.3f}, {bb_max[1]:.3f}, {bb_max[2]:.3f})",
        )
        stats.add_row(
            "Domain size [m]",
            "",
            "",
            f"({bb_size[0]:.3f}, {bb_size[1]:.3f}, {bb_size[2]:.3f})",
        )

        self._console.print(stats)

    def _load_mesh_from_file(self) -> MeshModel:
        """Load mesh from H5 or pickle file."""
        file_config = self.config.mesh.file
        if file_config is None:
            raise ValueError("Mesh file configuration is missing")

        file_path = Path(file_config.path)

        if not file_path.exists():
            raise FileNotFoundError(f"Mesh file not found: {file_path}")

        self._console.print(f"      Loading mesh from: {file_path}")
        return MeshModel.load(str(file_path), format=file_config.format)

    def _rehydrate_composite_generator(self) -> None:
        """Rebuild generator metadata needed for composite-property extraction."""
        if self._mesh_generator is not None or not self._uses_generator_composite_materials:
            return

        gen_config = self.config.mesh.generator
        if gen_config is None:
            return

        params = gen_config.params
        reject_excel_file(params)

        if gen_config.type == MeshGeneratorType.GMSH_BLADE.value:
            generator = self._gmsh_blade_generator(params)
        elif gen_config.type == MeshGeneratorType.ROTOR.value:
            yaml_file = params.get("yaml_file")
            airfoil_dir = params.get("airfoil_dir")
            hub_diameter = params.get("hub_diameter")
            rotor_diameter = params.get("rotor_diameter")

            if yaml_file and self.config_path and not Path(yaml_file).is_absolute():
                yaml_file = str(self.config_path.parent / yaml_file)
            if airfoil_dir and self.config_path and not Path(airfoil_dir).is_absolute():
                airfoil_dir = str(self.config_path.parent / airfoil_dir)

            generator = RotorMesh(
                yaml_file=yaml_file,
                **({"airfoil_dir": airfoil_dir} if airfoil_dir else {}),
                n_blades=params.get("n_blades", 3),
                hub_radius=params.get("hub_radius"),
                hub_diameter=hub_diameter,
                rotor_diameter=rotor_diameter,
                **{k: params[k] for k in _ROTOR_MESH_FORWARD_KEYS if k in params},
            )
        else:
            yaml_file = params.get("yaml_file")
            airfoil_dir = params.get("airfoil_dir")
            hub_diameter = params.get("hub_diameter")
            rotor_diameter = params.get("rotor_diameter")

            if yaml_file and self.config_path and not Path(yaml_file).is_absolute():
                yaml_file = str(self.config_path.parent / yaml_file)
            if airfoil_dir and self.config_path and not Path(airfoil_dir).is_absolute():
                airfoil_dir = str(self.config_path.parent / airfoil_dir)

            generator = BladeMesh(
                yaml_file=yaml_file,
                **({"airfoil_dir": airfoil_dir} if airfoil_dir else {}),
                skin_reference=_blade_skin_reference(params),
                **{k: params[k] for k in _BLADE_MESH_FORWARD_KEYS if k in params},
            )

        self._console.print("      Rehydrating composite metadata from generator...")
        generator.generate(renumber=None, verbose=False)
        self._mesh_generator = generator

    def _gmsh_blade_generator(self, params: Dict[str, Any]) -> GmshBladeMesh:
        yaml_file = params.get("yaml_file")
        if yaml_file and self.config_path and not Path(yaml_file).is_absolute():
            yaml_file = str(self.config_path.parent / yaml_file)
        from aeroelast.core.mesh.gmsh_blade import gmsh_blade_from_config  # noqa: PLC0415

        # the sizing must be stated (rule 9): no silent element_size=0.25 any more (odd/tasks/l3-v2-closure.md L38)
        return gmsh_blade_from_config(yaml_file, params, default_skin=_blade_skin_reference(params))

    def _generate_mesh(self) -> MeshModel:
        """Generate mesh using the configured generator."""
        gen_config = self.config.mesh.generator
        if gen_config is None:
            raise ValueError("Mesh generator configuration is missing")

        gen_type = gen_config.type
        params = gen_config.params
        reject_excel_file(params)

        self._console.print(f"      Generating mesh with: [bold]{gen_type}[/bold]")

        if gen_type == MeshGeneratorType.SQUARE.value:
            mesh = SquareShapeMesh(
                width=params["width"],
                height=params["height"],
                nx=params["nx"],
                ny=params["ny"],
                quadratic=params.get("quadratic", False),
                triangular=params.get("triangular", False),
            ).generate()

        elif gen_type == MeshGeneratorType.BOX.value:
            mesh = BoxSurfaceMesh(
                center=tuple(params["center"]),
                dims=tuple(params["dims"]),
                nx=params["nx"],
                ny=params["ny"],
                nz=params["nz"],
                quadratic=params.get("quadratic", False),
                triangular=params.get("triangular", False),
            ).generate()

        elif gen_type == MeshGeneratorType.MULTIFLAP.value:
            mesh = MultiFlapMesh(
                n_flaps=params["n_flaps"],
                flap_width=params["flap_width"],
                flap_height=params["flap_height"],
                x_spacing=params["x_spacing"],
                base_height=params.get("base_height", 0.05),
                nx_flap=params.get("nx_flap", 4),
                ny_flap=params.get("ny_flap", 20),
                nx_base_segment=params.get("nx_base_segment", 10),
                ny_base=params.get("ny_base", 2),
                quadratic=params.get("quadratic", False),
            ).generate()

        elif gen_type == MeshGeneratorType.ROTOR.value:
            yaml_file = params.get("yaml_file")
            airfoil_dir = params.get("airfoil_dir")
            hub_diameter = params.get("hub_diameter")
            rotor_diameter = params.get("rotor_diameter")

            if yaml_file and self.config_path and not Path(yaml_file).is_absolute():
                yaml_file = str(self.config_path.parent / yaml_file)
            if airfoil_dir and self.config_path and not Path(airfoil_dir).is_absolute():
                airfoil_dir = str(self.config_path.parent / airfoil_dir)

            generator = RotorMesh(
                yaml_file=yaml_file,
                **({"airfoil_dir": airfoil_dir} if airfoil_dir else {}),
                n_blades=params.get("n_blades", 3),
                hub_radius=params.get("hub_radius"),
                hub_diameter=hub_diameter,
                rotor_diameter=rotor_diameter,
                **{k: params[k] for k in _ROTOR_MESH_FORWARD_KEYS if k in params},
            )
            mesh = generator.generate(renumber="rcm")
            self._mesh_generator = generator

        elif gen_type == MeshGeneratorType.GMSH_BLADE.value:
            generator = self._gmsh_blade_generator(params)
            mesh = generator.generate(renumber=None)
            self._mesh_generator = generator

        elif gen_type == MeshGeneratorType.BLADE.value:
            # Single blade mesh from a windIO 2.x YAML
            yaml_file = params.get("yaml_file")
            airfoil_dir = params.get("airfoil_dir")

            if yaml_file and self.config_path and not Path(yaml_file).is_absolute():
                yaml_file = str(self.config_path.parent / yaml_file)
            if airfoil_dir and self.config_path and not Path(airfoil_dir).is_absolute():
                airfoil_dir = str(self.config_path.parent / airfoil_dir)

            generator = BladeMesh(
                yaml_file=yaml_file,
                **({"airfoil_dir": airfoil_dir} if airfoil_dir else {}),
                skin_reference=_blade_skin_reference(params),
                **{k: params[k] for k in _BLADE_MESH_FORWARD_KEYS if k in params},
            )
            mesh = generator.generate(renumber=None)
            self._mesh_generator = generator

        else:
            raise ValueError(f"Unknown mesh generator type: {gen_type}")

        return mesh

    def _create_node_sets(self, mesh: MeshModel) -> None:
        """Create node sets from geometric criteria defined in configuration."""
        for ns_cfg in self.config.mesh.node_sets:
            if ns_cfg.name in mesh.node_sets:
                self._console.print(
                    f"      Node set [bold]'{ns_cfg.name}'[/bold]: already exists "
                    f"({mesh.node_sets[ns_cfg.name].node_count} nodes), skipping"
                )
                continue
            kwargs = ns_cfg.params or {}
            nset = mesh.create_node_set_by_geometry(
                name=ns_cfg.name,
                criteria_type=ns_cfg.criteria_type,
                on_surface=ns_cfg.on_surface,
                **kwargs,
            )
            self._console.print(
                f"      Node set [bold]'{ns_cfg.name}'[/bold]: {nset.node_count} nodes "
                f"(criteria={ns_cfg.criteria_type}, on_surface={ns_cfg.on_surface})"
            )

    def _log_mesh_analysis(self, mesh: MeshModel) -> None:
        """Log mesh size statistics and RBF support-radius guidance."""
        from itertools import combinations

        # Edge lengths for RBF radius estimation
        edge_lengths = []
        for elem in mesh.elements:
            coords = np.array([n.coords for n in elem.nodes])
            for i, j in combinations(range(len(coords)), 2):
                edge_lengths.append(np.linalg.norm(coords[i] - coords[j]))
        edge_lengths = np.array(edge_lengths)

        tbl = Table(
            title="RBF Support-Radius Guidance",
            title_style="bold cyan",
            show_lines=False,
            pad_edge=True,
            expand=False,
        )
        tbl.add_column("Metric", style="bold")
        tbl.add_column("Value", justify="right")

        tbl.add_row("Edge length min", f"{edge_lengths.min():.6f} m")
        tbl.add_row("Edge length max", f"{edge_lengths.max():.6f} m")
        tbl.add_row("Edge length mean", f"{edge_lengths.mean():.6f} m")
        tbl.add_row("Edge length median", f"{np.median(edge_lengths):.6f} m")

        # Coupling surface nearest-neighbor spacing
        if self.config.coupling and self.config.coupling.boundaries:
            for boundary_name in self.config.coupling.boundaries:
                ns = mesh.node_sets.get(boundary_name)
                if ns is None or ns.node_count == 0:
                    self._console.print(
                        f"      [yellow]⚠[/yellow] Coupling surface "
                        f"'{boundary_name}' not found for spacing analysis"
                    )
                    continue

                from scipy.spatial import cKDTree

                surface_coords = np.array([mesh.nodes[nid].coords for nid in ns.node_ids])
                tree = cKDTree(surface_coords)
                dists, _ = tree.query(surface_coords, k=2)
                nn_dists = dists[:, 1]

                tbl.add_section()
                tbl.add_row(f"Surface '{boundary_name}'", "")
                tbl.add_row("  Nodes", f"{ns.node_count:,}")
                tbl.add_row("  NN spacing min", f"{nn_dists.min():.6f} m")
                tbl.add_row("  NN spacing max", f"{nn_dists.max():.6f} m")
                tbl.add_row("  NN spacing mean", f"{nn_dists.mean():.6f} m")
                tbl.add_row(
                    "  Recommended radius (4×mean)",
                    f"[bold green]{nn_dists.mean() * 4:.6f} m[/bold green]",
                )
                tbl.add_row(
                    "  Conservative (3×max)",
                    f"[green]{nn_dists.max() * 3:.6f} m[/green]",
                )

                bb_min = surface_coords.min(axis=0)
                bb_max = surface_coords.max(axis=0)
                tbl.add_row(
                    "  Bounding box min",
                    f"({bb_min[0]:.4f}, {bb_min[1]:.4f}, {bb_min[2]:.4f})",
                )
                tbl.add_row(
                    "  Bounding box max",
                    f"({bb_max[0]:.4f}, {bb_max[1]:.4f}, {bb_max[2]:.4f})",
                )

        self._console.print()
        self._console.print(tbl)

        # Validate RBF support-radius from preCICE XML against mesh spacing
        self._validate_rbf_radius(mesh)

    def _validate_rbf_radius(self, mesh: MeshModel) -> None:
        """Compare preCICE RBF support-radius against coupling surface spacing."""
        if not self._precice_info or not self._precice_info.rbf_mappings:
            return
        if not self.config.coupling or not self.config.coupling.boundaries:
            return

        # Compute nearest-neighbor spacing on coupling surfaces
        from scipy.spatial import cKDTree

        boundary_spacings = {}
        for boundary_name in self.config.coupling.boundaries:
            ns = mesh.node_sets.get(boundary_name)
            if ns is None or ns.node_count < 2:
                continue
            coords = np.array([mesh.nodes[nid].coords for nid in ns.node_ids])
            tree = cKDTree(coords)
            dists, _ = tree.query(coords, k=2)
            nn_dists = dists[:, 1]
            boundary_spacings[boundary_name] = {
                "mean": float(nn_dists.mean()),
                "max": float(nn_dists.max()),
            }

        if not boundary_spacings:
            return

        # Use the first boundary for comparison (primary coupling surface)
        spacing = next(iter(boundary_spacings.values()))
        recommended_min = spacing["mean"] * 4
        recommended_max = spacing["max"] * 3

        # Check each RBF mapping
        warnings = []
        for rbf in self._precice_info.rbf_mappings:
            sr = rbf.support_radius
            label = f"{rbf.direction} {rbf.from_mesh}→{rbf.to_mesh}"

            if sr < spacing["max"]:
                warnings.append(
                    f"  ✗ {label}: support-radius={sr:.6f} < max_spacing={spacing['max']:.6f}\n"
                    f"    Too small — some nodes will have no neighbors in the support region.\n"
                    f"    Recommended: {recommended_min:.6f} (4×mean) or {recommended_max:.6f} (3×max)"
                )
            elif sr < recommended_max * 0.5:
                warnings.append(
                    f"  ⚠ {label}: support-radius={sr:.6f} may be marginal\n"
                    f"    Recommended: {recommended_min:.6f} (4×mean) or {recommended_max:.6f} (3×max)"
                )
            elif sr > spacing["mean"] * 10:
                warnings.append(
                    f"  ⚠ {label}: support-radius={sr:.6f} >> mean_spacing={spacing['mean']:.6f}\n"
                    f"    Very large radius — may cause expensive RBF evaluations and smoothing.\n"
                    f"    Recommended: {recommended_min:.6f} (4×mean) or {recommended_max:.6f} (3×max)"
                )

        if warnings:
            warn_text = "\n".join(warnings)
            self._console.print()
            self._console.print(
                Panel(
                    warn_text,
                    title="RBF support-radius may not be optimal",
                    border_style="bold yellow",
                    expand=False,
                )
            )
        else:
            for rbf in self._precice_info.rbf_mappings:
                self._console.print(
                    f"      [green]✓[/green] RBF {rbf.direction} "
                    f"{rbf.from_mesh}→{rbf.to_mesh}: "
                    f"support-radius={rbf.support_radius:.6f} OK"
                )

    def _create_material(self):
        """Create material from configuration.

        For blade/rotor generators without explicit material section,
        extracts composite properties from the blade YAML sections.
        """
        self._console.print("\n[bold cyan]\\[2/6] Creating material...[/bold cyan]")

        # Reset cached blade properties before resolving current material mode.
        # This prevents stale composite properties from a previous run/export
        # from overriding an explicit material section in the current YAML.
        self._blade_properties = None

        # Check if blade/rotor generator provides composite properties
        if self._uses_generator_composite_materials:
            self._blade_properties = self._extract_blade_properties()
            self._console.print(
                f"      Composite properties from blade YAML: "
                f"[bold]{len(self._blade_properties)}[/bold] element sets"
            )
            return None

        mat_config = self.config.material
        if mat_config is None:
            raise ValueError(
                "Material configuration is required unless using BladeMesh or RotorMesh generator."
            )

        if mat_config.type == MaterialType.ISOTROPIC.value:
            if mat_config.E is None or mat_config.nu is None or mat_config.rho is None:
                raise ValueError("Isotropic material requires E, nu, and rho")
            e_val = float(mat_config.E) if not isinstance(mat_config.E, list) else mat_config.E[0]
            nu_val = (
                float(mat_config.nu) if not isinstance(mat_config.nu, list) else mat_config.nu[0]
            )
            material = IsotropicMaterial(
                name=mat_config.name,
                E=e_val,
                nu=nu_val,
                rho=float(mat_config.rho),
            )
        else:
            if (
                mat_config.E is None
                or mat_config.G is None
                or mat_config.nu is None
                or mat_config.rho is None
            ):
                raise ValueError("Orthotropic material requires E, G, nu, and rho")
            # Build proper 3-tuples for orthotropic material
            e_list = mat_config.E if isinstance(mat_config.E, list) else [mat_config.E] * 3
            g_list = (
                mat_config.G
                if len(mat_config.G) >= 3
                else mat_config.G + [mat_config.G[0]] * (3 - len(mat_config.G))
            )
            nu_list = mat_config.nu if isinstance(mat_config.nu, list) else [mat_config.nu] * 3
            material = OrthotropicMaterial(
                name=mat_config.name,
                E=(float(e_list[0]), float(e_list[1]), float(e_list[2])),
                G=(float(g_list[0]), float(g_list[1]), float(g_list[2])),
                nu=(float(nu_list[0]), float(nu_list[1]), float(nu_list[2])),
                rho=float(mat_config.rho),
            )

        self._console.print(f"      Material: [bold]{material.name}[/bold]")
        self._console.print(f"      Type: {mat_config.type}")
        if mat_config.type == MaterialType.ISOTROPIC.value:
            self._console.print(f"      E={mat_config.E}, nu={mat_config.nu}, rho={mat_config.rho}")

        return material

    def _extract_blade_properties(self) -> dict:
        """Extract per-element-set composite properties from blade YAML.

        Delegates to ``build_rust_properties()`` — returns Rust-native
        ``_aeroelast.Laminate`` / isotropic dict directly, with no
        intermediate Python ``Laminate``/``Ply``/``CompositeShellProperty``.

        Returns
        -------
        dict[str, _aeroelast.Laminate | dict]
            Mapping of element-set name to Rust property, ready for
            ``PyMeshAssembler.from_model()``.
        """
        from ...models.blade.model import build_rust_properties  # noqa: PLC0415

        self._rehydrate_composite_generator()
        if self._mesh_generator is None:
            raise RuntimeError("Composite generator metadata is not available.")

        numad_data = self._mesh_generator.numad_mesh_data
        return self._expand_rotor_blade_properties(build_rust_properties(numad_data))

    def _expand_rotor_blade_properties(self, properties: dict[str, Any]) -> dict[str, Any]:
        """Map base-blade composite properties onto RotorMesh blade-suffixed sets.

        ``build_rust_properties()`` returns section properties keyed by the
        base blade element-set names produced by ``BladeMesh``. ``RotorMesh``
        duplicates those sets as ``<set_name>_blade_N`` for each blade, so the
        structural assembler needs the property map expanded to those concrete
        set names.
        """
        gen_config = self.config.mesh.generator
        if (
            self.mesh is None
            or gen_config is None
            or gen_config.type != MeshGeneratorType.ROTOR.value
        ):
            return properties

        expanded: dict[str, Any] = {}
        for mesh_set_name in self.mesh.element_sets_names:
            if mesh_set_name in properties:
                expanded[mesh_set_name] = properties[mesh_set_name]
                continue

            base_name, sep, _blade_suffix = mesh_set_name.rpartition("_blade_")
            if sep and base_name in properties:
                expanded[mesh_set_name] = properties[base_name]

        return expanded or properties

    def _build_model_config(self) -> Dict[str, Any]:
        """Build the model configuration dictionary for the solver."""
        self._console.print("\n[bold cyan]\\[3/6] Building model configuration...[/bold cyan]")

        elem_family = ElemFamily.SHELL  # the only family a case can have (ElementConfig refuses the others)

        # Base configuration
        model_config: Dict[str, Any] = {
            "solver": {
                "total_time": self.config.solver.total_time,
                "time_step": self.config.solver.time_step,
                "use_critical_dt": self.config.solver.use_critical_dt,
                "safety_factor": self.config.solver.safety_factor,
                "solver_type": self.config.solver.solver_type,
                "debug_interface": self.config.solver.debug_interface,
                "num_modes": self.config.solver.num_modes,
                # NonlinearStatic load stepping: None (key absent in the case) keeps the solver's default
                "atol": self.config.solver.atol,
                "rtol": self.config.solver.rtol,
                "stol": self.config.solver.stol,
                "max_it": self.config.solver.max_it,
                "continuation": self.config.solver.continuation,
                "continuation_steps": self.config.solver.continuation_steps,
                "continuation_max_steps": self.config.solver.continuation_max_steps,
                "diagnostics": self.config.solver.diagnostics,
                "diagnostics_every": self.config.solver.diagnostics_every,
            },
            "elements": {
                "element_family": elem_family,
            },
        }

        # Use composite properties from blade YAML when available,
        # otherwise use the single material
        if self._blade_properties is not None:
            model_config["elements"]["properties"] = self._blade_properties
        else:
            model_config["elements"]["material"] = self._material

        # Forward span_direction for composite fibre orientation correction
        span_dir = getattr(self.config.elements, "span_direction", None)
        if span_dir is None and self._blade_properties is not None:
            logger.warning(
                "[runner] composite blade properties without elements.span_direction: "
                "fibres follow quad edge 0->1 (chordwise on BladeMesh); using (0, 0, 1)"
            )
            span_dir = (0.0, 0.0, 1.0)
        if span_dir is not None:
            cone_deg = self._structure_precone()
            if cone_deg != 0.0:  # S39: fibres follow the coned span, from the same rotation as the mesh
                span_dir = cone_directions(cone_deg, span_dir)[0]
            model_config["elements"]["span_direction"] = tuple(float(v) for v in span_dir)

        # Add thickness for shell elements
        if self.config.elements.thickness:
            model_config["elements"]["thickness"] = self.config.elements.thickness

        # Rotor stress-recovery cadence; absent keeps the solver default (1)
        if self.config.solver.stress_output_interval is not None:
            model_config["solver"]["stress_output_interval"] = (
                self.config.solver.stress_output_interval
            )

        # Add Newmark parameters (average acceleration defaults — unconditionally stable)
        if self.config.solver.newmark:
            model_config["solver"]["beta"] = self.config.solver.newmark.beta
            model_config["solver"]["gamma"] = self.config.solver.newmark.gamma
        else:
            model_config["solver"]["beta"] = 0.25
            model_config["solver"]["gamma"] = 0.5

        # Add damping parameters
        if self.config.solver.damping:
            cfg = self.config.solver.damping
            damping_dict = {
                "enabled": cfg.enabled,
                "eta_m": cfg.eta_m,
                "eta_k": cfg.eta_k,
                "zeta": cfg.zeta,
                "zeta_1": cfg.zeta_1,
                "zeta_2": cfg.zeta_2,
                "mode_i": cfg.mode_i,
                "mode_j": cfg.mode_j,
                "num_modes": cfg.num_modes,
            }
            model_config["solver"]["damping"] = damping_dict
            # Keep flat keys for backward compatibility with solvers that
            # still read eta_m / eta_k directly from solver_params
            if cfg.eta_m is not None:
                model_config["solver"]["eta_m"] = cfg.eta_m
            if cfg.eta_k is not None:
                model_config["solver"]["eta_k"] = cfg.eta_k

        # Add coupling configuration for FSI
        if self.config.coupling:
            model_config["solver"]["coupling"] = {
                "participant": self.config.coupling.participant,
                "config_file": self.config.coupling.config_file,
                "coupling_mesh": self.config.coupling.coupling_mesh,
                "write_data": self.config.coupling.write_data,
                "read_data": self.config.coupling.read_data,
            }
            model_config["solver"]["coupling_boundaries"] = self.config.coupling.boundaries

            # Add force limiting parameters if specified
            if self.config.coupling.force_max_cap is not None:
                model_config["solver"]["force_max_cap"] = self.config.coupling.force_max_cap
            if self.config.coupling.force_ramp_time is not None:
                model_config["solver"]["force_ramp_time"] = self.config.coupling.force_ramp_time

        # Add output configuration
        if self.config.output:
            model_config["solver"]["output_folder"] = self.config.output.folder
            model_config["solver"]["write_interval"] = self.config.output.write_interval
            model_config["solver"]["start_from"] = self.config.output.start_from
            model_config["solver"]["start_time"] = self.config.output.start_time
            model_config["solver"]["save_deformed_mesh"] = self.config.output.save_deformed_mesh
            model_config["solver"]["deformed_mesh_scale"] = self.config.output.deformed_mesh_scale
            model_config["solver"]["write_initial_state"] = self.config.output.write_initial_state

        # Add rotor configuration (for LinearDynamicFSIRotor)
        if self.config.solver.rotor:
            rotor = self.config.solver.rotor.to_dict()
            generator = self.config.mesh.generator
            if rotor.get("n_blades") is None and generator and generator.type == MeshGeneratorType.ROTOR.value:
                rotor["n_blades"] = 1  # the mesh holds every blade: its loads are already those of the rotor
            model_config["solver"]["rotor"] = rotor

        # Forward postprocess performance parameters to solver
        if self.config.postprocess:
            perf = {}
            if self.config.postprocess.fluid_density is not None:
                perf["fluid_density"] = self.config.postprocess.fluid_density
            if self.config.postprocess.flow_velocity is not None:
                perf["flow_velocity"] = self.config.postprocess.flow_velocity
            if perf:
                model_config["solver"]["performance"] = perf

        # Forward BEM configuration (for BEMStandalone solver)
        if self.config.bem:
            model_config["bem"] = self.config.bem.as_given()
            cone_deg = self._structure_precone()
            if cone_deg != 0.0:  # the load normal turns with the coned mesh, like the span above
                normal = cone_directions(cone_deg, normal=self.config.bem.normal_direction)[1]
                model_config["bem"]["normal_direction"] = [float(v) for v in normal]

        # Forward blade file path for BEM / aero loading
        if self.config.mesh.generator and self.config.mesh.generator.params:
            params = self.config.mesh.generator.params
            blade_file = params.get("yaml_file")
            if blade_file and self.config_path and not Path(blade_file).is_absolute():
                blade_file = str(self.config_path.parent / blade_file)
            if blade_file:
                model_config["blade_file"] = blade_file

        self._console.print(f"      Solver type: [bold]{self.config.solver.type}[/bold]")
        self._console.print(f"      Element family: [bold]{self.config.elements.family}[/bold]")

        return model_config

    def _create_solver(self, model_config: Dict[str, Any]):
        """Create the appropriate solver based on configuration."""
        self._console.print("\n[bold cyan]\\[4/6] Creating solver...[/bold cyan]")

        if self.mesh is None:
            raise RuntimeError("Mesh must be loaded before creating solver")

        solver_type = self.config.solver.type

        if solver_type == SolverType.LINEAR_STATIC.value:
            from ..elasticity import StaticLinearSolver

            solver = StaticLinearSolver(self.mesh, model_config)

        elif solver_type == SolverType.NONLINEAR_STATIC.value:
            from ..elasticity import StaticNonlinearSolver

            solver = StaticNonlinearSolver(self.mesh, model_config)

        elif solver_type == SolverType.LINEAR_DYNAMIC.value:
            from ..elasticity import DynamicNewmarkSolver

            solver = DynamicNewmarkSolver(self.mesh, model_config)

        elif solver_type == SolverType.LINEAR_DYNAMIC_FSI.value:
            from . import LinearDynamicFSISolver

            solver = LinearDynamicFSISolver(self.mesh, model_config)

        elif solver_type == SolverType.LINEAR_DYNAMIC_FSI_ROTOR.value:
            # Legacy name — currently maps to corotational solver
            from .rotor import LinearDynamicFSIRotorSolver

            solver = LinearDynamicFSIRotorSolver(self.mesh, model_config)

        elif solver_type == SolverType.LINEAR_DYNAMIC_FSI_ROTOR_COROTATIONAL.value:
            from .rotor import LinearDynamicFSIRotorCorotationalSolver

            solver = LinearDynamicFSIRotorCorotationalSolver(self.mesh, model_config)

        elif solver_type == SolverType.STRESS_STIFFENED_DYNAMIC_FSI.value:
            from .stress_stiffened_dynamic import StressStiffenedFSISolver

            solver = StressStiffenedFSISolver(self.mesh, model_config)

        elif solver_type == SolverType.MODAL.value:
            from ..modal import ModalSolver

            solver = ModalSolver(self.mesh, model_config)

        elif solver_type == SolverType.BEM_STANDALONE.value:
            from ..bem.standalone import BEMStandaloneSolver

            require_wind_speed(model_config.get("bem", {}).get("wind_speed"))

            solver = BEMStandaloneSolver(self.mesh, model_config)

        else:
            raise ValueError(f"Unknown solver type: {solver_type}")

        self._console.print(f"      Created: [bold]{solver_type}[/bold]")
        return solver

    def _apply_boundary_conditions(self) -> None:
        """Apply boundary conditions to the solver."""
        from ...core.bc import BodyForce, DirichletCondition, NodalLoad

        self._console.print("\n[bold cyan]\\[5/6] Applying boundary conditions...[/bold cyan]")

        if self.solver is None or self.mesh is None:
            raise RuntimeError("Solver and mesh must be initialized before applying BCs")

        # Apply Dirichlet conditions
        dirichlet_conditions = []
        for bc_config in self.config.boundary_conditions.dirichlet:
            try:
                if bc_config.components is None:
                    dofs = self.solver.get_dofs_by_nodeset_name(bc_config.nodeset)
                else:
                    dofs = self.solver.get_dofs_by_nodeset_name(bc_config.nodeset, components=bc_config.components)
            except KeyError:
                raise ValueError(
                    f"Node set '{bc_config.nodeset}' not found in mesh. "
                    f"Available: {list(self.mesh.node_sets.keys())}"
                )
            condition = DirichletCondition(dofs, bc_config.value)
            try:
                self.solver.add_dirichlet_conditions([condition])
            except ValueError as exc:
                raise ValueError(f"boundary_conditions.dirichlet, node set '{bc_config.nodeset}': {exc}") from exc
            dirichlet_conditions.append(condition)
            which = "" if bc_config.components is None else f", components {list(bc_config.components)}"
            self._console.print(
                f"      Dirichlet BC: [bold]'{bc_config.nodeset}'[/bold] = {bc_config.value} ({len(dofs)} DOFs{which})"
            )

        extra = self._fix_rotation_about_the_normal()
        if extra is not None:
            self.solver.add_dirichlet_conditions([extra])
        self._refuse_rigid_motion()

        # Apply body forces
        body_forces = []
        for bf_config in self.config.boundary_conditions.body_forces:
            body_forces.append(BodyForce(bf_config.value))
            self._console.print(f"      Body force: {bf_config.value}")

        if body_forces:
            self.solver.add_body_forces(body_forces)

        # Apply nodal loads (concentrated forces)
        nodal_loads: list[NodalLoad] = []
        dofs_per_node = self.solver.domain.dofs_per_node
        for nl_config in self.config.loads.nodal:
            force_vec = nl_config.value  # full force vector [Fx, Fy, Fz, ...]

            if nl_config.nodeset is not None:
                # Distribute evenly across all nodes in the nodeset
                try:
                    node_ids = self.solver.get_nodeids_by_nodeset_name(nl_config.nodeset)
                except KeyError:
                    raise ValueError(
                        f"Node set '{nl_config.nodeset}' not found in mesh. "
                        f"Available: {list(self.mesh.node_sets.keys())}"
                    )
                n_nodes = len(node_ids)
                force_per_node = [f / n_nodes for f in force_vec]
                node_id_to_index = self.mesh.node_id_to_index
                for node_id in node_ids:
                    idx = node_id_to_index[node_id]
                    dofs = list(range(idx * dofs_per_node, idx * dofs_per_node + len(force_vec)))
                    nodal_loads.append(NodalLoad(dofs, force_per_node))
                self._console.print(
                    f"      Nodal load (nodeset [bold]'{nl_config.nodeset}'[/bold], "
                    f"{n_nodes} nodes): total={force_vec}, per_node={force_per_node}"
                )

            else:
                # Single node — full force applied
                node_id = nl_config.node
                node_id_to_index = self.mesh.node_id_to_index
                if node_id not in node_id_to_index:
                    raise ValueError(f"Node ID {node_id} not found in mesh.")
                idx = node_id_to_index[node_id]
                dofs = list(range(idx * dofs_per_node, idx * dofs_per_node + len(force_vec)))
                nodal_loads.append(NodalLoad(dofs, force_vec))
                self._console.print(
                    f"      Nodal load (node [bold]{node_id}[/bold]): force={force_vec}"
                )

        if nodal_loads:
            self.solver.add_nodal_loads(nodal_loads)

        self._console.print(f"      Total Dirichlet BCs: {len(dirichlet_conditions)}")
        self._console.print(f"      Total body forces: {len(body_forces)}")
        self._console.print(f"      Total nodal loads: {len(nodal_loads)}")

    def _constrained_dofs(self) -> np.ndarray:
        return np.array(sorted({dof for bc in self.solver.dirichlet_conditions for dof in bc.dofs}), dtype=np.int64)

    def _fix_rotation_about_the_normal(self) -> "Optional[DirichletCondition]":
        """The extra support of a flat quadrilateral shell whose supports leave the rotation about its normal free.

        These elements have no stiffness against two patterns of that rotation when all of them lie in one plane, so the
        stiffness matrix is singular.  Fixed at the supported nodes; the bending of the plate does not depend on it.
        """
        from ...core.bc import DirichletCondition

        fixed = self._constrained_dofs()
        partial = any(bc.components is not None for bc in self.config.boundary_conditions.dirichlet)
        if not partial or not fixed.size or self.solver.domain.dofs_per_node != 6:
            return None
        if not any(e.element_type == ElementType.quad for e in self.mesh.elements):
            return None
        coords = np.asarray(self.mesh.coords_array, dtype=float)
        _, sizes, axes = np.linalg.svd(coords - coords.mean(axis=0), full_matrices=False)
        if sizes[2] > 1e-9 * sizes[0]:
            return None  # not flat
        rotations = np.bincount(fixed[fixed % 6 >= 3] % 6, minlength=6)[3:] > 0
        axis = int(np.argmax(np.abs(axes[2])))
        if abs(axes[2][axis]) < 1.0 - 1e-9:
            if rotations.all():
                return None
            raise ValueError(
                "boundary_conditions: this flat shell is inclined to the global axes and its supports leave the rotation about "
                "its normal free, which these elements do not resist. Fix all the rotations of one node set (components 3, 4, 5)"
            )
        if rotations[axis]:
            return None
        nodes = np.unique(fixed // 6)
        self._console.print(
            f"      Flat shell: rotation about its normal (component {3 + axis}) fixed at the {len(nodes)} supported nodes"
        )
        return DirichletCondition((6 * nodes + 3 + axis).tolist(), 0.0)

    def _refuse_rigid_motion(self) -> None:
        """``ValueError`` when the supports of a static analysis let the structure move as a rigid body."""
        if self.config.solver.type not in (SolverType.LINEAR_STATIC.value, SolverType.NONLINEAR_STATIC.value):
            return
        fixed, dofs_per_node = self._constrained_dofs(), self.solver.domain.dofs_per_node
        coords = np.asarray(self.mesh.coords_array, dtype=float)
        coords = (coords - coords.mean(axis=0)) / np.ptp(coords, axis=0).max()
        n_nodes, plane = len(coords), dofs_per_node == 2
        motion = np.zeros((n_nodes, dofs_per_node, 3 if plane else 6))
        for axis in range(2 if plane else 3):
            motion[:, axis, axis] = 1.0
        for column, axis in enumerate((2,) if plane else (0, 1, 2)):
            spin = np.eye(3)[axis]
            motion[:, :3, (2 if plane else 3) + column] = np.cross(spin, coords)[:, :dofs_per_node]
            if not plane:
                motion[:, 3 + axis, 3 + column] = 1.0
        held = motion.reshape(n_nodes * dofs_per_node, -1)[fixed]
        if not fixed.size or np.linalg.matrix_rank(held, tol=1e-8 * np.sqrt(len(fixed))) < held.shape[1]:
            raise ValueError(
                "boundary_conditions.dirichlet: the supports let the structure move as a rigid body, so a static analysis has "
                "no unique answer. Fix more node sets or more components"
            )

    def _print_modal_results(self, result) -> None:
        """Print modal analysis results (frequencies and mode shapes)."""
        frequencies, mode_shapes = result
        n = len(frequencies)

        # Participation factors from solver (may be None if not computed)
        pf = self.solver.participation_factors
        has_pf = pf is not None and pf.shape[0] >= n

        table = Table(
            title="MODAL ANALYSIS RESULTS",
            title_style="bold cyan",
            show_lines=False,
            pad_edge=True,
        )

        table.add_column("Mode", justify="right", style="bold")
        table.add_column("Frequency [Hz]", justify="right")
        table.add_column("Period [s]", justify="right")
        table.add_column("ω [rad/s]", justify="right")

        if has_pf:
            n_dirs = pf.shape[1]
            all_labels = ["Ux%", "Uy%", "Uz%", "Rx%", "Ry%", "Rz%"]
            for lb in all_labels[:n_dirs]:
                table.add_column(lb, justify="right")
            table.add_column("Type", justify="right", style="bold green")

        for i in range(n):
            f = frequencies[i]
            omega = 2.0 * np.pi * f
            period = 1.0 / f if f > 0 else float("inf")
            row: list[str] = [
                str(i + 1),
                f"{f:.6f}",
                f"{period:.6f}",
                f"{omega:.4f}",
            ]

            if has_pf:
                n_trans = min(n_dirs, 3)
                trans_max = pf[i, :n_trans].max()
                rot_max = pf[i, n_trans:n_dirs].max() if n_dirs > 3 else 0.0
                rb_labels = ["Ux", "Uy", "Uz", "Rx", "Ry", "Rz"][:n_dirs]
                if trans_max < 1.0 and rot_max < 1.0:
                    mode_type = "Local"
                else:
                    dominant = int(np.argmax(pf[i, :n_dirs]))
                    mode_type = rb_labels[dominant]
                for d in range(n_dirs):
                    row.append(f"{pf[i, d]:.1f}")
                row.append(mode_type)

            table.add_row(*row)

        self._console.print()
        self._console.print(table)
        self._console.print()

        # Write results to CSV
        csv_path = self.working_dir / "modal_frequencies.csv"
        with open(csv_path, "w") as fh:
            csv_dir_names = ["Ux", "Uy", "Uz", "Rx", "Ry", "Rz"]
            header = "mode,frequency_hz,period_s,omega_rad_s"
            if has_pf:
                for d in range(pf.shape[1]):
                    lbl = csv_dir_names[d] if d < len(csv_dir_names) else f"dir{d}"
                    header += f",eff_mass_{lbl}_pct"
            fh.write(header + "\n")
            for i, f in enumerate(frequencies):
                omega = 2.0 * np.pi * f
                period = 1.0 / f if f > 0 else float("inf")
                row = f"{i + 1},{f:.8e},{period:.8e},{omega:.8e}"
                if has_pf:
                    for d in range(pf.shape[1]):
                        row += f",{pf[i, d]:.4f}"
                fh.write(row + "\n")

        # Write mode shapes
        np_path = self.working_dir / "modal_modes.npy"
        np.save(str(np_path), mode_shapes)

        # Write VTU files for ParaView visualization
        output_dir = self.working_dir / "modal_results"
        self.solver.write_modal_results(str(output_dir), frequencies, mode_shapes)

        out_tbl = Table(
            title="Output Files",
            title_style="bold cyan",
            show_lines=False,
            pad_edge=True,
            expand=False,
        )
        out_tbl.add_column("File", style="bold")
        out_tbl.add_column("Path", style="dim")
        out_tbl.add_row("Frequencies (CSV)", str(csv_path))
        out_tbl.add_row("Mode shapes (NPY)", str(np_path))
        out_tbl.add_row("Mode shapes (VTU)", str(output_dir) + "/")
        out_tbl.add_row("ParaView collection", str(output_dir / "modal_results.pvd"))
        self._console.print()
        self._console.print(out_tbl)

    def _print_bem_results(self, result: dict) -> None:
        """Print BEM standalone analysis results."""
        table = Table(
            title="BEM STANDALONE RESULTS",
            title_style="bold cyan",
            show_lines=False,
            pad_edge=True,
        )
        table.add_column("Quantity", style="bold")
        table.add_column("Value", justify="right")
        table.add_column("Unit", justify="left")

        table.add_row("Thrust", f"{result['thrust']:.2f}", "N")
        table.add_row("Torque", f"{result['torque']:.2f}", "N·m")
        table.add_row("Power", f"{result['power']:.2f}", "W")
        table.add_row("Force projection error", f"{result['force_error']:.2e}", "N")

        self._console.print()
        self._console.print(table)
        self._console.print()

    def _print_static_tip_results(self, result) -> None:
        """Extract tip-node displacements from the static solution and print + save to CSV."""
        import csv

        from rich.table import Table

        # --- find tip node (max Z coordinate) ---
        # mesh.nodes is a list of Node objects with .id, .x, .y, .z
        nodes = self.mesh.nodes
        tip_node = max(nodes, key=lambda n: n.z)
        tip_index = nodes.index(tip_node)  # sequential index in the list
        dof_per_node = self.solver.domain.dofs_per_node

        # --- extract u_full from solver ---
        # result is a PETSc.Vec; convert to numpy
        try:
            u_array = result.getArray()
        except AttributeError:
            # Already a numpy array (non-linear solver returns np.ndarray)
            u_array = np.asarray(result)

        base = tip_index * dof_per_node
        ux = float(u_array[base])
        uy = float(u_array[base + 1])
        uz = float(u_array[base + 2]) if dof_per_node > 2 else 0.0  # a plane element has no uz

        # --- print table ---
        table = Table(title="Tip Node Displacements", show_header=True, header_style="bold cyan")
        table.add_column("Node ID", justify="right")
        table.add_column("X [m]", justify="right")
        table.add_column("Y [m]", justify="right")
        table.add_column("Z [m]", justify="right")
        table.add_column("Ux [m]", justify="right")
        table.add_column("Uy [m]", justify="right")
        table.add_column("Uz [m]", justify="right")
        table.add_row(
            str(tip_node.id),
            f"{tip_node.x:.4f}",
            f"{tip_node.y:.4f}",
            f"{tip_node.z:.4f}",
            f"{ux:.6f}",
            f"{uy:.6f}",
            f"{uz:.6f}",
        )
        self._console.print()
        self._console.print(table)

        # --- save CSV ---
        csv_path = "static_tip_displacement.csv"
        with open(csv_path, "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["node_id", "x", "y", "z", "ux", "uy", "uz"])
            writer.writerow([tip_node.id, tip_node.x, tip_node.y, tip_node.z, ux, uy, uz])
        self._console.print(f"      Saved: {csv_path}")

        # --- save full results HDF5 (node coords + displacement vector) ---
        output_folder = self.config.output.folder if self.config.output else "results"
        h5_path = f"{output_folder}.h5"
        try:
            import h5py  # noqa: PLC0415

            coords = np.array([[n.x, n.y, n.z] for n in nodes], dtype=np.float64)
            with h5py.File(h5_path, "w") as hf:
                hf.attrs["format_version"] = "1.0"
                hf.attrs["solver"] = type(self.solver).__name__
                hf.attrs["n_dofs"] = int(len(u_array))
                hf.attrs["converged_reason"] = 1
                hf.attrs["iterations"] = 0
                hf.create_dataset("nodes", data=coords, compression="gzip")
                hf.create_dataset("displacements", data=u_array, compression="gzip")
            self._console.print(f"      Saved: {h5_path}")
        except Exception as _e:  # noqa: BLE001
            self._console.print(f"      [yellow]Warning:[/yellow] Could not save {h5_path}: {_e}")

    def _run_postprocessing(self) -> None:
        """Run post-processing if configured."""
        if not self.config.postprocess:
            return

        self._console.print("\n[bold cyan]\\[Post-processing][/bold cyan]")

        try:
            from ...postprocess.precice import FSIDataVisualizer

            if self.config.postprocess.watchpoint_file:
                visualizer = FSIDataVisualizer(self.config.postprocess.watchpoint_file)

                if self.config.postprocess.plots:
                    if "displacement" in self.config.postprocess.plots:
                        save_path = self.config.postprocess.plots["displacement"]
                        visualizer.plot_displacement(save_path=save_path)
                        self._console.print(f"      Saved: {save_path}")

                    if "force" in self.config.postprocess.plots:
                        save_path = self.config.postprocess.plots["force"]
                        visualizer.plot_force(save_path=save_path)
                        self._console.print(f"      Saved: {save_path}")

        except Exception as e:
            logger.warning("Post-processing failed: %s", e)
            self._console.print(f"      [yellow]Warning:[/yellow] Could not generate plots: {e}")

    # =========================================================================
    # Utility methods
    # =========================================================================

    def get_available_nodesets(self) -> list:
        """Get list of available node sets in the mesh.

        Returns
        -------
        list
            Names of available node sets.

        Raises
        ------
        RuntimeError
            If mesh has not been loaded yet.
        """
        if self.mesh is None:
            raise RuntimeError("Mesh not loaded. Call run() or _setup_mesh() first.")
        return list(self.mesh.node_sets.keys())

    def visualize(self) -> None:
        """Visualize the model mesh.

        This loads the mesh if needed and opens the interactive viewer.
        For blade/rotor generators, shows element data fields (thickness,
        stiffness, plies, etc.) and colors by element sets.
        """
        if self.mesh is None:
            self.mesh = self._setup_mesh()

        element_data = None
        if self._uses_generator_composite_materials:
            # Extract composite properties and build visualization fields
            if self._blade_properties is None:
                self._blade_properties = self._extract_blade_properties()
            from ...core.properties import build_element_data

            element_data = build_element_data(self._blade_properties, self.mesh)

        self.mesh.view(color_by_sets=True, element_data=element_data)

    def preview_config(self) -> str:
        """Get a preview of the configuration.

        Returns
        -------
        str
            Human-readable configuration summary.
        """
        return str(self.config)


def run_from_yaml(yaml_path: Union[str, Path], working_dir: Optional[str] = None) -> Any:
    """
    Convenience function to run FSI simulation from YAML file.

    Parameters
    ----------
    yaml_path : str or Path
        Path to the YAML configuration file.
    working_dir : str, optional
        Working directory for the simulation.

    Returns
    -------
    Any
        The solver instance after running.

    Examples
    --------
    >>> from aeroelast.solvers.fsi import run_from_yaml
    >>> solver = run_from_yaml("simulation.yaml")
    """
    runner = FSIRunner(yaml_path, working_dir)
    return runner.run()
