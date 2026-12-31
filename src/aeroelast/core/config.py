"""
FSI Simulation Configuration Module.

This module provides a YAML-based configuration system for FSI simulations,
allowing users to define complete simulations without writing Python code.

Example YAML configuration:
    mesh:
      source: "file"
      file:
        path: "mesh.h5"

    material:
      type: "isotropic"
      E: 4.0e6
      nu: 0.3
      rho: 3000.0

    solver:
      type: "LinearDynamicFSI"
      total_time: 5.0
      time_step: 0.001
"""

import difflib
import logging
import xml.etree.ElementTree as ET
from dataclasses import asdict, dataclass, field, fields
from enum import Enum
from pathlib import Path
from typing import Any, Dict, List, Optional, Union

import yaml

logger = logging.getLogger(__name__)

# =============================================================================
# preCICE Configuration Parser
# =============================================================================


@dataclass
class PreciceTimeConfig:
    """Time configuration extracted from preCICE config XML."""

    max_time: Optional[float] = None
    time_window_size: Optional[float] = None


@dataclass
class PreciceWatchpoint:
    """Watch-point configuration from preCICE config XML."""

    name: str
    mesh: str
    coordinate: str


@dataclass
class PreciceRBFMapping:
    """RBF mapping configuration from preCICE config XML."""

    direction: str  # "read" or "write"
    from_mesh: str
    to_mesh: str
    support_radius: float
    basis_function: str  # e.g. "compact-polynomial-c6"


@dataclass
class PreciceConfigInfo:
    """Information extracted from preCICE configuration XML.

    This class parses a preCICE XML configuration file and extracts:
    - Time parameters (max-time, time-window-size)
    - Watch-points for a specific participant
    - RBF mapping configurations (support-radius values)
    """

    time: PreciceTimeConfig
    watchpoints: List[PreciceWatchpoint]
    rbf_mappings: List[PreciceRBFMapping] = field(default_factory=list)
    participant: Optional[str] = None

    @classmethod
    def from_xml(
        cls, xml_path: Union[str, Path], participant: str = "Solid"
    ) -> "PreciceConfigInfo":
        """Parse preCICE configuration XML and extract relevant information.

        Parameters
        ----------
        xml_path : str or Path
            Path to the preCICE configuration XML file.
        participant : str
            Name of the participant to extract watch-points for.

        Returns
        -------
        PreciceConfigInfo
            Extracted configuration information.
        """
        xml_path = Path(xml_path)
        if not xml_path.exists():
            raise FileNotFoundError(f"preCICE config file not found: {xml_path}")

        # preCICE XML uses custom namespace prefixes (data:, mapping:, m2n:, etc.)
        # without declaring them, which causes standard XML parsers to fail.
        # We preprocess the file to remove namespace prefixes before parsing.
        with open(xml_path, "r") as f:
            xml_content = f.read()

        # Remove namespace prefixes from tags (e.g., data:vector -> data-vector)
        # Also handles nested prefixes like basis-function:compact-polynomial-c6
        import re

        # Replace namespace colons in tags with hyphens
        # Pattern matches tag names that contain colons
        xml_content = re.sub(r"<(/?)([\w-]+):([\w-]+)", r"<\1\2-\3", xml_content)
        # Run again for nested namespace prefixes (e.g., basis-function:compact-polynomial-c6)
        xml_content = re.sub(r"<(/?)([\w-]+):([\w-]+)", r"<\1\2-\3", xml_content)

        root = ET.fromstring(xml_content)

        # Extract time configuration from coupling-scheme
        # After preprocessing, coupling-scheme:parallel-implicit becomes coupling-scheme-parallel-implicit
        time_config = PreciceTimeConfig()
        for coupling_scheme in root.iter():
            if coupling_scheme.tag.startswith("coupling-scheme-"):
                # Find max-time
                max_time_elem = coupling_scheme.find("max-time")
                if max_time_elem is not None:
                    time_config.max_time = float(max_time_elem.get("value", 0))

                # Find time-window-size
                tw_elem = coupling_scheme.find("time-window-size")
                if tw_elem is not None:
                    time_config.time_window_size = float(tw_elem.get("value", 0))
                break

        # Extract watch-points for the specified participant
        watchpoints = []
        for part_elem in root.findall("participant"):
            if part_elem.get("name") == participant:
                for wp in part_elem.findall("watch-point"):
                    watchpoints.append(
                        PreciceWatchpoint(
                            name=wp.get("name", ""),
                            mesh=wp.get("mesh", ""),
                            coordinate=wp.get("coordinate", ""),
                        )
                    )
                break

        # Extract RBF mapping configurations
        rbf_mappings = []
        for elem in root.iter():
            if elem.tag.startswith("mapping-rbf"):
                direction = elem.get("direction", "")
                from_mesh = elem.get("from", "")
                to_mesh = elem.get("to", "")
                # Find basis-function child with support-radius
                for child in elem:
                    sr = child.get("support-radius")
                    if sr is not None:
                        # Tag like basis-function-compact-polynomial-c6
                        bf_name = child.tag.replace("basis-function-", "")
                        rbf_mappings.append(
                            PreciceRBFMapping(
                                direction=direction,
                                from_mesh=from_mesh,
                                to_mesh=to_mesh,
                                support_radius=float(sr),
                                basis_function=bf_name,
                            )
                        )

        return cls(
            time=time_config,
            watchpoints=watchpoints,
            rbf_mappings=rbf_mappings,
            participant=participant,
        )

    def get_watchpoint_files(self) -> List[str]:
        """Generate list of watchpoint output file names.

        Returns
        -------
        List[str]
            List of expected watchpoint log file names.
        """
        return [f"precice-{self.participant}-watchpoint-{wp.name}.log" for wp in self.watchpoints]


class MeshSource(str, Enum):
    """Source type for mesh data."""

    FILE = "file"
    GENERATOR = "generator"


class MaterialType(str, Enum):
    """Type of material model."""

    ISOTROPIC = "isotropic"
    ORTHOTROPIC = "orthotropic"


class ElementFamily(str, Enum):
    """Element family type.

    Only ``SHELL`` has elements.  ``PLANE`` (two-dimensional) is a name that old
    case files may carry; a case that asks for it is refused.
    """

    PLANE = "PLANE"
    SHELL = "SHELL"


class SolverType(str, Enum):
    """Type of solver to use.

    For rotor FSI solvers:
    - LINEAR_DYNAMIC_FSI_ROTOR: Legacy name, currently maps to corotational solver
    - LINEAR_DYNAMIC_FSI_ROTOR_COROTATIONAL: Explicit corotational formulation
      (rotating reference frame with spin-softening, geometric stiffness, Coriolis terms)

    The inertial-frame rotor solver (``LinearDynamicFSIRotorInertial``) was removed on 2026-12-09; the name is
    refused at config load by ``SolverConfig`` (see ``REMOVED_SOLVER_TYPES``).
    """

    LINEAR_STATIC = "LinearStatic"
    NONLINEAR_STATIC = "NonlinearStatic"
    LINEAR_DYNAMIC = "LinearDynamic"
    LINEAR_DYNAMIC_FSI = "LinearDynamicFSI"
    LINEAR_DYNAMIC_FSI_ROTOR = "LinearDynamicFSIRotor"
    LINEAR_DYNAMIC_FSI_ROTOR_COROTATIONAL = "LinearDynamicFSIRotorCorotational"
    STRESS_STIFFENED_DYNAMIC_FSI = "StressStiffenedDynamicFSI"
    MODAL = "Modal"
    BEM_STANDALONE = "BEMStandalone"
    BEM_FSI = "BEMFSI"
    AERO_FSI = "AeroFSI"


# Solver type names that existed once and are refused with a pointer to their replacement.
REMOVED_SOLVER_TYPES: Dict[str, str] = {
    "LinearDynamicFSIRotorInertial": (
        "the inertial rotor solver was removed on 2026-12-09; use LinearDynamicFSIRotorCorotational "
        "(alias LinearDynamicFSIRotor), the only rotor solver"
    ),
}


# `solver.rotor` keys that were removed, refused at config load for every solver type. The value completes the
# sentence "solver.rotor.<key> ..." so each key says why it went.
REMOVED_ROTOR_KEYS: Dict[str, str] = {
    "precice_displacement_mode": "belonged to the removed inertial rotor solver and must be deleted from the yaml",
    "kg_deflection_rebuild_rel_low": (
        "never had an effect (the solver never read it) and must be deleted from the yaml; "
        "the live threshold is solver.rotor.kg_deflection_rebuild_rel_high"
    ),
}

# `solver` keys that were removed, same mechanism: the value completes "solver.<key> ...".
REMOVED_SOLVER_KEYS: Dict[str, str] = {
    "probes": (
        "was removed because it had no effect (nothing has filled its node list since 2026-04-28) "
        "and must be deleted from the yaml; to record a point of the solid over time use a <watch-point> of the "
        "participant in the preCICE config"
    ),
}


# `solver` keys that a case file may carry and that no solver reads (kept loadable: many existing cases set them).
UNREAD_SOLVER_KEYS: tuple = (
    "solver_type",
    "atol",
    "rtol",
    "stol",
    "max_it",
    "continuation",
    "diagnostics_every",
    "debug_interface",
)


def warn_unread_solver_keys(solver_data: Dict[str, Any]) -> None:
    """Log one warning naming the ``solver`` keys of the case that have no effect; nothing when there is none."""
    unread = [f"solver.{key}" for key in UNREAD_SOLVER_KEYS if key in solver_data]
    if solver_data.get("solver_type") in ("direct", "auto"):
        unread.remove("solver.solver_type")  # what happens anyway: every solver factorises directly
    if unread:
        logger.warning(
            "These keys have no effect, no solver reads them: %s. The case runs as if they were absent.", ", ".join(unread)
        )


def reject_removed_solver_type(solver_type: Any) -> None:
    """Raise ValueError when ``solver_type`` names a solver that no longer exists."""
    if solver_type in REMOVED_SOLVER_TYPES:
        raise ValueError(f"Solver type {solver_type} is no longer available: {REMOVED_SOLVER_TYPES[solver_type]}")


def reject_removed_rotor_keys(rotor_data: Dict[str, Any]) -> None:
    """Raise ValueError naming the first ``solver.rotor`` key that was removed, with the reason it went."""
    for key, reason in REMOVED_ROTOR_KEYS.items():
        if key in rotor_data:
            raise ValueError(f"solver.rotor.{key} {reason}")


def reject_removed_solver_keys(solver_data: Dict[str, Any]) -> None:
    """Raise ValueError naming the first ``solver`` key that was removed, with the reason it went."""
    for key, reason in REMOVED_SOLVER_KEYS.items():
        if key in solver_data:
            raise ValueError(f"solver.{key} {reason}")


class MeshGeneratorType(str, Enum):
    """Available mesh generators."""

    SQUARE = "SquareShapeMesh"
    BOX = "BoxSurfaceMesh"
    MULTIFLAP = "MultiFlapMesh"
    BLADE = "BladeMesh"
    GMSH_BLADE = "GmshBladeMesh"
    ROTOR = "RotorMesh"


# =============================================================================
# Configuration Data Classes
# =============================================================================


@dataclass
class MeshFileConfig:
    """Configuration for loading mesh from file."""

    path: str
    format: str = "auto"

    def __post_init__(self):
        if self.format not in ("auto", "hdf5", "pickle"):
            raise ValueError(f"Invalid mesh format: {self.format}")


@dataclass
class SquareMeshParams:
    """Parameters for SquareShapeMesh generator."""

    width: float
    height: float
    nx: int
    ny: int
    quadratic: bool = False
    triangular: bool = False


@dataclass
class BoxMeshParams:
    """Parameters for BoxSurfaceMesh generator."""

    center: tuple
    dims: tuple
    nx: int
    ny: int
    nz: int
    quadratic: bool = False
    triangular: bool = False


@dataclass
class MultiFlapMeshParams:
    """Parameters for MultiFlapMesh generator."""

    n_flaps: int
    flap_width: float
    flap_height: float
    x_spacing: float
    base_height: float = 0.05
    nx_flap: int = 4
    ny_flap: int = 20
    nx_base_segment: int = 10
    ny_base: int = 2
    quadratic: bool = False


@dataclass
class BladeMeshParams:
    """Parameters for BladeMesh generator (single blade)."""

    yaml_file: str  # Path to a windIO 2.x blade YAML (BladeMesh builds with gmsh, gmsh-official-mesher S7)
    element_size: Optional[float] = None  # None (and no chord_divisions): reference mesh N20 AR 1
    chord_divisions: Optional[int] = None
    span_aspect: Optional[float] = None
    skin_reference: str = "mid"  # "mid" | "oml"; a case file is built on "mid" when the key is absent
    tip_cap: bool = True  # close the open tip ring with shell elements (TipCapEls)


@dataclass
class GmshBladeMeshParams:
    """Parameters for the GmshBladeMesh generator (gmsh skin mesher, single blade)."""

    yaml_file: str  # Path to blade YAML definition (WindIO format)
    # No default sizing: the YAML block states element_size or chord_divisions, or gmsh_blade_from_config refuses it
    # (AGENTS.md rule 9; odd/tasks/l3-v2-closure.md L41, L48).
    element_size: Optional[float] = None
    chord_divisions: Optional[int] = None
    skin_reference: str = "mid"  # "mid" | "oml"
    tip_cap: bool = True  # close the open tip ring with shell elements (TipCapEls)
    # [m] floor on the web laminate at each web's free end; null switches it off.  This is the default of a mesh built from a
    # case file (``gmsh_blade_from_config`` reads it here); the ``GmshBladeMesh`` class itself applies no floor unless asked.
    web_min_thickness: Optional[float] = 0.001


@dataclass
class RotorMeshParams:
    """Parameters for RotorMesh generator."""

    yaml_file: str  # Path to blade YAML definition
    n_blades: int = 3
    hub_radius: Optional[float] = None  # If None, uses blade definition
    element_size: Optional[float] = None  # None (and no chord_divisions): reference mesh N20 AR 1
    chord_divisions: Optional[int] = None
    span_aspect: Optional[float] = None


@dataclass
class RotorConfig:
    """Configuration for LinearDynamicFSIRotorSolver rotor physics.

    This maps to the ``solver_params["rotor"]`` dict consumed by
    ``LinearDynamicFSIRotorSolver._init_rotor_config()``.
    """

    omega: float = 0.0
    # Blades of the rotor that the modelled structure stands for: its rotor-equivalent power and its coefficients are sums over
    # them.  None = 3 for a single-blade mesh, 1 for a RotorMesh, which holds every blade.
    n_blades: Optional[int] = None
    omega_ramp_time: float = 0.0
    moment_of_inertia: Optional[Union[float, str]] = None  # float, "auto", or None
    shaft_torque: float = 0.0
    rotation_axis: List[float] = field(default_factory=lambda: [1.0, 0.0, 0.0])
    rotation_center: List[float] = field(default_factory=lambda: [0.0, 0.0, 0.0])
    include_geometric_stiffness: bool = True
    include_spin_softening: bool = True
    include_centrifugal: bool = True
    include_coriolis: bool = True
    include_euler: bool = True
    # Smallest rotor speed [rad/s] used as the reference of the relative change that rebuilds K_G and K_SP
    ksp_omega_threshold: float = 1e-4
    kg_update_interval: int = 0
    use_corotational_kt: bool = False
    kt_coro_update_freq: int = 1
    force_ramp_time: float = 0.0
    send_omega_to_precice: bool = True
    omega_mesh_name: str = "GlobalSolidMesh"  # preCICE mesh of one vertex that carries the rotor speed
    omega_write_data: str = "AngularVelocity"
    # None = solver default: on for the corotational rotor solver, off for the stress-stiffened
    # solver (odd/tasks/l5-two-way.md L62).
    send_velocity_to_precice: Optional[bool] = None
    velocity_write_data: str = "Velocity"
    force_max_magnitude: Optional[float] = None
    force_jump_factor: float = 1000.0
    # Relative |Δ(ω²)|/ω² thresholds for the unified K_G / K_SP rebuild predicate.
    # Both K_G and K_SP are proportional to ω², so they share the same sensitivity.
    # omega_rebuild_rel_high: high-band threshold — triggers rebuild (default 0.5%).
    # omega_rebuild_rel_low:  low-band threshold  — suppresses rebuild after a recent
    #                         one (hysteresis, default 0.3%).
    omega_rebuild_rel_high: float = 0.005
    omega_rebuild_rel_low: float = 0.003
    # K_G(u) — Nivel 2 reassembly with deformed geometry.
    # When kg_use_deformed_coords is True, K_G is reassembled at coords X₀+u
    # whenever the perpendicular-to-axis deflection ratio crosses the rebuild
    # band, capturing the foreshortening contribution that K_G(X₀) misses.
    # kg_use_deformed_coords:           master toggle (default OFF for parity
    #                                   with the explicit-in-geometry baseline).
    #                                   The L5 cases also run with it OFF (reference
    #                                   coordinates, odd/tasks/l5-two-way.md L84;
    #                                   docs/formulations/solvers.md).
    # kg_deflection_rebuild_rel_high:   rebuild threshold on the deflection-ratio drift
    #                                   since the last K_G rebuild (default 1%).
    kg_use_deformed_coords: bool = False
    kg_deflection_rebuild_rel_high: float = 0.01
    transform_displacement_to_inertial: bool = True
    gravity: List[float] = field(default_factory=lambda: [0.0, 0.0, -9.81])
    # DEPRECATED: use postprocess.fluid_density / postprocess.flow_velocity instead.
    # Kept for backward compatibility only.
    fluid_density: Optional[float] = None
    flow_velocity: Optional[float] = None
    radius: Optional[float] = None

    def to_dict(self) -> Dict[str, Any]:
        """Convert to the dict format expected by the rotor solver."""
        d: Dict[str, Any] = {
            "n_blades": self.n_blades,
            "omega": self.omega,
            "omega_ramp_time": self.omega_ramp_time,
            "shaft_torque": self.shaft_torque,
            "rotation_axis": self.rotation_axis,
            "rotation_center": self.rotation_center,
            "include_geometric_stiffness": self.include_geometric_stiffness,
            "include_spin_softening": self.include_spin_softening,
            "include_centrifugal": self.include_centrifugal,
            "include_coriolis": self.include_coriolis,
            "include_euler": self.include_euler,
            "ksp_omega_threshold": self.ksp_omega_threshold,
            "kg_update_interval": self.kg_update_interval,
            "use_corotational_kt": self.use_corotational_kt,
            "kt_coro_update_freq": self.kt_coro_update_freq,
            "force_ramp_time": self.force_ramp_time,
            "send_omega_to_precice": self.send_omega_to_precice,
            "omega_mesh_name": self.omega_mesh_name,
            "omega_write_data": self.omega_write_data,
            "send_velocity_to_precice": self.send_velocity_to_precice,
            "velocity_write_data": self.velocity_write_data,
            "force_jump_factor": self.force_jump_factor,
            "transform_displacement_to_inertial": self.transform_displacement_to_inertial,
            "gravity": self.gravity,
            "omega_rebuild_rel_high": self.omega_rebuild_rel_high,
            "omega_rebuild_rel_low": self.omega_rebuild_rel_low,
            "kg_use_deformed_coords": self.kg_use_deformed_coords,
            "kg_deflection_rebuild_rel_high": self.kg_deflection_rebuild_rel_high,
        }
        if self.moment_of_inertia is not None:
            d["moment_of_inertia"] = self.moment_of_inertia
        if self.force_max_magnitude is not None:
            d["force_max_magnitude"] = self.force_max_magnitude
        if self.radius is not None:
            d["radius"] = self.radius
        # Deprecated location — only forward if explicitly set
        if self.fluid_density is not None:
            d["fluid_density"] = self.fluid_density
        if self.flow_velocity is not None:
            d["flow_velocity"] = self.flow_velocity
        return d


@dataclass
class BEMConfig:
    """Configuration for BEM standalone aerodynamic solver."""

    n_blades: int = 3
    air_density: float = 1.225
    dynamic_viscosity: float = 1.81206e-5
    # [m/s] Required wherever a BEM is evaluated (``require_wind_speed``).  The structure side of a coupled case carries this block
    # only for ``precone`` and ``hub_radius`` and leaves it out.
    wind_speed: Optional[float] = None
    omega: float = 0.0
    pitch: float = 0.0
    hub_radius: float = 0.0
    hub_height: float = 150.0
    shear_exp: float = 0.2
    # ``precone`` / ``tilt`` [deg] follow the deck convention (OpenFAST PreCone / ShftTilt: negative = upwind); the BEM engine converts
    # them to CCBlade's own frame (x downwind) at its one hand-off (docs/records/formulations/teoria_formulacion_fsi_rotor.md 2.6).
    precone: float = 0.0
    # Build the structure (and the BEM-FSI coupling mesh) with the blade coned by ``precone`` about the hub.  On by default: a
    # coned BEM on a straight structure is an inconsistent model.  No effect at precone 0; needs ``hub_radius`` > 0 otherwise.
    # ``false`` keeps the structure straight and gives ``precone`` to the aerodynamics only.
    cone_structure: bool = True
    tilt: float = 0.0
    yaw: float = 0.0
    polar_source: str = "yaml"
    neuralfoil_model: str = "large"
    default_re: float = 1e7
    viterna_ar: float = 17.0
    viterna_confidence_threshold: float = 0.5
    span_direction: List[float] = field(default_factory=lambda: [0.0, 0.0, 1.0])
    normal_direction: List[float] = field(default_factory=lambda: [0.0, 1.0, 0.0])
    tangential_direction: Optional[List[float]] = None
    # Deformed-geometry feedback isolation (diagnostic experiments).  The
    # participant reads these with cfg.get(...), but until they were declared
    # here the config validator rejected any YAML that set them -- the toggles
    # were unreachable from a case file.
    deformed_twist: bool = True
    deformed_radius: bool = True
    # S7 (l5-two-way): feed the BEM the deformed out-of-plane axis, precurve = reference prebend + the strip-mean flap
    # displacement along the downwind normal (edge/sweep is not fed).  On by default (since 2026-12-28); false keeps the
    # reference prebend.
    deformed_precurve: bool = True
    # L5 T50 (S7, edge twin of ``deformed_precurve``): feed the BEM the deformed in-plane axis, presweep = reference sweep + the
    # strip-mean displacement toward the trailing edge (flap and axial are not fed here).  On by default (user decision
    # 2026-12-15, l5-two-way S7); independent of ``deformed_precurve`` and of the other feedback keys, so a case that feeds no
    # deformation to the BEM (one-way) sets it false.  False hands CCBlade no presweep at all, the path before the default.
    deformed_presweep: bool = True
    # L5 T58 (S5 S11): the strip load normal follows the DEFORMED flap-plane axis the BEM was given (CCBlade's cone of the deformed
    # path), not the reference blade's; only the direction of ``Np`` changes, the projector is not rebuilt.  Opt-in; needs
    # ``deformed_precurve`` on, its default (``ValueError`` otherwise).  False is the reference direction, bit-identical to before the key.
    deformed_load_direction: bool = False
    # L5 T107 (S5 S7 S10): the pitching moment ``Mp`` acts about the tangent of the axis the load normal rides (AeroDyn's rule): the reference axis, or the
    # deformed one together with ``deformed_load_direction``.  Opt-in, no prerequisite; False is the constant coned span axis, bit-identical to before the key.
    deformed_moment_axis: bool = False
    # L5 T61 (S5 S11): which section-rotation estimator feeds the BEM twist.  ``flat_cut`` (default until 2026-12-31) reads the flat
    # cut of the skin at the strip centre (the read of T125's mesh-convergence evidence); ``ring`` reads the strip's mesh ring (the default until
    # T127, bit-identical to before the key); ``box_skin`` reads the skin between the outer shear-web junctions (T53 ``skin_between_arc``; not the T53 ``box``, which
    # needs web displacements the BEM never receives); ``box_cut`` (default) reads the flat cut clipped to the box between the webs, interpolated from the last box section to the capped tip
    # (odd/tasks/box-twist-read.md).  ``flat_cut`` / ``box_skin`` / ``box_cut`` in a case file need ``deformed_twist: true`` (``ValueError``
    # otherwise); the key absent is legal without it, and then a mesh
    # without a box falls back to ``flat_cut``, and one without skin elements to the ring, by name (fsi_participant.py).
    twist_estimator: str = "box_cut"
    include_pitching_moment: bool = True

    def as_given(self) -> Dict[str, Any]:
        """The block as a dict, without a blade count or hub radius that the case file does not state."""
        block = asdict(self)
        stated = getattr(self, "_stated_keys", block)
        for key in ("n_blades", "hub_radius"):
            if key not in stated:
                del block[key]
        return block


def require_wind_speed(value: Optional[float]) -> float:
    """``bem.wind_speed`` [m/s] of the case; ``ValueError`` when it is absent or null (it is case data, there is no default)."""
    if value is None:
        raise ValueError("bem.wind_speed is required: state the free-stream wind speed in m/s in the bem block of the case file")
    return float(value)


@dataclass
class NodeSetConfig:
    """Configuration for creating a node set by geometric criteria.

    Maps to ``MeshModel.create_node_set_by_geometry()``.

    Examples
    --------
    YAML::

        node_sets:
          - name: "turbine"
            criteria_type: "all"
            on_surface: true

          - name: "base_nodes"
            criteria_type: "direction"
            params:
              point: [0, 0, 0]
              direction: [0, 1, 0]
              method: "radial"
              distance: 0.0265
              mode: "inside"
    """

    name: str
    criteria_type: str  # "all", "coordinate", "box", "distance", "direction"
    on_surface: bool = False
    params: Optional[Dict[str, Any]] = None


@dataclass
class MeshPartExportConfig:
    """Configuration for exporting named mesh parts into separate files."""

    enabled: bool = False
    format: str = "stl"
    output_dir: str = "mesh_parts"

    def __post_init__(self):
        mesh_format = self.format.lstrip(".").lower()
        if not mesh_format:
            raise ValueError("Mesh part export format cannot be empty")
        if not self.output_dir:
            raise ValueError("Mesh part export output_dir cannot be empty")
        self.format = mesh_format


@dataclass
class MeshGeneratorConfig:
    """Configuration for mesh generation."""

    type: str
    params: Dict[str, Any]

    def get_params_class(self):
        """Get the appropriate params dataclass for the generator type."""
        mapping = {
            MeshGeneratorType.SQUARE.value: SquareMeshParams,
            MeshGeneratorType.BOX.value: BoxMeshParams,
            MeshGeneratorType.MULTIFLAP.value: MultiFlapMeshParams,
            MeshGeneratorType.BLADE.value: BladeMeshParams,
            MeshGeneratorType.GMSH_BLADE.value: GmshBladeMeshParams,
            MeshGeneratorType.ROTOR.value: RotorMeshParams,
        }
        return mapping.get(self.type)

    def get_typed_params(self):
        """Get typed parameters for the mesh generator."""
        params_class = self.get_params_class()
        if params_class is None:
            raise ValueError(f"Unknown mesh generator type: {self.type}")
        return params_class(**self.params)


@dataclass
class MeshConfig:
    """Complete mesh configuration."""

    source: str
    file: Optional[MeshFileConfig] = None
    generator: Optional[MeshGeneratorConfig] = None
    # Output mesh file (format inferred from extension)
    # Supported formats: .vtk, .vtu, .msh, .inp (CalculiX), .h5/.hdf5, .obj, .stl
    output_file: Optional[str] = None
    export_parts: Optional[MeshPartExportConfig] = None
    # Renumbering algorithm applied after loading/generating ("rcm" or None)
    renumber: Optional[str] = None
    # Node sets created by geometric criteria after loading
    node_sets: Optional[List[NodeSetConfig]] = None

    def __post_init__(self):
        if self.source == MeshSource.FILE.value:
            if self.file is None:
                raise ValueError("Mesh source is 'file' but no file config provided")
        elif self.source == MeshSource.GENERATOR.value:
            if self.generator is None:
                raise ValueError("Mesh source is 'generator' but no generator config provided")
        else:
            raise ValueError(f"Invalid mesh source: {self.source}")


@dataclass
class IsotropicMaterialConfig:
    """Configuration for isotropic material."""

    name: str
    E: float
    nu: float
    rho: float

    def __post_init__(self):
        if self.E <= 0:
            raise ValueError(f"Young's modulus must be positive: {self.E}")
        if not -1 < self.nu < 0.5:
            raise ValueError(f"Poisson's ratio must be in (-1, 0.5): {self.nu}")
        if self.rho <= 0:
            raise ValueError(f"Density must be positive: {self.rho}")


@dataclass
class OrthotropicMaterialConfig:
    """Configuration for orthotropic material."""

    name: str
    E: tuple  # (E1, E2, E3)
    G: tuple  # (G12, G23, G31)
    nu: tuple  # (nu12, nu23, nu31)
    rho: float

    def __post_init__(self):
        if len(self.E) != 3:
            raise ValueError("E must have 3 components")
        if len(self.G) != 3:
            raise ValueError("G must have 3 components")
        if len(self.nu) != 3:
            raise ValueError("nu must have 3 components")


@dataclass
class MaterialConfig:
    """Complete material configuration."""

    type: str
    name: str = "Material"
    # Isotropic properties
    E: Optional[Union[float, List[float]]] = None
    nu: Optional[Union[float, List[float]]] = None
    rho: Optional[float] = None
    # Orthotropic additional property
    G: Optional[List[float]] = None

    def __post_init__(self):
        if self.type not in (MaterialType.ISOTROPIC.value, MaterialType.ORTHOTROPIC.value):
            raise ValueError(f"Invalid material type: {self.type}")

    def get_material_config(self):
        """Get the appropriate material configuration object."""
        if self.type == MaterialType.ISOTROPIC.value:
            if self.E is None or self.nu is None or self.rho is None:
                raise ValueError("Isotropic material requires E, nu, and rho")
            return IsotropicMaterialConfig(
                name=self.name,
                E=float(self.E) if not isinstance(self.E, list) else self.E[0],
                nu=float(self.nu) if not isinstance(self.nu, list) else self.nu[0],
                rho=float(self.rho),
            )
        else:
            if self.E is None or self.G is None or self.nu is None or self.rho is None:
                raise ValueError("Orthotropic material requires E, G, nu, and rho")
            return OrthotropicMaterialConfig(
                name=self.name,
                E=tuple(self.E) if isinstance(self.E, list) else (self.E, self.E, self.E),
                G=tuple(self.G),
                nu=tuple(self.nu) if isinstance(self.nu, list) else (self.nu, self.nu, self.nu),
                rho=float(self.rho),
            )


@dataclass
class ElementConfig:
    """Element configuration."""

    family: str
    thickness: Optional[float] = None
    # Fibre reference axis for composite plies. ``from_dict`` defaults it to the span axis
    # [0, 0, 1] for blade/rotor generator cases (composite); None means "no correction",
    # which puts the fibre along quad edge 0->1 (chordwise on BladeMesh).
    span_direction: Optional[list] = None
    shear_correction: Optional[float] = None
    drilling_scale: Optional[float] = None

    def __post_init__(self):
        valid_families = (
            ElementFamily.PLANE.value,
            ElementFamily.SHELL.value,
        )
        if self.family not in valid_families:
            raise ValueError(f"Invalid element family: {self.family}")
        if self.family == ElementFamily.PLANE.value:
            raise ValueError(
                "elements.family: PLANE is not available, the two-dimensional elements were removed. Use SHELL with a "
                "thickness: a flat shell loaded in its own plane is in plane stress"
            )


@dataclass
class NewmarkConfig:
    """Newmark-β integration parameters."""

    beta: float = 0.25
    gamma: float = 0.5


@dataclass
class DampingConfig:
    """Rayleigh damping parameters for C = η_k·K + η_m·M.

    Modes
    -----
    Manual  : provide ``eta_m`` and/or ``eta_k`` explicitly.
    Auto    : set ``enabled=True`` and omit manual coefficients; the solver
              runs a mini modal analysis on the assembled K and M matrices and
              computes α (``eta_k``) and β (``eta_m``) from the two-point
              Rayleigh formula at the user-specified reference modes.
    Disabled: set ``enabled=False`` to skip the damping matrix entirely.
    """

    # Manual coefficients – override auto when explicitly given
    eta_m: Optional[float] = None  # β : mass-proportional coefficient  [1/s]
    eta_k: Optional[float] = None  # α : stiffness-proportional coeff   [s]

    # Master on/off switch (False → C = 0, no performance cost)
    enabled: bool = True

    # Auto-computation parameters (used when enabled=True and manual
    # coefficients are not provided)
    zeta: float = 0.02  # Target damping ratio at reference modes
    zeta_1: Optional[float] = None  # ζ at mode_i  (overrides zeta when set)
    zeta_2: Optional[float] = None  # ζ at mode_j  (overrides zeta when set)
    mode_i: int = 1  # First reference mode index (1-based)
    mode_j: int = 2  # Second reference mode index (1-based)
    num_modes: int = 6  # Total modes to compute in modal solve


@dataclass
class SolverConfig:
    """Solver configuration.

    For FSI simulations, total_time and time_step can be omitted if they
    should be read from the preCICE configuration XML file.
    """

    type: str
    total_time: Optional[float] = None  # Can be read from preCICE config
    time_step: Optional[float] = None  # Can be read from preCICE config
    newmark: Optional[NewmarkConfig] = None
    damping: Optional[DampingConfig] = None
    use_critical_dt: bool = False
    safety_factor: float = 0.8
    # Accepted and read by nothing (see UNREAD_SOLVER_KEYS)
    solver_type: str = "auto"
    # Rotor-specific configuration (for LinearDynamicFSIRotor)
    rotor: Optional[RotorConfig] = None
    # Modal analysis settings
    num_modes: int = 6
    # Accepted and read by nothing (see UNREAD_SOLVER_KEYS)
    debug_interface: bool = False
    # Settings of an earlier nonlinear solver, accepted and read by nothing (see UNREAD_SOLVER_KEYS)
    atol: Optional[float] = None
    rtol: Optional[float] = None
    stol: Optional[float] = None
    max_it: Optional[int] = None
    continuation: Optional[bool] = None
    # Nonlinear static load stepping; None = the solver's own default (StaticNonlinearSolver)
    continuation_steps: Optional[int] = None
    continuation_max_steps: Optional[int] = None
    diagnostics: Optional[bool] = None
    diagnostics_every: Optional[int] = None  # read by nothing (see UNREAD_SOLVER_KEYS)
    # Rotor FSI: stress recovery every N preCICE windows (None -> solver default 1)
    stress_output_interval: Optional[int] = None
    # CCX nonlinear static step controls (for export parity/stability)
    nl_initial_increment: Optional[float] = None
    nl_min_increment: Optional[float] = None
    nl_max_increment: Optional[float] = None
    nl_max_increments: Optional[int] = None

    def __post_init__(self):
        valid_types = [s.value for s in SolverType]
        reject_removed_solver_type(self.type)
        if self.type not in valid_types:
            raise ValueError(f"Invalid solver type: {self.type}. Valid: {valid_types}")
        # For FSI solvers, time parameters can be read from preCICE config later
        # So we only validate if they are provided
        if self.total_time is not None and self.total_time <= 0:
            raise ValueError(f"total_time must be positive: {self.total_time}")
        if self.time_step is not None and self.time_step <= 0:
            raise ValueError(f"time_step must be positive: {self.time_step}")
        if self.stress_output_interval is not None and (
            isinstance(self.stress_output_interval, bool)
            or not isinstance(self.stress_output_interval, int)
            or self.stress_output_interval < 1
        ):
            raise ValueError(
                f"stress_output_interval must be a positive integer: {self.stress_output_interval}"
            )

    def update_from_precice(self, precice_info: "PreciceConfigInfo") -> None:
        """Update time parameters from preCICE configuration.

        Parameters
        ----------
        precice_info : PreciceConfigInfo
            Parsed preCICE configuration information.
        """
        if self.total_time is None and precice_info.time.max_time is not None:
            self.total_time = precice_info.time.max_time
        if self.time_step is None and precice_info.time.time_window_size is not None:
            self.time_step = precice_info.time.time_window_size

    def validate_complete(self) -> None:
        """Validate that all required parameters are set.

        Raises
        ------
        ValueError
            If required parameters are missing.
        """
        if self.type in (
            SolverType.MODAL.value,
            SolverType.BEM_STANDALONE.value,
            SolverType.BEM_FSI.value,
            SolverType.AERO_FSI.value,
        ):
            return  # Modal / BEM analysis does not require time parameters
        if self.total_time is None:
            raise ValueError(
                "total_time not set. Provide in YAML or ensure preCICE config has max-time."
            )
        if self.time_step is None:
            raise ValueError(
                "time_step not set. Provide in YAML or ensure preCICE config has time-window-size."
            )


@dataclass
class DirichletBCConfig:
    """Dirichlet boundary condition configuration."""

    nodeset: str
    value: float = 0.0
    # Components to fix, counted from 0: displacements 0, 1, 2 and, for a shell, rotations 3, 4, 5.  None = all of them.
    components: Optional[List[int]] = None


@dataclass
class BodyForceConfig:
    """Body force configuration."""

    value: List[float]


@dataclass
class NodalLoadConfig:
    """Nodal load configuration.

    A force vector applied to a nodeset (distributed equally among all nodes)
    or to a single node (applied in full).

    Parameters
    ----------
    value : List[float]
        Force vector, e.g. [Fx, Fy, Fz]. Length must match the number of
        geometric DOFs per node (3 for shells, 2 for plane problems).
    nodeset : str, optional
        Name of the node set. The total force is divided equally among all
        nodes in the set.
    node : int, optional
        Single node ID. The full force vector is applied to this node.

    Notes
    -----
    Exactly one of ``nodeset`` or ``node`` must be provided.
    """

    value: List[float]
    nodeset: Optional[str] = None
    node: Optional[int] = None

    def __post_init__(self) -> None:
        if self.nodeset is None and self.node is None:
            raise ValueError("NodalLoadConfig requires either 'nodeset' or 'node'")
        if self.nodeset is not None and self.node is not None:
            raise ValueError("NodalLoadConfig accepts 'nodeset' OR 'node', not both")


@dataclass
class LoadsConfig:
    """All applied loads (excluding body forces and Dirichlet BCs)."""

    nodal: List[NodalLoadConfig] = field(default_factory=list)


@dataclass
class BoundaryConditionsConfig:
    """Complete boundary conditions configuration."""

    dirichlet: List[DirichletBCConfig] = field(default_factory=list)
    body_forces: List[BodyForceConfig] = field(default_factory=list)


@dataclass
class CouplingConfig:
    """FSI coupling (preCICE) configuration.

    All preCICE parameters are configured inline - no external adapter file needed.

    Examples
    --------
    coupling:
      participant: "Solid"
      config_file: "../precice-config.xml"
      coupling_mesh: "Solid-Mesh"
      write_data:
        - "Displacement"
      read_data:
        - "Force"
      boundaries:
        - "left"
        - "top"
        - "right"
    """

    boundaries: List[str]
    participant: str
    config_file: str
    coupling_mesh: str
    write_data: List[str] = field(default_factory=lambda: ["Displacement"])
    read_data: List[str] = field(default_factory=lambda: ["Force"])
    # Force limiting parameters
    force_max_cap: Optional[float] = None
    force_ramp_time: Optional[float] = None


@dataclass
class OutputConfig:
    """Output and checkpoint configuration."""

    folder: str = "results"
    write_interval: float = 0.0
    start_from: str = "startTime"
    start_time: float = 0.0
    save_deformed_mesh: bool = True
    deformed_mesh_scale: float = 1.0
    write_vtk: bool = True
    vtk_file: Optional[str] = None
    write_initial_state: bool = True


@dataclass
class PostprocessConfig:
    """Post-processing configuration.

    Watchpoint files can be specified explicitly or auto-detected from
    the preCICE configuration.
    """

    # Legacy single watchpoint (kept for backward compatibility)
    watchpoint_file: Optional[str] = None
    # Multiple watchpoint files (auto-populated from preCICE config)
    watchpoint_files: Optional[List[str]] = None
    plots: Optional[Dict[str, str]] = None

    # Freestream parameters for non-dimensional performance coefficients (Cp, Cq, Ct, TSR).
    # These do NOT affect the simulation — only post-processing metrics.
    fluid_density: Optional[float] = None
    flow_velocity: Optional[float] = None

    def get_all_watchpoint_files(self) -> List[str]:
        """Get list of all watchpoint files.

        Returns
        -------
        List[str]
            All configured watchpoint files.
        """
        files = []
        if self.watchpoint_files:
            files.extend(self.watchpoint_files)
        if self.watchpoint_file and self.watchpoint_file not in files:
            files.append(self.watchpoint_file)
        return files

    def update_from_precice(self, precice_info: "PreciceConfigInfo") -> None:
        """Update watchpoint files from preCICE configuration.

        Parameters
        ----------
        precice_info : PreciceConfigInfo
            Parsed preCICE configuration information.
        """
        auto_files = precice_info.get_watchpoint_files()
        if auto_files:
            if self.watchpoint_files is None:
                self.watchpoint_files = []
            for f in auto_files:
                if f not in self.watchpoint_files:
                    self.watchpoint_files.append(f)


# =============================================================================
# Keys of a structure file
# =============================================================================


def _names(cls, *more: str) -> frozenset:
    return frozenset(f.name for f in fields(cls)) | frozenset(more)


#: Parameters each mesh generator reads.  ``precone`` is read for every blade mesh, to refuse a value that differs from
#: ``bem.precone``; the keys of retired options are listed because the generator refuses them with an explanation.
GENERATOR_PARAM_KEYS: Dict[str, frozenset] = {
    MeshGeneratorType.SQUARE.value: _names(SquareMeshParams),
    MeshGeneratorType.BOX.value: _names(BoxMeshParams),
    MeshGeneratorType.MULTIFLAP.value: _names(MultiFlapMeshParams),
    MeshGeneratorType.BLADE.value: _names(
        BladeMeshParams, "n_samples", "span_grading", "airfoil_spacing", "refine_tip", "max_bay_length", "laminate_per_row",
        "include_webs", "h_range", "min_band_elements", "min_band_fraction", "airfoil_dir", "excel_file", "precone",
    ),
    MeshGeneratorType.GMSH_BLADE.value: _names(
        GmshBladeMeshParams, "span_aspect", "h_range", "min_band_elements", "min_band_fraction", "eta_bounds", "excel_file",
        "precone",
    ),
    MeshGeneratorType.ROTOR.value: _names(
        RotorMeshParams, "n_samples", "airfoil_spacing", "include_webs", "airfoil_dir", "hub_diameter", "rotor_diameter",
        "excel_file", "precone",
    ),
}

# Block -> keys read in it; "[]" marks a list of blocks.  ``solver.rotor``, ``solver.newmark``, ``solver.damping``, ``bem``,
# ``mesh.file`` and ``mesh.export_parts`` are not here: an unknown key in them is an error already.
_STRUCTURE_KEYS: Dict[str, frozenset] = {
    "mesh": _names(MeshConfig, "output_vtk"),
    "mesh.generator": _names(MeshGeneratorConfig, "coupling_node_set"),
    "mesh.node_sets[]": _names(NodeSetConfig),
    "material": _names(MaterialConfig),
    "elements": _names(ElementConfig),
    "solver": _names(SolverConfig, *REMOVED_SOLVER_KEYS),
    "boundary_conditions": _names(BoundaryConditionsConfig),
    "boundary_conditions.dirichlet[]": _names(DirichletBCConfig),
    "boundary_conditions.body_forces[]": _names(BodyForceConfig),
    "loads": _names(LoadsConfig),
    "loads.nodal[]": _names(NodalLoadConfig),
    "coupling": _names(CouplingConfig, "interface"),
    "coupling.interface": frozenset({"coupling_mesh", "write_data", "read_data"}),
    "output": _names(OutputConfig),
    "postprocess": _names(PostprocessConfig) - {"watchpoint_files"},
    "performance": frozenset({"fluid_density", "flow_velocity"}),
}


def _blocks(data: Any, path: str) -> List[tuple]:
    """``(printed path, mapping)`` of every block at ``path``."""
    found = [("", data)]
    for part in path.split("."):
        name, is_list = part.removesuffix("[]"), part.endswith("[]")
        nested = []
        for prefix, node in found:
            child = node.get(name) if isinstance(node, dict) else None
            here = f"{prefix}.{name}" if prefix else name
            if is_list:
                nested += [(f"{here}[{i}]", item) for i, item in enumerate(child if isinstance(child, list) else [])]
            else:
                nested.append((here, child))
        found = nested
    return [(where, node) for where, node in found if isinstance(node, dict)]


def unknown_case_keys(data: Dict[str, Any]) -> List[str]:
    """Paths of the keys of a structure file that nothing reads, with the closest known name; empty for a correct file.

    The files of the aerodynamic participants (a ``BEMFSI`` or ``AeroFSI`` type, stated or implied) have other keys and are
    not checked here.
    """
    solver = data.get("solver") or {}
    kind = solver.get("type") if isinstance(solver, dict) else None
    aerodynamic = (SolverType.BEM_FSI.value, SolverType.AERO_FSI.value)
    if kind in aerodynamic or (kind is None and ("aero" in data or "bem" in data)):
        return []

    blocks = [("", data, _names(FSISimulationConfig, "performance"))]
    for path, known in _STRUCTURE_KEYS.items():
        blocks += [(where, node, known) for where, node in _blocks(data, path)]
    for where, params in _blocks(data, "mesh.generator.params"):
        known = GENERATOR_PARAM_KEYS.get(data["mesh"]["generator"].get("type"))
        if known is not None:
            blocks.append((where, params, known))

    unknown = []
    for where, node, known in blocks:
        for key in node:
            if key not in known:
                close = difflib.get_close_matches(str(key), sorted(known), n=1, cutoff=0.75)
                hint = f" (did you mean {close[0]}?)" if close else ""
                unknown.append(f"{where}.{key}{hint}" if where else f"{key}{hint}")
    return unknown


def warn_unknown_case_keys(data: Dict[str, Any]) -> None:
    """Log one warning naming the keys of the structure file that nothing reads; nothing when there is none."""
    unknown = unknown_case_keys(data)
    if unknown:
        logger.warning(
            "Unknown keys in the case file, IGNORED (the case runs as if they were absent): %s", ", ".join(unknown)
        )


@dataclass
class FSISimulationConfig:
    """Complete FSI simulation configuration."""

    mesh: MeshConfig
    solver: SolverConfig
    boundary_conditions: BoundaryConditionsConfig
    loads: LoadsConfig = field(default_factory=LoadsConfig)
    material: Optional[MaterialConfig] = None
    elements: ElementConfig = field(default_factory=lambda: ElementConfig(family="SHELL"))
    coupling: Optional[CouplingConfig] = None
    output: Optional[OutputConfig] = None
    postprocess: Optional[PostprocessConfig] = None
    bem: Optional[BEMConfig] = None

    @classmethod
    def from_yaml(cls, yaml_path: Union[str, Path]) -> "FSISimulationConfig":
        """Load configuration from YAML file.

        Parameters
        ----------
        yaml_path : str or Path
            Path to the YAML configuration file.

        Returns
        -------
        FSISimulationConfig
            Validated configuration object.

        Raises
        ------
        FileNotFoundError
            If the YAML file does not exist.
        ValueError
            If the configuration is invalid.
        """
        yaml_path = Path(yaml_path)
        if not yaml_path.exists():
            raise FileNotFoundError(f"Configuration file not found: {yaml_path}")

        with open(yaml_path, "r") as f:
            data = yaml.safe_load(f)

        return cls.from_dict(data, base_path=yaml_path.parent)

    @classmethod
    def from_dict(
        cls, data: Dict[str, Any], base_path: Optional[Path] = None
    ) -> "FSISimulationConfig":
        """Create configuration from dictionary.

        Parameters
        ----------
        data : dict
            Configuration dictionary.
        base_path : Path, optional
            Base path for resolving relative file paths.

        Returns
        -------
        FSISimulationConfig
            Validated configuration object.
        """
        warn_unknown_case_keys(data)

        # Parse mesh configuration
        mesh_data = data.get("mesh", {})
        mesh_file = None
        mesh_generator = None
        export_parts_config = None

        if mesh_data.get("source") == MeshSource.FILE.value:
            file_data = mesh_data.get("file", {})
            # Resolve relative paths
            if base_path and not Path(file_data.get("path", "")).is_absolute():
                file_data["path"] = str(base_path / file_data.get("path", ""))
            mesh_file = MeshFileConfig(**file_data)
        elif mesh_data.get("source") == MeshSource.GENERATOR.value:
            gen_data = mesh_data.get("generator", {})
            mesh_generator = MeshGeneratorConfig(
                type=gen_data.get("type"),
                params=gen_data.get("params", {}),
            )

        # Parse node set definitions
        node_sets_config = None
        node_sets_data = mesh_data.get("node_sets")
        if node_sets_data:
            node_sets_config = [
                NodeSetConfig(
                    name=ns.get("name"),
                    criteria_type=ns.get("criteria_type"),
                    on_surface=ns.get("on_surface", False),
                    params=ns.get("params"),
                )
                for ns in node_sets_data
            ]

        export_parts_data = mesh_data.get("export_parts")
        if export_parts_data is not None:
            export_parts_data = dict(export_parts_data)
            output_dir = export_parts_data.get("output_dir")
            if base_path and output_dir and not Path(output_dir).is_absolute():
                export_parts_data["output_dir"] = str(base_path / output_dir)
            export_parts_config = MeshPartExportConfig(**export_parts_data)

        mesh_config = MeshConfig(
            source=mesh_data.get("source"),
            file=mesh_file,
            generator=mesh_generator,
            output_file=mesh_data.get(
                "output_file", mesh_data.get("output_vtk")
            ),  # backward compat
            export_parts=export_parts_config,
            renumber=mesh_data.get("renumber"),
            node_sets=node_sets_config,
        )

        # Parse material configuration (optional for blade/rotor generators)
        mat_data = data.get("material")
        material_config = None
        if mat_data:
            material_config = MaterialConfig(
                type=mat_data.get("type", "isotropic"),
                name=mat_data.get("name", "Material"),
                E=mat_data.get("E"),
                nu=mat_data.get("nu"),
                rho=mat_data.get("rho"),
                G=mat_data.get("G"),
            )

        # Parse element configuration
        elem_data = data.get("elements", {})
        span_direction = elem_data.get("span_direction")
        generator_type = mesh_generator.type if mesh_generator is not None else None
        is_blade_mesh = generator_type in (
            MeshGeneratorType.BLADE.value,
            MeshGeneratorType.GMSH_BLADE.value,
            MeshGeneratorType.ROTOR.value,
        )
        if span_direction is None and not data.get("material") and is_blade_mesh:
            # Composite blade: without it the fibre follows edge 0->1, which is chordwise.
            span_direction = [0.0, 0.0, 1.0]
        element_config = ElementConfig(
            family=elem_data.get("family", ElementFamily.SHELL.value),
            thickness=elem_data.get("thickness"),
            span_direction=span_direction,
            shear_correction=elem_data.get("shear_correction"),
            drilling_scale=elem_data.get("drilling_scale"),
        )

        # Parse solver configuration
        solver_data = data.get("solver", {})
        reject_removed_solver_type(solver_data.get("type"))
        reject_removed_solver_keys(solver_data)
        warn_unread_solver_keys(solver_data)
        newmark_data = solver_data.get("newmark", {})
        damping_data = solver_data.get("damping", {})

        newmark_config = NewmarkConfig(**newmark_data) if newmark_data else None
        damping_config = DampingConfig(**damping_data) if damping_data else None

        # Parse rotor configuration (for LinearDynamicFSIRotor)
        rotor_config = None
        rotor_data = solver_data.get("rotor")
        if rotor_data:
            # A removed solver type is reported before its rotor keys, so its message is the one the user sees.
            reject_removed_solver_type(solver_data.get("type"))
            reject_removed_rotor_keys(rotor_data)
            rotor_config = RotorConfig(**rotor_data)

        # Auto-infer standalone aerodynamic participants when the YAML has an
        # aerodynamic section but no explicit solver type.
        _default_solver_type = "LinearDynamicFSI"
        if "type" not in solver_data and "aero" in data:
            _default_solver_type = SolverType.AERO_FSI.value
        elif "type" not in solver_data and "bem" in data:
            _default_solver_type = SolverType.BEM_FSI.value

        solver_config = SolverConfig(
            type=solver_data.get("type", _default_solver_type),
            total_time=solver_data.get("total_time"),
            time_step=solver_data.get("time_step"),
            newmark=newmark_config,
            damping=damping_config,
            use_critical_dt=solver_data.get("use_critical_dt", False),
            safety_factor=solver_data.get("safety_factor", 0.8),
            solver_type=solver_data.get("solver_type", "auto"),
            rotor=rotor_config,
            num_modes=solver_data.get("num_modes", 6),
            debug_interface=solver_data.get("debug_interface", False),
            atol=solver_data.get("atol"),
            rtol=solver_data.get("rtol"),
            stol=solver_data.get("stol"),
            max_it=solver_data.get("max_it"),
            continuation=solver_data.get("continuation"),
            continuation_steps=solver_data.get("continuation_steps"),
            continuation_max_steps=solver_data.get("continuation_max_steps"),
            diagnostics=solver_data.get("diagnostics"),
            diagnostics_every=solver_data.get("diagnostics_every"),
            stress_output_interval=solver_data.get("stress_output_interval"),
            nl_initial_increment=solver_data.get("nl_initial_increment"),
            nl_min_increment=solver_data.get("nl_min_increment"),
            nl_max_increment=solver_data.get("nl_max_increment"),
            nl_max_increments=solver_data.get("nl_max_increments"),
        )

        # Parse boundary conditions
        bc_data = data.get("boundary_conditions", {})
        dirichlet_list = []
        for bc in bc_data.get("dirichlet", []):
            dirichlet_list.append(
                DirichletBCConfig(
                    nodeset=bc.get("nodeset"),
                    value=bc.get("value", 0.0),
                    components=bc.get("components"),
                )
            )

        body_forces_list = []
        for bf in bc_data.get("body_forces", []):
            body_forces_list.append(BodyForceConfig(value=bf.get("value")))

        bc_config = BoundaryConditionsConfig(
            dirichlet=dirichlet_list,
            body_forces=body_forces_list,
        )

        # Parse loads (nodal concentrated forces)
        loads_data = data.get("loads", {})
        nodal_loads_list = []
        for nl in loads_data.get("nodal", []):
            raw_value = nl.get("value")
            if raw_value is None:
                raise ValueError("NodalLoad entry is missing required 'value' field")
            # value must be a list (force vector)
            if not isinstance(raw_value, list):
                raise ValueError(
                    f"NodalLoad 'value' must be a list (force vector), got {type(raw_value).__name__}. "
                    "Example: value: [0.0, 0.0, 100000.0]"
                )
            nodal_loads_list.append(
                NodalLoadConfig(
                    value=raw_value,
                    nodeset=nl.get("nodeset"),
                    node=nl.get("node"),
                )
            )
        loads_config = LoadsConfig(nodal=nodal_loads_list)

        # Parse coupling configuration (optional for non-FSI solvers)
        coupling_config = None
        coupling_data = data.get("coupling")
        if coupling_data:
            boundaries = coupling_data.get("boundaries", [])

            # Resolve config_file path
            config_file = coupling_data.get("config_file")
            if base_path and config_file and not Path(config_file).is_absolute():
                config_file = str(base_path / config_file)

            # Support both flat structure and nested 'interface' structure
            # Flat: coupling.coupling_mesh, coupling.write_data, coupling.read_data
            # Nested: coupling.interface.coupling_mesh, coupling.interface.write_data, etc.
            interface_data = coupling_data.get("interface", {})

            # Handle write_data and read_data as lists (check interface first, then flat)
            write_data = interface_data.get("write_data") or coupling_data.get(
                "write_data", ["Displacement"]
            )
            read_data = interface_data.get("read_data") or coupling_data.get("read_data", ["Force"])
            coupling_mesh = interface_data.get("coupling_mesh") or coupling_data.get(
                "coupling_mesh"
            )

            # Ensure they are lists
            if isinstance(write_data, str):
                write_data = [write_data]
            if isinstance(read_data, str):
                read_data = [read_data]

            coupling_config = CouplingConfig(
                boundaries=boundaries,
                participant=coupling_data.get("participant"),
                config_file=config_file,
                coupling_mesh=coupling_mesh,
                write_data=write_data,
                read_data=read_data,
                force_max_cap=coupling_data.get("force_max_cap"),
                force_ramp_time=coupling_data.get("force_ramp_time"),
            )

        # Parse output configuration
        output_config = None
        output_data = data.get("output")
        if output_data:
            output_config = OutputConfig(
                folder=output_data.get("folder", "results"),
                write_interval=output_data.get("write_interval", 0.0),
                start_from=output_data.get("start_from", "startTime"),
                start_time=output_data.get("start_time", 0.0),
                save_deformed_mesh=output_data.get("save_deformed_mesh", True),
                deformed_mesh_scale=output_data.get("deformed_mesh_scale", 1.0),
                write_vtk=output_data.get("write_vtk", True),
                vtk_file=output_data.get("vtk_file"),
                write_initial_state=output_data.get("write_initial_state", True),
            )

        # Parse postprocess configuration
        postprocess_config = None
        postprocess_data = data.get("postprocess")
        # Also accept top-level "performance:" key as alias for postprocess
        # fluid_density / flow_velocity.
        perf_alias = data.get("performance") or {}
        if postprocess_data:
            postprocess_config = PostprocessConfig(
                watchpoint_file=postprocess_data.get("watchpoint_file"),
                plots=postprocess_data.get("plots"),
                fluid_density=(
                    postprocess_data.get("fluid_density") or perf_alias.get("fluid_density")
                ),
                flow_velocity=(
                    postprocess_data.get("flow_velocity") or perf_alias.get("flow_velocity")
                ),
            )
        elif perf_alias.get("fluid_density") or perf_alias.get("flow_velocity"):
            postprocess_config = PostprocessConfig(
                fluid_density=perf_alias.get("fluid_density"),
                flow_velocity=perf_alias.get("flow_velocity"),
            )

        # Parse BEM configuration (for BEMStandalone solver)
        bem_config = None
        bem_data = data.get("bem")
        if bem_data:
            bem_config = BEMConfig(**bem_data)
            bem_config._stated_keys = frozenset(bem_data)
        if solver_config.type in (SolverType.BEM_STANDALONE.value, SolverType.BEM_FSI.value):
            require_wind_speed((bem_data or {}).get("wind_speed"))

        return cls(
            mesh=mesh_config,
            material=material_config,
            elements=element_config,
            solver=solver_config,
            boundary_conditions=bc_config,
            loads=loads_config,
            coupling=coupling_config,
            output=output_config,
            postprocess=postprocess_config,
            bem=bem_config,
        )

    def to_dict(self) -> Dict[str, Any]:
        """Convert configuration to dictionary for serialization."""
        result = {
            "mesh": {
                "source": self.mesh.source,
            },
            "elements": {
                "family": self.elements.family,
            },
            "solver": {
                "type": self.solver.type,
                "total_time": self.solver.total_time,
                "time_step": self.solver.time_step,
            },
            "boundary_conditions": {
                "dirichlet": [
                    {
                        "nodeset": bc.nodeset,
                        "value": bc.value,
                        **({"components": list(bc.components)} if bc.components is not None else {}),
                    }
                    for bc in self.boundary_conditions.dirichlet
                ],
                "body_forces": [{"value": bf.value} for bf in self.boundary_conditions.body_forces],
            },
            "loads": {
                "nodal": [
                    {
                        "value": load.value,
                        **({"nodeset": load.nodeset} if load.nodeset is not None else {"node": load.node}),
                    }
                    for load in self.loads.nodal
                ],
            },
        }

        # Solver options that differ from their defaults (the unread ones are not worth keeping)
        written = {"type", "total_time", "time_step", "newmark", "damping", "rotor", *UNREAD_SOLVER_KEYS}
        for option in fields(SolverConfig):
            value = getattr(self.solver, option.name)
            if option.name not in written and value != option.default:
                result["solver"][option.name] = value

        # Add mesh specifics
        if self.mesh.file:
            result["mesh"]["file"] = {
                "path": self.mesh.file.path,
                "format": self.mesh.file.format,
            }
        if self.mesh.generator:
            result["mesh"]["generator"] = {
                "type": self.mesh.generator.type,
                "params": self.mesh.generator.params,
            }
        if self.mesh.renumber:
            result["mesh"]["renumber"] = self.mesh.renumber
        if self.mesh.node_sets:
            result["mesh"]["node_sets"] = [
                {
                    "name": ns.name,
                    "criteria_type": ns.criteria_type,
                    "on_surface": ns.on_surface,
                    **({"params": ns.params} if ns.params else {}),
                }
                for ns in self.mesh.node_sets
            ]

        # Add material if present
        if self.material is not None:
            result["material"] = {
                "type": self.material.type,
                "name": self.material.name,
                "E": self.material.E,
                "nu": self.material.nu,
                "rho": self.material.rho,
            }

        # Add optional configurations
        if self.elements.thickness:
            result["elements"]["thickness"] = self.elements.thickness
        if self.elements.shear_correction is not None:
            result["elements"]["shear_correction"] = self.elements.shear_correction
        if self.elements.drilling_scale is not None:
            result["elements"]["drilling_scale"] = self.elements.drilling_scale
        if self.elements.span_direction is not None:
            result["elements"]["span_direction"] = list(self.elements.span_direction)

        if self.material is not None and self.material.G:
            result["material"]["G"] = self.material.G

        if self.solver.newmark:
            result["solver"]["newmark"] = {
                "beta": self.solver.newmark.beta,
                "gamma": self.solver.newmark.gamma,
            }

        if self.solver.damping:
            d = self.solver.damping
            damping_dict: Dict = {"enabled": d.enabled}
            if d.eta_m is not None:
                damping_dict["eta_m"] = d.eta_m
            if d.eta_k is not None:
                damping_dict["eta_k"] = d.eta_k
            if not d.enabled:
                result["solver"]["damping"] = damping_dict
            else:
                # Include auto-computation parameters
                damping_dict.update(
                    {
                        "zeta": d.zeta,
                        "mode_i": d.mode_i,
                        "mode_j": d.mode_j,
                        "num_modes": d.num_modes,
                    }
                )
                if d.zeta_1 is not None:
                    damping_dict["zeta_1"] = d.zeta_1
                if d.zeta_2 is not None:
                    damping_dict["zeta_2"] = d.zeta_2
                result["solver"]["damping"] = damping_dict

        if self.solver.solver_type != "auto":
            result["solver"]["solver_type"] = self.solver.solver_type

        if self.solver.rotor:
            result["solver"]["rotor"] = self.solver.rotor.to_dict()

        if self.solver.debug_interface:
            result["solver"]["debug_interface"] = True

        if self.coupling:
            result["coupling"] = {
                "participant": self.coupling.participant,
                "config_file": self.coupling.config_file,
                "coupling_mesh": self.coupling.coupling_mesh,
                "write_data": self.coupling.write_data,
                "read_data": self.coupling.read_data,
                "boundaries": self.coupling.boundaries,
            }
            if self.coupling.force_max_cap is not None:
                result["coupling"]["force_max_cap"] = self.coupling.force_max_cap
            if self.coupling.force_ramp_time is not None:
                result["coupling"]["force_ramp_time"] = self.coupling.force_ramp_time

        if self.output:
            result["output"] = {
                "folder": self.output.folder,
                "write_interval": self.output.write_interval,
                "start_from": self.output.start_from,
                "start_time": self.output.start_time,
                "save_deformed_mesh": self.output.save_deformed_mesh,
                "deformed_mesh_scale": self.output.deformed_mesh_scale,
            }

        if self.postprocess:
            result["postprocess"] = {}
            if self.postprocess.watchpoint_file:
                result["postprocess"]["watchpoint_file"] = self.postprocess.watchpoint_file
            if self.postprocess.plots:
                result["postprocess"]["plots"] = self.postprocess.plots
            for key in ("fluid_density", "flow_velocity"):
                if getattr(self.postprocess, key) is not None:
                    result["postprocess"][key] = getattr(self.postprocess, key)

        if self.bem is not None:
            result["bem"] = {key: value for key, value in self.bem.as_given().items() if value is not None}

        return result

    def save_yaml(self, yaml_path: Union[str, Path]) -> None:
        """Save configuration to YAML file.

        Parameters
        ----------
        yaml_path : str or Path
            Path to the output YAML file.
        """
        with open(yaml_path, "w") as f:
            yaml.dump(self.to_dict(), f, default_flow_style=False, sort_keys=False)

    def validate(self) -> List[str]:
        """Validate the complete configuration.

        Returns
        -------
        list of str
            List of validation warnings (empty if all OK).
        """
        warnings = []

        # Check FSI solver requires coupling config
        fsi_types = (SolverType.LINEAR_DYNAMIC_FSI.value, SolverType.LINEAR_DYNAMIC_FSI_ROTOR.value)
        if self.solver.type in fsi_types:
            if not self.coupling:
                warnings.append("FSI solver requires coupling configuration")
            elif not self.coupling.boundaries:
                warnings.append("FSI coupling requires at least one boundary")

        # Check rotor solver requires rotor config
        if self.solver.type == SolverType.LINEAR_DYNAMIC_FSI_ROTOR.value:
            if not self.solver.rotor:
                warnings.append("LinearDynamicFSIRotor solver requires rotor configuration")

        # Check boundary conditions reference valid nodesets
        # (This would need mesh to be loaded to fully validate)

        return warnings

    def __str__(self) -> str:
        """Human-readable string representation."""
        lines = [
            "FSI Simulation Configuration",
            "=" * 40,
            f"Mesh: {self.mesh.source}",
        ]
        if self.mesh.file:
            lines.append(f"  File: {self.mesh.file.path}")
        if self.mesh.generator:
            lines.append(f"  Generator: {self.mesh.generator.type}")

        if self.material is not None:
            lines.extend(
                [
                    f"Material: {self.material.type} ({self.material.name})",
                    f"  E={self.material.E}, nu={self.material.nu}, rho={self.material.rho}",
                ]
            )
        else:
            lines.append("Material: from blade/rotor YAML (composite)")

        lines.extend(
            [
                f"Elements: {self.elements.family}",
                f"Solver: {self.solver.type}",
            ]
        )

        # Handle optional time parameters
        if self.solver.type == SolverType.MODAL.value:
            lines.append(f"  Modes: {self.solver.num_modes}")
        else:
            total_time = self.solver.total_time or "auto (from preCICE)"
            time_step = self.solver.time_step or "auto (from preCICE)"
            lines.append(f"  Time: 0 → {total_time}s (dt={time_step}s)")
        lines.append(f"Boundary Conditions: {len(self.boundary_conditions.dirichlet)} Dirichlet")

        if self.coupling:
            lines.append(f"Coupling: {len(self.coupling.boundaries)} boundaries")

        if self.solver.rotor:
            lines.append(f"Rotor: omega={self.solver.rotor.omega} rad/s")

        return "\n".join(lines)

    def load_precice_config(self) -> Optional[PreciceConfigInfo]:
        """Load and parse the preCICE configuration XML file.

        Returns
        -------
        PreciceConfigInfo or None
            Parsed preCICE configuration, or None if not applicable.
        """
        if not self.coupling:
            return None

        # Get the preCICE config file path
        config_file = self.coupling.config_file
        participant = self.coupling.participant

        if not config_file or not Path(config_file).exists():
            return None

        return PreciceConfigInfo.from_xml(config_file, participant=participant or "Solid")

    def auto_complete_from_precice(self) -> None:
        """Auto-complete configuration from preCICE XML file.

        This method reads the preCICE configuration and fills in:
        - total_time from <max-time>
        - time_step from <time-window-size>
        - watchpoint_files from <watch-point> elements

        Only values that are not already set in the YAML will be updated.
        """
        precice_info = self.load_precice_config()
        if not precice_info:
            return

        # Update solver time parameters
        self.solver.update_from_precice(precice_info)

        # Update postprocess watchpoint files
        if self.postprocess is None:
            self.postprocess = PostprocessConfig()
        self.postprocess.update_from_precice(precice_info)

    def validate_complete(self) -> None:
        """Validate that all required parameters are set after auto-completion.

        Raises
        ------
        ValueError
            If required parameters are missing.
        """
        self.solver.validate_complete()
