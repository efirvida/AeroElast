#!/usr/bin/env python3
"""
FSI Simulation CLI Runner.

This script provides a command-line interface for running FSI simulations
from YAML configuration files.

Usage:
    python -m aeroelast.cli.run_fsi config.yaml [options]

Examples:
    # Run simulation from YAML
    python -m aeroelast.cli.run_fsi simulation.yaml

    # Run with custom working directory
    python -m aeroelast.cli.run_fsi simulation.yaml --workdir /path/to/case

    # Preview configuration without running
    python -m aeroelast.cli.run_fsi simulation.yaml --preview

    # Generate template configuration
    python -m aeroelast.cli.run_fsi --template > my_config.yaml
"""

import argparse
import logging
import sys
from pathlib import Path

# ---------------------------------------------------------------------------------------------------------------------------
# Templates.  A template is a head (generator, sets, material, solver) plus the blocks every case shares; ``render_template``
# puts them together into ONE case file, so ``--template > case.yaml`` always loads.
# ---------------------------------------------------------------------------------------------------------------------------
_BLADE_HEAD = """# Structure side of a coupled blade case (rotating blade, preCICE)
# ================================================================
# The options below are the ones the validated rated case of the IEA-15 runs with. Replace the blade file and the operating
# point with yours. The fluid side is a separate file: aeroelast-bem-fsi --template
# "precone", "hub_radius" and "cone_structure" must be the same in both files.

mesh:
  source: "generator"   # or "file", with  file: {path: "mesh.h5"}
@GENERATOR@
  renumber: "rcm"       # bandwidth reduction before the factorisation
  # output_file: "mesh.vtk"   # write the mesh (.vtk, .vtu, .msh, .inp, .h5, .obj, .stl)

# No material block: the laminates come from the blade file.
elements:
  family: "SHELL"
  span_direction: [0.0, 0.0, 1.0]   # fibre reference axis, along the blade

# Blade cone. The structure reads only these three keys of the block.
bem:
  precone: @PRECONE@          # deg, negative = tip upwind
  hub_radius: 3.97       # m
  cone_structure: @CONE@   # the blade is meshed with its precone; false = straight structure

solver:
  type: "LinearDynamicFSIRotor"   # rotating frame
  total_time: 60.0       # s, must match <max-time> of the preCICE configuration
  time_step: 0.01        # s, must match <time-window-size>
  newmark: {beta: 0.25, gamma: 0.5}
  damping:
    enabled: true        # Rayleigh, from a modal analysis of the mesh
    zeta: 0.03           # damping ratio at modes mode_i and mode_j
    mode_i: 1
    mode_j: 2
    num_modes: 10
  stress_output_interval: 50   # recover stresses every N time windows
  rotor:
    omega: 0.7917                      # rad/s (7.56 rpm)
    rotation_axis: [0.0, 1.0, 0.0]
    rotation_center: [0.0, 0.0, @CENTER@]   # the blade root is at z = 0, the hub centre at z = -hub_radius
    gravity: [0.0, 0.0, 0.0]           # m/s2; [0, 0, -9.81] to include the weight
    include_geometric_stiffness: true
    include_spin_softening: true
    include_centrifugal: true
    include_coriolis: true
    include_euler: true
    send_omega_to_precice: true
    send_velocity_to_precice: true     # the fluid side needs it: the BEM inflow is relative to the moving blade

boundary_conditions:
  dirichlet:
@ROOTS@

coupling:
  participant: "Solid"
  config_file: "precice-config.xml"
  coupling_mesh: "Solid-Mesh"
  write_data: ["Displacement"]
  read_data: ["Force"]
  boundaries:
@SURFACES@
"""

_PLANE_HEAD = """# FSI Simulation Configuration
# ============================
mesh:
  source: "generator"   # or "file", with  file: {path: "mesh.h5", format: "auto"}
@GENERATOR@
  # output_file: "mesh.vtk"   # write the mesh (.vtk, .vtu, .msh, .inp, .h5, .obj, .stl)
  # renumber: "rcm"           # Reverse Cuthill-McKee reordering
  # node_sets:                # node sets by geometric criteria
  #   - name: "fixed_base"
  #     criteria_type: "direction"   # "all", "coordinate", "box", "distance", "direction"
  #     params: {point: [0, 0, 0], direction: [0, 1, 0], method: "radial", distance: 0.03, mode: "inside"}

material:
  type: "isotropic"  # "isotropic" or "orthotropic"
  name: "Steel"
  E: 4.0e6       # Young's modulus [Pa]
  nu: 0.3        # Poisson's ratio [-]
  rho: 3000.0    # Density [kg/m3]
  # Orthotropic: E: [E1, E2, E3], G: [G12, G23, G31], nu: [nu12, nu23, nu31]

elements:
@ELEMENTS@

solver:
  # "LinearStatic", "NonlinearStatic", "LinearDynamic", "LinearDynamicFSI", "LinearDynamicFSIRotor" or "Modal"
  type: "LinearDynamicFSI"
  total_time: 5.0    # Total simulation time [s]
  time_step: 0.001   # Time step size [s]
  newmark:
    beta: 0.25   # 0.25 = constant average acceleration
    gamma: 0.5   # 0.5 = no numerical damping
  damping:
    eta_m: 1.0e-4  # Mass proportional damping
    eta_k: 1.0e-4  # Stiffness proportional damping
  use_critical_dt: false  # Auto-calculate critical time step
  safety_factor: 0.8      # Safety factor for critical dt
  # num_modes: 6          # Number of modes to extract (Modal solver only)

boundary_conditions:
  dirichlet:
    - nodeset: "bottom"   # Name of node set in mesh
      value: 0.0
  body_forces: []         # - value: [0, -9810, 0]

coupling:
  participant: "Solid"
  config_file: "../precice-config.xml"    # relative to this file
  coupling_mesh: "Solid-Mesh"
  write_data: ["Displacement"]
  read_data: ["Force"]
  boundaries:             # node sets of the wetted surface
@SURFACES@
  # force_max_cap: 1.0e6  # Maximum force per node [N]
  # force_ramp_time: 0.01 # Ramp time for force application [s]
"""

_OUTPUT_TAIL = """
output:
  folder: "results"
  write_interval: @INTERVAL@       # checkpoint interval [s], 0 = disabled
  start_from: "startTime"   # "startTime" or "latestTime" (restart)
  start_time: 0.0
  save_deformed_mesh: false
  write_vtk: true
"""

_BLADE_GENERATORS = {
    "GmshBladeMesh": """  generator:
    type: "GmshBladeMesh"
    params:
      yaml_file: "path/to/blade.yaml"   # windIO 2.x blade definition
      skin_reference: "mid"       # shell on the laminate mid-surface; the same surface on both sides of the coupling
      chord_divisions: 20         # elements per local chord (required: there is no default mesh size)
      span_aspect: 1.0            # spanwise over chordwise element size
      web_min_thickness: 0.001    # m, floor on the web laminate where it tapers to zero; null = no floor
""",
    "BladeMesh": """  generator:
    type: "BladeMesh"   # prefer GmshBladeMesh: this generator has no web_min_thickness option
    params:
      yaml_file: "path/to/blade.yaml"   # windIO 2.x blade definition
      skin_reference: "mid"
      chord_divisions: 20
      span_aspect: 1.0
""",
    "RotorMesh": """  generator:
    type: "RotorMesh"   # all the blades, straight: a precone needs a single-blade mesh
    params:
      yaml_file: "path/to/blade.yaml"   # windIO 2.x blade definition
      n_blades: 3
      hub_radius: 3.97
      chord_divisions: 20
      span_aspect: 1.0
  # export_parts: {enabled: true, format: "stl", output_dir: "blade_parts"}   # one file per blade
""",
}

_PLANE_GENERATORS = {
    "SquareShapeMesh": """  generator:
    type: "SquareShapeMesh"
    params:
      width: 0.1       # Width in X direction [m]
      height: 1.0      # Height in Y direction [m]
      nx: 4            # Elements in X direction
      ny: 26           # Elements in Y direction
      quadratic: true  # Use quadratic elements
      triangular: false
""",
    "BoxSurfaceMesh": """  generator:
    type: "BoxSurfaceMesh"
    params:
      center: [0, 5.0, 0]    # Center coordinates [x, y, z]
      dims: [1.0, 10.0, 1.0] # Box dimensions [dx, dy, dz]
      nx: 5                   # Elements in X direction
      ny: 20                  # Elements in Y direction
      nz: 5                   # Elements in Z direction
      quadratic: false
      triangular: false
""",
    "MultiFlapMesh": """  generator:
    type: "MultiFlapMesh"
    params:
      n_flaps: 5           # Number of flaps
      flap_width: 0.1      # Width of each flap [m]
      flap_height: 1.0     # Height of each flap [m]
      x_spacing: 2.0       # Spacing between flaps [m]
      base_height: 0.05    # Base strip height [m]
      nx_flap: 4           # Elements per flap width
      ny_flap: 26          # Elements per flap height
      nx_base_segment: 10  # Elements in base segments
      ny_base: 2           # Elements in base height
      quadratic: true
""",
}

GENERATOR_TEMPLATES = {**_PLANE_GENERATORS, **_BLADE_GENERATORS}

# node sets of the wetted surface of each non-blade generator
_PLANE_SURFACES = {
    "SquareShapeMesh": ("left", "top", "right"),
    "BoxSurfaceMesh": ("left", "right", "front", "back", "top"),
    "MultiFlapMesh": ("flaps_left", "flaps_top", "flaps_right"),
}


def render_template(generator_type: str = "GmshBladeMesh") -> str:
    """One complete case file for ``generator_type``; the default is the validated single-blade case."""

    def _items(names, suffix=""):
        return "\n".join(f'    - {suffix}"{name}"' for name in names)

    if generator_type in _BLADE_GENERATORS:
        rotor = generator_type == "RotorMesh"
        blades = [f"_blade_{i}" for i in (1, 2, 3)] if rotor else [""]
        text, interval = _BLADE_HEAD + _OUTPUT_TAIL, "2.0"
        values = {
            "@PRECONE@": "0.0" if rotor else "-4.0",
            "@CONE@": "false" if rotor else "true",
            "@CENTER@": "0.0" if rotor else "-3.97",
            "@ROOTS@": _items([f"RootNodes{b}" for b in blades], "nodeset: "),
            "@SURFACES@": _items([f"allOuterShellNods{b}" for b in blades]),
        }
        if rotor:
            text = text.replace("the blade root is at z = 0, the hub centre at z = -hub_radius", "the hub centre is the origin")
    else:
        text, interval = _PLANE_HEAD + _OUTPUT_TAIL, "0.1"
        box = generator_type == "BoxSurfaceMesh"
        values = {
            "@ELEMENTS@": '  family: "SHELL"    # "PLANE" for 2D, "SHELL" for 3D shell\n  thickness: 0.1     # m'
            if box
            else '  family: "PLANE"    # "PLANE" for 2D, "SHELL" for 3D shell (which needs a thickness)',
            "@SURFACES@": _items(_PLANE_SURFACES[generator_type]),
        }
    values["@GENERATOR@"] = GENERATOR_TEMPLATES[generator_type].rstrip("\n")
    values["@INTERVAL@"] = interval
    for marker, value in values.items():
        text = text.replace(marker, value)
    return text


#: What ``--template`` prints without ``--generator`` (``aeroelast --template`` prints the same).
TEMPLATE_CONFIG = render_template()


def setup_logging(verbose: bool = False) -> None:
    """Configure logging for the CLI."""
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        level=level,
        format="%(asctime)s - %(name)s - %(levelname)s - %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )


def print_template(generator_type: str | None = None) -> None:
    """Print one complete template case to stdout (the validated blade case without a generator)."""
    print(render_template(generator_type) if generator_type else TEMPLATE_CONFIG, end="")


def list_generators() -> None:
    """List available mesh generators with descriptions."""
    print("\nAvailable mesh generators:")
    print("=" * 50)
    print("\n1. SquareShapeMesh")
    print("   2D rectangular mesh for plane stress/strain")
    print("   Node sets: left, right, top, bottom, corners")

    print("\n2. BoxSurfaceMesh")
    print("   3D box surface mesh for shell analysis")
    print("   Node sets: left, right, top, bottom, front, back")

    print("\n3. MultiFlapMesh")
    print("   Multiple flaps on a common base for FSI")
    print("   Node sets: bottom, flaps_left, flaps_right, flaps_top")

    print("\n4. RotorMesh")
    print("   Wind turbine rotor mesh from blade YAML definition")
    print("   Node sets: RootNodes_blade_N, allOuterShellNods_blade_N")

    print("\n5. BladeMesh")
    print("   Single wind turbine blade mesh from WindIO YAML definition")
    print("   Node sets: RootNodes, allOuterShellNods")
    print("   Material: auto-extracted composite properties from YAML sections")

    print("\n6. GmshBladeMesh (recommended for a single blade)")
    print("   Same blade mesher as BladeMesh, with every meshing option (web_min_thickness, tip_cap, ...)")
    print("   Node sets and material: as BladeMesh")

    print("\nUse --template --generator <name> for example configuration")


def validate_config(config_path: str) -> bool:
    """Validate configuration file without running."""
    from aeroelast.core.config import FSISimulationConfig, SolverType

    try:
        config = FSISimulationConfig.from_yaml(config_path)
        warnings = config.validate()

        print("Configuration validation:")
        print("=" * 50)
        print(config)

        if warnings:
            print("\nWarnings:")
            for w in warnings:
                print(f"  ⚠️  {w}")

        # Cross-validate against preCICE XML if applicable
        fsi_types = (
            SolverType.LINEAR_DYNAMIC_FSI.value,
            SolverType.LINEAR_DYNAMIC_FSI_ROTOR.value,
            SolverType.STRESS_STIFFENED_DYNAMIC_FSI.value,
        )
        if config.solver.type in fsi_types:
            precice_info = config.load_precice_config()
            if precice_info:
                precice_time = precice_info.time
                mismatches = []
                if precice_time.time_window_size and config.solver.time_step:
                    yaml_dt = config.solver.time_step
                    xml_dt = precice_time.time_window_size
                    if abs(yaml_dt - xml_dt) / max(abs(xml_dt), 1e-30) > 1e-6:
                        mismatches.append(f"time_step: YAML={yaml_dt:.2e} vs preCICE={xml_dt:.2e}")
                if precice_time.max_time and config.solver.total_time:
                    yaml_t = config.solver.total_time
                    xml_t = precice_time.max_time
                    if abs(yaml_t - xml_t) / max(abs(xml_t), 1e-30) > 1e-6:
                        mismatches.append(f"total_time: YAML={yaml_t:.2e} vs preCICE={xml_t:.2e}")
                if mismatches:
                    print("\n  ⚠ preCICE time parameter mismatch:")
                    for m in mismatches:
                        print(f"    {m}")
                    warnings.extend(mismatches)
                else:
                    print("\n  ✓ YAML ↔ preCICE time parameters match")

                if precice_info.rbf_mappings:
                    print(
                        f"\n  ℹ {len(precice_info.rbf_mappings)} RBF mapping(s) found"
                        " — run with --view or full run for radius validation against mesh"
                    )

        if not warnings:
            print("\n✓ Configuration is valid")
            return True
        return False

    except Exception as e:
        print(f"\n✗ Validation failed: {e}")
        return False


def main():
    """Main entry point for the CLI."""
    parser = argparse.ArgumentParser(
        description="Run FSI simulations from YAML configuration files.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  %(prog)s config.yaml                    Run simulation
  %(prog)s config.yaml --preview          Preview configuration
  %(prog)s --template > config.yaml       Generate template
  %(prog)s --template --generator MultiFlapMesh
  %(prog)s --list-generators              List available generators
        """,
    )

    parser.add_argument(
        "config",
        nargs="?",
        help="Path to YAML configuration file",
    )

    parser.add_argument(
        "--workdir",
        "-w",
        help="Working directory for simulation",
    )

    parser.add_argument(
        "--preview",
        "-p",
        action="store_true",
        help="Preview configuration without running",
    )

    parser.add_argument(
        "--validate",
        action="store_true",
        help="Validate configuration file",
    )

    parser.add_argument(
        "--view",
        action="store_true",
        help="Visualize the model configuration",
    )

    parser.add_argument(
        "--template",
        "-t",
        action="store_true",
        help="Print template configuration to stdout",
    )

    parser.add_argument(
        "--generator",
        "-g",
        choices=list(GENERATOR_TEMPLATES.keys()),
        help="Print the template case for this mesh generator (default: GmshBladeMesh, the validated blade case)",
    )

    parser.add_argument(
        "--list-generators",
        action="store_true",
        help="List available mesh generators",
    )

    parser.add_argument(
        "--verbose",
        "-v",
        action="store_true",
        help="Enable verbose logging",
    )

    parser.add_argument(
        "--export-ccx",
        metavar="FILE",
        help="Export model to CalculiX .inp format (mesh + composite materials + modal step)",
    )

    args = parser.parse_args()

    # Handle special commands first
    if args.template:
        print_template(args.generator)
        return 0

    if args.list_generators:
        list_generators()
        return 0

    # Require config file for other operations
    if not args.config:
        parser.print_help()
        return 1

    config_path = Path(args.config)
    if not config_path.exists():
        print(f"Error: Configuration file not found: {config_path}")
        return 1

    setup_logging(args.verbose)

    # Visualization
    if args.view:
        try:
            from aeroelast.solvers.fsi.runner import FSIRunner

            # Initialize runner but don't run simulation
            runner = FSIRunner(str(config_path), args.workdir)
            print("Visualizing model configuration...")
            runner.visualize()
            return 0
        except Exception as e:
            logging.error("Visualization failed: %s", e)
            return 1

    # Validate only
    if args.validate:
        return 0 if validate_config(str(config_path)) else 1

    # Preview configuration
    if args.preview:
        from aeroelast.core.config import FSISimulationConfig

        config = FSISimulationConfig.from_yaml(str(config_path))
        print(config)
        return 0

    # Export to CalculiX
    if args.export_ccx:
        try:
            from aeroelast.solvers.fsi.runner import FSIRunner

            runner = FSIRunner(str(config_path), args.workdir)
            num_modes = 10
            if runner.config.solver.num_modes:
                num_modes = runner.config.solver.num_modes
            # Use span direction from config; fall back to Z for shell blade models
            span_direction = None
            elem_cfg = getattr(runner.config, "elements", None)
            if elem_cfg is not None and getattr(elem_cfg, "span_direction", None) is not None:
                span_direction = tuple(float(v) for v in elem_cfg.span_direction)
            elif elem_cfg is not None and getattr(elem_cfg, "family", None) == "SHELL":
                span_direction = (0.0, 0.0, 1.0)
            runner.export_calculix(
                args.export_ccx, num_modes=num_modes, span_direction=span_direction
            )
            return 0
        except Exception as e:
            logging.exception("CalculiX export failed")
            print(f"\nError: {e}")
            return 1

    # Run simulation
    try:
        from aeroelast.solvers.fsi.runner import FSIRunner

        runner = FSIRunner(str(config_path), args.workdir)
        runner.run()
        return 0

    except KeyboardInterrupt:
        print("\nSimulation interrupted by user")
        return 130

    except Exception as e:
        logging.exception("Simulation failed")
        print(f"\nError: {e}")
        return 1


if __name__ == "__main__":
    sys.exit(main())
