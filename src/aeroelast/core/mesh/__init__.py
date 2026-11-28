"""
Mesh package for aeroelast.

This package provides comprehensive mesh handling capabilities including:
- Mesh entities (Node, MeshElement, NodeSet, ElementSet)
- Mesh model (MeshModel)
- Mesh generators (SquareShapeMesh, BoxSurfaceMesh, MultiFlapMesh, BladeMesh, RotorMesh)
- Axisymmetric turbine components (TowerMesh, HubMesh, NacelleMesh)
- I/O functions for various file formats

Usage
-----
>>> from aeroelast.core.mesh import MeshModel, Node, MeshElement
>>> from aeroelast.core.mesh import SquareShapeMesh, BladeMesh, RotorMesh

Creating a simple rectangular mesh:

>>> mesh = SquareShapeMesh.create_rectangle(width=1.0, height=2.0, nx=10, ny=20)
>>> mesh.view()

Creating a wind turbine blade mesh:

>>> blade_mesh = BladeMesh("blade_definition.yaml", element_size=0.05)
>>> mesh = blade_mesh.generate(renumber="rcm")

Creating a wind turbine rotor mesh:

>>> rotor_mesh = RotorMesh("blade_definition.yaml", n_blades=3, hub_radius=1.5)
>>> mesh = rotor_mesh.generate(renumber="rcm")

Creating a CFD blade surface (no shear webs) and turbine components:

>>> surface = BladeMesh("blade_definition.yaml", include_webs=False).generate()
>>> tower = TowerMesh.from_windio("turbine.yaml").generate()
>>> body = NacelleMesh.from_windio("turbine.yaml").generate()

Loading and saving meshes:

>>> mesh.save("my_mesh.h5")
>>> loaded_mesh = MeshModel.load("my_mesh.h5")
"""

# Selection utilities
from aeroelast.core.mesh import selectors

# Core entities
from aeroelast.core.mesh.entities import (
    ELEMENT_NODES_MAP,
    ElementSet,
    ElementType,
    MeshElement,
    Node,
    NodeSet,
)

# Mesh generators
from aeroelast.core.mesh.generators import (
    BladeMesh,
    BoxSurfaceMesh,
    CylindricalSurfaceMesh,
    HyperbolicParaboloidMesh,
    MultiFlapMesh,
    RaaschHookMesh,
    RotorHubMesh,
    RotorMesh,
    SphericalSurfaceMesh,
    SquareShapeMesh,
)

# Axisymmetric turbine components (tower, nacelle body)
from aeroelast.core.mesh.components import (
    HubDefinition,
    NacelleMesh,
    NacelleDefinition,
    TowerDefinition,
    TowerMesh,
    TurbineDefinition,
    build_revolved_shell,
    read_windio_components,
)

# Full turbine assembly (blades + hub/nacelle + tower, separate meshes)
from aeroelast.core.mesh.turbine import TurbineMesh, TurbineMeshes

# I/O functions
from aeroelast.core.mesh.io import (
    load_hdf5,
    load_mesh,
    load_pickle,
    write_ccx_mesh,
    write_gmsh_mesh,
    write_hdf5,
    write_mesh,
    write_meshio,
    write_pickle,
    write_plot3d,
)

# Main mesh model
from aeroelast.core.mesh.model import MeshModel

# Blade precone (S39)
from aeroelast.core.mesh.cone import (
    cone_directions,
    cone_mesh,
    cone_pivot,
    cone_rotation,
    resolve_precone,
    structure_precone,
)

# Utility functions
from aeroelast.core.mesh.utils import (
    boolean_union_meshes,
    close_open_boundaries,
    detect_open_boundaries,
)

__all__ = [
    # Blade precone
    "cone_mesh",
    "cone_pivot",
    "cone_rotation",
    "cone_directions",
    "resolve_precone",
    "structure_precone",
    # Entities
    "Node",
    "MeshElement",
    "NodeSet",
    "ElementSet",
    "ElementType",
    "ELEMENT_NODES_MAP",
    # Model
    "MeshModel",
    # Generators
    "SquareShapeMesh",
    "BoxSurfaceMesh",
    "MultiFlapMesh",
    "BladeMesh",
    "RotorMesh",
    "RotorHubMesh",
    "CylindricalSurfaceMesh",
    "HyperbolicParaboloidMesh",
    "RaaschHookMesh",
    "SphericalSurfaceMesh",
    # Axisymmetric components
    "TowerMesh",
    "NacelleMesh",
    "TowerDefinition",
    "HubDefinition",
    "NacelleDefinition",
    "TurbineDefinition",
    "build_revolved_shell",
    "read_windio_components",
    # Turbine assembly
    "TurbineMesh",
    "TurbineMeshes",
    # Writers
    "write_mesh",
    "write_meshio",
    "write_plot3d",
    "write_ccx_mesh",
    "write_gmsh_mesh",
    "write_hdf5",
    "write_pickle",
    # Readers
    "load_mesh",
    "load_hdf5",
    "load_pickle",
    # Utilities
    "selectors",
    "detect_open_boundaries",
    "close_open_boundaries",
    "boolean_union_meshes",
]
