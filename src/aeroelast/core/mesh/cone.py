"""Blade precone applied to a mesh: one rotation about the hub, one helper.

L3 v2 closure S39 / T60 (``odd/tasks/l3-v2-closure.md`` L98-L99, option A).  The BEM carries the deck precone
(``bem.precone``, ElastoDyn sign: **negative = tip upwind**) but the shell was straight, so the centrifugal load,
``K_G`` / ``K_SP`` and the load projection acted on a blade with no cone.  The structure and the BEM-FSI fluid
participant now rotate the generated mesh once, after generation, with :func:`cone_mesh`; everything downstream reads
the coned coordinates (the Rust centrifugal / Coriolis / Euler terms use the general radial vector, no Rust change).

Frame of the mesh (checked on the windIO blade, L99 T60): the blade span is ``+z``, the rotor axis (downwind) is
``+y`` and the windIO prebend lies on ``-y`` (tip at y = -3.98 m, upwind).  An upwind precone ``c < 0`` therefore
carries the tip to ``-y``: ``R = R_x(-c)``, ``R z = (0, sin c, cos c)``.  The sign is fixed by the tests
(``tests/software/test_cone_mesh.py``, ``tests/validation/bem/test_production_load_conservation.py``), not by eye.

``precone = 0`` is the identity: the mesh is returned untouched (bit-identical coordinates) and
:func:`cone_directions` returns the input vectors exactly.
"""

from __future__ import annotations

import numpy as np

from aeroelast.core.config import BEMConfig, MeshGeneratorType


def cone_rotation(precone_deg: float) -> np.ndarray:
    """Rotation matrix of the cone: ``R_x(-precone)`` (about the tangential axis, ``+z`` -> ``(0, sin c, cos c)``).

    ``precone_deg`` is the deck sign (negative = tip upwind = ``-y`` on the mesh).  Exactly ``eye(3)`` for 0.
    """
    c = float(precone_deg)
    if c == 0.0:
        return np.eye(3)
    a = np.radians(-c)
    ca, sa = np.cos(a), np.sin(a)
    return np.array([[1.0, 0.0, 0.0], [0.0, ca, -sa], [0.0, sa, ca]])


def cone_directions(precone_deg: float, span=(0.0, 0.0, 1.0), normal=(0.0, 1.0, 0.0)):
    """``(span, normal)`` of the coned blade: the straight-blade vectors rotated by :func:`cone_rotation`.

    For ``precone_deg == 0`` the input vectors are returned as float arrays, unchanged (bit-identical, no matrix
    product).
    """
    span = np.asarray(span, dtype=float)
    normal = np.asarray(normal, dtype=float)
    if float(precone_deg) == 0.0:
        return span.copy(), normal.copy()
    rot = cone_rotation(precone_deg)
    return rot @ span, rot @ normal


def resolve_precone(bem_precone, structure_precone=None) -> float:
    """The single precone value: ``bem.precone``; a structure-side value that disagrees is an error.

    ``structure_precone`` is any other place a case states the cone (``None`` when there is none).  Silent
    disagreement would give the structure and the aerodynamics two geometries, so it fails loudly.
    """
    value = 0.0 if bem_precone is None else float(bem_precone)
    if structure_precone is not None and abs(float(structure_precone) - value) > 1e-12:
        raise ValueError(
            f"precone disagrees: bem.precone = {value} deg but the structure side states {float(structure_precone)} "
            "deg; bem.precone is the single source, drop the other value"
        )
    return value


def cone_pivot(hub_radius, rotation_center=None) -> tuple[float, float, float]:
    """The cone pivot, the hub ``(0, 0, -hub_radius)`` (S39 "about the hub"), checked against the rotor centre.

    ``hub_radius`` is ``bem.hub_radius`` and must be positive (its default 0 would put the pivot at the blade root).
    ``rotation_center`` is the structure's ``solver.rotor.rotation_center`` when there is one; disagreement is an error,
    because the rotation centre defaults to the origin and a coned case that forgot it would be coned about the wrong
    point without any other symptom.  Called only when the cone is on.
    """
    radius = 0.0 if hub_radius is None else float(hub_radius)
    if radius <= 0.0:
        raise ValueError(f"the coned structure needs bem.hub_radius > 0 (got {radius}); the cone pivots about the hub")
    pivot = (0.0, 0.0, -radius)
    if rotation_center is not None:
        center = tuple(float(v) for v in rotation_center)
        if len(center) != 3 or max(abs(a - b) for a, b in zip(center, pivot, strict=True)) > 1e-9:
            raise ValueError(
                f"solver.rotor.rotation_center = {list(center)} disagrees with the hub (0, 0, -bem.hub_radius) = "
                f"{list(pivot)}; the coned structure pivots about the hub"
            )
    return pivot


def structure_precone(bem_cfg, structure_precone=None) -> float:
    """The precone the structure is built with: ``bem.precone`` when ``bem.cone_structure`` is true, else 0.

    ``bem.cone_structure`` defaults to true (since 2026-12-28).  A case that sets ``bem.precone`` for the aerodynamics
    only says ``cone_structure: false`` and keeps its straight structure bit-for-bit.  The fluid and the structure YAML
    of one coupled case must both carry the same ``precone``, ``hub_radius`` and ``cone_structure``: a structure YAML
    without a ``bem`` block is not coned, because it states no precone.
    """
    if not bem_cfg or not bool(bem_cfg.get("cone_structure", BEMConfig.cone_structure)):
        return 0.0
    return resolve_precone(bem_cfg.get("precone", 0.0), structure_precone)


def check_cone_generator(precone_deg: float, generator_type) -> None:
    """``ValueError`` when a non-zero cone would be applied to a rotor mesh.

    The cone is one rigid rotation of the whole mesh about the hub of a single blade.  Applied to a ``RotorMesh`` it would
    tilt the rotor instead of coning its blades.
    """
    if float(precone_deg) != 0.0 and generator_type == MeshGeneratorType.ROTOR.value:
        raise ValueError(
            f"bem.precone = {float(precone_deg):g} deg cannot be applied to a RotorMesh: the cone rotates the mesh as one body, "
            "which is right for a single blade only. Set bem.cone_structure: false to keep the rotor straight (the precone "
            "then acts on the aerodynamics only), or use a single-blade mesh"
        )


def cone_mesh(mesh, precone_deg: float, center):
    """Rotate every node of ``mesh`` by the cone about ``center`` (the hub, e.g. ``(0, 0, -hub_radius)``), in place.

    Returns the same mesh.  ``precone_deg == 0`` leaves the coordinates untouched (bit-identical).  Node ids, element
    and node sets are unchanged: the cone is a rigid rotation of the whole blade, so a clamped root stays clamped
    and keeps its section plane's orientation relative to the span.
    """
    if float(precone_deg) == 0.0:
        return mesh
    center = np.asarray(center, dtype=float)
    rot = cone_rotation(precone_deg)
    coords = np.asarray(mesh.coords_array, dtype=float)
    mesh.coords_array = center + (coords - center) @ rot.T
    return mesh
