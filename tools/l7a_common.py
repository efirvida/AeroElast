"""L3 v2 closure phase 7b, S35 (block A, T55): shared builders for the L5 production load measurements.

Everything here *reuses* the existing tooling and adds no estimator of its own to production:

* the production load: ``tools/l5_oneway_bd_parity.production_load`` recipe (the Fluid participant built as
  ``run_bem_fsi.main`` builds it from ``cases/l5_oneway_rated/fluid/fluid.yaml``, 36-azimuth mean, rebuilt branch), here
  with the participant exposed so that its BEM results, rings and solvers can be read (``mean_load``);
* the realisations: ``min-norm`` is the production default (``bem.wall_flow_realisation`` unset -> no element
  properties); ``wall-flow`` hands the projector the property map, as ``l3_w6_run`` does (``solve_rated(wall_flow=True)``);
* the deformed-geometry BEM evaluation of ``tools/l3_torque_sensitivity.evaluate`` / ``tools/l3_w6_run`` (rigid, deformed,
  twist_only, radius_only), evaluated on the *production* BEM solver (tilt -6, precone -4, windIO polars, 53 stations).

Mesh configuration actually built (state it, rule 9): ``gmsh_blade_from_config`` on the official windIO v2 yaml with the
config's ``skin_reference: mid``, ``chord_divisions: 20``, ``span_aspect: 1.0``, ``h_range [0.05, 0.25]`` -- the coupling
mesh (``allOuterShellNods`` subset, no web nodes); the shell structure is ``tests.support.v2_blade.build_v2_blade(0.25,
skin_reference="mid", mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=20)``, and ``production_cfg`` /
``coupling_index`` verify that the first is a vertex subset of the second (max distance < 1e-6 m).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "tools"))

import l5_oneway_bd_parity as bp  # noqa: E402  (existing tool, reused, never modified)

N_AZ = bp.N_AZ
CHORD_DIVISIONS = 20.0
SPAN_FRACTIONS = bp.SPAN_FRACTIONS


# ---------------------------------------------------------------------------------------------------------------
# production participant and load
# ---------------------------------------------------------------------------------------------------------------
def load_coupling():
    """``(cfg, cmesh, viz, ep_available)``: the L5 config and the coupling mesh as ``run_bem_fsi.main`` builds them."""
    from aeroelast.cli.run_bem_fsi import _build_mesh

    cfg = bp.production_cfg()
    cmesh, viz, ep = _build_mesh(cfg, bp.FLUID_YAML)
    return cfg, cmesh, viz, ep


def restrict_props(props, cmesh):
    """The property map restricted to the coupling mesh's element sets (``run_bem_fsi._element_properties_for``)."""
    return {name: p for name, p in props.items() if name in cmesh.element_sets}


def make_participant(cfg, cmesh, viz, element_properties):
    """The production Fluid participant; ``element_properties=None`` is the production default (min-norm)."""
    from aeroelast.solvers.bem.fsi_participant import build_from_config

    return build_from_config(cmesh, cfg, viz_mesh=viz, element_properties=element_properties)


def coupling_index(prod, mesh):
    """Index of every coupling node in the full shell mesh; raises unless the coupling mesh is a vertex subset of it."""
    from scipy.spatial import cKDTree

    Xc, Xf = np.asarray(prod._ref_coords), np.asarray(mesh.coords_array)
    dist, idx = cKDTree(Xf).query(Xc)
    if dist.max() > 1e-6 or len(np.unique(idx)) != len(Xc):
        raise RuntimeError(f"coupling mesh is not a vertex subset of the shell mesh: max dist {dist.max():.3e} m")
    return idx


def mean_load(prod, n_az=N_AZ):
    """Azimuth-mean production load on the coupling nodes and the per-azimuth BEM results.

    Same recipe as ``l5_oneway_bd_parity.production_loads`` (rebuilt branch: u = 1e-6 x on every node, one
    ``_compute_forces`` per azimuth, mean over ``n_az``), returning the participant's own ``BEMResult`` as well.
    """
    u = np.zeros((len(prod._ref_coords), 3))
    u[:, 0] = 1e-6
    acc = np.zeros_like(u)
    results = []
    for a in np.radians(np.arange(n_az) * 360.0 / n_az):
        prod._partner_theta = float(a)
        f, res = prod._compute_forces(u)
        acc += f / n_az
        results.append(res)
    return acc, results


def to_full(f_coupling, idx, n_full):
    f3 = np.zeros((n_full, 3))
    f3[idx] = f_coupling
    return f3


def enable_feedback(prod):
    """Switch the one-way config to the two feedback channels (the L3 ``deformed`` case); mutates the participant."""
    prod._bem_cfg["deformed_twist"] = True
    prod._bem_cfg["deformed_radius"] = True


def bem_eval(prod, r, twist):
    """Rotor thrust/torque/power [N, N m, W] of the production BEM on strip radii ``r`` and twist (``l3 evaluate``)."""
    solver, _ = prod._rebuild_bem_solver(r, twist)
    omega_rpm = prod._current_omega * 60.0 / (2.0 * np.pi)
    res = solver.compute(float(prod._bem_cfg["wind_speed"]), omega_rpm, float(prod._bem_cfg.get("pitch", 0.0)))
    return {"thrust": float(res.thrust), "torque": float(res.torque), "power": float(res.power)}


# ---------------------------------------------------------------------------------------------------------------
# section rotation readings on the production rings
# ---------------------------------------------------------------------------------------------------------------
def ring_z(prod):
    return np.array([float(prod._ref_coords[np.asarray(r), 2].mean()) for r in prod._strip_ring_indices])


def production_twist(prod, Uc):
    """Per-strip production section rotation [rad] about global +z (NaN where the ring defines none)."""
    out = np.full(len(prod._strip_ring_indices), np.nan)
    for k, ring in enumerate(prod._strip_ring_indices):
        v = prod._section_rotation(Uc, np.asarray(ring))
        out[k] = np.nan if v is None else v
    return out


def strip_tangents(prod, Uc, deformed, window=None):
    """Unit tangent of the strip-centroid line per strip: reference, or the deformed centroids (X + mean u of the ring).

    ``window=None``: ``np.gradient`` of the centroids over the arc length (one-sided at the ends); ``window=w`` (odd):
    the slope of a local least-squares line through the ``w`` nearest centroids (clipped at the ends), which does not
    amplify the centroid noise of the tip strips.
    """
    c = np.array([prod._ref_coords[np.asarray(r)].mean(0) + (Uc[np.asarray(r)].mean(0) if deformed else 0.0)
                  for r in prod._strip_ring_indices])
    s = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(c, axis=0), axis=1))])
    if window is None:
        t = np.column_stack([np.gradient(c[:, a], s) for a in range(3)])
    else:
        half, t = window // 2, np.empty_like(c)
        for k in range(len(c)):
            lo, hi = max(0, k - half), min(len(c), k + half + 1)
            A = np.column_stack([np.ones(hi - lo), s[lo:hi] - s[k]])
            t[k] = np.linalg.lstsq(A, c[lo:hi], rcond=None)[0][1]
    return t / np.linalg.norm(t, axis=1, keepdims=True)


def tangent_twist(prod, Uc, tangents):
    """Per-strip section rotation [rad] about the local tangent, same equal-weight affine fit as production."""
    from aeroelast.solvers.bem.section_contour import ring_section_rotation

    out = np.full(len(prod._strip_ring_indices), np.nan)
    for k, ring in enumerate(prod._strip_ring_indices):
        ring = np.asarray(ring)
        v = ring_section_rotation(prod._ref_coords[ring], Uc[ring], tangents[k])
        out[k] = np.nan if v is None else v
    return out


def twist_to_bem(prod, theta):
    """BEM twist [rad] for per-strip mesh-sense rotations; a strip without a reading keeps its reference twist."""
    return prod._ref_twist + prod._twist_mesh_to_bem * np.nan_to_num(theta)


# ---------------------------------------------------------------------------------------------------------------
# rigid bending rotation applied to rings (S35 d)
# ---------------------------------------------------------------------------------------------------------------
def rigid_rotation_field(X, axis, phi, X0=(0.0, 0.0, 0.0)):
    """u = phi * axis x (X - X0): a small rigid rotation of every point (the linearised field)."""
    return phi * np.cross(np.asarray(axis, float), np.asarray(X, float) - np.asarray(X0, float))


def bending_leak(prod, axis, phi):
    """Section rotation [rad] the production estimator reads on a rigid rotation about ``axis`` (expected 0), per strip."""
    U = rigid_rotation_field(prod._ref_coords, axis, phi)
    return production_twist(prod, U)


def ring_plane_slopes(points):
    """Least-squares plane z = a x + b y + c of a ring's nodes -> (a, b): the tilt through which bending leaks."""
    A = np.column_stack([points[:, 0], points[:, 1], np.ones(len(points))])
    return tuple(np.linalg.lstsq(A, points[:, 2], rcond=None)[0][:2])
