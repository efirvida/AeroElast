#!/usr/bin/env python3
"""L5 two-way T4 / S4: the deformed out-of-plane shape channel -- pure helpers (shape extraction and composition).

Frames and signs (the only ones used here)
-----------------------------------------
* ``prebend`` / AeroDyn ``BlCrvAC`` / BeamDyn ``kp_xr`` / windIO ``reference_axis.x``: metres, in the **blade root frame**
  (z along the coned span axis, x normal to it, positive downwind = pressure side at zero pitch), so **negative = upwind**;
  the tip of the IEA 15 MW blade is at -4 m.  Our BEM (``engine.BEMSolver``) passes ``precurve = +prebend`` to CCBlade (its frame has x
  downwind) together with the precone / tilt converted to that frame (L5 T45; before T45 it passed ``-prebend`` next to the deck-sign precone).
* Flap deflection: BeamDyn ``TDxr`` (m), same frame, **positive downwind**.  The deformed reference axis is
  ``prebend + TDxr`` (``compose_shape``); no sign flip, no cone rotation (``TDxr`` is already normal to the coned axis).
* Edge deflection: BeamDyn ``TDyr`` (m), IEC blade y, positive toward the trailing edge = AeroDyn ``BlSwpAC`` positive.
* ``BlCrvAng`` (deg) is ``atan(d BlCrvAC / d BlSpn)`` (checked on the deck file in ``tools/l5tw_t4_run.py``).
* Axial: ``TDzr`` (m, along the blade z): the deformed radius ``r + TDzr``; the two-way feedback of production feeds this
  (and only this) as ``deformed_radius``.

BeamDyn reports its 51 output nodes at quadrature points; their span position is the cumulative polyline arc length of the
reference nodes (``tools/openfast_flexible_rated_reference.py``), converted to the blade ``z`` through the key-point polyline
(``arc_to_z``).
"""

from __future__ import annotations

import numpy as np


def read_fast_out(path):
    """``(names, data)`` of an OpenFAST text output (header row 7, units row 8, data from row 9)."""
    lines = open(path).read().split("\n")
    names = lines[6].split()
    data = np.array([[float(x) for x in ln.split()] for ln in lines[8:] if ln.strip()])
    return names, data


def window_mean(t, y, t_end, length):
    """Mean of ``y`` over ``(t_end - length, t_end]`` (whole revolutions in the callers); returns ``(mean, std, n)``."""
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    m = (t > t_end - length + 1e-9) & (t <= t_end + 1e-9)
    if not m.any():
        raise ValueError("empty averaging window")
    return float(y[m].mean()), float(y[m].std()), int(m.sum())


def arc_to_z(kp_x, kp_z, s):
    """Blade ``z`` at cumulative polyline arc length ``s`` along the key-point polyline ``(kp_x, kp_z)``."""
    kp_x = np.asarray(kp_x, float)
    kp_z = np.asarray(kp_z, float)
    arc = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(kp_x), np.diff(kp_z)))])
    return np.interp(np.asarray(s, float), arc, kp_z)


def shape_at(z_nodes, values, z_query):
    """Profile ``values`` given at ``z_nodes`` evaluated at ``z_query``: monotone cubic (PCHIP), clamped at the ends."""
    from scipy.interpolate import PchipInterpolator

    z_nodes = np.asarray(z_nodes, float)
    order = np.argsort(z_nodes)
    f = PchipInterpolator(z_nodes[order], np.asarray(values, float)[order], extrapolate=False)
    zq = np.clip(np.asarray(z_query, float), z_nodes.min(), z_nodes.max())
    return f(zq)


def compose_shape(base, deflection):
    """Deformed axis coordinate = reference axis coordinate + deflection (same frame, same sign): ``base + deflection``."""
    base = np.asarray(base, float)
    deflection = np.asarray(deflection, float)
    if base.shape != deflection.shape:
        raise ValueError(f"shape mismatch {base.shape} vs {deflection.shape}")
    return base + deflection


def to_ccblade_precurve(prebend):
    """CCBlade ``precurve`` as ``engine.BEMSolver`` hands it over (CCBlade's own frame, x downwind) from the windIO prebend: ``+prebend``.

    Before T45 this was ``-prebend`` (the mirrored frame of the old hand-off, with the deck-sign precone).  No tool calls it; the T4 / T30 / T31 tools
    build CCBlade through ``BEMSolver`` and need no conversion of their own.
    """
    return np.asarray(prebend, float).copy()


def crv_ang_deg_after(crv_ang_deg, z, deflection):
    """``BlCrvAng`` (deg) of the axis shifted by ``deflection(z)``: ``atan(tan(ang_old) + d deflection / dz)``."""
    slope = np.tan(np.radians(np.asarray(crv_ang_deg, float))) + np.gradient(np.asarray(deflection, float), np.asarray(z, float))
    return np.degrees(np.arctan(slope))


def shell_profile(z, flap_m, z_query):
    """The shell (l3-v2 production one-way) flap profile through the origin: ``(0, 0)`` plus the given stations, PCHIP."""
    z = np.concatenate([[0.0], np.asarray(z, float)])
    f = np.concatenate([[0.0], np.asarray(flap_m, float)])
    return shape_at(z, f, z_query)


def inextensible_axial(z, prebend, flap, edge=None):
    """Axial displacement ``u_s(z) = z_def(z) - z`` [m] of an inextensible axis bent by ``flap`` (and ``edge``).

    Arc length is conserved: ``z_def' = sqrt(1 + y0'^2 - (y0' + v')^2 - w'^2)`` with ``y0`` the prebend, ``v`` the flap
    deflection and ``w`` the edge deflection, all functions of the undeformed ``z``; ``z_def(0) = 0`` (clamped root).  This
    is the first-order prebent-axis straightening plus the second-order shortening that production feeds as
    ``deformed_radius`` (``fsi_participant._span_shortening``).  Negative for a bent blade.
    """
    z = np.asarray(z, float)
    y0 = np.asarray(prebend, float)
    v = np.asarray(flap, float)
    w = np.zeros_like(z) if edge is None else np.asarray(edge, float)
    dy0 = np.gradient(y0, z)
    dv = np.gradient(v, z)
    dw = np.gradient(w, z)
    rad = np.clip(1.0 + dy0**2 - (dy0 + dv) ** 2 - dw**2, 0.0, None)
    g = np.sqrt(rad)
    zdef = np.concatenate([[0.0], np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(z))])
    return zdef - (z - z[0])
