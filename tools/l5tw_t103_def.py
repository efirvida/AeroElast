"""L5 T103 (odd/tasks/l5-two-way.md T93 -> T103; README logs/l5_twoway/t103/README.md): definition C, AeroDyn's torque / thrust definition, applied to any per-length strip load.

What AeroDyn does with a BEM_Mod 1 strip load (sources opened in OpenFAST v5.0.0, README section 1.1):

* the load per unit length in the annulus frame is ``(Cx q c, -Cy q c, 0)`` and ``(0, 0, Cm q c^2)`` (``AeroDyn.f90:4097-4128``: ``Cz = Cmx = Cmy = 0`` for BEM_Mod 1, ``BEMT.f90:1394-1404``);
* the annulus frame is the section rotated by its cant ``kappa`` only (``AeroDyn.f90:3839-3890``: toe and twist set to zero), so in the rotor-plane ``p`` system (x along the shaft, downwind;
  y tangential; z radial) with ``theta`` the angle of the node's axis from the rotor plane, positive downwind (``theta = precone + kappa``): normal ``(cos theta, 0, -sin theta)``, axis
  ``(sin theta, 0, cos theta)``, tangential ``y`` unchanged (``p_loads``);
* the loads are lumped on the nodes with ``Lump_Line2_to_Point`` (consistent weights of the REFERENCE element lengths, ``ModMesh_Mapping.f90:5019-5151``) and moved to the hub with the node positions
  (``Transfer_Loads_Point_to_Point``, ``:3026-3106``); the shaft torque is the x component: ``sum (y F_z - z F_y) + sum M_x`` (``definition_c``, the T80 ``rebuild_blade``).

The strip-weight evaluation of ours (``strip_resultants``: CCBlade's trapezoid weights, no consistent lumping) and the bookkeeping helpers sit here too.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t4_shape as S  # noqa: E402
import l5tw_t80_reverse_swap as T80  # noqa: E402

element_lengths = T80.element_lengths


def theta(precone_deg: float, kappa_deg) -> np.ndarray:
    """Angle of the node's axis from the rotor plane, radians, positive downwind: precone plus the cant ``kappa`` (both in degrees)."""
    return np.radians(float(precone_deg) + np.asarray(kappa_deg, float))


def p_loads(np_, tp_, mp_, theta_dir, theta_axis, s_m: float = 1.0):
    """Per-unit-length force and moment in the ``p`` system from the strip loads ``Np`` (normal), ``Tp`` (tangential), ``Mp`` (about the axis).

    ``theta_dir``: angle of the axis the NORMAL load is perpendicular to; ``theta_axis``: angle of the axis the MOMENT acts about (the two are separate arguments so a code that keeps one of them fixed can be
    evaluated).  ``Tp`` is along the root-frame tangential with AeroDyn's sign (``Fy = -Tp``) and never rotates.  ``s_m`` fixes the sign of ``Mp`` against AeroDyn's ``Cm``.  Shapes ``(n,)`` -> ``(n, 3)``.
    """
    np_, tp_, mp_, td, ta = (np.asarray(v, float) for v in (np_, tp_, mp_, theta_dir, theta_axis))
    f = np.column_stack([np_ * np.cos(td), -tp_, -np_ * np.sin(td)])
    m = float(s_m) * np.column_stack([mp_ * np.sin(ta), np.zeros_like(mp_), mp_ * np.cos(ta)])
    return f, m


def definition_c(pos, f, m, L=None) -> dict:
    """Blade hub resultants about the shaft of per-length loads ``f``, ``m`` (``(n, 3)``) on the nodes ``pos``: consistent lumping on the element lengths ``L`` (default: the lengths of ``pos``; the
    REFERENCE lengths in AeroDyn, so a caller that wants other weights passes them) and the hub transfer.  ``thrust``, ``torque_force`` (the force resultant at the node positions), ``torque_full`` (adds the lumped moment)."""
    pos = np.asarray(pos, float)
    length = element_lengths(pos) if L is None else np.asarray(L, float)
    r = T80.rebuild_blade(pos, length, np.asarray(f, float), np.asarray(m, float))
    return {k: float(v) for k, v in r.items()}


def strip_resultants(pos, f, m, w) -> dict:
    """Ours: the load of strip ``k`` is ``f_k w_k`` at the position ``pos_k`` (CCBlade's trapezoid weights ``w``, no lumping), the same resultants as :func:`definition_c`."""
    pos, w = np.asarray(pos, float), np.asarray(w, float)[:, None]
    ff, mm = np.asarray(f, float) * w, np.asarray(m, float) * w
    t_force = float((pos[:, 1] * ff[:, 2] - pos[:, 2] * ff[:, 1]).sum())
    return {"thrust": float(ff[:, 0].sum()), "torque_force": t_force, "torque_full": t_force + float(mm[:, 0].sum())}


def root_axial_force(np_, w, theta_dir) -> float:
    """Spanwise (toward the tip) component of the normal loads at the root, ``-sum Np w sin(theta)``: positive when the load is applied along an upwind-coned axis, negative along a downwind-deflected one."""
    return float(-(np.asarray(np_, float) * np.asarray(w, float) * np.sin(np.asarray(theta_dir, float))).sum())


def d_pp(flex: dict, rigid: dict) -> dict:
    """D1 (power) / D2 (torque) / D3 (thrust) in pp of the rigid value of the same channel, for the channels both dicts carry."""
    names = {"power": "D1", "torque": "D2", "thrust": "D3"}
    return {names[k]: 100.0 * (float(flex[k]) / float(rigid[k]) - 1.0) for k in names if k in flex and k in rigid}


def resample(z_from, values, z_to) -> np.ndarray:
    """PCHIP, clamped at the ends (``l5tw_t4_shape.shape_at``, the interpolant that put our field on the AeroDyn nodes in T80)."""
    return np.asarray(S.shape_at(z_from, values, z_to), float)


def aerodyn_node_loads(rundir: Path) -> dict:
    """Window means (last whole revolution, three blades) of the node loads of the stored T80 twins ``rundir/{flex,rigid}/run.out`` in the ``p`` system, with the node positions of their blade files.

    Per case: ``pos`` (n, 3), ``f``, ``m`` (n, 3, per unit length), ``z`` (``BlSpn``).  Linear in the loads, so :func:`definition_c` of the means is the mean of the per-sample values."""
    out = {}
    for case in T80.CASES:
        d = Path(rundir) / case
        names, data = S.read_fast_out(d / "run.out")
        win = T80.last_rev_mask(data[:, names.index("Time")])
        nodes = T80.ad_blade_nodes((d / "IEA-15-240-RWT_AeroDyn15_blade.dat").read_text())
        ed = (d / "ElastoDyn.dat").read_text()
        pos = T80.p_frame_positions(nodes["z"], nodes["crv"], nodes["swp"], T80.ed_value(ed, "HubRad"), T80.ed_value(ed, "PreCone(1)"))
        nn = len(nodes["z"])
        f = np.stack([T80.node_channel(names, data, c, T80.BLADES, nn)[win].mean(axis=(0, 1)) for c in ("Fxp", "Fyp", "Fzp")], axis=-1)
        m = np.stack([T80.node_channel(names, data, c, T80.BLADES, nn)[win].mean(axis=(0, 1)) for c in ("Mxp", "Myp", "Mzp")], axis=-1)
        out[case] = {"pos": pos, "f": f, "m": m, "z": np.asarray(nodes["z"], float)}
    return out
