"""L5 T105 step 3 machinery (``tools/l5tw_t105_blade.py``), validated on the canonical box BEFORE any blade number.  Written BEFORE the module existed (RED first).

* ``flows_for_sources``: for the unit-shear sources of the T97 solver (``ea * (rel @ B^-1 e_h)``) the zero-twist flows have the resultant force (0, 1) and the torque ``c_sc`` of the T97
  solution (the same linear system, generalised to arbitrary sources);
* ``taper_tau``: the two-part torque per unit bending moment of a tapered section (transverse components of the axial loads of the inclined walls about the shear centre + the torque of the
  zero-twist flows of the M-proportional sources) from networks at three stations: for the homothetic canonical box it equals ``-(s'/s) c_sc`` (the closed form of README section 2) and its
  edgewise counterpart is zero by symmetry (h_sc = 0); for s' = 0 it vanishes.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import l5tw_t97_shear_centre as SC  # noqa: E402
import l5tw_t105_blade as BL  # noqa: E402
import l5tw_t105_core as C  # noqa: E402


def box_net(s=1.0):
    """The canonical box wall network scaled by ``s`` (positions x s, ``E t ds`` x s^2, compliance ``ds / G t`` unchanged)."""
    G = C.E / (2.0 * (1.0 + C.NU))
    b, a = C.B_MID, C.A_MID
    pts = [(-b / 2, -a / 2), (b / 2, -a / 2), (b / 2, a / 2), (-b / 2, a / 2), (-b / 2, -a / 2)]
    ts = [C.T_FL, C.T_TE, C.T_FL, C.T_LE]
    br = [SC.polyline_branch([pts[i], pts[i + 1]], [C.E * ts[i]], [G * ts[i]], 100, i, (i + 1) % 4) for i in range(4)]
    out = []
    for x in br:
        out.append(SC.Branch(x.u, x.v, x.d * s, x.pos * s, x.posq * s, x.ea * s * s, x.comp.copy()))
    return SC.Network(4, out)


def unit_sources(net, e):
    ea = np.concatenate([b.ea for b in net.branches])
    pos = np.concatenate([b.pos for b in net.branches])
    ec = (ea[:, None] * pos).sum(0) / ea.sum()
    rel = pos - ec
    B = (ea[:, None] * rel).T @ rel
    return ea * (rel @ np.linalg.solve(B, e))


def test_flows_reproduce_the_t97_unit_shear_solution():
    net = box_net()
    sol = SC.solve(net)
    f = BL.flows_for_sources(net, unit_sources(net, np.array([0.0, 1.0])))
    assert f["force"] == pytest.approx([0.0, 1.0], abs=1e-9)
    assert f["moment"] == pytest.approx(sol.c_sc, rel=1e-9)
    f = BL.flows_for_sources(net, 3.0 * unit_sources(net, np.array([0.0, 1.0])))
    assert f["moment"] == pytest.approx(3.0 * sol.c_sc, rel=1e-9)  # linear in the sources


def test_tau_of_the_homothetic_box_is_minus_s_prime_over_s_c_sc():
    d = 0.01  # scale step
    sp_over_s = -1.0 / C.TAPER_LEN  # at s = 1: s'/s = -1/40 per m
    lo, mid, hi = box_net(1.0 - d), box_net(1.0), box_net(1.0 + d)
    dz2 = 2.0 * d / (-sp_over_s)  # z-distance between lo and hi: s = 1 - z / 40
    tau = BL.taper_tau(lo, mid, hi, dz2_signed=-dz2)
    sol = SC.solve(mid)
    assert tau["tau_h"] == pytest.approx(-sp_over_s * sol.c_sc, rel=5e-3)
    assert abs(tau["tau_c"]) <= 2e-3 * abs(tau["tau_h"])
    # both parts are needed in general: for the homothetic box the flow part about the shear centre vanishes, the axial part carries it
    assert abs(tau["flows_h"]) <= 2e-3 * abs(tau["tau_h"])


def test_no_taper_no_correction():
    n = box_net()
    tau = BL.taper_tau(n, n, n, dz2_signed=1.0)
    assert tau["tau_h"] == pytest.approx(0.0, abs=1e-12) and tau["tau_c"] == pytest.approx(0.0, abs=1e-12)


def test_twist_increment_integral():
    z = np.linspace(0.0, 10.0, 101)
    T = np.full_like(z, 2.0)  # torque rate source [N m]
    gj = np.full_like(z, 4.0)
    assert BL.twist_increment(z, T, gj, 6.0) == pytest.approx(np.degrees(2.0 / 4.0 * 6.0), rel=1e-12)
