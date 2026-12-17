"""L5 T64 (S5, S11) -- verifier regression: the projector's weights re-derived from bem.f90 / ccblade.py by hand.

The expected weights are written here from the statements of CCBlade (constructor: first/last station on Rhub/Rtip moved to the 1 % / 99 %
point, last station's precurve/presweep interpolated at the 99 % point, tip node carries the ORIGINAL last value; thrustTorque: trapezoid over
the path [Rhub, r..., Rtip] with zero end loads; the path length uses r, precurve, presweep and not the precone).  Nothing is read from
``ccblade_strip_lengths`` or from the worker's helpers.  Non-uniform station spacing (the worker's synthetic blades are uniform).
"""
from __future__ import annotations

import dataclasses

import numpy as np
import pytest

pytest.importorskip("ccblade")
pytest.importorskip("_aeroelast")
from ccblade import _bem  # noqa: E402

from aeroelast.solvers.bem.engine import BEMSolver  # noqa: E402
from aeroelast.solvers.bem.force_projection import ccblade_strip_lengths  # noqa: E402
from tests.validation.bem import test_load_frame_local_tangent as lf  # noqa: E402
from tests.validation.bem.test_force_projection import _make_uniform_bem_result  # noqa: E402


def _hand_weights(r, precurve, presweep, rhub, rtip):
    r = np.asarray(r, float)
    n = len(r)
    c0 = np.zeros(n) if precurve is None else np.asarray(precurve, float)
    w0 = np.zeros(n) if presweep is None else np.asarray(presweep, float)
    nd = (r - r[0]) / (r[-1] - r[0])
    rr, c, w = r.copy(), c0.copy(), w0.copy()
    if rhub == r[0]:
        rr[0] = np.interp(min(0.01, nd[:2].mean()), nd, r)
    if rtip == r[-1]:
        rr[-1] = np.interp(max(0.99, nd[-2:].mean()), nd, r)
    c[-1] = np.interp(max(0.99, nd[-2:].mean()), nd, c0)
    w[-1] = np.interp(max(0.99, nd[-2:].mean()), nd, w0)
    R, C, W = np.r_[rhub, rr, rtip], np.r_[0.0, c, c0[-1]], np.r_[0.0, w, w0[-1]]
    ds = np.sqrt(np.diff(R) ** 2 + np.diff(C) ** 2 + np.diff(W) ** 2)
    out = np.zeros(n + 2)
    out[:-1] += 0.5 * ds
    out[1:] += 0.5 * ds
    return out[1:-1]


def _nonuniform(ends_on_hub_and_tip: bool):
    blade = lf._prebent_blade(-1.5, ends_on_hub_and_tip)
    st = list(blade.stations)
    eta = np.linspace(0.0, 1.0, len(st))
    r0, r1 = st[0].r, st[-1].r
    newr = r0 + (r1 - r0) * (eta + 0.2 * eta * (1 - eta) * np.sin(2 * np.pi * eta))
    xi = (newr - r0) / (r1 - r0)
    st = [dataclasses.replace(s, r=float(newr[i]), prebend=float(-1.5 * xi[i] ** 2), sweep=float(0.8 * xi[i] ** 2)) for i, s in enumerate(st)]
    return dataclasses.replace(blade, stations=st)


@pytest.mark.parametrize("ends_on_hub_and_tip", [True, False])
@pytest.mark.parametrize("precone_deg", [lf.PRECONE_DEG, 0.0])
@pytest.mark.parametrize("use_presweep", [False, True])
def test_projector_applies_ccblades_integral_with_hand_derived_weights(ends_on_hub_and_tip, precone_deg, use_presweep):
    blade = _nonuniform(ends_on_hub_and_tip)
    _, projector = lf._projector(blade, precone_deg)
    rotor = BEMSolver(blade, precone=precone_deg, use_presweep=use_presweep).rotor
    n = len(blade.stations)
    eta = np.linspace(0.0, 1.0, n)
    bem = dataclasses.replace(_make_uniform_bem_result(blade, 1.0, 1.0), Np=900 * (1 + 0.7 * np.cos(3 * eta) + 0.3 * eta), Tp=250 * (1.1 - 0.6 * eta**2))
    sweep = blade.sweep if use_presweep else None
    hand = _hand_weights(blade.r, blade.prebend, sweep, blade.hub_radius, blade.tip_radius)
    lengths = ccblade_strip_lengths(blade.r, blade.prebend, sweep, blade.hub_radius, blade.tip_radius)
    np.testing.assert_allclose(lengths, hand, rtol=1e-12, atol=0.0)
    crv = np.zeros(n) if rotor.precurve is None else rotor.precurve
    swp = np.zeros(n) if rotor.presweep is None else rotor.presweep
    t, _y, _z, q, _m = _bem.thrusttorque(bem.Np, bem.Tp, rotor.r, crv, swp, rotor.precone, rotor.Rhub, rotor.Rtip, rotor.precurveTip, rotor.presweepTip)
    forces = projector.project(bem, strip_lengths=lengths)
    assert forces[:, 1].sum() / t - 1.0 == pytest.approx(0.0, abs=1e-12)
    x_az_r = np.r_[rotor.Rhub, rotor.r, rotor.Rtip]
    z_az = (x_az_r * np.cos(rotor.precone) + np.r_[0.0, crv, rotor.precurveTip] * np.sin(rotor.precone))[1:-1]
    th = np.asarray(projector._rotor_tangential_dir)
    q_strip = sum(float((forces[s.node_indices] @ th).sum()) * z_az[k] for k, s in enumerate(projector._strips))
    assert q_strip / q - 1.0 == pytest.approx(0.0, abs=1e-12)
