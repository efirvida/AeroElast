"""Rigid rotor of chapter 4: AeroDyn's total against our distributed load summed with two integration rules, same 50 stations."""
import sys, tempfile; from pathlib import Path
import numpy as np
sys.path.insert(0, '.')
import tests.validation.bem.test_bem_openfast_parity as p
from aeroelast.solvers.bem.force_projection import ccblade_prebend_cone, ccblade_strip_lengths
drv = p.ob.aerodyn_driver_of(p.ob.find_openfast_bin()); C = np.deg2rad(p.ob.IEA15MW_PRECONE_DEG)
with tempfile.TemporaryDirectory() as td:
    td = Path(td); pr = p.ob.write_bem_primary(p.PRIMARY, td / 'AD.dat'); deck = p.ob.build_blade_aero_from_aerodyn(pr); refs = p.ob.parse_aerodyn_outs(p.ob.run_aerodyn_driver(drv, p.ob.write_aerodyn_dvr(td / 'c.dvr', pr, p.CASES, dt=.25, tmax=40.), td))
    s = p.BEMSolver(deck, shear_exp=0.0, rho=1.225, mu=1.464e-5, precone=p.ob.IEA15MW_PRECONE_DEG, tilt=p.ob.IEA15MW_SHAFT_TILT_DEG, hub_height=p.ob.IEA15MW_HUB_HEIGHT)
    r, pb = deck.r, deck.prebend; L = ccblade_strip_lengths(r, pb, None, deck.hub_radius, deck.tip_radius); sl = ccblade_prebend_cone(r, pb, deck.hub_radius, deck.tip_radius)
    ds = np.hypot(np.diff(r), np.diff(pb)); w = np.append(ds, 0) / 2 + np.insert(ds, 0, 0) / 2
    print('stations', len(r), 'last three', r[-3:], 'Rhub, Rtip', deck.hub_radius, deck.tip_radius, '| length CCBlade', L.sum(), 'trapezoid', w.sum()); print('largest length differences at', [(round(r[i], 2), round(L[i] - w[i], 3)) for i in np.argsort(-abs(L - w))[:5]])
    for c, f in zip(p.CASES, refs):
        q = [s.compute(*c, azimuth=30. * i) for i in range(12)]; Np, Tp = np.mean([x.Np for x in q], 0), np.mean([x.Tp for x in q], 0); arm = r * np.cos(C) - pb * np.sin(C)
        T = [3 * np.sum(Np * k * np.cos(C + sl)) for k in (L, w)]; Q = [3 * np.sum(Tp * k * arm) for k in (L, w)]
        print(c, 'thrust, %% of AeroDyn: CCBlade total %.3f, its rule on our strips %.3f, trapezoid of all stations %.3f' % tuple(100 * (x / f.thrust - 1) for x in (q[0].thrust, *T)), '| torque %.3f %.3f %.3f' % tuple(100 * (x / f.torque - 1) for x in (q[0].torque, *Q)), '| last loads N/m', Np[-3:].round(0))
