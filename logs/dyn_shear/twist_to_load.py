"""How much 1P thrust and torque does the 1P twist difference (ours - OpenFAST quasi-steady) make? Linear response of our BEM to a twist profile, wake (induction) free to follow."""
import copy, sys
import numpy as np, yaml
sys.path.insert(0, '.')
from aeroelast.models.blade.aerodynamics import load_blade_aero
from aeroelast.solvers.bem.engine import BEMSolver
from aeroelast.solvers.bem.force_projection import ccblade_prebend_cone, ccblade_strip_lengths
b = yaml.safe_load(open('cases/dyn_shear/n20/fluid.yaml')); c = b['bem']
aero = load_blade_aero(b['blade_file'], default_re=c['default_re'], neuralfoil_model=c['neuralfoil_model'], hub_radius=c['hub_radius'], n_blades=3, viterna_ar=c['viterna_ar'], viterna_confidence_threshold=c['viterna_confidence_threshold'])
d = np.load('logs/dyn_shear/twist_n20.npz'); r = aero.r
ci = lambda x, y: np.interp(r, x, y.real) + 1j * np.interp(r, x, y.imag)
ours, of = ci(d['r'], d['ours']), -ci(d['z'] + 3.97, d['of_quasi'])  # RDzr is nose-up positive, the BEM twist nose-down positive
cone = np.deg2rad(c['precone']); L = ccblade_strip_lengths(r, aero.prebend, aero.sweep, aero.hub_radius, aero.tip_radius); sl = ccblade_prebend_cone(r, aero.prebend, aero.hub_radius, aero.tip_radius); arm = r * np.cos(cone) - aero.prebend * np.sin(cone)
def loads(dt):
    a = copy.deepcopy(aero)
    for s, x in zip(a.stations, dt): s.twist = s.twist + np.radians(x)  # AeroStation.twist is in rad
    assert np.allclose(a.twist - aero.twist, np.radians(dt)) and np.abs(aero.twist).max() < 0.5
    s = BEMSolver(a, rho=c['air_density'], mu=c['dynamic_viscosity'], precone=c['precone'], tilt=c['tilt'], yaw=0.0, hub_height=c['hub_height'], shear_exp=0.0, use_presweep=True)
    q = [s.compute(c['wind_speed'], 7.56, 0.0, azimuth=p) for p in range(0, 360, 45)]
    return np.array([np.mean([np.sum(x.Np * L * np.cos(cone + sl)) for x in q]), np.mean([np.sum(x.Tp * L * arm) for x in q])])
z0 = loads(0 * r); resp = lambda t: (loads(t.real) - z0) + 1j * (loads(t.imag) - z0)
f = lambda z: f"{abs(z):.5g} @ {np.degrees(np.angle(z)):.1f}"
P = lambda a, p: a * np.exp(1j * np.radians(p))
# velocity channel: flap velocity i w u, u(r) = tip difference x normalised shape of OpenFAST's own shear increment (same shape assumed for ours)
import os
from tools import dynshear_read as rd
R = {k: rd.read_openfast(os.environ['SCRATCH'] + f'/dyn_shear/of/flex_{k}_ua0_mu6/deck/run.out') for k in 'us'}
def h(k, j):
    t, p, _, q = R[k]; m = rd.window(t, 2); return rd.harmonics(p[m], q[f'B1N{j:03d}_TDxr'][m])[1][0]
u = np.array([h('s', j) - h('u', j) for j in range(1, 52)]); shape = np.interp(r, d['z'] + 3.97, abs(u)) / np.interp(115.36 + 3.97, d['z'] + 3.97, abs(u))
v = 1j * rd.OMEGA * (P(1.8732, -37.28) - P(1.5417, -29.31)) * shape
base = BEMSolver(aero, rho=c['air_density'], mu=c['dynamic_viscosity'], precone=c['precone'], tilt=c['tilt'], yaw=0.0, hub_height=c['hub_height'], shear_exp=0.0, use_presweep=True)
def vel(w):
    q = [base.compute(c['wind_speed'], 7.56, 0.0, azimuth=p, structural_velocity=(w, 0 * w)) for p in range(0, 360, 45)]
    return np.array([np.mean([np.sum(x.Np * L * np.cos(cone + sl)) for x in q]), np.mean([np.sum(x.Tp * L * arm) for x in q])])
dv = (vel(v.real) - z0) + 1j * (vel(v.imag) - z0)
obs = (P(85002, -26.93) - P(75845, -20.22), P(1.5649e6, -27.15) - P(1.6377e6, -22.51))
dt = resp(ours - of)
for n, o, a, e in zip(('thrust [N]', 'torque [N m]'), obs, dt, dv):
    print(n, '| observed', f(o), '| twist', f(a), '| flap velocity', f(e), '| both', f(a + e), '| left', f(o - a - e), f'= {100 * abs(o - a - e) / abs(o):.0f} % of the gap')
