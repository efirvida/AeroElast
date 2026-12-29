"""Our BEM driven by a RECORDED blade motion at every azimuth, wake free: OpenFAST's own (quasi-steady run), then with parts replaced by ours.
If the motion of OpenFAST gives OpenFAST's loads, the aerodynamics and the way the deformation enters the BEM are cleared and the whole gap is structural motion."""
import os, sys, copy, json
from concurrent.futures import ProcessPoolExecutor
import numpy as np, yaml
sys.path[:0] = ['.', 'tools']
from tools import dynshear_read as rd
import l5tw_t5d_defs as DF
from aeroelast.models.blade.aerodynamics import load_blade_aero
from aeroelast.solvers.bem.engine import BEMSolver
from aeroelast.solvers.bem.force_projection import ccblade_prebend_cone, ccblade_strip_lengths
S = os.environ['SCRATCH']; NH, NAZ, om = 3, 24, rd.OMEGA
c0 = yaml.safe_load(open('cases/dyn_shear/n20/fluid.yaml')); b = c0['bem']
aero = load_blade_aero(c0['blade_file'], default_re=b['default_re'], neuralfoil_model=b['neuralfoil_model'], hub_radius=b['hub_radius'], n_blades=3, viterna_ar=b['viterna_ar'], viterna_confidence_threshold=b['viterna_confidence_threshold'])
r = aero.r; pre0, sw0, tw0 = aero.prebend.copy(), aero.sweep.copy(), aero.twist.copy(); cone = np.deg2rad(b['precone'])
kp, _, _ = DF.T4.kp_rows(DF.BD_MAIN.read_text()); z = np.asarray(DF.S.arc_to_z(kp[:, 0], kp[:, 2], DF.T4.qp_arcs())) + 3.97
def H(p, y):  # (1 + NH, stations): mean and complex amplitudes at the BEM stations
    q = [rd.harmonics(p, y[:, j], 4) for j in range(y.shape[1])]; return np.array([[m for m, _ in q]] + [[h[k] for _, h in q] for k in range(NH)], complex)
at = lambda x, a: np.array([np.interp(r, x, k.real) + 1j * np.interp(r, x, k.imag) for k in a])
def motion_of(name):
    t, p, load, d = rd.read_openfast(f'{S}/dyn_shear/of/{name}/deck/run.out'); m = rd.window(t, 2); col = lambda k: np.column_stack([d[f'B1N{i:03d}_{k}'][m] for i in range(1, 52)])
    return dict(flap=at(z, H(p[m], col('TDxr'))), edge=at(z, H(p[m], col('TDyr'))), twist=at(z, H(p[m], -DF.C5.wm_angle_deg(col('RDzr'))))), {k: rd.harmonics(p[m], load[k][m], 4) for k in ('thrust', 'torque', 'flap', 'edge')}
def twist_ours(run):
    n = np.arange(6000 - 1580, 6001, 10); a = np.array([np.loadtxt(f'{run}/bem_fsi_results/{i / 100:g}/bem_sectional.csv', delimiter=',', skiprows=1, usecols=(0, 3)) for i in n])
    h = H(om * n / 100, a[..., 1]); h[0] -= np.degrees(tw0); return h
def fields(mo, psi):
    ex = lambda h, w=False: (0 if w else h[0].real) + sum(((1j * k * om if w else 1) * h[k] * np.exp(1j * k * psi)).real for k in range(1, NH + 1))
    f, e = ex(mo['flap']), ex(mo['edge']); g = lambda y: np.gradient(y, r); dz = g(pre0) * g(f) + .5 * (g(f) ** 2 + g(e) ** 2); short = np.concatenate([[0], np.cumsum(.5 * (dz[1:] + dz[:-1]) * np.diff(r))])
    return f, e, ex(mo['twist']), short, ex(mo['flap'], True), ex(mo['edge'], True)
def one(a):
    mo, shear, psi, vel = a; f, e, t, sh, vf, ve = fields(mo, psi); x = copy.deepcopy(aero); rn = np.maximum(r - sh, aero.hub_radius)
    for k, s in enumerate(x.stations): s.r, s.twist, s.prebend, s.sweep = rn[k], tw0[k] + np.radians(t[k]), pre0[k] + f[k], sw0[k] + e[k]
    x.rotor_radius = max(aero.tip_radius + rn[-1] - r[-1], rn.max()); assert np.allclose(x.r, rn) and np.allclose(x.prebend, pre0 + f)
    s = BEMSolver(x, rho=b['air_density'], mu=b['dynamic_viscosity'], precone=b['precone'], tilt=b['tilt'], yaw=0.0, hub_height=b['hub_height'], shear_exp=shear, use_presweep=True)
    q = s.compute(b['wind_speed'], om * 30 / np.pi, 0.0, azimuth=float(np.degrees(psi)), structural_velocity=(vf, -ve) if vel else None)
    L = ccblade_strip_lengths(x.r, x.prebend, x.sweep, x.hub_radius, x.tip_radius); sl = ccblade_prebend_cone(x.r, x.prebend, x.hub_radius, x.tip_radius)
    return np.sum(q.Np * L * np.cos(cone + sl)), np.sum(q.Tp * L * (x.r * np.cos(cone) - x.prebend * np.sin(cone)))
psis = np.arange(NAZ) * 2 * np.pi / NAZ
def fm(c): return f'{abs(c):10.5g} @ {np.degrees(np.angle(c)):7.2f}'
if __name__ == '__main__':
    U, Lu = motion_of('flex_u_ua0_mu6'); V, Ls = motion_of('flex_s_ua0_mu6'); R = json.load(open('logs/dyn_shear/coupled_n20.json'))
    Tu, Ts = twist_ours(S + '/l5_twoway/t126/cut_n20-11800099'), twist_ours(S + '/dyn_shear/n20-11802573')
    P = lambda a, p: a * np.exp(1j * np.radians(p)); zero = {k: 0 * v for k, v in U.items()}
    # our flap and edge: only the point at 0.986 R is recorded; the 1P increment takes OpenFAST's shape, scaled there
    amp = json.loads(open('logs/dyn_shear/replay_tip.json').read())
    def ours_tip(M0, M1, k):
        d = M1[k][1] - M0[k][1]; i = lambda x: np.interp(119.33, r, x.real) + 1j * np.interp(119.33, r, x.imag); out = M1[k].copy(); out[1] = M0[k][1] + d * P(*amp[k]) / i(d); return out
    swap = lambda M, **k: {**M, **k}
    osc = V['twist'].copy(); osc[1:] = U['twist'][1:] + Ts[1:] - Tu[1:]
    case = {'rigid': (zero, zero, True), 'OpenFAST motion': (U, V, True), 'without the velocity': (U, V, False), 'our twist, oscillation only': (U, swap(V, twist=osc), True), 'our twist, mean and oscillation': (swap(U, twist=Tu), swap(V, twist=Ts), True),
            'our flap': (U, swap(V, flap=ours_tip(U, V, 'flap')), True), 'our edge': (U, swap(V, edge=ours_tip(U, V, 'edge')), True),
            'all ours': (swap(U, twist=Tu), swap(V, twist=Ts, flap=ours_tip(U, V, 'flap'), edge=ours_tip(U, V, 'edge')), True)}
    jobs = [(m, s, p, v) for u, w, v in case.values() for m, s in ((u, 0.0), (w, 0.2)) for p in psis]
    with ProcessPoolExecutor(4) as ex: y = np.array(list(ex.map(one, jobs, chunksize=6))).reshape(len(case), 2, NAZ, 2)
    ref = {k: Ls[k][1][0] - Lu[k][1][0] for k in Lu}; print('OpenFAST', {k: fm(v) for k, v in ref.items()}, 'mean thrust', Ls['thrust'][0], 'torque', Ls['torque'][0]); out = {}
    for i, n in enumerate(case):
        o = [rd.harmonics(psis, y[i, 1, :, j], 3)[1][0] - rd.harmonics(psis, y[i, 0, :, j], 3)[1][0] for j in (0, 1)]; out[n] = [[x.real, x.imag] for x in o]
        e = [f'{100 * (abs(x) / abs(ref[k]) - 1):+6.2f} % {np.degrees(np.angle(x / ref[k])):+6.2f} deg' for x, k in zip(o, ('thrust', 'torque'))]
        print(f'{n:34s} thrust {fm(o[0])} ({e[0]}) torque {fm(o[1])} ({e[1]}) mean {y[i, 1, :, 0].mean():.5g} {y[i, 1, :, 1].mean():.5g}')
    json.dump({'openfast': {k: [v.real, v.imag] for k, v in ref.items()}, **out}, open('logs/dyn_shear/replay.json', 'w'), indent=1)
