"""Exact strip-wise origin of the 1P gap (ours - OpenFAST quasi-steady): Fn = 1/2 rho c W^2 Cn, Ft likewise; which of W^2, twist, inflow angle and polar carries it.
Inflow angle phi = alpha + theta; the normal wind through the disc W sin(phi) is split into induction and the rest (blade velocity, position)."""
import os, sys, re, glob, json
import numpy as np
sys.path[:0] = ['.', 'tools']
from tools import dynshear_read as rd
import l5tw_t5d_defs as DF
S = os.environ['SCRATCH']; tag = sys.argv[1] if len(sys.argv) > 1 else 'n20'
RUN = {'n20': (S + '/l5_twoway/t126/cut_n20-11800099', S + '/dyn_shear/n20-11802573'), 'n30': (S + '/l5_twoway/t126/cut_n30-11800097', S + '/dyn_shear/n30-11802574')}[tag]
D = np.pi / 180; steps = np.arange(6000 - 1580, 6001, 10); psi0 = rd.OMEGA * steps / 100
def h1(p, y): m, h = [], []; r = [rd.harmonics(p, y[:, j], 4) for j in range(y.shape[1])]; return np.array([a for a, _ in r]), np.array([b[0] for _, b in r])
def ours(run):
    a = np.array([np.loadtxt(f'{run}/bem_fsi_results/{n / 100:g}/bem_sectional.csv', delimiter=',', skiprows=1) for n in steps]); g = dict(zip('r dr c tw Np Tp al cl cd cn ct a ap W Re cm Mp L'.split(), np.moveaxis(a, 2, 0)))
    g['c'] = g['c']; return psi0, g
kp, _, _ = DF.T4.kp_rows(DF.BD_MAIN.read_text()); z = np.asarray(DF.S.arc_to_z(kp[:, 0], kp[:, 2], DF.T4.qp_arcs())) + 3.97
def openfast(name):
    deck = f'{S}/dyn_shear/of/{name}/deck'; f = open(deck + '/run.out')
    for l in f:
        if l.startswith('Time'): break
    n = [x.strip() for x in l.split('\t')]; next(f); d = np.loadtxt(f); t = d[:, 0]; m = rd.window(t, 2); ix = {k: i for i, k in enumerate(n)}
    p = np.unwrap(np.radians(d[:, ix['Azimuth']])); q = lambda k, N, pre: d[:, [ix[f'{pre}{i:03d}{k}'] for i in range(1, N + 1)]]
    g = {a: q(b, 50, 'AB1N') for a, b in dict(W='Vrel', al='Alpha', cn='Cn', ct='Ct', Np='Fn', Tp='Ft', a='AxInd', Fx='Fx', Fy='Fy').items()}
    g['rz'] = q('_RDzr', 51, 'B1N'); ang = DF.C5.wm_angle_deg(g['rz']); g['rz'] = np.asarray(ang); g['ux'] = q('_TDxr', 51, 'B1N')
    g['Np'], g['Tp'] = g['Fx'], g['Fy']  # AeroDyn's Fn, Ft are normal and tangential to the chord; ours refer to the rotor plane, as Fx, Fy
    return p[m], {k: v[m] for k, v in g.items()}, deck
pu, ou = ours(RUN[0]); ps, os_ = ours(RUN[1]); qu, fu, deck = openfast('flex_u_ua0_mu6'); qs, fs, _ = openfast('flex_s_ua0_mu6')
bl = re.search(r'"([^"]+)"\s+ADBlFile\(1\)', open(deck + '/AeroDyn15.dat').read()).group(1); bl = bl if os.path.isabs(bl) else os.path.join(deck, bl)
rows = [l.split() for l in open(bl) if re.match(r'^\s*[-+]?\d\.\d+[eE]?', l) and len(l.split()) >= 7]; rows = np.array([[float(x) for x in r[:7]] for r in rows]); rA, chord, twA = rows[:, 0] + 3.97, rows[:, 5], rows[:, 4]
print('AeroDyn nodes', len(rA), 'span', rA[[0, -1]], 'ours', ou['r'].mean(0)[[0, -1]], 'chord max diff', np.abs(np.interp(ou['r'].mean(0), rA, chord) - ou['c'].mean(0)).max())
r0 = ours_r = np.linspace(0, 1, 1); 
inc = lambda a, b, k: (h1(a[0], a[1][k])[0], h1(b[0], b[1][k])[1] - h1(a[0], a[1][k])[1], h1(b[0], b[1][k])[0])
def fields(u, s, own):
    out = {}
    for g in (u[1], s[1]):
        if not own: g['cn'], g['ct'] = g['Np'] / (.5 * 1.225 * chord * g['W'] ** 2), g['Tp'] / (.5 * 1.225 * chord * g['W'] ** 2)
        g['W2'] = g['W'] ** 2
        th = g['tw'] if own else twA + np.array([np.interp(rA, z, -x) for x in g['rz']])   # nose-down positive, deg; RDzr nose-up positive
        g['th'] = th; g['ph'] = g['al'] + th; g['Vn'] = g['W'] * np.sin(g['ph'] * D); g['Vt'] = g['W'] * np.cos(g['ph'] * D); g['fr'] = g['Vn'] / np.clip(1 - g['a'], .3, None)
    for k in ('W2', 'al', 'cn', 'ct', 'Np', 'Tp', 'th', 'ph', 'Vn', 'Vt', 'a', 'fr', 'W'): out[k] = inc(u, s, k)
    return out
o, f = fields((pu, ou), (ps, os_), True), fields((qu, fu), (qs, fs), False)
r = ou['r'].mean(0); L = ou['L'].mean(0); rg = rA
def onto(x): return np.interp(rg, r, x.real) + 1j * np.interp(rg, r, x.imag)
O = {k: (onto(v[0] + 0j).real, onto(v[1])) for k, v in o.items()}; F = {k: (v[0], v[1]) for k, v in f.items()}
w = np.gradient(rg); rho = 1.225; K = .5 * rho * chord
fm = lambda c: f'{abs(c):9.4g} @ {np.degrees(np.angle(c)):7.1f}'
print('mean / 1P increment by station: ours | OpenFAST qs')
for x in (.4, .6, .8, .9, .95):
    j = np.argmin(abs(rg / 120.97 - x)); print(f' r/R {x}:'); [print(f'   {k:3s} mean {O[k][0][j]:9.4g} {F[k][0][j]:9.4g} | 1P {fm(O[k][1][j])} | {fm(F[k][1][j])} | diff {fm(O[k][1][j] - F[k][1][j])}') for k in ('Np', 'W2', 'cn', 'al', 'th', 'ph', 'Vn', 'Vt', 'a', 'fr')]
res = {}
ph = .5 * (O['ph'][0] + F['ph'][0]) * D; q = .5 * (O['W2'][0] + F['W2'][0]); W = np.sqrt(q); fr = .5 * (O['fr'][0] + F['fr'][0]); cp, sp = np.cos(ph), np.sin(ph)
Cx, Cy = .5 * (O['cn'][0] + F['cn'][0]), .5 * sum(np.sign(np.sum(X['ct'][0] * rg)) * X['ct'][0] for X in (O, F))
def liftdrag(X):  # lift and drag 1P of one code from its forces in the rotor plane, mean angle of its own
    sg = np.sign(np.sum(X['ct'][0] * rg)); p = X['ph'][0] * D; cx, cy, dx, dy, dp = X['cn'][0], sg * X['ct'][0], X['cn'][1], sg * X['ct'][1], X['ph'][1] * D
    return dx * np.cos(p) + dy * np.sin(p) + (-cx * np.sin(p) + cy * np.cos(p)) * dp, dx * np.sin(p) - dy * np.cos(p) + (cx * np.cos(p) + cy * np.sin(p)) * dp
(lo, do), (lf, df) = liftdrag(O), liftdrag(F); ao, af = O['al'][1], F['al'][1]; am = .5 * (ao + af)
la, da = .5 * (lo / ao + lf / af), .5 * (do / ao + df / af)
dal, dth, dph = ao - af, O['th'][1] - F['th'][1], O['ph'][1] - F['ph'][1]; dvn, dvt = O['Vn'][1] - F['Vn'][1], O['Vt'][1] - F['Vt'][1]; dind = -(O['a'][1] - F['a'][1]) * fr
ind, rest, tan = dind * cp / W / D, (dvn - dind) * cp / W / D, -dvt * sp / W / D
for lab, N, c, arm in (('thrust [N]', 'Np', 'cn', 1.0), ('torque [N m]', 'Tp', 'ct', rg)):
    sg = [np.sign(np.sum(X[N][0] * arm * w)) for X in (O, F)]; I = lambda y: np.sum(y * arm * w)
    ga, gb = I(O[N][1] * sg[0]), I(F[N][1] * sg[1]); gap = ga - gb; n = N == 'Np'
    ca = la * cp + da * sp if n else la * sp - da * cp                    # d C / d alpha at fixed inflow angle, per deg
    cf = (-Cy if n else Cx) * D                                            # turning of the lift with the inflow angle, per deg
    mean = lambda k, m: sg[m] * (O, F)[m][k][0]; onep = lambda k, m: sg[m] * (O, F)[m][k][1]
    dl, dd = (lo / ao - lf / af) * am, (do / ao - df / af) * am
    pt = {'elastic twist': K * q * ca * -dth, 'induction': K * q * (ca + cf) * ind, 'other normal wind (flap velocity, position)': K * q * (ca + cf) * rest, 'tangential wind': K * q * (ca + cf) * tan,
          'dynamic pressure': K * .5 * (mean(c, 0) + mean(c, 1)) * (O['W2'][1] - F['W2'][1]), 'polar followed (lift, drag slopes)': K * q * (dl * cp + dd * sp if n else dl * sp - dd * cp),
          'different mean state': K * (O['W2'][0] - F['W2'][0]) * .5 * (onep(c, 0) + onep(c, 1)) + K * (mean(c, 0) - mean(c, 1)) * .5 * (O['W2'][1] + F['W2'][1])}
    # the same mean-state term inside the direction of lift: both codes turn the lift about their own mean angle
    pt['different mean state'] = pt['different mean state'] + K * q * .5 * ((lo + lf) * ((np.cos(O['ph'][0] * D) - np.cos(F['ph'][0] * D)) if n else (np.sin(O['ph'][0] * D) - np.sin(F['ph'][0] * D)))) + K * q * ((0.0 if n else O['cn'][0] - F['cn'][0]) * .5 * (O['ph'][1] + F['ph'][1]) * D)
    tot = sum(I(v) for v in pt.values()); print(f'\n{lab}: ours {fm(ga)} OpenFAST {fm(gb)} gap {fm(gap)}; sum of the parts {fm(tot)}; unexplained {100 * abs(gap - tot) / abs(gap):.1f} % of the gap')
    for k, v in pt.items(): x = I(v); print(f'   {k:46s} {fm(x)}   along the gap {100 * (x * np.conj(gap)).real / abs(gap) ** 2:+6.1f} %')
    res[lab] = {k: [I(v).real, I(v).imag] for k, v in pt.items()} | {'ours': [ga.real, ga.imag], 'openfast': [gb.real, gb.imag], 'gap': [gap.real, gap.imag]}
json.dump(res, open(f'logs/dyn_shear/strip_gap_{tag}.json', 'w'), indent=1)
