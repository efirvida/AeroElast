"""Does each code see the same incoming wind once its own flap velocity is put back? fr = Vn/(1-a) (1P, sheared minus uniform) + i w flap(r).
Ours has no flap record per strip: the amplitude and phase at 0.986 R times OpenFAST's own shape. Then the same strip budget with the flap velocity separated."""
import sys, runpy, numpy as np, io, contextlib
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path('logs/dyn_shear/strip_gap.py')
O, F, rg, w, K, q, ca = g['O'], g['F'], g['rg'], g['w'], g['K'], g['q'], None
h1, z, qu, qs, fu, fs = (g[k] for k in ('h1', 'z', 'qu', 'qs', 'fu', 'fs')); om = g['rd'].OMEGA
u = h1(qs, fs['ux'])[1] - h1(qu, fu['ux'])[1]; uF = np.interp(rg, z, u.real) + 1j * np.interp(rg, z, u.imag)
P = lambda a, p: a * np.exp(1j * np.radians(p)); it = lambda x: np.interp(119.33, rg, x.real) + 1j * np.interp(119.33, rg, x.imag)
uO = uF * P(1.8732, -37.28) / it(uF); print('OpenFAST flap at 0.986 R', g['fm'](it(uF)), 'expected 1.5417 @ -29.31')
wO, wF = O['fr'][1] + 1j * om * uO, F['fr'][1] + 1j * om * uF; fm = g['fm']
wind = 10.59 * ((1 + rg / 150) ** .2 - (1 - rg / 150) ** .2) / 2
for x in (.3, .4, .5, .6, .7, .8, .9, .95, .98):
    j = np.argmin(abs(rg / 120.97 - x)); print(f'{x:4.2f} wind seen: ours {fm(wO[j])} | OpenFAST {fm(wF[j])} | shear law {wind[j]:.3f} | difference {fm(wO[j] - wF[j])} | difference of flap velocity {fm(1j * om * (uO - uF)[j])}')
ph, W, cp, sp, D, la, da, ind, rest = (g[k] for k in ('ph', 'W', 'cp', 'sp', 'D', 'la', 'da', 'ind', 'rest')); mA = .5 * (O['a'][0] + F['a'][0])
fl = -1j * om * (uO - uF) * (1 - mA) * cp / W / D
for lab, arm, N in (('thrust', 1., 'n'), ('torque', rg, 't')):
    ca = la * cp + da * sp if N == 'n' else la * sp - da * cp; cf = (-g['Cy'] if N == 'n' else g['Cx']) * D; I = lambda y: np.sum(y * arm * w)
    print(lab, 'other normal wind', fm(I(K * q * (ca + cf) * rest)), '| flap velocity', fm(I(K * q * (ca + cf) * fl)), '| rest', fm(I(K * q * (ca + cf) * (rest - fl))), '| gap', fm(I(1.0 * 0) + complex(*g['res'][[k for k in g['res'] if lab in k][0]]['gap'])))
