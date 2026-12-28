"""Shear increment (1P) of the section twist fed to the BEM along the span, both codes."""
import os, sys
import numpy as np
sys.path[:0] = ['.', 'tools']
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from tools import dynshear_read as rd
import l5tw_t5d_defs as DF
S = os.environ['SCRATCH']; RUN = {'u': S + '/l5_twoway/t126/cut_n20-11800099', 's': S + '/dyn_shear/n20-11802573'}
steps = np.arange(6000 - 1590, 6001, 10); col = (0, 3, 4, 6)
O = {}
for k, r in RUN.items():
    a = np.array([np.loadtxt(f'{r}/bem_fsi_results/{n / 100:g}/bem_sectional.csv', delimiter=',', skiprows=1, usecols=col) for n in steps]); O[k] = a
psi = rd.OMEGA * steps / 100
H = lambda y, p: np.array([rd.harmonics(p, y[:, j], 3)[1][0] for j in range(y.shape[1])])
M = lambda y, p: np.array([rd.harmonics(p, y[:, j], 3)[0] for j in range(y.shape[1])])
r = O['u'][..., 0].mean(0); dtw = H(O['s'][..., 1], psi) - H(O['u'][..., 1], psi)
kp, _, _ = DF.T4.kp_rows(DF.BD_MAIN.read_text()); z = np.asarray(DF.S.arc_to_z(kp[:, 0], kp[:, 2], DF.T4.qp_arcs()))
def of(n):
    t, p, _, d = rd.read_openfast(f'{S}/dyn_shear/of/{n}/deck/run.out'); m = rd.window(t, 2)
    rz = np.column_stack([DF.C5.wm_angle_deg(d[f'B1N{i:03d}_RDzr'][m]) for i in range(1, 52)]); return rz, p[m]
o = {}
for lab, a, b in (('unsteady', 'flex_u', 'flex_s'), ('quasi', 'flex_u_ua0_mu6', 'flex_s_ua0_mu6')):
    (yu, pu), (ys, ps) = of(a), of(b); o[lab] = (H(ys, ps) - H(yu, pu), M(yu, pu))
tw0 = None
print('sign: ours fed twist (CCBlade, + toward feather or stall as in the file); OpenFAST RDzr')
print(' r/R | ours 1P incr | OF unsteady | OF quasi [deg @ phase]')
f = lambda c: f"{abs(c):.4f} @ {np.degrees(np.angle(c)):7.2f}"
for x in (.3, .4, .5, .6, .7, .8, .9, .95):
    R = x * 120.97; c = np.interp(R, r, dtw.real) + 1j * np.interp(R, r, dtw.imag); q = [np.interp(R - 3.97, z, o[l][0].real) + 1j * np.interp(R - 3.97, z, o[l][0].imag) for l in o]
    print(f' {x:.2f} |', f(c), '|', f(q[0]), '|', f(q[1]))
fig, ax = plt.subplots(1, 2, figsize=(12, 4.6)); ax[0].plot(r / 120.97, abs(dtw), 'k-', label='AeroElast (fed to the BEM)'); 
for l, s in (('unsteady', 'C0--'), ('quasi', 'C1:')): ax[0].plot((z + 3.97) / 120.97, abs(o[l][0]), s, label='OpenFAST ' + l)
ax[0].set_ylabel('twist, once-per-rev increment [deg]'); ax[0].legend(); ax[0].grid(alpha=.3); ax[0].set_xlabel('r/R')
ax[1].plot(r / 120.97, np.degrees(np.angle(dtw)), 'k-'); ax[1].plot((z + 3.97) / 120.97, np.degrees(np.angle(o['quasi'][0])), 'C1:'); ax[1].plot((z + 3.97) / 120.97, np.degrees(np.angle(o['unsteady'][0])), 'C0--'); ax[1].set_ylabel('phase [deg]'); ax[1].grid(alpha=.3); ax[1].set_xlabel('r/R')
plt.tight_layout(); plt.savefig('logs/dyn_shear/fig/twist_n20.png', dpi=75)
np.savez('logs/dyn_shear/twist_n20.npz', r=r, ours=dtw, z=z, of_unsteady=o['unsteady'][0], of_quasi=o['quasi'][0])
