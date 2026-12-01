"""L3 cross-model T1 diagnostic: Euler-Bernoulli static cantilever from the ElastoDyn blade distributions alone (no modal truncation).

Gravity g along -x_b, blade along z_b, flap/edge principal axes rotated by StrcTwst(z) from the section frame (the sign of the
rotation changes only the x-y coupling, not u_x under an x load).  Uses the official ElastoDyn blade file read-only; prints the
tip u_x [m].  Purpose: separate the ElastoDyn modal-basis effect (OpenFAST run) from the effect of the ElastoDyn blade data.

python tools/l3xm_t1_ed_eb_check.py
"""
import numpy as np
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BLADE = ROOT / 'tests/IEA15MW/of_bd_modal/ed_blade.dat'
L, G = 117.0, 9.81


def read_blade(path):
    rows, on = [], False
    for line in path.read_text().splitlines():
        if line.split()[:1] == ['BlFract']:
            on = True
            continue
        if on and line.strip() and not line.strip().startswith('(-)'):
            try:
                rows.append([float(v) for v in line.split()[:6]])
            except ValueError:
                break
        elif on and line.strip().startswith('---'):
            break
    return np.array(rows)


def tip_ux(n=20001):
    d = read_blade(BLADE)
    z = np.linspace(0, L, n)
    f = lambda col: np.interp(z / L, d[:, 0], d[:, col])
    m, ei_f, ei_e, th = f(3), f(4), f(5), np.deg2rad(f(2))
    q = -m * G                                         # N/m along x_b
    # shear and moment about the section at z (moment of the load outboard of z about the y_b axis, load along x_b)
    mom = np.zeros(n)
    cum = lambda y: np.concatenate([[0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(z))])
    shear = cum(q)[-1] - cum(q)                         # resultant outboard of z
    mom = cum(shear)[-1] - cum(shear)                   # moment of that resultant, integrated outboard
    # the bending moment vector M = (M about y_b) acts only along x loads: curvature in the (x,y) frame through the twisted principal axes
    c, s = np.cos(th), np.sin(th)
    kx = (c * c / ei_f + s * s / ei_e) * mom
    slope = cum(kx)
    ux = cum(slope)
    return ux[-1], {"mass": float(np.trapezoid(m, z)), "first_moment": float(np.trapezoid(m * z, z))}


if __name__ == '__main__':
    u, info = tip_ux()
    print(f'EB tip u_x from ElastoDyn blade data (no modal truncation): {u:.4f} m  blade mass {info["mass"]:.1f} kg  '
          f'first moment {info["first_moment"]:.0f} kg m')
