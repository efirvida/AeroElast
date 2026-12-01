"""L3 cross-model T1 diagnostic: Euler-Bernoulli static cantilever from the ElastoDyn blade distributions alone (no modal truncation).

Gravity g along -x_b, blade along z_b, flap/edge principal axes rotated by StrcTwst(z) from the section frame (the sign of the
rotation changes only the x-y coupling, not u_x under an x load).  Uses the blade's official ElastoDyn blade file read-only
(``Blade.ed_blade``); prints and writes the tip u_x [m] and the blade mass integral of that file.  Purpose: separate the ElastoDyn
modal-basis effect (OpenFAST run) from the effect of the ElastoDyn blade data, and give the cross-model mass table its ElastoDyn row.

python tools/l3xm_t1_ed_eb_check.py [--blade iea15] [--chord-divisions 20]      -> logs/l3xm/<blade>/N<N>/ed_lc1/eb_check.json
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'tools'))
import l3xm_blade as B  # noqa: E402

G = 9.81


def read_blade(path):
    """(n, 6) rows BlFract, PitchAxis, StrcTwst, BMassDen, FlpStff, EdgStff of an ElastoDyn blade file."""
    rows, on = [], False
    for line in Path(path).read_text().splitlines():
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


def blade_mass(path, length, n=20001):
    """Mass [kg] and first moment about the root [kg m] of the file's BMassDen over ``length`` (trapezoid on a fine z grid)."""
    d = read_blade(path)
    z = np.linspace(0, length, n)
    m = np.interp(z / length, d[:, 0], d[:, 3])
    return {"mass": float(np.trapezoid(m, z)), "first_moment": float(np.trapezoid(m * z, z))}


def tip_ux(path, length, n=20001):
    d = read_blade(path)
    z = np.linspace(0, length, n)
    f = lambda col: np.interp(z / length, d[:, 0], d[:, col])  # noqa: E731
    m, ei_f, ei_e, th = f(3), f(4), f(5), np.deg2rad(f(2))
    q = -m * G                                         # N/m along x_b
    # shear and moment about the section at z (moment of the load outboard of z about the y_b axis, load along x_b)
    cum = lambda y: np.concatenate([[0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(z))])  # noqa: E731
    shear = cum(q)[-1] - cum(q)                         # resultant outboard of z
    mom = cum(shear)[-1] - cum(shear)                   # moment of that resultant, integrated outboard
    # the bending moment vector M (about y_b) acts only along x loads: curvature in the (x,y) frame through the twisted principal axes
    c, s = np.cos(th), np.sin(th)
    kx = (c * c / ei_f + s * s / ei_e) * mom
    slope = cum(kx)
    ux = cum(slope)
    return float(ux[-1]), blade_mass(path, length, n)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    run = B.Run.from_args(ap.parse_args(argv))
    try:
        path = run.blade.require('ed_blade')
    except B.MissingBladeInput as exc:
        raise SystemExit(str(exc)) from exc
    length = run.blade.blade_length_m
    u, info = tip_ux(path, length)
    print(f'{run.blade.key} EB tip u_x from ElastoDyn blade data (no modal truncation): {u:.4f} m  blade mass {info["mass"]:.1f} kg  '
          f'first moment {info["first_moment"]:.0f} kg m')
    out = run.make('ed_lc1')
    (out / 'eb_check.json').write_text(json.dumps({'blade': run.blade.key, 'chord_divisions': run.n, 'ed_blade': str(path), 'length_m': length,
                                                   'gravity_ms2': G, 'tip_ux_m': u, **info}, indent=1) + '\n')
    B.print_todos(run.blade)


if __name__ == '__main__':
    main()
