"""L3 cross-model T1 diagnostic: Euler-Bernoulli static cantilever from the ElastoDyn blade distributions alone (no modal truncation).

Gravity g along -x_b, blade along z_b, flap/edge principal axes rotated by StrcTwst(z) from the section frame (the sign of the
rotation changes only the x-y coupling, not u_x under an x load).  Uses the blade's official ElastoDyn blade file read-only
(``Blade.ed_blade``); prints and writes the tip u_x [m] and the blade mass integral of that file.  Purpose: separate the ElastoDyn
modal-basis effect (OpenFAST run) from the effect of the ElastoDyn blade data, and give the cross-model mass table its ElastoDyn row.

python tools/l3xm_t1_ed_eb_check.py [--blade iea15] [--chord-divisions 20]      -> logs/l3xm/<blade>/N<N>/ed_lc1/eb_check.json

``ritz_modes`` (T8c) adds the third reading: the ElastoDyn three-mode basis (BldFl1Sh, BldFl2Sh, BldEdgSh polynomials of the same file) used as a
Rayleigh-Ritz basis on the file's EI and mass, i.e. what ElastoDyn solves without OpenFAST: parked frequencies and the static gravity tip.  It
separates "the blade data" (``tip_ux``, EB) from "the polynomial mode shapes" (this) when an OpenFAST ElastoDyn run disagrees with the data.
"""
from __future__ import annotations

import argparse
import json
import re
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


def read_mode_shapes(path):
    """{'F1': [c2..c6], 'F2': [...], 'E1': [...]}: the polynomial coefficients (x = z / L, powers 2..6) of the ElastoDyn blade file."""
    text = Path(path).read_text()
    out = {}
    for key, label in (('F1', 'BldFl1Sh'), ('F2', 'BldFl2Sh'), ('E1', 'BldEdgSh')):
        coef = [re.search(rf'^[ \t]*(\S+)[ \t]+{re.escape(label)}\({k}\)', text, flags=re.M) for k in range(2, 7)]
        if not all(coef):
            raise ValueError(f'{label}(2..6) not all found in {path}')
        out[key] = [float(mt[1]) for mt in coef]
    return out


def ritz_modes(path, length, n=20001):
    """Parked frequencies [Hz] and static gravity tip u_x [m] (g along -x_b) of the file's three polynomial modes as a Ritz basis.

    Stiffness K_i = int EI_i phi_i''^2 dz (flap modes on EI_flap, edge on EI_edge, principal axes rotated by StrcTwst), mass M_ij = int m phi_i phi_j (d_i . d_j),
    load f_i = -g int m phi_i d_i.x; modes are labelled by the dominant generalised coordinate.  No pitch-axis offset, no centre-of-mass offset, no
    ElastoDyn nodal quadrature (BldNodes): a reproduction of ElastoDyn's basis, not of its code."""
    d = read_blade(path)
    shapes = read_mode_shapes(path)
    z = np.linspace(0, length, n)
    x = z / length
    f = lambda col: np.interp(x, d[:, 0], d[:, col])  # noqa: E731
    m, ei_f, ei_e, th = f(3), f(4), f(5), np.deg2rad(f(2))
    names = ['F1', 'F2', 'E1']
    phi = {k: sum(c * x ** (j + 2) for j, c in enumerate(v)) for k, v in shapes.items()}
    d2 = {k: sum(c * (j + 2) * (j + 1) * x ** j for j, c in enumerate(v)) / length**2 for k, v in shapes.items()}
    dirs = {'F1': (np.cos(th), np.sin(th)), 'F2': (np.cos(th), np.sin(th)), 'E1': (-np.sin(th), np.cos(th))}
    tr = lambda y: np.trapezoid(y, z)  # noqa: E731
    stiff = np.diag([tr((ei_e if k == 'E1' else ei_f) * d2[k] ** 2) for k in names])
    mass = np.array([[tr(m * phi[a] * phi[b] * (dirs[a][0] * dirs[b][0] + dirs[a][1] * dirs[b][1])) for b in names] for a in names])
    w2, vec = np.linalg.eig(np.linalg.solve(mass, stiff))
    label = {'F1': '1F', 'F2': '2F', 'E1': '1E'}
    freqs = {label[names[int(np.argmax(np.abs(vec[:, i])))]]: float(np.sqrt(w2[i].real) / (2 * np.pi)) for i in range(3)}
    force = np.array([tr(-m * G * phi[a] * dirs[a][0]) for a in names])
    q = np.linalg.solve(stiff, force)
    tip = float(sum(q[i] * phi[a][-1] * dirs[a][0][-1] for i, a in enumerate(names)))
    return {'freqs_hz': {k: freqs[k] for k in ('1F', '1E', '2F')}, 'tip_ux_m': tip, 'shape_values_at_tip': {k: float(phi[k][-1]) for k in names},
            'work_J': float(0.5 * force @ q)}


def ed_flex_length(ed_dat):
    """ElastoDyn's flexible blade length BldFlexL = TipRad - HubRad [m] of an ElastoDyn main file (the length the BlFract of the blade file is mapped onto)."""
    text = Path(ed_dat).read_text()
    val = {}
    for key in ('TipRad', 'HubRad'):
        mt = re.search(rf'^[ \t]*(\S+)[ \t]+{key}[ \t]', text, flags=re.M)
        if mt is None:
            raise ValueError(f'{key} not found in {ed_dat}')
        val[key] = float(mt[1])
    return val['TipRad'] - val['HubRad']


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
    ritz = ritz_modes(path, length)
    print(f'{run.blade.key} ElastoDyn polynomial modes as a Ritz basis: tip u_x {ritz["tip_ux_m"]:.4f} m, parked 1F/1E/2F '
          f'{ritz["freqs_hz"]["1F"]:.4f} / {ritz["freqs_hz"]["1E"]:.4f} / {ritz["freqs_hz"]["2F"]:.4f} Hz')
    out = run.make('ed_lc1')
    rec = {'blade': run.blade.key, 'chord_divisions': run.n, 'ed_blade': str(path), 'length_m': length,
           'gravity_ms2': G, 'tip_ux_m': u, **info, 'ritz': ritz}
    if run.blade.ed_case is not None:
        # ElastoDyn maps the blade file onto BldFlexL = TipRad - HubRad, which is the yaml length for IEA-15 / IEA-22 and 0.09 m shorter on IEA-3.4
        # (precone); the same two readings at that length, next to the ones above (which keep the yaml length)
        flex = ed_flex_length(run.blade.ed_case / 'ed.dat')
        u_f, info_f = tip_ux(path, flex)
        rec['ed_flex_length_m'] = flex
        rec['at_ed_flex_length'] = {'tip_ux_m': u_f, **info_f, 'ritz': ritz_modes(path, flex)}
        print(f'{run.blade.key} at the ElastoDyn flexible length {flex:.4f} m (yaml length {length} m): EB tip {u_f:.4f} m, blade mass {info_f["mass"]:.1f} kg, '
              f'Ritz tip {rec["at_ed_flex_length"]["ritz"]["tip_ux_m"]:.4f} m')
    (out / 'eb_check.json').write_text(json.dumps(rec, indent=1) + '\n')
    B.print_todos(run.blade)


if __name__ == '__main__':
    main()
