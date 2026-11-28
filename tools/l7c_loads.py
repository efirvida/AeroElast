"""P7c (S37) shared helpers: station-load sums in the shell mesh frame, the cached mesh loads, OpenFAST ``.out`` means.

Frames (L5 tools, ``apply_ad_loads``): mesh frame = blade frame, +z span, +y flap (downwind), +x edge (LE); the AeroDyn
chord frame is rotated by psi = -BlTwist about +z, ``n_hat = (-sin psi, cos psi)``, ``t_hat = (cos psi, sin psi)``, so
``F_mesh = fn n_hat + ft t_hat``.  ``sign = +1`` reproduces the pre-T11 frame (psi = +BlTwist) that the L6/L7 numbers used.

Pure functions (``ad_frame_sums``, ``cumulative_force``, ``window_mean``) are unit-tested by
``tools/tests/test_l7c_loads.py``; ``mesh_loads`` builds the gmsh N20 mesh (about 3 min) and caches the nodal loads.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "tools"))

T_REV = 60.0 / 7.56  # s, one rotor revolution at 7.56 rpm
AD_BLADE = Path("/scratch/leahk/eduardo.donestevez/ofruns/OpenFAST/IEA-15-240-RWT/IEA-15-240-RWT_AeroDyn15_blade.dat")
S5_OUT = Path("/scratch/leahk/eduardo.donestevez/ofruns/OpenFAST/IEA-15-240-RWT-Monopile/IEA-15-240-RWT-Monopile.out")


def ad_frame_components(fn, ft, twist_deg, sign=-1.0):
    """Mesh-frame (edge x, flap y) force per unit length from the AeroDyn chord-frame fn, ft; psi = sign * BlTwist."""
    psi = sign * np.deg2rad(np.asarray(twist_deg, float))
    fn, ft = np.asarray(fn, float), np.asarray(ft, float)
    return ft * np.cos(psi) - fn * np.sin(psi), fn * np.cos(psi) + ft * np.sin(psi)


def ad_frame_sums(r, fn, ft, twist_deg, sign=-1.0):
    """(sum Fx, sum Fy, sum ft, sum fn) [N] of per-length station loads, trapezoid over r."""
    fx, fy = ad_frame_components(fn, ft, twist_deg, sign)
    return (float(np.trapezoid(fx, r)), float(np.trapezoid(fy, r)), float(np.trapezoid(ft, r)), float(np.trapezoid(fn, r)))


def cumulative_force(r, f, edges):
    """Integral of per-length ``f(r)`` from 0 to each edge (linear interpolation of f between stations), trapezoid."""
    r, f = np.asarray(r, float), np.asarray(f, float)
    out = []
    for e in edges:
        rr = np.concatenate([r[r < e], [e]])
        out.append(float(np.trapezoid(np.interp(rr, r, f), rr)))
    return np.array(out)


def window_mean(time, values, t0, t1):
    """Mean of ``values`` (n_t, ...) over t0 <= t <= t1; raises when the window is empty."""
    time = np.asarray(time, float)
    sel = (time >= t0) & (time <= t1)
    if not sel.any():
        raise ValueError(f"no samples in [{t0}, {t1}]")
    return np.asarray(values)[sel].mean(axis=0)


def read_ad_blade(path=AD_BLADE):
    """(r, twist_deg, chord) of the AeroDyn blade file nodes (columns BlSpn, BlTwist, BlChord)."""
    lines = Path(path).read_text().splitlines()
    n = int(lines[3].split()[0])
    rows = np.array([[float(v) for v in ln.split()[:6]] for ln in lines[6:6 + n]])
    return rows[:, 0], rows[:, 4], rows[:, 5]


def read_out_columns(path, columns):
    """DataFrame of the requested columns of an OpenFAST text ``.out`` (header on line 7, units line 8)."""
    import pandas as pd

    with open(path) as fh:
        for _ in range(6):
            fh.readline()
        names = fh.readline().split()
    missing = [c for c in columns if c not in names]
    if missing:
        raise KeyError(f"{path}: channels missing {missing[:5]}")
    return pd.read_csv(path, sep=r"\s+", skiprows=8, header=None, names=names, usecols=list(columns))


def ad_station_means(path, t0, t1, n_nodes=50):
    """Mean AB1N###Fn / Ft (N/m) over [t0, t1] of an OpenFAST output, plus the mean of Time-resolved operating channels."""
    cols = ["Time"] + [f"AB1N{k:03d}{c}" for k in range(1, n_nodes + 1) for c in ("Fn", "Ft")]
    df = read_out_columns(path, cols)
    fn = np.array([window_mean(df.Time, df[f"AB1N{k:03d}Fn"], t0, t1) for k in range(1, n_nodes + 1)])
    ft = np.array([window_mean(df.Time, df[f"AB1N{k:03d}Ft"], t0, t1) for k in range(1, n_nodes + 1)])
    return fn, ft


def mesh_loads(cache: Path, chord_divisions=20.0, tilt=-6.0, precone=-4.0):
    """Nodal loads on the reference gmsh N20 mesh: ``X``, ``f_ad`` (S-5 AeroDyn csv), ``f_prod`` (production BEM),
    ``f_bem`` (pre-T18 T3 BEM: AeroDyn polars, azimuth 0).  Built once (about 3 min) and cached in ``cache`` (npz)."""
    cache = Path(cache)
    if cache.exists():
        z = np.load(cache)
        return {k: z[k] for k in z.files}
    import l5_oneway_bd_parity as p

    mesh, props, asm = p.build_shell(chord_divisions)
    dpn = asm.dofs_per_node
    out = {"X": np.asarray(mesh.coords_array)}
    for key, kind in (("f_ad", "ad"), ("f_bem", "bem")):
        f, _ = p.shell_loads(kind, asm, mesh, props, tilt, precone)
        out[key] = np.column_stack([f[d::dpn] for d in range(3)])
    out["f_prod"] = p.production_loads(mesh, tilt, precone)
    cache.parent.mkdir(parents=True, exist_ok=True)
    np.savez(cache, **out)
    return out
