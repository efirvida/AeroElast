"""Amplitude and phase of the shear study (logs/dyn_shear/PRESET.md).

    python tools/dynshear_read.py --of <dir of the OpenFAST runs> [--ours n20=<shear run>,<uniform run> ...] --out <json>

Harmonics are complex amplitudes X_n = a - i b of x = mean + sum_n (a_n cos(n psi) + b_n sin(n psi)), psi the azimuth of
blade 1 (0 = up, positive with the rotation), so ``angle(X_n)`` > 0 leads. Compared quantity: X_1(shear) - X_1(uniform).
"""

import argparse
import json
from pathlib import Path

import numpy as np

OMEGA = 0.7916813487046279
PERIOD = 2 * np.pi / OMEGA
CONE = np.deg2rad(4.0)
AMP_TOL, PHASE_TOL = 0.05, 2.9
#: BeamDyn blade coordinate of z = 117 m (root at 0, the hub radius is not part of it)
Z_TIP_ROW = 117.0


def harmonics(psi, x, n_max=6):
    """Mean and complex amplitudes 1..n_max by least squares (uniform sampling over whole turns is not assumed)."""
    psi, x = np.asarray(psi, float), np.asarray(x, float)
    cols = [np.ones_like(psi)]
    for n in range(1, n_max + 1):
        cols += [np.cos(n * psi), np.sin(n * psi)]
    c, *_ = np.linalg.lstsq(np.column_stack(cols), x, rcond=None)
    return c[0], c[1::2] - 1j * c[2::2]


def window(t, turns, end=0.0):
    """Mask of the ``turns`` revolutions that finish ``end`` revolutions before the last sample."""
    stop = t[-1] - end * PERIOD
    return (t > stop - turns * PERIOD + 1e-9) & (t <= stop + 1e-9)


def reading(t, psi, series):
    out = {}
    for name, x in series.items():
        w = window(t, 2)
        mean, h = harmonics(psi[w], x[w])
        last = harmonics(psi[window(t, 1)], x[window(t, 1)])[1][0]
        prev = harmonics(psi[window(t, 1, 1)], x[window(t, 1, 1)])[1][0]
        out[name] = {"mean": mean, "h": h, "drift": abs(abs(last) - abs(prev)) / abs(prev) if abs(prev) > 0 else 0.0}
    return out


def compare(ours, ref):
    """Amplitude ratio - 1 and phase difference [deg] of two complex amplitudes, and the pass of the pre-set."""
    amp, ph = abs(ours) / abs(ref) - 1.0, float(np.rad2deg(np.angle(ours / ref)))
    return {"amp": amp, "phase_deg": ph, "pass": bool(abs(amp) <= AMP_TOL and abs(ph) <= PHASE_TOL)}


def read_openfast(path):
    with open(path) as fh:
        for line in fh:
            if line.startswith("Time"):
                break
        names = [n.strip() for n in line.split("\t")]
        next(fh)
        keep = [i for i, n in enumerate(names) if n in _wanted(names)]
        data = np.loadtxt(fh, usecols=keep)
    d = {names[k]: data[:, j] for j, k in enumerate(keep)}
    t, psi = d["Time"], np.unwrap(np.deg2rad(d["Azimuth"]))
    s = {"torque": d["B1AeroPwr"] / OMEGA, "rotor_torque": d["RtAeroMxh"],
         # blade-root axes are coned by -4 deg about the hub: rotor-axis component of the blade's aerodynamic force
         "thrust": d["B1AeroFx"] * np.cos(CONE) - d["B1AeroFz"] * np.sin(CONE),
         "thrust_z_plus": d["B1AeroFx"] * np.cos(CONE) + d["B1AeroFz"] * np.sin(CONE),
         "rotor_thrust": d["RtAeroFxh"], "flap": d["B1TipTDxr"], "edge": d["B1TipTDyr"]}
    return t, psi, s, d


def _wanted(names):
    fixed = {"Time", "Azimuth", "RtAeroMxh", "RtAeroFxh", "B1AeroPwr", "B1AeroFx", "B1AeroFy", "B1AeroFz", "B1TipTDxr", "B1TipTDyr"}
    return fixed | {n for n in names if n.startswith("B1N") and n.endswith(("_TDxr", "_TDyr", "_RDzr"))}


def to_blade(disp, psi):
    """Inertial tip displacement (rotor axis = +y) to blade axes: edge (+x of the mesh), flap (normal to the coned span), span.

    preCICE exchanges the displacement in the inertial frame; the rotation about +y by -psi brings it back to the mesh frame.
    """
    c, s = np.cos(psi), np.sin(psi)
    x, y, z = disp.T
    xb, zb = c * x - s * z, s * x + c * z
    return {"edge_x": xb, "flap": y * np.cos(CONE) + zb * np.sin(CONE), "span": zb * np.cos(CONE) - y * np.sin(CONE)}


def read_ours(run):
    run = Path(run)
    perf = np.genfromtxt(run / "results" / "rotor_performance.csv", delimiter=",", names=True, deletechars="")
    t = perf["Time_[s]"]
    psi = np.deg2rad(perf["Angle_[deg]"])
    tip = np.loadtxt(run / "precice-Solid-watchpoint-tip.log", skiprows=1)
    disp = np.column_stack([np.interp(t, tip[:, 0], tip[:, k]) for k in (7, 8, 9)])
    s = {"torque": perf["Aero_Torque_[Nm]"], "thrust": perf["Aero_Thrust_[N]"], **to_blade(disp, psi)}
    return t, psi, s


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--of", type=Path, required=True)
    ap.add_argument("--out", type=Path)
    args = ap.parse_args()
    res = {}
    for deck in sorted(args.of.glob("*/deck/run.out")):
        t, psi, s, _ = read_openfast(deck)
        res[deck.parts[-3]] = reading(t, psi, s)
    for name, r in res.items():
        print(name, {k: (f"{v['mean']:.5g}", f"{abs(v['h'][0]):.5g}", f"{np.rad2deg(np.angle(v['h'][0])):.1f}", f"{v['drift']:.1e}") for k, v in r.items()})
    if args.out:
        args.out.write_text(json.dumps({n: {k: {"mean": v["mean"], "amp": np.abs(v["h"]).tolist(), "phase_deg": np.rad2deg(np.angle(v["h"])).tolist(), "drift": v["drift"]} for k, v in r.items()} for n, r in res.items()}, indent=1))
