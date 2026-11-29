"""T67 / S47 (1): what the deck 6x6 predicts for the unit-load compliance blocks, in closed form (no BeamDyn, no shell).

Linear cantilever of the L5 BeamDyn deck at omega = 0: the FULL 6x6 section compliance ``K^-1`` in the section frames of the deck (key-point twist and tilt,
``twist_p1.section_frames``), force strains (shear included) and curvatures integrated to small rotations and displacements
(``u' = gamma + theta x t`` with the tangent t of the key-point curve: ``u_x' = gamma_x + theta_y t_z``, ``u_y' = gamma_y + theta_z t_x - theta_x t_z``; the prebend slope t_x is what
``l7k_closed.full6`` omitted), as ``l7k_closed.full6``, for a unit point load at span station s on the reference
axis (BD frame: flap force = +x, edge force = -y (mesh +x), torque about z).  ``C[r, i, s, j]``: response i in (flap = u_x, edge = -u_y, twist = theta_z [rad]) at the read
station r per unit load j at s, same index layout as ``tools/l7l_comp.py``.

Variants (each isolates a piece of the coupling the deck carries):
  full         the deck 6x6 as is (pretwist frames, K45 bending coupling, shear, bending-torsion terms);
  nocross      K[3,4] = K[4,3] = 0 (the flap-edge bending coupling of the section frame removed; the pretwist still rotates the frame, so a global flap-edge
               coupling remains whenever EI_flap != EI_edge);
  diag         only the diagonal of the 6x6 (Euler-Bernoulli bending, St-Venant torsion, axial, shear separately);
  <v>_tab      the same with the shell S-1 table scaled in (``l7k_bd.property_ratios('full')`` EA / EI_edge / EI_flap / GJ, ``K' = S K S``), as the BeamDyn ``full`` variant.
Also per z the sectional compliance in the global flap/edge axes: ``fe_ff`` = edge curvature per flap curvature under a pure flap moment
(``C_g[x, y] / C_g[y, y]`` with ``C_g = R (K^-1)_bending R^T``) and the principal angle of that 2x2 compliance (the quantities of L44, which measured fe/ff -0.0615,
psi -7.53 deg at z 45 on the solid section).

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l7l_closed.py <comp_N.json> <out.json>     (stations from the shell run)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l7k_bd as B  # noqa: E402
import l7k_closed as K  # noqa: E402
import l5_oneway_bd_parity as p  # noqa: E402
import twist_p1 as tp  # noqa: E402

NSUB = 64
# BeamDyn acts as if the section frame were rotated by MINUS the deck's initial_twist about the tangent (``twist_p1.section_frames`` rotates by +twist): with +1 the closed form's
# tip flap->edge cross compliance is -3.8e-8 m/N, with -1 it is +7.5e-7, BeamDyn (omega 0, deck as run) gives +7.4e-7 (logs/l3v2/p7k66/bd.json probes), see summary.txt.
TWIST_SIGN = -1.0


def deck_arrays(kp, variant, delta_fn=None):
    """Dense deck arrays; ``delta_fn(z) -> deg`` adds a section rotation about the tangent (principal-axis offset) to the frames at the key points."""
    twist = TWIST_SIGN * tp.twist_deg_of((p.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())
    if delta_fn is not None:
        twist = twist + np.asarray(delta_fn(kp[:, 2]), float)
    deck = tp.Deck(kp, p.DECK_DIR / "IEA-15-240-RWT_BeamDyn_blade.dat", twist)
    eta, arc, Kd, R = deck.dense(NSUB)
    z = np.interp(eta * deck.length, deck.arc_kp, kp[:, 2])
    dk = np.gradient(kp, deck.arc_kp, axis=0)  # tangent of the key-point curve on the dense grid (prebend slope): u' = gamma + theta x t
    tan = np.column_stack([np.interp(eta * deck.length, deck.arc_kp, dk[:, a]) for a in range(3)])
    tan /= np.linalg.norm(tan, axis=1, keepdims=True)
    Kd = Kd.copy()
    base = variant.replace("_tab", "")
    if base == "nocross":
        Kd[:, 3, 4] = Kd[:, 4, 3] = 0.0
    elif base == "diag":
        Kd = np.einsum("nij,ij->nij", Kd, np.eye(6))
    if variant.endswith("_tab"):
        rt = B.property_ratios("full")
        for i in range(len(eta)):
            s = np.ones(6)
            for pr in ("ea", "edge", "flap", "gj"):
                s[B.IDX[pr]] = np.sqrt(B.ratio_at(rt[pr], z[i]))
            Kd[i] = Kd[i] * np.outer(s, s)
    return eta, arc, z, Kd, R, tan


def respond(kp, arrays, rows):
    """Profiles (flap, edge, twist [rad]) on the dense grid for BD-frame point-load ``rows``."""
    eta, arc, z, Kd, R, tan = arrays
    V, M = K.resultants(rows, kp, z)
    s_loc = np.concatenate([np.einsum("nji,nj->ni", R, V), np.einsum("nji,nj->ni", R, M)], axis=1)
    e_loc = np.linalg.solve(Kd, s_loc[..., None])[..., 0]
    gam = np.einsum("nij,nj->ni", R, e_loc[:, :3])
    kap = np.einsum("nij,nj->ni", R, e_loc[:, 3:])
    cum = lambda y: tp.cumtrapz(y, arc)  # noqa: E731
    th = np.column_stack([cum(kap[:, a]) for a in range(3)])
    tx, tz = tan[:, 0], tan[:, 2]  # t_y = 0 on the IEA-15 key points
    ux = cum(gam[:, 0] + th[:, 1] * tz)
    uy = cum(gam[:, 1] + th[:, 2] * tx - th[:, 0] * tz)
    return np.column_stack([ux, -uy, th[:, 2]])  # (n, 3): flap, edge, twist


def unit_row(kp, z, j):
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))])
    eta = float(np.interp(z, kp[:, 2], arc / arc[-1]))
    f = np.zeros(6)
    f[[0, 1, 5][j]] = [1.0, -1.0, 1.0][j]
    return np.array([[eta, *f]])


def sectional(kp, zs):
    eta, arc, z, Kd, R, tan = deck_arrays(kp, "full")
    out = []
    for zz in zs:
        i = int(np.argmin(np.abs(z - zz)))
        Cb = np.linalg.inv(Kd[i])[3:, 3:]
        Cg = R[i] @ Cb @ R[i].T
        c2 = Cg[:2, :2]
        psi = 0.5 * np.degrees(np.arctan2(2 * c2[0, 1], c2[0, 0] - c2[1, 1]))
        Kl = Kd[i]
        out.append({"z": float(z[i]), "fe_ff": float(Cg[0, 1] / Cg[1, 1]), "principal_angle_deg": float(psi),
                    "EI_flap_local": float(1 / np.linalg.inv(Kl)[4, 4]), "EI_edge_local": float(1 / np.linalg.inv(Kl)[3, 3]),
                    "K45_over_sqrt_K44K55": float(Kl[3, 4] / np.sqrt(Kl[3, 3] * Kl[4, 4])), "GJ_local": float(1 / np.linalg.inv(Kl)[5, 5])})
    return out


def main():
    comp = json.loads(Path(sys.argv[1]).read_text())
    zs = comp["stations_zbar"]
    kp = tp.read_keypoints((p.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    out = {"stations_zbar": zs, "source": sys.argv[1], "variants": {}, "sectional": sectional(kp, [25.0, 40.0, 45.0, 55.0, 70.0, 85.0, 100.0, 110.0])}
    for v in ("full", "nocross", "diag", "full_tab", "nocross_tab", "diag_tab"):
        arrays = deck_arrays(kp, v)
        C = np.zeros((len(zs), 3, len(zs), 3))
        zgrid = arrays[2]
        for s, z in enumerate(zs):
            for j in range(3):
                prof = respond(kp, arrays, unit_row(kp, z, j))
                for r, zr in enumerate(zs):
                    C[r, :, s, j] = [np.interp(zr, zgrid, prof[:, i]) for i in range(3)]
        out["variants"][v] = C.tolist()
        t = len(zs) - 1
        print(f"{v:12s} tip 3x3 (rows flap/edge/twist, cols F flap/F edge/M tors):\n{np.array2string(C[t, :, t, :], precision=4)}", flush=True)
    for r in out["sectional"]:
        print(f"z {r['z']:7.2f} fe_ff {r['fe_ff']:+.4f} psi {r['principal_angle_deg']:+.3f} deg  EIf {r['EI_flap_local']:.4e} EIe {r['EI_edge_local']:.4e} K45n {r['K45_over_sqrt_K44K55']:+.4f}")
    Path(sys.argv[2]).write_text(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
