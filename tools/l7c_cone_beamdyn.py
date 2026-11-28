"""P7c S37 (a): BeamDyn (the L5 deck, the L5 rated loads) with precone -4 and 0: what the coneless straight shell omits.

``odd/tasks/l3-v2-closure.md`` P7-3: precone reaches the BEM but the structure of the one-way chain is straight, so the
centrifugal flap moment of the coned blade (~ omega^2 sin c int mu r^2 dr) is absent.  Here the same BeamDyn deck and the
same station resultants (``tools/l5_oneway_bd_parity.py``: ``--loads prod`` the production BEM load, ``--loads ad`` the
S-5 AeroDyn csv, both binned by ``bin_rows`` on the reference gmsh N20 mesh) run with the blade root coned.

Cone in the BeamDyn driver (``Driver_Beam_Subs.f90``): ``GlbRotBladeT0 = False``, ``RootOri = D`` (DCM global -> blade
root, rows = blade axes), rotor axis = global x (``RootVel(4) = omega``), ``GlbPos = (0, 0, hub radius)`` in the blade
frame (the driver moves the root to ``D^T GlbPos``), point loads are expressed in the GLOBAL frame (calibrated: an axial
tip load at 4 deg gives the predicted 698 N flap component) so the blade-frame rows are rotated by ``D^T``.  A tilted
rotation axis with ``GlbRotBladeT0 = True`` aborts the single-precision driver ("Passed invalid rotation matrix").
``up`` = upwind tilt of the blade axis = -PreCone (ElastoDyn PreCone -4 -> up = +4): blade z = cos(up) z_g - sin(up) x_g.

Output: JSON under ``logs/l3v2/p7c/``; per run the tip flap/edge/twist (mesh convention: flap = BD x, edge = -BD y, twist
= 4 atan(c_z / 4)) and the root reaction moments (BeamDyn ``RootMyr``: + = tip pushed downwind).
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7c_loads as L  # noqa: E402
import twist_p1 as tp  # noqa: E402

HUB = tp.HUB_RADIUS
OMEGA = 7.56 * 2.0 * np.pi / 60.0
UPS = (4.0, 0.0, -4.0)  # upwind tilt [deg]: PreCone -4 (the L5 deck), 0, +4 (downwind control)
CFG = {"up": 0.0}
_ORIG_WRITE_DRIVER = tp.write_driver


def blade_dcm(up_deg):
    """DCM global -> blade root: rows are the blade axes in the global frame (x_g downwind, z_g radial in the plane)."""
    u = np.radians(up_deg)
    return np.array([[np.cos(u), 0.0, np.sin(u)], [0.0, 1.0, 0.0], [-np.sin(u), 0.0, np.cos(u)]])


def rows_to_global(rows, up_deg):
    """BeamDyn point-load rows (eta F M, blade frame) -> global frame: F_g = D^T F_b."""
    rows = np.array(rows, float)
    D = blade_dcm(up_deg)
    out = rows.copy()
    out[:, 1:4] = rows[:, 1:4] @ D
    out[:, 4:7] = rows[:, 4:7] @ D
    return out


def _coned_write_driver(case, deck, dynamic, omega, rows, t_final, dt):
    """``twist_p1.write_driver`` with the root orientation of ``CFG['up']`` (GlbRotBladeT0 False); loads already global."""
    _ORIG_WRITE_DRIVER(case, deck, dynamic, omega, rows, t_final, dt)
    f = Path(case) / "bd_driver.inp"
    lines = f.read_text().splitlines()
    i = next(k for k, ln in enumerate(lines) if "GlbRotBladeT0" in ln)
    D = blade_dcm(CFG["up"])
    lines[i - 3:i] = ["  ".join(f"{v:.17g}" for v in D[r]) for r in range(3)]
    lines[i] = "False   GlbRotBladeT0"
    f.write_text("\n".join(lines) + "\n")


def centrifugal_flap_moment(kp_bd, mu_s, up_deg, omega=OMEGA, hub=HUB):
    """Exact root moment about BD y of the centrifugal force of the point masses on the key-point curve (blade frame).

    ``kp_bd`` (n, 3) BD-frame key points (x flap/prebend, y, z span from the root), ``mu_s`` mass per length at them.
    Rotation about the rotor axis a = (cos u, 0, -sin u) through the apex at (0, 0, -hub) from the root.  Returns
    (M_y, spec_literal, spec_literal_root_r), the first the exact value, then omega^2 sin(u) int mu r^2 dr with r the
    distance from the apex along z (hub + z) and from the root (z).  Signs: + = tip pushed downwind.
    """
    kp = np.asarray(kp_bd, float)
    s = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))])
    u = np.radians(up_deg)
    a = np.array([np.cos(u), 0.0, -np.sin(u)])
    p = kp + np.array([0.0, 0.0, hub])  # position from the apex, blade frame
    rho = p - np.outer(p @ a, a)  # perpendicular to the axis
    f = omega**2 * np.asarray(mu_s, float)[:, None] * rho  # N/m
    d = kp - kp[0]
    my = np.trapezoid(d[:, 2] * f[:, 0] - d[:, 0] * f[:, 2], s)
    lit_apex = omega**2 * np.sin(u) * np.trapezoid(mu_s * (hub + kp[:, 2]) ** 2, s)
    lit_root = omega**2 * np.sin(u) * np.trapezoid(mu_s * kp[:, 2] ** 2, s)
    return float(my), float(lit_apex), float(lit_root)


def applied_root_moment(rows_bd, kp_bd):
    """Flap moment about BD y at the root of BD-frame point-load rows (eta F M), + = pushes the tip downwind."""
    kp = np.asarray(kp_bd, float)
    s = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))])
    eta = rows_bd[:, 0]
    pos = np.column_stack([np.interp(eta * s[-1], s, kp[:, a]) for a in range(3)]) - kp[0]
    M = np.cross(pos, rows_bd[:, 1:4]) + rows_bd[:, 4:7]
    return float(M[:, 1].sum())


METRICS = ("tip_flap_m", "tip_edge_m", "tip_twist_deg")


def cone_effects(cases, a="up+4", b="up+0"):
    """Cone ``a`` minus no cone ``b`` for every loaded run: total state and load-induced delta (run minus own no-load).

    The shell of the one-way chain reports the load-induced delta from the straight, unloaded blade; the total state
    (centrifugal pre-deflection of the coned blade included) is what a coupled OpenFAST run reports.
    """
    out = {}
    for key in cases[a]:
        if key == "noload":
            continue
        row = {}
        for met in METRICS:
            tot_a, tot_b = cases[a][key][met], cases[b][key][met]
            del_a, del_b = tot_a - cases[a]["noload"][met], tot_b - cases[b]["noload"][met]
            row[met] = {"total_a": tot_a, "total_b": tot_b, "total_diff": tot_a - tot_b, "total_rel": (tot_a - tot_b) / tot_b,
                        "delta_a": del_a, "delta_b": del_b, "delta_diff": del_a - del_b, "delta_rel": (del_a - del_b) / del_b}
        my_a, my_b = cases[a][key]["root"]["RootMyr"], cases[b][key]["root"]["RootMyr"]
        row["RootMyr_MNm"] = {"total_a": my_a / 1e6, "total_b": my_b / 1e6, "total_diff": (my_a - my_b) / 1e6, "total_rel": (my_a - my_b) / my_b}
        out[key] = row
    return out


def run_one(work, name, up, rows_global):
    """One BeamDyn dynamic run (QuasiStaticInit, first row) -> tip metrics and root channels."""
    import diagnose_radii_beamdyn as dmr
    import l5_oneway_bd_parity as p

    CFG["up"] = up
    tp.write_driver = _coned_write_driver
    try:
        ctx = {"work": Path(work), "deck_dir": p.DECK_DIR, "beamdyn": p.BEAMDYN, "dmr": dmr, "hashes": {}}
        deck, names, data = tp.run_case(ctx, name, dynamic=True, omega=OMEGA, rows=rows_global)
    finally:
        tp.write_driver = _ORIG_WRITE_DRIVER
    row = tp.pick_row(data, True)
    td, rd = tp.node_fields(names, row, len(deck.eta))
    col = {h: i for i, h in enumerate(names)}
    twist = np.rad2deg(tp.wm_z_angle(rd[:, 2]))
    return {"tip_flap_m": float(td[-1, 0]), "tip_edge_m": float(-td[-1, 1]), "tip_axial_m": float(td[-1, 2]), "tip_twist_deg": float(twist[-1]),
            "root": {k: float(row[col[k]]) for k in names if k.startswith("Root")}, "sha256": ctx["hashes"][name]}, deck


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cache", type=Path, default=Path("/scratch/leahk/eduardo.donestevez/l7c/mesh_loads_v2.npz"))
    ap.add_argument("--work", type=Path, required=True, help="BeamDyn case directory (outside the repository)")
    ap.add_argument("--out", type=Path, default=L.REPO / "logs/l3v2/p7c/cone_beamdyn.json")
    ap.add_argument("--scales", type=float, nargs="+", default=[1.0, 0.01])
    args = ap.parse_args()

    import l5_oneway_bd_parity as p

    m = L.mesh_loads(args.cache)
    kp_bd = tp.read_keypoints((p.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    sets = {}
    for key, name in (("f_prod", "prod"), ("f_ad", "ad")):
        rows, F, M, z = p.bin_rows(m["X"], m[key], kp_bd)
        sets[name] = rows
    doc = {"hub_radius": HUB, "omega_rad_s": OMEGA, "rpm": 7.56, "gravity": 0.0, "cases": {}, "beamdyn": p.BEAMDYN,
           "load_sets": {n: {"n_rows": len(r), "applied_root_flap_moment_MNm": applied_root_moment(r, kp_bd) / 1e6,
                              "sum_F_bd_kN": (r[:, 1:4].sum(0) / 1e3).tolist()} for n, r in sets.items()}}
    deck = None
    for up in UPS:
        tag = f"up{up:+g}"
        res = {}
        res["noload"], deck = run_one(args.work, f"{tag}_noload", up, None)
        for name, rows in sets.items():
            for s in args.scales:
                r = rows.copy()
                r[:, 1:] *= s
                res[f"{name}_x{s:g}"], _ = run_one(args.work, f"{tag}_{name}_x{s:g}", up, rows_to_global(r, up))
        doc["cases"][tag] = res
    doc["cone_effect_up+4_minus_up+0"] = cone_effects(doc["cases"])
    st, _, M = tp.parse_blade(args.work / "up+4_noload" / "IEA-15-240-RWT_BeamDyn_blade.dat")
    s_kp = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp_bd, axis=0), axis=1))])
    mu = np.interp(s_kp / s_kp[-1], st, M[:, 0, 0])
    doc["analytic_centrifugal_flap_moment_MNm"] = {}
    for up in UPS:
        ex, lit_apex, lit_root = centrifugal_flap_moment(kp_bd, mu, up)
        doc["analytic_centrifugal_flap_moment_MNm"][f"up{up:+g}"] = {"exact_point_mass_on_keypoints": ex / 1e6,
                                                                    "spec_omega2_sin_c_int_mu_r2_apex": lit_apex / 1e6,
                                                                    "spec_omega2_sin_c_int_mu_r2_from_root": lit_root / 1e6}
    doc["blade_mass_kg"] = float(np.trapezoid(mu, s_kp))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({k: doc[k] for k in ("load_sets", "analytic_centrifugal_flap_moment_MNm", "blade_mass_kg")}, indent=1))
    for key, row in doc["cone_effect_up+4_minus_up+0"].items():
        print(f"cone -4 minus 0, {key:11s} " + "  ".join(f"{k.replace('tip_', '')} tot {v['total_diff']:+.4f} ({v['total_rel']:+.2%}) delta {v['delta_diff']:+.4f} ({v['delta_rel']:+.2%})" for k, v in row.items() if k in METRICS)
              + f"  RootMyr {row['RootMyr_MNm']['total_diff']:+.3f} MN m ({row['RootMyr_MNm']['total_rel']:+.2%})")
    for tag, res in doc["cases"].items():
        for k, v in res.items():
            print(f"{tag:8s} {k:11s} flap {v['tip_flap_m']:9.4f} m  edge {v['tip_edge_m']:8.4f} m  twist {v['tip_twist_deg']:8.4f} deg  RootMyr {v['root']['RootMyr'] / 1e6:8.4f} MN m  RootMxr {v['root']['RootMxr'] / 1e6:8.4f}")


if __name__ == "__main__":
    main()
