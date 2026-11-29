"""P7c S37 (a): BeamDyn (the L5 deck, the L5 rated loads) with precone -4 and 0: what the coneless straight shell omits.

``odd/tasks/l3-v2-closure.md`` P7-3: precone reaches the BEM but the structure of the one-way chain is straight, so the
centrifugal flap moment of the coned blade (~ omega^2 sin c int mu r^2 dr) is absent.  Here the same BeamDyn deck and the
same station resultants (``tools/l5_oneway_bd_parity.py``: ``--loads prod`` the production BEM load, ``--loads ad`` the
S-5 AeroDyn csv, both binned by ``bin_rows`` on the reference gmsh N20 mesh) run with the blade root coned.

Cone in the BeamDyn driver (``Driver_Beam_Subs.f90``), as of T70 (S47, L115): ``GlbRotBladeT0 = True``, ``RootOri = D`` (DCM global -> blade root, rows = blade axes), rotor axis =
global x (``RootVel(4) = omega``), ``GlbPos = hub * D[2]`` (the root at the hub radius ALONG the coned blade axis, the ElastoDyn convention; the x component is on the rotor axis and
moves nothing).  The driver reads the point-load rows as BLADE-frame components (``eta Fx Fy Fz Mx My Mz``), whatever the root orientation: they are passed as they are
(``rows_to_driver``).  T55-T67 (``GlbRotBladeT0 = False``, ``RootOri = D``, rows rotated by ``D^T``) were wrong twice: the rotation turned the cone angle into a load-direction
error (an axial tip load of 1e4 N left a spurious 698 N flap force), and with ``GlbRotBladeT0 = False`` an interior point load picks up a spurious moment ~ (rigid-rotation displacement of its node)
x F (edge force at eta 0.65, 1e4 N: twist -0.036 -> -0.573 deg at precone -4; ``tools/l7m_frame.py``, ``logs/l3v2/p7m70/``), which is absent with ``GlbRotBladeT0 = True``; the rated no-load
state is bit-identical between the two (L95 reproduces full OpenFAST to 0.02 %).
``up`` = upwind tilt of the blade axis = -PreCone (ElastoDyn PreCone -4 -> up = +4): blade z = cos(up) z_g - sin(up) x_g.

Output: JSON under ``logs/l3v2/p7c/``; per run the tip flap/edge/twist (mesh convention: flap = BD x, edge = -BD y, twist
= 4 atan(c_z / 4)) and the root reaction moments (BeamDyn ``RootMyr``: + = tip pushed downwind).
"""

from __future__ import annotations

import argparse
import json
import re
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


LEGACY = {"on": False}  # True reproduces the defective T55-T67 harness exactly (rows rotated by D^T, GlbRotBladeT0 False, GlbPos in the blade frame, no snapping); only ``tools/l7m_frame.py --legacy`` sets it


def rows_to_driver(rows, up_deg=None):
    """BeamDyn point-load rows (eta F M) as the driver takes them: BLADE-frame components, a copy, unrotated whatever ``up_deg`` (kept for call-site symmetry).

    The driver reads the rows in the blade-root frame (``tools/l7m_frame.py``: the same blade-frame load set at precone 0 and -4 gives the same blade-frame response only so)."""
    if LEGACY["on"]:
        return rows_rotated_by_cone_legacy(rows, up_deg)
    return np.array(rows, float)


def rows_to_global(rows, up_deg):
    """Legacy name of the T55-T67 harness, which rotated the rows by ``D^T`` (F_g = D^T F_b) and so fed the cone angle in as a load-direction error.  Since T70 it is ``rows_to_driver``."""
    return rows_to_driver(rows, up_deg)


def rows_rotated_by_cone_legacy(rows, up_deg):
    """The defective T55-T67 mapping (rows -> ``D^T`` rows), kept ONLY to reproduce those numbers / the RED of ``tools/l7m_frame.py``; never use for a result."""
    rows = np.array(rows, float)
    D = blade_dcm(up_deg)
    out = rows.copy()
    out[:, 1:4] = rows[:, 1:4] @ D
    out[:, 4:7] = rows[:, 4:7] @ D
    return out


def gll_eta(order):
    """eta (0..1 along the single element) of the ``order + 1`` Gauss-Lobatto-Legendre nodes BeamDyn puts its point loads on (``BD_Interp_Pos_CRV``: eta_local = 2 eta - 1)."""
    from numpy.polynomial import legendre as Lg

    c = np.zeros(order + 1)
    c[order] = 1.0
    return (np.concatenate([[-1.0], np.sort(Lg.legroots(Lg.legder(c))), [1.0]]) + 1.0) / 2.0


def snap_rows_to_nodes(rows, kp, order):
    """Move every point-load row onto its nearest GLL node, adding the blade-frame offset moment ``(p_row - p_node) x F`` (rows summed per node).

    Why (T70, L115): the driver maps each row to the nearest BeamDyn node with a lever arm ``r x F`` evaluated from the DEFORMED, root-rotated positions (global frame) while it reads F and M
    in the blade frame; with the root coned by ``D`` that moment is ``(D r) x F`` instead of ``D^-1 (...)``, i.e. wrong by ~sin(cone) r F (edge force at eta 0.7 at order 10, 1e4 N: twist
    -0.060 -> -0.674 deg at precone -4).  A row ON a node has r = 0, so nothing is left to be misread; the exact (static) moment transfer is done here, in the blade frame, from the key-point
    curve (cubic spline of the key points over the arc fraction, the parametrisation of ``l5_oneway_bd_parity.bin_rows``).  Force resultant, and moment about any point, are conserved.
    """
    from scipy.interpolate import CubicSpline

    kp = np.asarray(kp, float)
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))])
    curve = CubicSpline(arc / arc[-1], kp)
    eta_n = gll_eta(order)
    rows = np.asarray(rows, float).reshape(-1, 7)
    acc = {}
    for r in rows:
        j = int(np.argmin(np.abs(eta_n - r[0])))
        lever = curve(r[0]) - curve(eta_n[j])
        f = acc.setdefault(j, np.zeros(6))
        f[:3] += r[1:4]
        f[3:] += r[4:7] + np.cross(lever, r[1:4])
    return np.array([[eta_n[j], *acc[j]] for j in sorted(acc)]) if acc else np.zeros((0, 7))


SNAP = {"on": True}  # tools/l7m_frame.py switches it off to measure BeamDyn's own transfer at precone 0


def _driver_table(lines):
    """(first, last+1) line indices of the point-load table of a ``twist_p1.write_driver`` input and its NumPointLoads line."""
    n = next(k for k, ln in enumerate(lines) if "NumPointLoads" in ln)
    a = n + 3  # NumPointLoads, "eta Fx ...", "(-) (N) ...", then the rows
    b = next(k for k in range(a, len(lines)) if lines[k].startswith("---"))
    return n, a, b


def set_root_orientation(driver, up_deg, order=None, kp=None):
    """Rewrite a ``twist_p1.write_driver`` input for the blade root coned by ``up_deg``: ``RootOri = D``, ``GlbRotBladeT0 = True``, ``GlbPos = hub * D[2]``, and the point-load rows snapped
    onto the GLL nodes of the element of order ``order`` (``snap_rows_to_nodes``; ``order``/``kp`` default to the case's ``bd_primary.dat`` next to the driver; ``SNAP['on']``).

    The hub radius is read from the file (0 for a static case, 3.97 for the dynamic ones); at ``up_deg`` 0 the frame block is the unrotated one.  The single place every tool uses.
    """
    f = Path(driver)
    lines = f.read_text().splitlines()
    i = next(k for k, ln in enumerate(lines) if "GlbRotBladeT0" in ln)
    D = blade_dcm(up_deg)
    lines[i - 3:i] = ["  ".join(f"{v:.17g}" for v in D[r]) for r in range(3)]
    if LEGACY["on"]:
        lines[i] = "False   GlbRotBladeT0"
        f.write_text("\n".join(lines) + "\n")
        return
    lines[i] = "True   GlbRotBladeT0"
    j = next(k for k, ln in enumerate(lines) if "GlbPos(3)" in ln)
    hub = float(lines[j].split()[0])
    for k, v in enumerate(hub * D[2]):
        lines[j - 2 + k] = f"{v:.17g}   GlbPos({k + 1})"
    n, a, b = _driver_table(lines)
    if SNAP["on"] and b > a:
        text = (f.parent / "bd_primary.dat").read_text()
        if order is None:
            order = int(re.search(r"^\s*(\d+)\s+order_elem\b", text, flags=re.M).group(1))
        if kp is None:
            kp = tp.read_keypoints(text)[:, :3]
        rows = snap_rows_to_nodes(np.array([[float(v) for v in ln.split()] for ln in lines[a:b]]), kp, order)
        lines[a:b] = [f"{r[0]:.12f} " + " ".join(f"{v:.8e}" for v in r[1:]) for r in rows]
        lines[n] = f"{len(rows)}   NumPointLoads"
    f.write_text("\n".join(lines) + "\n")


def _coned_write_driver(case, deck, dynamic, omega, rows, t_final, dt):
    """``twist_p1.write_driver`` with the root orientation of ``CFG['up']`` (``set_root_orientation``); rows in the blade frame."""
    _ORIG_WRITE_DRIVER(case, deck, dynamic, omega, rows, t_final, dt)
    set_root_orientation(Path(case) / "bd_driver.inp", CFG["up"])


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


def run_one(work, name, up, rows_global):  # rows in the blade frame (name kept)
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
                res[f"{name}_x{s:g}"], _ = run_one(args.work, f"{tag}_{name}_x{s:g}", up, rows_to_driver(r, up))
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
