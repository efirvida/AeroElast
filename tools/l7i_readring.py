"""S41 (T63): which ring the production twist is read on, on the repaired grouping, against BeamDyn under the same loads.

    scripts/aeroenv.sh env PYTHONPATH=$PWD V2_BLADE_CHORD_DIVISIONS=20 python -u tools/l7i_readring.py logs/l3v2/p7i/readring.json

DIAGNOSTIC ONLY (nothing in ``src/`` is touched).  The L93 configuration of ``tools/l7a_run.py`` (variant ``base``: gmsh N20 AR 1
skin=mid shell, K + K_G + K_SP at 7.56 rpm, gravity off, no precone in the structure, the S40 load frame, 36-azimuth mean production
load), both realisations.  The shell displacement field is solved once per realisation; the production section-rotation estimator
(``BEMFSIParticipant._section_rotation``, equal nodal weights, untouched) is then applied to a different ring of every strip:

* ``R0 production``: ``_strip_ring_indices`` -- the group that holds the strip node nearest the strip centre (``_find_strip_rings``);
* ``R1 nearest mean``: the group (>= 3 nodes) whose mean span is nearest the strip centre (what ``_station_ring_points`` uses);
* ``R2 flattest``: among the strip's groups of >= 3 nodes whose plane-fit residual is at most the strip's median residual, the one
  nearest the strip centre (``residual`` = rms of ``z - (a x + b y + c)`` over the ring; a stepped ring has a large one, and
  tilts the ring plane against the span axis, which leaks bending into the section rotation: S35 (d), L93);
* ``R3 strip mean``: the mean of the section rotations of every group of >= 3 nodes of the strip.

Reference: BeamDyn twist of ``l5_oneway_bd_parity.run_beamdyn`` under the same binned station resultants, at the span of each ring.
Reported per realisation and rule: the twist at the tip strip, and the rms / max of ``shell - BeamDyn`` over the strips with z >= 88 m.
"""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7a_run as r  # noqa: E402  (sets the environment of the L93 configuration)
import l7a_common as c  # noqa: E402
import numpy as np  # noqa: E402
import twist_p1 as tp  # noqa: E402

bp = c.bp
T0 = time.time()


def stamp(msg):
    print(f"[{time.time() - T0:6.0f}s] {msg}", flush=True)


def plane_residual(points):
    A = np.column_stack([points[:, 0], points[:, 1], np.ones(len(points))])
    coef, *_ = np.linalg.lstsq(A, points[:, 2], rcond=None)
    return float(np.sqrt(np.mean((points[:, 2] - A @ coef) ** 2)))


def rings_of_strip(prod, k):
    """``[(global node indices, mean z, plane residual)]`` of every group of >= 3 nodes of strip ``k``."""
    proj = prod._projector
    strip = proj._strips[k]
    X = np.asarray(prod._ref_coords)
    out = []
    for g in proj._strip_ring_groups[k]:
        if len(g) < 3:
            continue
        idx = strip.node_indices[g]
        out.append((idx, float(X[idx, 2].mean()), plane_residual(X[idx])))
    return out


def readings(prod, Uc, k):
    """``{rule: (twist rad or None, z of the ring)}`` for strip ``k``."""
    strip = prod._projector._strips[k]
    rings = rings_of_strip(prod, k)
    if not rings:
        return {}
    centre = float(strip.r_center)
    X = np.asarray(prod._ref_coords)
    out = {}
    read = np.asarray(prod._strip_ring_indices[k])
    out["R0_production"] = (prod._section_rotation(Uc, read), float(X[read, 2].mean()))
    near = min(rings, key=lambda t: abs(t[1] - centre))
    out["R1_nearest_mean"] = (prod._section_rotation(Uc, near[0]), near[1])
    median = float(np.median([t[2] for t in rings]))
    flat = min((t for t in rings if t[2] <= median), key=lambda t: abs(t[1] - centre))
    out["R2_flattest"] = (prod._section_rotation(Uc, flat[0]), flat[1])
    vals = [prod._section_rotation(Uc, t[0]) for t in rings]
    vals = [v for v in vals if v is not None]
    out["R3_strip_mean"] = (
        float(np.mean(vals)) if vals else None,
        float(np.mean([t[1] for t in rings])),
    )
    return out


def rule_rings(prod, rule):
    """The read ring of every strip under ``rule`` (``R0_production`` or ``R2_flattest``) as global coupling-node indices."""
    out = []
    for k, strip in enumerate(prod._projector._strips):
        rings = rings_of_strip(prod, k)
        if rule == "R0_production" or not rings:
            out.append(np.asarray(prod._strip_ring_indices[k]))
            continue
        median = float(np.median([t[2] for t in rings]))
        flat = min(
            (t for t in rings if t[2] <= median), key=lambda t: abs(t[1] - float(strip.r_center))
        )
        out.append(flat[0])
    return out


def bending_leak_by_rule(prod, phi=0.3):
    """S35 (d) on the rings of each rule: max |section rotation| [deg] read on a rigid bending rotation phi about ex / ey.

    ``tests/validation/bem/test_section_rotation_bending_leak.py`` (bound 0.05 deg per strip; HEAD: ex 0.105, ey 0.868 deg, L93/L104).
    """
    saved = prod._strip_ring_indices
    out = {}
    for rule in ("R0_production", "R2_flattest"):
        prod._strip_ring_indices = rule_rings(prod, rule)
        res = {}
        for name, axis in (("ex", (1.0, 0.0, 0.0)), ("ey", (0.0, 1.0, 0.0))):
            leak = np.rad2deg(np.abs(c.bending_leak(prod, np.array(axis), phi)))
            k = int(np.nanargmax(leak))
            res[name] = {
                "max_deg": float(np.nanmax(leak)),
                "strip": k,
                "n_over_0.05": int(np.sum(leak > 0.05)),
            }
        out[rule] = res
    prod._strip_ring_indices = saved
    return out


def main(out_path):
    mesh, props, asm = r.build_structure("base")
    cfg, cmesh, viz, ep_avail = c.load_coupling()
    ep_use = c.restrict_props(props, cmesh)
    hub = bp.tp.HUB_RADIUS
    omega = bp.OMEGA
    K, free = bp.rotating_keff(asm, mesh, omega, hub)
    from run_s5_oneway import solve_static  # noqa: PLC0415

    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    X = np.asarray(mesh.coords_array, float)
    stamp("structure and K_eff ready")
    doc = {"realisations": {}}
    for tag, ep in (("min_norm", None), ("wall_flow", ep_avail or ep_use)):
        prod = c.make_participant(cfg, cmesh, viz, ep)
        idx = c.coupling_index(prod, mesh)
        f_cpl, _ = c.mean_load(prod)
        f3 = c.to_full(f_cpl, idx, mesh.node_count)
        f = np.zeros(asm.dofs_count)
        for d in range(3):
            f[d :: asm.dofs_per_node] = f3[:, d]
        u = solve_static(asm, K, free, f)
        U = np.column_stack([u[d::6] for d in range(3)])
        Uc = U[idx]
        rows, *_ = bp.bin_rows(X, f3, kp_bd)
        work = Path(out_path).parent / f"bd_readring_{tag}"
        work.mkdir(parents=True, exist_ok=True)
        bd, _ = bp.run_beamdyn(work, rows, hub, [1.0], omega)
        stamp(f"{tag}: shell and BeamDyn solved")
        table = {}
        for k in range(len(prod._projector._strips)):
            for rule, (th, zr) in readings(prod, Uc, k).items():
                if th is None:
                    continue
                ref = float(np.interp(zr, bd["z"], bd[1.0]["twist"]))
                table.setdefault(rule, []).append(
                    {
                        "strip": k,
                        "z_ring": zr,
                        "shell_deg": float(np.rad2deg(th)),
                        "bd_deg": float(np.rad2deg(ref)),
                    }
                )
        doc["realisations"][tag] = table
        if tag == "min_norm":
            doc["bending_leak"] = bending_leak_by_rule(prod)
            for rule, res in doc["bending_leak"].items():
                stamp(
                    f"bending leak (phi 0.3 rad) {rule}: "
                    + ", ".join(
                        f"{a} max {v['max_deg']:.3f} deg at strip {v['strip']} ({v['n_over_0.05']} strips > 0.05)"
                        for a, v in res.items()
                    )
                )
        for rule, rows_ in table.items():
            sel = [x for x in rows_ if x["z_ring"] >= 88.0]
            err = np.array([x["shell_deg"] - x["bd_deg"] for x in sel])
            sh = np.array([x["shell_deg"] for x in sel])
            d2 = np.diff(sh, 2)
            stamp(
                f"{tag:9s} {rule:16s} tip {rows_[-1]['shell_deg']:+.3f} (BD {rows_[-1]['bd_deg']:+.3f}) | z>=88 ({len(sel)} strips): "
                f"rms(shell-BD) {np.sqrt(np.mean(err**2)):.3f} max|.| {np.max(np.abs(err)):.3f} deg, rms 2nd diff {np.sqrt(np.mean(d2**2)):.3f} deg"
            )
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    Path(out_path).write_text(json.dumps(doc, indent=1) + "\n")
    stamp(f"written {out_path}")


if __name__ == "__main__":
    main(sys.argv[1])
