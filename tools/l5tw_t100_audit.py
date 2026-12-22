"""L5 two-way T100: the wrench audit (README section 3): are two nodal realisations of the same strip wrench statically the same, about the SAME point, in all three components?

``wrench_about`` / ``audit_realisations`` / ``axial_second_moments`` are pure; ``main`` (login node, stored fields, no solve) audits the T5f shear state of T98's V1 (skin against web
realisation) and of each wrench component of ``l5tw_t100_blade.shear_components``, and writes ``logs/l5_twoway/t100/audit_wrench.json``.
"""

from __future__ import annotations

import numpy as np

from l5tw_t100_core import strip_wrench


def wrench_about(X, f, r0):
    """``(F, M)``: net force and net moment about ``r0`` of the nodal forces ``f`` at ``X``, all three components."""
    return strip_wrench(X, f, r0)


def axial_second_moments(X, f, r0, c_hat, h_hat) -> dict:
    """Second moments of the axial (z) force over the section about ``r0``: ``sum f_z c^2``, ``sum f_z c h``, ``sum f_z h^2`` (the proxy of the bi-moment: no wrench contains them)."""
    X, f = np.asarray(X, float), np.asarray(f, float)
    d = X - np.asarray(r0, float)
    c, h = d @ np.asarray(c_hat, float), d @ np.asarray(h_hat, float)
    fz = f[:, 2]
    return {"sum_fz_c2": float(np.sum(fz * c * c)), "sum_fz_c_h": float(np.sum(fz * c * h)), "sum_fz_h2": float(np.sum(fz * h * h))}


def audit_realisations(Xb, f_a, f_b, kp_bd, z_strips, bp, strip_m: float | None = None) -> dict:
    """Per 0.5 m strip: the net wrench of ``f_a`` and ``f_b`` about the strip's reference-axis point ``r0`` (the one the realisations were built about) and about a second point; the largest
    relative differences, the strip where they occur, and the share of the axial force in each realisation.

    A difference is relative to the strip's own value of ``f_a`` with a FLOOR of 1e-9 times the largest strip force or moment of the field (a force or moment that is zero by
    construction is a round-off number, not a scale; force and moment are compared through a 1 m arm).
    """
    Xb, f_a, f_b = np.asarray(Xb, float), np.asarray(f_a, float), np.asarray(f_b, float)
    sm = bp.STRIP_M if strip_m is None else strip_m
    k = np.floor(Xb[:, 2] / sm).astype(int)
    bins = [b for b in np.unique(k) if np.any(f_a[k == b])]
    rows = []
    for i, b in enumerate(bins):
        m = k == b
        r0 = bp.ref_axis_mesh(kp_bd, float(z_strips[i]))[0]
        other = r0 + np.array([0.5, 0.3, 0.2])
        Fa, Ma = wrench_about(Xb[m], f_a[m], r0)
        Fb, Mb = wrench_about(Xb[m], f_b[m], r0)
        _, Ma2 = wrench_about(Xb[m], f_a[m], other)
        _, Mb2 = wrench_about(Xb[m], f_b[m], other)
        rows.append((i, Fa, Ma, Ma2, Fb - Fa, Mb - Ma, Mb2 - Ma2, f_a[m], f_b[m]))
    f_max = max([np.linalg.norm(r[1]) for r in rows] + [0.0])
    m_max = max([max(np.linalg.norm(r[2]), np.linalg.norm(r[3])) for r in rows] + [0.0])
    scale = max(f_max, m_max)  # force and moment compared through a 1 m arm
    floor = {"F": 1e-9 * scale, "M": 1e-9 * scale, "M2": 1e-9 * scale}
    out = {"n_strips": len(bins), "max_rel_force": 0.0, "max_rel_moment": 0.0, "max_rel_moment_other_point": 0.0, "worst_strip_force": -1, "worst_strip_moment": -1, "per_strip": []}
    for i, Fa, Ma, Ma2, dF, dM, dM2, fa, fb in rows:
        rf = float(np.linalg.norm(dF) / max(np.linalg.norm(Fa), floor["F"], 1e-300))
        rm = float(np.linalg.norm(dM) / max(np.linalg.norm(Ma), floor["M"], 1e-300))
        rm2 = float(np.linalg.norm(dM2) / max(np.linalg.norm(Ma2), floor["M2"], 1e-300))
        if rf > out["max_rel_force"]:
            out["max_rel_force"], out["worst_strip_force"] = rf, i
        if rm > out["max_rel_moment"]:
            out["max_rel_moment"], out["worst_strip_moment"] = rm, i
        out["max_rel_moment_other_point"] = max(out["max_rel_moment_other_point"], rm2)
        na, nb = np.linalg.norm(fa), np.linalg.norm(fb)
        out["per_strip"].append({"strip": i, "rel_force": rf, "rel_moment": rm, "axial_share_a": float(np.linalg.norm(fa[:, 2]) / max(na, 1e-300)),
                                 "axial_share_b": float(np.linalg.norm(fb[:, 2]) / max(nb, 1e-300)), "norm_ratio_b_over_a": float(nb / max(na, 1e-300))})
    return out


def second_moment_table(Xb, f_skin, f_web, kp_bd, z_strips, bp, c_hat, h_hat, window=None) -> dict:
    """Sums over the 0.5 m strips (all, or those whose reference z lies in ``window = (z_lo, z_hi)``) of the axial-force second moments about each strip's ``r0`` for the skin and the web
    realisation: ``sum f_z c^2``, ``sum f_z c h``, ``sum f_z h^2`` and ``sum |f_z|``."""
    Xb = np.asarray(Xb, float)
    k = np.floor(Xb[:, 2] / bp.STRIP_M).astype(int)
    bins = [b for b in np.unique(k) if np.any(np.asarray(f_skin)[k == b])]
    out = {"n_strips": len(bins), "skin": dict.fromkeys(("sum_fz_c2", "sum_fz_c_h", "sum_fz_h2", "sum_abs_fz"), 0.0), "web": dict.fromkeys(("sum_fz_c2", "sum_fz_c_h", "sum_fz_h2", "sum_abs_fz"), 0.0)}
    for i, b in enumerate(bins):
        if window is not None and not window[0] <= float(z_strips[i]) <= window[1]:
            continue
        m = k == b
        r0 = bp.ref_axis_mesh(kp_bd, float(z_strips[i]))[0]
        for tag, f in (("skin", f_skin), ("web", f_web)):
            s2 = axial_second_moments(Xb[m], np.asarray(f)[m], r0, c_hat, h_hat)
            for key, val in s2.items():
                out[tag][key] += val
            out[tag]["sum_abs_fz"] += float(np.abs(np.asarray(f)[m][:, 2]).sum())
    return out


def main(argv=None) -> int:
    """Login node, stored fields, no solve: the second moments of the axial force of the skin and the web realisation of every V1 component and of the total shear state, over all strips and over
    the strips around 0.6 R (z 56.5 - 68.6 m, the read radius of 0.5 - 0.6 r/R) -> ``logs/l5_twoway/t100/audit_second_moments.json``."""
    import json
    import os
    import sys
    from pathlib import Path

    repo = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(repo))
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_core as C
    import l5tw_t33_twist_diag as T33
    import l5tw_t98_run as R98
    import l5tw_t100_blade as B
    import twist_p1 as tp

    scratch = Path(os.environ["SCRATCH"])
    mz = np.load(scratch / "l5_twoway/t5f/n20_means.npz")
    X, F = np.asarray(mz["X"], float), np.asarray(mz["F"], float)
    f_blade = C.to_blade_frame_vectors(F, -4.0)
    Xb = C.to_blade_frame_points(X, -4.0, (0.0, 0.0, -3.97))
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    coupling = np.asarray(T33.Mesh("n20").coupling, bool)
    support = np.flatnonzero(np.linalg.norm(F, axis=1) > 0.0)
    loads, meta = R98.state_loads(bp, Xb, f_blade, kp_bd, support, coupling)
    comps, _cmeta = B.shear_components(bp, Xb, f_blade, kp_bd, support, coupling)
    c_hat, h_hat = np.array([-1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0])  # the mesh axes (the twist is <= 3.2 deg here: a proxy)
    out = {"axes": "mesh -x (chord) and +y (flap): proxy", "n_strips": meta["n_strips"], "all": {}, "window_z_56_5_68_6": {}}
    for name, (fs, fw) in {"shear_total": (loads["shear"], loads["shear_web"]), **{n: (c["skin"], c["web"]) for n, c in comps.items()}}.items():
        out["all"][name] = second_moment_table(Xb, fs, fw, kp_bd, meta["z_strips"], bp, c_hat, h_hat)
        out["window_z_56_5_68_6"][name] = second_moment_table(Xb, fs, fw, kp_bd, meta["z_strips"], bp, c_hat, h_hat, window=(56.5, 68.6))
    path = repo / "logs/l5_twoway/t100/audit_second_moments.json"
    path.write_text(json.dumps(out) + "\n")
    for name, t in out["window_z_56_5_68_6"].items():
        print(name, {k: {kk: round(vv, 1) for kk, vv in t[k].items()} for k in ("skin", "web")})
    return 0


if __name__ == "__main__":
    import sys

    sys.exit(main())
