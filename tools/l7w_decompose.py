"""T80 / S54 (i)+(ii): decompose the S-7 global torsion ratio (17.64 %) against the S-1 sectional GJ gap (8.16 %) on gmsh N20.

One process, one mesh, one tip torque.  Reuses, unmodified, the helpers of ``tests/validation/blade/v2/test_v2_iea15mw_s7_torsion.py`` (S-7 load, production-ring twist
estimator, deck reference) and of ``tests/support/v2_sectional.py`` + ``tools/run_s1_sectional.py`` (the S-1 GJ extraction of record: end-ring wall shear flow, box rigid fit,
bay-centre stations).  Nothing is written outside ``<out_prefix>.json`` / ``.npz``.

Steps (odd/tasks/l3-v2-closure.md S54)
  (i)   the S-7 ratio as the test reads it (reproduce 1.17643 at N20; sign stated);
  (ii)  the same shell twist against  theta = M int (n.t) dz / GJ_shell(z),  GJ_shell the S-1 extraction profile of THIS mesh, and against the S-1 estimator's own cumulative
        rotation (box fit at the bay stations); per-z-band twist increments (root warping, mid-span, outboard); tip flap / edge displacement and tip twist under the torque;
  reference variants of the beam twist: K66 as S-7 reads it (``bd.gj``), the pure-torque compliance 1/(K^-1)[5,5] as S-1 reads it (``lc.gj_torque``).

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD V2_BLADE_CHORD_DIVISIONS=20 python -u tools/l7w_decompose.py <out_prefix>
"""
from __future__ import annotations

import json
import logging
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")

import numpy as np  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "tools"))

BANDS = [(0.0, 0.1), (0.1, 0.2), (0.2, 0.4), (0.4, 0.6), (0.6, 0.85), (0.85, 1.0)]
BAND_S7 = (0.2, 0.85)


def theta_from_gj_deg(moment, zs, tang, normal, z_prof, gj_prof, z_cut=None):
    """``theta(z) = M int_0^z (n.t) dz / GJ`` [deg] at ``zs`` with the SAME integration rule as ``run_s7_torsion.beam_twist_profile_deg`` (1/GJ linear between stations,
    the partial last segment included) and the SAME projection weights as ``beam_twist_about_tangent_deg`` (n.t / t_z, mid-point increments); ``gj_prof`` at ``z_prof``."""
    z_prof = np.asarray(z_prof, float)
    gj_prof = np.asarray(gj_prof, float)
    ok = np.isfinite(gj_prof) & (gj_prof > 0)
    z_prof, inv = z_prof[ok], 1.0 / gj_prof[ok]
    if z_cut is not None:
        keep = z_prof <= z_cut
        z_prof, inv = z_prof[keep], inv[keep]
    if z_prof[0] > 0.0:  # inboard of the first station: hold the first value (clamped root, zero twist at z = 0)
        z_prof, inv = np.concatenate([[0.0], z_prof]), np.concatenate([[inv[0]], inv])
    base = np.empty(len(zs))
    for i, zq in enumerate(np.maximum(zs, 0.0)):
        z_end = min(float(zq), float(z_prof[-1]))
        m = z_prof <= z_end
        zz, ii = z_prof[m], inv[m]
        if z_end > zz[-1]:
            zz = np.append(zz, z_end)
            ii = np.append(ii, np.interp(z_end, z_prof, inv))
        base[i] = np.rad2deg(moment * np.trapezoid(ii, zz))
    proj = (tang @ np.asarray(normal, float)) / tang[:, 2]
    inc = np.diff(np.concatenate([[0.0], base]))
    w = np.concatenate([[proj[0]], 0.5 * (proj[1:] + proj[:-1])])
    return np.cumsum(inc * w)


def band_mean_ratio(zs, num, den, band=BAND_S7):
    lo, hi = band
    zt = float(zs.max())
    m = (zs >= lo * zt) & (zs <= hi * zt) & np.isfinite(num) & (np.abs(den) > 0)
    return float(np.mean(num[m] / den[m])), int(m.sum())


def increments(zs, th, edges):
    """Twist increment of a ring-sampled profile over each (lo, hi) band of z/z_tip (linear interpolation at the band edges)."""
    zt = float(zs.max())
    ok = np.isfinite(th)
    f = lambda x: float(np.interp(x * zt, zs[ok], th[ok]))  # noqa: E731
    return [f(hi) - f(lo) for lo, hi in edges]


def main():
    out_prefix = Path(sys.argv[1])
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    stamp = lambda msg: print(f"[{time.time() - t0:6.0f}s] {msg}", flush=True)  # noqa: E731
    logging.getLogger().setLevel(logging.ERROR)
    import aeroelast
    import aeroelast.postprocess.sectional as sectional
    from beam_reference import load_beamdyn_blade, load_beamdyn_load_case
    from tests.support.production_rings import production_stations
    from tests.support.v2_blade import mesh_identity
    from tests.support.v2_sectional import (
        bay_centres_v2,
        ea_gj_from_static_response_v2,
        ring_ids_for_v2_mesh,
        v2_extractor_substituted,
    )
    from tests.validation.blade.v2 import test_v2_iea15mw_s7_torsion as s7

    stamp(f"aeroelast.__file__ = {aeroelast.__file__}  SLURM_JOB_ID={os.environ.get('SLURM_JOB_ID')}")
    mesh, props = s7.build_v2_blade(s7.ELEMENT_SIZE, skin_reference=s7.SKIN_REFERENCE)
    ident = mesh_identity(mesh)
    stamp(ident)
    coords = np.asarray(mesh.coords_array, float)
    n_nodes = len(coords)
    M = s7.MOMENT_NM

    # ---------------------------------------------------------------- (i) S-7 as the test reads it
    u = np.asarray(s7.run_torsion_case_v2(mesh, props, M), float)
    normal = np.asarray(s7._LAST_NORMAL["n"], float)
    zs, th_s7, tang = s7.ring_twists_deg(mesh, u)
    th_ref66 = s7.beam_twist_about_tangent_deg(zs, tang, normal)
    ratio_s7, n_band, nan_band = s7._band_ratio(zs, th_s7, th_ref66, s7._BAND)
    ratio_leg, n_leg, _ = s7._band_ratio(zs, th_s7, th_ref66, s7._BAND_LEGACY)
    stamp(f"(i) S-7 ratio {ratio_s7:.6f} ({n_band} rings, {nan_band} NaN) legacy band {ratio_leg:.6f} ({n_leg}); rings {len(zs)}; z_tip {zs.max():.3f}")

    idx_of = mesh.node_id_to_index
    tip = np.asarray(sorted(idx_of[nid] for nid in mesh.get_node_set("TipNodes").nodes), dtype=np.intp)
    disp = u.reshape(n_nodes, -1)[:, :3]
    tip_mean = disp[tip].mean(axis=0)
    st, rr = production_stations(mesh)
    ring_list = [np.asarray(rr[s]) for s in sorted(st)]
    edge_ring = np.array([disp[r, 0].mean() for r in ring_list])  # mesh x = edgewise
    flap_ring = np.array([disp[r, 1].mean() for r in ring_list])  # mesh y = flapwise
    stamp(f"tip-node mean displacement under {M:.0f} N.m: x(edge) {tip_mean[0]:+.4e} y(flap) {tip_mean[1]:+.4e} z {tip_mean[2]:+.4e} m")

    # ---------------------------------------------------------------- deck references
    deck = REPO / "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat"
    bd = load_beamdyn_blade(deck, 117.0)
    lc = load_beamdyn_load_case(deck)
    # the self-check: my integrator with K66 must reproduce the test's reference
    th_ref66_mine = theta_from_gj_deg(M, zs, tang, normal, bd.z, bd.gj, z_cut=111.2)
    chk = float(np.max(np.abs(th_ref66_mine - th_ref66)))
    stamp(f"reference integrator self-check max|mine - test| = {chk:.3e} deg")
    th_reflc = theta_from_gj_deg(M, zs, tang, normal, lc.z, lc.gj_torque, z_cut=111.2)

    # ---------------------------------------------------------------- (ii) S-1 extraction of record on this mesh
    ring = ring_ids_for_v2_mesh(mesh)
    stations = bay_centres_v2()
    info: dict = {}
    z_eg, _ea, gj_shell, _clt = ea_gj_from_static_response_v2(
        mesh, props, numad_data=None, stations=stations, ring_ids=ring, fit_nodes="box", info=info
    )
    gj_lc = np.interp(z_eg, lc.z, lc.gj_torque)
    gj_66 = np.interp(z_eg, bd.z, bd.gj)
    mid = (z_eg > 0.2 * z_eg.max()) & (z_eg < 0.85 * z_eg.max())
    rel_lc = gj_shell[mid] / gj_lc[mid] - 1
    rel_66 = gj_shell[mid] / gj_66[mid] - 1
    stamp(
        f"S-1 GJ (box fit, {len(z_eg)} stations, {int(np.isfinite(gj_shell).sum())} finite; {int(mid.sum())} in 0.2-0.85 of z_eg.max()={z_eg.max():.2f}): mean|rel| vs lc "
        f"{np.nanmean(np.abs(rel_lc)):.4%} (signed {np.nanmean(rel_lc):+.4%}); vs raw K66 mean|rel| {np.nanmean(np.abs(rel_66)):.4%} (signed {np.nanmean(rel_66):+.4%})"
    )

    # theta from the S-1 GJ profile, integrated from the root like the S-7 reference
    th_gj = theta_from_gj_deg(M, zs, tang, normal, z_eg, gj_shell)
    # the S-1 estimator's own cumulative rotation (box fit at the bay stations) -- rebuild the S-1 membership exactly as ea_gj_from_static_response does
    with v2_extractor_substituted(ring):
        ext = sectional.SectionalExtractor(mesh, props)
    membership = ext.station_membership()
    sts_all = sorted(membership)
    sts = [sts_all[i] for i in sectional.select_stations([membership[s]["z"] for s in sts_all], stations)]
    z_st = np.array([membership[s]["z"] for s in sts])
    cents = np.array([coords[membership[s]["nodes"]].mean(axis=0) for s in sts])
    t_st = np.gradient(cents, z_st, axis=0)
    t_st /= np.linalg.norm(t_st, axis=1)[:, None]
    box = sectional.box_node_mask(mesh)
    u1 = info["solutions"]["torque"].reshape(n_nodes, -1)[:, :3]
    ring1, f1, c1 = info["torque_nodes"], info["torque_forces"], info["torque_centre"]
    m_del1 = np.cross(coords[ring1] - c1, f1).sum(axis=0)
    scale = M / float(m_del1 @ normal)
    th_box_st = (
        np.array(
            [np.rad2deg(float(sectional.station_rigid_rotation(coords, membership[s]["nodes"], u1, "box", box) @ t_st[i])) for i, s in enumerate(sts)]
        )
        * scale
    )
    stamp(f"S-1 torque load: |M| {np.linalg.norm(m_del1):.3f} N.m (nominal 1e6), scale to {M:.0f} N.m = {scale:.6e}; box-fit stations {len(sts)}, NaN {int(np.isnan(th_box_st).sum())}")
    ok_s7 = np.isfinite(th_s7)
    th_s7_at_st = np.interp(z_st, zs[ok_s7], th_s7[ok_s7])
    th_ref66_at_st = np.interp(z_st, zs, th_ref66)
    th_gj_at_st = np.interp(z_st, zs, th_gj)

    # ---------------------------------------------------------------- ratios (band means over 0.2-0.85 z_tip, the S-7 band)
    out = {"mesh": ident, "aeroelast_file": aeroelast.__file__, "jobid": os.environ.get("SLURM_JOB_ID"), "N": os.environ.get("V2_BLADE_CHORD_DIVISIONS"),
           "nodes": n_nodes, "moment_nm": M, "normal": normal.tolist(), "elapsed_s": None}
    r = {}
    r["s7_over_ref66"] = band_mean_ratio(zs, th_s7, th_ref66)[0]
    r["ref_lc_over_ref66"] = band_mean_ratio(zs, th_reflc, th_ref66)[0]
    r["gj_over_ref66"] = band_mean_ratio(zs, th_gj, th_ref66)[0]
    r["gj_over_reflc"] = band_mean_ratio(zs, th_gj, th_reflc)[0]
    r["s7_over_gj"] = band_mean_ratio(zs, th_s7, th_gj)[0]
    r["s7_over_reflc"] = band_mean_ratio(zs, th_s7, th_reflc)[0]
    zt = float(zs.max())
    mstb = (z_st >= BAND_S7[0] * zt) & (z_st <= BAND_S7[1] * zt) & np.isfinite(th_box_st)
    r["box_over_s7_stations"] = float(np.mean(th_box_st[mstb] / th_s7_at_st[mstb]))
    r["box_over_gj_stations"] = float(np.mean(th_box_st[mstb] / th_gj_at_st[mstb]))
    r["box_over_ref66_stations"] = float(np.mean(th_box_st[mstb] / th_ref66_at_st[mstb]))
    r["n_band_stations"] = int(mstb.sum())
    r["s1_signed_mean_rel_lc"] = float(np.nanmean(rel_lc))
    r["s1_mean_abs_rel_lc"] = float(np.nanmean(np.abs(rel_lc)))
    r["s1_signed_mean_rel_66"] = float(np.nanmean(rel_66))
    r["s1_mean_gjlc_over_gjshell"] = float(np.nanmean(gj_lc[mid] / gj_shell[mid]))
    r["s1_mean_gj66_over_gjshell"] = float(np.nanmean(gj_66[mid] / gj_shell[mid]))
    out["ratios"] = r
    for k, v in r.items():
        stamp(f"  {k}: {v:.6f}" if isinstance(v, float) else f"  {k}: {v}")

    # ---------------------------------------------------------------- per-band twist increments (root warping / mid / outboard)
    series = {"s7": th_s7, "ref66": th_ref66, "reflc": th_reflc, "gj": th_gj}
    inc = {k: increments(zs, v, BANDS) for k, v in series.items()}
    okb = np.isfinite(th_box_st)
    inc["box"] = [float(np.interp(hi * zt, z_st[okb], th_box_st[okb]) - np.interp(lo * zt, z_st[okb], th_box_st[okb])) for lo, hi in BANDS]
    out["bands"] = [list(b) for b in BANDS]
    out["increments_deg"] = inc
    stamp("band increments [deg] (z/z_tip band: s7 | box | gj | reflc | ref66 | s7/ref66 | s7/gj | gj/reflc)")
    for i, b in enumerate(BANDS):
        a = {k: inc[k][i] for k in inc}
        stamp(
            f"  {b[0]:.2f}-{b[1]:.2f}: {a['s7']:+.5f} {a['box']:+.5f} {a['gj']:+.5f} {a['reflc']:+.5f} {a['ref66']:+.5f} | "
            f"{a['s7'] / a['ref66']:.4f} {a['s7'] / a['gj']:.4f} {a['gj'] / a['reflc']:.4f}"
        )
    out["tip"] = {"x_edge_m": float(tip_mean[0]), "y_flap_m": float(tip_mean[1]), "z_m": float(tip_mean[2]),
                  "twist_s7_deg_last_ring": float(th_s7[ok_s7][-1]), "twist_ref66_deg_last_ring": float(th_ref66[-1]),
                  "ring_z_last": float(zs[-1]), "delivered_moment_vector_1e6": m_del1.tolist(), "scale_1e6_to_M": scale}
    out["integrator_selfcheck_max_abs_deg"] = chk
    out["s1_reproduction"] = {"n_stations": int(len(z_eg)), "n_finite": int(np.isfinite(gj_shell).sum()), "mean_abs_rel_vs_lc": r["s1_mean_abs_rel_lc"],
                              "z_eg_max": float(z_eg.max())}
    out["elapsed_s"] = time.time() - t0
    out_prefix.with_suffix(".json").write_text(json.dumps(out, indent=1) + "\n")
    np.savez(
        out_prefix.with_suffix(".npz"),
        z=zs, tang=tang, normal=normal, th_s7=th_s7, th_ref66=th_ref66, th_reflc=th_reflc, th_gj=th_gj, edge_ring=edge_ring, flap_ring=flap_ring,
        z_eg=z_eg, gj_shell=gj_shell, gj_lc=gj_lc, gj_66=gj_66, z_st=z_st, th_box_st=th_box_st, u_s7=u,
    )
    stamp(f"written {out_prefix}.json/.npz")


if __name__ == "__main__":
    main()
