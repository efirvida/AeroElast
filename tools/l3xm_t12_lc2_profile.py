"""Where along the span does the shell's LC2 deflection exceed its Euler-Bernoulli beam?  Bending vs shear split of the shell's own LC2 profile.
(odd/tasks/l3-cross-model-multiblade.md, T12, S8.)

    scripts/aeroenv.sh python tools/l3xm_t12_lc2_profile.py [--blade iea22 --chord-divisions 20]

Reads the stored LC2 translation field (``$SCRATCH/tmp/l3xm/<blade>/N<N>/shell_static_fields.npz``, key LC2, the node order of
``l3xm_t3_common.build_mesh``; no new solve) and, per station of the v2 extractor as ``l3xm_shell_s1.compute_s1`` builds it
(``V2SectionalExtractor`` on ``ring_ids_for_v2_mesh``, the stations nearest to ``bay_centres_v2(yaml)``):

  w(z)      station-mean global uy (the LC2 tip force is global +Y), also ux, uz for the record;
  theta(z)  bending slope from ``station_rigid_rotation`` (all station nodes, as the S-1 EI extraction): theta = SLOPE_SIGN * rot_x.  The sign is
            *measured* here (sign of sum(dw/dz * rot_x) over the bays) and must equal the pinned SLOPE_SIGN = -1: a section at +y of a beam that tips toward
            +y moves to -z, so the rotation vector of the section about x is -dw/dz;
  w_bend    int_0^z theta dz, trapezoid, with the clamp point (z = 0, theta = 0, w = 0) as the first node.  theta at the first station is reported
            separately (root rotation) with the share of w_bend that comes from the 0 -> first-station segment and from that rotation carried rigidly
            over the rest of the span;
  w_shear   w - w_bend;  gamma = dw/dz - theta per bay (the same trapezoid grid, so sum(gamma dz) = w_shear exactly).

The EB beam of ``l3xm_t7_s2_attrib.py`` has the shell's tangent-frame EI(z), i.e. it holds only int theta dz; this tool says what is left.

Two station sets are analysed, both with the same functions: ``s1_stations`` (the S-1 stations above) and ``all_bays`` (every ring-to-ring bay of the
extractor, reaching the tip ring).  The S-1 set stops at the bay nearest to the last yaml bay centre, short of the tip ring (0.34 m on IEA-22, 1.2 m on
IEA-15), where the deflection slope is of the order of 10 m/m (the tip chord goes to zero), so its last station is not the tip; ``all_bays`` is the one
compared with the FE ring tip.
Writes ``logs/l3xm/<blade>/N<N>/lc2_profile/{result.json,table.md}``.  Nothing runs at import.
"""

from __future__ import annotations

import argparse
import json
import time

import l3xm_blade as B
import l3xm_t3_common as C
import numpy as np

SLOPE_SIGN = -1.0  #: theta (= dw/dz of bending) = SLOPE_SIGN * rot_x of the rigid-fit rotation vector, for a beam along +z deflecting in +y
BANDS = ((0.0, 0.1), (0.1, 0.2), (0.2, 0.5), (0.5, 0.85), (0.85, 1.0))  #: span bands, fractions of the blade length


# ------------------------------------------------------------------------------------------------ pure decomposition (no mesh)
def measured_slope_sign(z, w, rot_x) -> float:
    """+1 / -1: the sign s with theta = s * rot_x best matching the bay slopes dw/dz (sum over bays of dw/dz * mean rot_x, clamp (0, 0, 0) first)."""
    z = np.concatenate([[0.0], np.asarray(z, float)])
    w = np.concatenate([[0.0], np.asarray(w, float)])
    r = np.concatenate([[0.0], np.asarray(rot_x, float)])
    dwdz = np.diff(w) / np.diff(z)
    return float(np.sign(np.sum(dwdz * 0.5 * (r[1:] + r[:-1]))))


def decompose(z, w, theta) -> dict:
    """Bending / shear split of a deflection profile.

    ``z`` (ascending, > 0), ``w`` (deflection) and ``theta`` (bending slope) at the stations; the clamp (z = 0, w = 0, theta = 0) is prepended.
    Returns arrays over the stations (``w_bend``, ``w_shear``) and over the bays of the grid clamp + stations (``z_mid``, ``dwdz``, ``theta_mid``,
    ``gamma``, ``d_bend``, ``d_shear``; first bay = clamp -> first station), plus the root terms:

      ``theta_root``                  theta at the first station;
      ``root_segment_bend``           the 0 -> first-station part of w_bend (trapezoid from theta = 0): 0.5 theta_1 z_1;
      ``root_rotation_carried``       theta_1 (z_last - z_1): the first station's rotation held rigid over the rest of the span (part of w_bend).
    """
    z = np.asarray(z, float)
    w = np.asarray(w, float)
    th = np.asarray(theta, float)
    if not (z.ndim == w.ndim == th.ndim == 1 and z.size == w.size == th.size >= 2):
        raise ValueError("z, w, theta must be 1-D of equal length >= 2")
    if z[0] <= 0.0 or np.any(np.diff(z) <= 0.0):
        raise ValueError("z must be ascending and > 0 (the clamp at z = 0 is added here)")
    zc = np.concatenate([[0.0], z])
    wc = np.concatenate([[0.0], w])
    tc = np.concatenate([[0.0], th])
    dz = np.diff(zc)
    theta_mid = 0.5 * (tc[1:] + tc[:-1])
    dwdz = np.diff(wc) / dz
    d_bend = theta_mid * dz
    d_shear = (dwdz - theta_mid) * dz
    w_bend = np.cumsum(d_bend)
    return {"w_bend": w_bend, "w_shear": w - w_bend, "z_mid": 0.5 * (zc[1:] + zc[:-1]), "dwdz": dwdz, "theta_mid": theta_mid,
            "gamma": dwdz - theta_mid, "d_bend": d_bend, "d_shear": d_shear,
            "theta_root": float(th[0]), "root_segment_bend": float(d_bend[0]), "root_rotation_carried": float(th[0] * (z[-1] - z[0]))}


def band_increments(z, w_bend, w_shear, edges_m) -> list[dict]:
    """Increments of ``w_bend`` and ``w_shear`` inside each ``(a, b)`` of ``edges_m`` [m].  The cumulative curves (clamp node 0 added, linear between
    stations) are evaluated at the band edges clipped to [0, z_last]; a band entirely beyond the last station has zero increment and ``covered`` 0."""
    zc = np.concatenate([[0.0], np.asarray(z, float)])
    bc = np.concatenate([[0.0], np.asarray(w_bend, float)])
    sc = np.concatenate([[0.0], np.asarray(w_shear, float)])
    zmax = zc[-1]
    out = []
    for a, b in edges_m:
        a2, b2 = min(a, zmax), min(b, zmax)
        db = float(np.interp(b2, zc, bc) - np.interp(a2, zc, bc))
        ds = float(np.interp(b2, zc, sc) - np.interp(a2, zc, sc))
        out.append({"z_from": float(a), "z_to": float(b), "covered_m": float(b2 - a2), "d_bend": db, "d_shear": ds, "d_total": db + ds})
    return out


def tangent_shear(cen, mean_u, rot) -> dict:
    """Frame audit of ``gamma``: the shear angle vector of the bays between consecutive stations in the frame of the (prebent, swept) axis.

    ``cen`` (n, 3) undeformed station centroids, ``mean_u`` (n, 3) station-mean translations, ``rot`` (n, 3) rigid rotations.  Per bay, with
    t = d cen / dz (so t_z = 1), the section's rigid rotation moves the axis tangent by theta x t, and ``r = d u / dz - theta x t`` is what the axis
    strain (``eps t``) and the shear leave.  Returns ``z_mid``, ``eps`` (axial part), ``gamma_y`` (y component of r minus ``eps t``) and ``d_shear_y = gamma_y dz``.
    A rigid rotation of a tilted line gives r = 0 whatever the tilt (pinned by a test); on a straight axis along z, ``gamma_y = dw/dz + rot_x`` = gamma."""
    cen, mean_u, rot = (np.asarray(a, float) for a in (cen, mean_u, rot))
    z = cen[:, 2]
    dz = np.diff(z)
    t = np.diff(cen, axis=0) / dz[:, None]
    r = np.diff(mean_u, axis=0) / dz[:, None] - np.cross(0.5 * (rot[1:] + rot[:-1]), t)
    eps = np.einsum("ij,ij->i", r, t) / np.einsum("ij,ij->i", t, t)
    gamma = r - eps[:, None] * t
    return {"z_mid": 0.5 * (z[1:] + z[:-1]), "eps": eps, "gamma_y": gamma[:, 1], "d_shear_y": gamma[:, 1] * dz}


# ------------------------------------------------------------------------------------------------ mesh side
def station_profile(ext, u, yaml_file, all_bays: bool, box_audit: bool = False):
    """(z, mean displacement (n_st, 3), rigid rotation (n_st, 3), station node counts, centroids, box-fit rotation or None) of the S-1 stations of the v2 extractor ``ext`` (``all_bays``:
    every ring-to-ring bay)."""
    from aeroelast.postprocess.sectional import box_node_mask, select_stations, station_rigid_rotation
    from tests.support.v2_sectional import bay_centres_v2

    membership = ext.station_membership()
    sts = sorted(membership)
    zs = np.array([membership[s]["z"] for s in sts])
    sel = np.arange(len(sts)) if all_bays else select_stations(zs, bay_centres_v2(yaml_file))
    nodes = [membership[sts[i]]["nodes"] for i in sel]
    xyz = ext.coords
    zst = np.array([xyz[n, 2].mean() for n in nodes])
    mean_u = np.array([u[n].mean(axis=0) for n in nodes])
    rot = np.array([station_rigid_rotation(xyz, n, u) for n in nodes])
    cen = np.array([xyz[n].mean(axis=0) for n in nodes])
    box = np.array([station_rigid_rotation(xyz, n, u, "box", box_node_mask(ext.mesh)) for n in nodes]) if box_audit else None
    return zst, mean_u, rot, [len(n) for n in nodes], cen, box


def analyse(z, mean_u, rot, counts, cen, box, L) -> dict:
    """Decomposition block of one station set (sign measured and checked against ``SLOPE_SIGN``)."""
    w = mean_u[:, 1]
    sign = measured_slope_sign(z, w, rot[:, 0])
    if sign != SLOPE_SIGN:
        raise SystemExit(f"measured slope sign {sign:+.0f} != pinned {SLOPE_SIGN:+.0f}: frame / sign problem, do not interpret")
    theta = SLOPE_SIGN * rot[:, 0]
    d = decompose(z, w, theta)
    wt, bt, st = float(w[-1]), float(d["w_bend"][-1]), float(d["w_shear"][-1])
    shear_share = d["w_shear"] / w
    inc_share = d["d_shear"] / (d["d_bend"] + d["d_shear"])
    audits = {}
    ts = tangent_shear(cen, mean_u, rot)
    cum = np.concatenate([[0.0], np.cumsum(ts["d_shear_y"])])  # from the first station
    audits["tangent_frame"] = {"w_shear_tip_from_first_station": float(cum[-1]), "w_shear_tip_isotropic_gamma_from_first_station": float(np.sum(d["d_shear"][1:])),
                               "band_d_shear": [b["d_shear"] for b in band_increments(z, np.zeros_like(cum), cum, [(a * L, b * L) for a, b in BANDS])]}
    if box is not None:
        ok = np.isfinite(box[:, 0])
        db = decompose(z[ok], w[ok], SLOPE_SIGN * box[ok, 0])
        audits["box_fit"] = {"n_stations_without_fit": int((~ok).sum()), "z_last_valid": float(z[ok][-1]), "w_last_valid": float(w[ok][-1]),
                             "w_bend": float(db["w_bend"][-1]), "w_shear": float(db["w_shear"][-1]),
                             "band_d_shear": [b["d_shear"] for b in band_increments(z[ok], db["w_bend"], db["w_shear"], [(a * L, b * L) for a, b in BANDS])]}
    return {"n_stations": int(len(z)), "z_first": float(z[0]), "z_last": float(z[-1]), "measured_slope_sign": sign,
            "tip": {"w": wt, "w_bend": bt, "w_shear": st, "w_bend_pct": 100 * bt / wt, "w_shear_pct": 100 * st / wt, "uz": float(mean_u[-1, 2]),
                    "ux": float(mean_u[-1, 0]), "theta": float(theta[-1])},
            "root": {"theta_root": d["theta_root"], "z_first": float(z[0]), "root_segment_bend": d["root_segment_bend"],
                     "root_segment_bend_pct_of_w_bend": 100 * d["root_segment_bend"] / bt, "root_rotation_carried": d["root_rotation_carried"],
                     "root_rotation_carried_pct_of_w": 100 * d["root_rotation_carried"] / wt},
            "audits": audits,
            "bands": band_increments(z, d["w_bend"], d["w_shear"], [(a * L, b * L) for a, b in BANDS]),
            "shear_share_of_w": {"min": float(shear_share.min()), "max": float(shear_share.max()), "sign_changes": int(np.sum(np.diff(np.sign(shear_share)) != 0)),
                                 "increment_share_sign_changes": int(np.sum(np.diff(np.sign(inc_share)) != 0)),
                                 "increment_share_max_abs": float(np.abs(inc_share).max())},
            "stations": {"z": z.tolist(), "n_nodes": counts, "ux": mean_u[:, 0].tolist(), "uy": w.tolist(), "uz": mean_u[:, 2].tolist(), "rot": rot.tolist(),
                         "theta": theta.tolist(), "w_bend": d["w_bend"].tolist(), "w_shear": d["w_shear"].tolist(), "shear_share": shear_share.tolist()},
            "bays": {"z_mid": d["z_mid"].tolist(), "dwdz": d["dwdz"].tolist(), "theta_mid": d["theta_mid"].tolist(), "gamma": d["gamma"].tolist(),
                     "d_bend": d["d_bend"].tolist(), "d_shear": d["d_shear"].tolist(), "increment_shear_share": inc_share.tolist()}}


def _fmt(x, nd=4):
    return f"{x:.{nd}f}"


def block_md(name, blk, fe_ring) -> list[str]:
    t = blk["tip"]
    lines = [f"## {name}: {blk['n_stations']} stations, z {blk['z_first']:.3f} - {blk['z_last']:.3f} m", "",
             "| at the last station | m | % of w |", "|---|---|---|",
             f"| w (station mean uy) | {_fmt(t['w'])} | 100 |", f"| w_bend = int theta dz | {_fmt(t['w_bend'])} | {_fmt(t['w_bend_pct'], 2)} |",
             f"| w_shear = w - w_bend | {_fmt(t['w_shear'])} | {_fmt(t['w_shear_pct'], 2)} |", "",
             f"w(last) / FE ring tip uy - 1 = {100 * (t['w'] / fe_ring - 1.0):.3f} %", "",
             (f"root rotation theta_1 = {blk['root']['theta_root']:.5f} rad at z_1 = {blk['z_first']:.3f} m; 0->z_1 segment of w_bend "
              f"{_fmt(blk['root']['root_segment_bend'], 5)} m; theta_1 carried rigid over the span {_fmt(blk['root']['root_rotation_carried'])} m "
              f"({_fmt(blk['root']['root_rotation_carried_pct_of_w'], 2)} % of w)"), "",
             "| band (of L) | z [m] | covered [m] | d w_bend [m] | d w_shear [m] | shear % of band | share of w_bend tip [%] | share of w_shear tip [%] |",
             "|---|---|---|---|---|---|---|---|"]
    for (fa, fb), b in zip(BANDS, blk["bands"], strict=True):
        lines.append(f"| {fa:g}-{fb:g} | {b['z_from']:.1f}-{b['z_to']:.1f} | {b['covered_m']:.1f} | {_fmt(b['d_bend'])} | {_fmt(b['d_shear'])} | "
                     f"{_fmt(100 * b['d_shear'] / b['d_total'], 1) if abs(b['d_total']) > 0 else 'n/a'} | {_fmt(100 * b['d_bend'] / t['w_bend'], 1)} | "
                     f"{_fmt(100 * b['d_shear'] / t['w_shear'], 1) if abs(t['w_shear']) > 0 else 'n/a'} |")
    ss = blk["shear_share_of_w"]
    a = blk["audits"]
    tf, bf = a["tangent_frame"], a["box_fit"]
    lines += ["", (f"audit tangent frame (axis tangent from the centroid line, axial strain removed): w_shear {_fmt(tf['w_shear_tip_from_first_station'])} m vs "
                   f"{_fmt(tf['w_shear_tip_isotropic_gamma_from_first_station'])} m (same bays, z-axis frame); band d_shear {[round(v, 3) for v in tf['band_d_shear']]}"),
              (f"audit box-fit rotation: {bf['n_stations_without_fit']} stations without a fit; up to z = {bf['z_last_valid']:.2f} m (w {_fmt(bf['w_last_valid'])} m): "
               f"w_bend {_fmt(bf['w_bend'])}, w_shear {_fmt(bf['w_shear'])} m; band d_shear {[round(v, 3) for v in bf['band_d_shear']]}")]
    lines += ["", (f"shear share of w(z): min {100 * ss['min']:.2f} %, max {100 * ss['max']:.2f} %, sign changes {ss['sign_changes']}; "
                   f"bay increment share: sign changes {ss['increment_share_sign_changes']}, max |.| {100 * ss['increment_share_max_abs']:.1f} %"), ""]
    return lines


def table_md(doc) -> str:
    fe = doc["compare"]["fe_shell_ring_m"]
    lines = [f"# LC2 profile, {doc['blade']} N{doc['chord_divisions']} (T12, S8)", "", f"mesh: {doc['mesh']}",
             (f"theta = {doc['slope_sign']:+.0f} * rot_x "
              f"(measured sign {doc['blocks']['s1_stations']['measured_slope_sign']:+.0f}); L = {doc['blade_length_m']} m"), ""]
    for name, blk in doc["blocks"].items():
        lines += block_md(name, blk, fe)
    c = doc["compare"]
    lines += ["## comparison", "", "| reference | m | w_bend(tip) of s1_stations / all_bays vs it [%] |", "|---|---|---|"]
    for k in ("eb_shell_m", "fe_shell_ring_m"):
        if c.get(k) is not None:
            lines.append(f"| {k} | {_fmt(c[k])} | " + " / ".join(f"{100 * (doc['blocks'][b]['tip']['w_bend'] / c[k] - 1.0):.2f}" for b in doc["blocks"]) + " |")
    a = c["tip_audit"]
    lines += ["", (f"sanity: s1_stations w(last) vs ring tip {100 * a['s1_w_last_over_ring_pct']:.3f} %; the same station against the ring-mean profile interpolated at its z "
                   f"({a['ring_profile_w_at_last_station_z']:.4f} m): {100 * a['s1_w_last_over_ring_profile_pct']:.3f} %; all_bays w(last) vs ring tip "
                   f"{100 * a['all_bays_w_last_over_ring_pct']:.3f} % (bound 1 %); last S-1 station z {a['s1_z_last']:.3f} m, tip z {a['tip_z']:.3f} m, local slope there "
                   f"{a['ring_profile_slope_at_last_station']:.2f} m/m"), "",
              (f"load check: sum of the LC2 nodal force vector = {c['force_sum']} N (spec {c['load_spec']}); ring uy {c['fe_shell_ring_m']:.4f} m (sign {c['ring_uy_sign']:+.0f}); "
               f"W = 0.5 sum f.u = {c['work_J']:.6e} J; ring uy recomputed from the npz {c['fe_ring_recomputed_from_npz_m']:.6f} m")]
    return "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument("--compute-eb", action="store_true", help="when s2_attribution/result.json is missing, compute the EB tip here (compute_s1 + l3xm_t7_s2_attrib.eb_tip, "
                    "the same calls as that tool; nothing is written outside lc2_profile/)")
    args = ap.parse_args(argv)
    run = B.Run.from_args(args)
    blade = run.blade
    t0 = time.time()
    L = blade.blade_length_m
    npz = run.big() / "shell_static_fields.npz"
    u = np.asarray(np.load(npz)["LC2"], float)
    mesh, props, ident = C.build_mesh(run)
    print(ident, flush=True)
    if mesh.node_count != len(u):
        raise SystemExit(f"{npz}: {len(u)} nodes, mesh {mesh.node_count}")
    from tests.support.v2_sectional import V2SectionalExtractor, ring_ids_for_v2_mesh

    ext = V2SectionalExtractor(mesh, props, ring_ids=ring_ids_for_v2_mesh(mesh))  # as l3xm_shell_s1.compute_s1 builds it
    blocks = {}
    for name, flag in (("s1_stations", False), ("all_bays", True)):
        z, mean_u, rot, counts, cen, box = station_profile(ext, u, blade.yaml, flag, box_audit=True)
        blocks[name] = analyse(z, mean_u, rot, counts, cen, box, L)

    # load -> deflection consistency, the FE ring tip, and where the last S-1 station sits
    loads = blade.s2_load_specs()
    f = C.nodal_forces(mesh, "LC2", loads)
    ring = C.tip_readings(mesh, u)
    fe = json.loads((run.dir("s2_shell") / "result.json").read_text())["cases"]["LC2"]
    fe_ring = fe["test"]["ring"][1]
    eb_path = run.dir("s2_attribution") / "result.json"
    eb, eb_source = None, "not available (run tools/l3xm_t7_s2_attrib.py or pass --compute-eb)"
    if eb_path.exists():
        eb, eb_source = json.loads(eb_path.read_text())["cases"]["LC2"]["eb_shell_m"], str(eb_path)
    elif args.compute_eb:
        import l3xm_shell_s1 as S1
        import l3xm_t7_s2_attrib as AT

        _, r = S1.compute_s1(run)
        z_e = np.asarray(r["z"], float)
        eb = AT.eb_tip(z_e, np.asarray(r["ei_flap"], float), np.interp(z_e, np.asarray(r["z_mass"], float), np.asarray(r["mass"], float)), L, "LC2", loads["LC2"]["value"][1])
        eb_source = "computed here: l3xm_shell_s1.compute_s1 + l3xm_t7_s2_attrib.eb_tip (same calls as tools/l3xm_t7_s2_attrib.py)"
    xyz, rid = ext.coords, ext.ring_ids
    n_rings = int(rid.max()) + 1
    zr = np.array([xyz[rid == r, 2].mean() for r in range(n_rings)])
    wr = np.array([u[rid == r, 1].mean() for r in range(n_rings)])
    s1, ab = blocks["s1_stations"], blocks["all_bays"]
    zl = s1["z_last"]
    w_prof = float(np.interp(zl, zr, wr))
    slope = float(np.gradient(wr, zr)[int(np.argmin(np.abs(zr - zl)))])
    audit = {"s1_z_last": zl, "tip_z": float(xyz[:, 2].max()), "s1_w_last_over_ring_pct": s1["tip"]["w"] / fe_ring - 1.0,
             "ring_profile_w_at_last_station_z": w_prof, "s1_w_last_over_ring_profile_pct": s1["tip"]["w"] / w_prof - 1.0,
             "ring_profile_slope_at_last_station": slope, "all_bays_z_last": ab["z_last"], "all_bays_w_last_over_ring_pct": ab["tip"]["w"] / fe_ring - 1.0,
             "ring_mean_uy_tip_ring": float(wr[-1]), "tip_ring_uy_min": float(u[rid == n_rings - 1, 1].min()), "tip_ring_uy_max": float(u[rid == n_rings - 1, 1].max())}
    compare = {"eb_shell_m": eb, "eb_source": eb_source,
               "fe_shell_ring_m": fe_ring, "fe_ring_recomputed_from_npz_m": ring["ring"][1], "fe_ring_node_m": ring["node"][1], "fe_ring_plain_m": ring["ring_plain"][1],
               "force_sum": [float(v) for v in f.sum(axis=0)], "load_spec": [float(v) for v in loads["LC2"]["value"]], "ring_uy_sign": float(np.sign(ring["ring"][1])),
               "work_J": float(0.5 * np.sum(f * u)), "tip_audit": audit}
    doc = {"blade": blade.key, "chord_divisions": run.n, "mesh": ident, "fields": str(npz), "blade_length_m": L, "slope_sign": SLOPE_SIGN, "fit_nodes": "all",
           "blocks": blocks, "compare": compare, "elapsed_s": time.time() - t0}
    out = run.make("lc2_profile")
    (out / "result.json").write_text(json.dumps(doc, indent=1) + "\n")
    (out / "table.md").write_text(table_md(doc))
    print((out / "table.md").read_text())


if __name__ == "__main__":
    main()
