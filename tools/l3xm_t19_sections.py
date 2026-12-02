"""T19 (odd/tasks/l3-cross-model-multiblade.md, S15, question 1): is the 3D input of IEA-3.4 N20 the section the beam references were built from?

    scripts/aeroenv.sh python tools/l3xm_t19_sections.py [--blade iea34 --chord-divisions 20] --out-dir logs/l3xm/t19/sections

Per station, on ONE mesh (``l3xm_t3_common.build_mesh``: gmsh chord-scaled N20, skin mid, the width_m yaml; identity printed and stored):

* **CLT of the mesh** (plane cut z = const through the shell elements, as ``l3xm_t16_ei_diag.section_ei``): EA, the principal EI about the elastic centre (flap = the smaller
  value), the elastic-centre position, the principal-axis angle, the mass per length (areal mass of the laminate x cut length) and the mass-centre position.  No FE solve.
* **SONATA 6x6** at its 40 stations (T10c 21 + T16 19, own-adhesive variant): EA = K33, principal EI of the Schur block of the bending rows, GJ = K66, mass = M11, the elastic centre
  from the K33-bending coupling, the mass centre from M, the shear centre from the shear-twist coupling, the principal-axis angle.
* **BD deck** 6x6 (21 stations): the same quantities, linearly interpolated at the SONATA stations.
* **Shell S-1** (FE, the extraction of ``l3xm_shell_s1.compute_s1`` with the axial response kept): EI flap / edge (tangent frame, load case), mass per length, GJ (static torsion,
  box fit), EA from the axial response and from the CLT, at the 49 shell stations, against SONATA (linear interpolation of the 40 stations, what BeamDyn does) and the deck.

Frames, units and signs are checked, not assumed: the offsets of the mesh (centroid minus the yaml reference axis, mesh frame: x chord, y flap) are compared with those of the 6x6 by
trying every signed permutation of the 6x6 components and a rotation by +-twist (yaml, degrees) and keeping the best (``frame_match``); the principal-axis angle of the CLT section is
compared with SONATA's plus +-twist (``angle_match``).  A convention that fits at every station with a residual far below the offset is the frame of the files; one that fits nowhere is reported.

Writes ``<out-dir>/result.json`` (raw arrays) and ``table.md``.  Nothing runs at import.
"""

from __future__ import annotations

import argparse
import itertools
import json
import os
import time
from pathlib import Path

import l3xm_blade as B
import numpy as np

BANDS = ((0.0, 0.1), (0.1, 0.2), (0.2, 0.5), (0.5, 0.85), (0.85, 1.0))  #: span bands (fractions of the blade length), as T13 / T16


# ------------------------------------------------------------------------------------------------ pure functions
def schur_bending(K):
    """The 2x2 bending block of a 6x6 ``K`` (rows / columns 3, 4) with the axial-bending coupling removed (Schur complement of K33)."""
    K = np.asarray(K, float)
    k = K[2, 3:5]
    return K[3:5, 3:5] - np.outer(k, k) / K[2, 2]


def props_6x6(K, M):
    """Section quantities of one 6x6 pair (BeamDyn convention: 1, 2 shear, 3 axial, 4 about axis 1, 5 about axis 2, 6 torsion)."""
    K, M = np.asarray(K, float), np.asarray(M, float)
    w, v = np.linalg.eigh(schur_bending(K))
    lo = v[:, 0]  # curvature vector (kappa1, kappa2) of the flap (smaller) principal bending
    ea = K[2, 2]
    return {
        "ea": ea, "ei_flap": float(w[0]), "ei_edge": float(w[1]), "gj": K[5, 5], "mass": M[0, 0],
        "k44": K[3, 3], "k55": K[4, 4],
        "d_elastic": np.array([K[2, 4], K[2, 3]]) / ea,  # (K35, K34) / K33; frame fixed by ``frame_match``
        "d_mass": np.array([M[1, 5], M[0, 5]]) / M[0, 0],  # (M26, M16) / m
        "d_shear": np.array([K[1, 5] / K[1, 1], K[0, 5] / K[0, 0]]),  # (K26 / K22, K16 / K11)
        "angle_flap_deg": float(np.degrees(np.arctan2(lo[1], lo[0])) % 180.0),
    }


def clt_section(polys, a11, rho_areal, zc):
    """CLT / mass of the plane z = zc: dict with EA, EI (flap = smaller principal), the elastic centre, the principal-axis angle of the *thickness* direction (the smaller eigenvector of
    the second-moment tensor, degrees mod 180, mesh frame), the mass per length and the mass-centre position (mesh x, y)."""
    from l3xm_t16_ei_diag import cut_segments, section_moments

    zlo = np.array([p[:, 2].min() for p in polys])
    zhi = np.array([p[:, 2].max() for p in polys])
    k = np.nonzero((zlo <= zc) & (zc < zhi))[0]
    sel = [polys[i] for i in k]
    w, mid, vec = cut_segments(sel, np.asarray(a11, float)[k], zc)
    ea, c, (lo, hi) = section_moments(w, mid, vec)
    d = mid - c
    inertia = (w[:, None, None] * d[:, :, None] * d[:, None, :]).sum(axis=0) + ((w / 12.0)[:, None, None] * vec[:, :, None] * vec[:, None, :]).sum(axis=0)
    _vals, vecs = np.linalg.eigh(inertia)
    t = vecs[:, 0]
    wm, midm, _vecm = cut_segments(sel, np.asarray(rho_areal, float)[k], zc)
    m = float(wm.sum())
    cm = (wm[:, None] * midm).sum(axis=0) / m
    return {"ea": ea, "ei_flap": lo, "ei_edge": hi, "elastic_centre": c, "angle_thickness_deg": float(np.degrees(np.arctan2(t[1], t[0])) % 180.0), "mass": m, "mass_centre": cm}


def signed_perms():
    """The 8 signed permutation matrices of the plane (the frame choices of an unknown 2D convention)."""
    out = []
    for perm in ((0, 1), (1, 0)):
        for s in itertools.product((1.0, -1.0), repeat=2):
            m = np.zeros((2, 2))
            m[0, perm[0]], m[1, perm[1]] = s
            out.append(m)
    return out


def rot(deg):
    c, s = np.cos(np.radians(deg)), np.sin(np.radians(deg))
    return np.array([[c, -s], [s, c]])


def frame_match(v_mesh, d_6x6, twist_deg, min_norm=0.04):
    """Which (twist sign, signed permutation) maps the 6x6 offset vectors ``d_6x6`` (n, 2) onto the mesh offset vectors ``v_mesh`` (n, 2): ``v_mesh = R(sign twist) P d_6x6``.
    Stations with both norms below ``min_norm`` [m] are skipped.  Returns the list of candidates sorted by the RMS residual [m]."""
    keep = (np.linalg.norm(v_mesh, axis=1) > min_norm) | (np.linalg.norm(d_6x6, axis=1) > min_norm)
    out = []
    for s in (1.0, -1.0):
        for pi, P in enumerate(signed_perms()):
            res = np.array([np.linalg.norm(v - rot(s * t) @ P @ d) for v, d, t in zip(v_mesh[keep], d_6x6[keep], twist_deg[keep], strict=True)])
            out.append({"twist_sign": s, "perm_index": pi, "perm": P.astype(int).tolist(), "rms_m": float(np.sqrt((res**2).mean())), "max_m": float(res.max()), "n": int(keep.sum())})
    return sorted(out, key=lambda r: r["rms_m"])


def angle_match(phi_mesh_deg, alpha_6x6_deg, twist_deg, ratio, min_ratio=1.1):
    """Residual of ``phi_mesh = alpha_6x6 + offset + sign x twist`` (degrees mod 180) for sign = +-1 and offset in {0, 90}; stations with a principal-value ratio below ``min_ratio`` are skipped
    (the angle of a near-isotropic section is undefined).  Returns candidates sorted by the RMS of the wrapped residual."""
    keep = np.asarray(ratio) > min_ratio
    out = []
    for s in (1.0, -1.0):
        for off in (0.0, 90.0):
            r = (np.asarray(phi_mesh_deg)[keep] - np.asarray(alpha_6x6_deg)[keep] - off - s * np.asarray(twist_deg)[keep] + 90.0) % 180.0 - 90.0
            out.append({"twist_sign": s, "offset_deg": off, "rms_deg": float(np.sqrt((r**2).mean())), "max_deg": float(np.abs(r).max()), "n": int(keep.sum()), "mean_deg": float(r.mean())})
    return sorted(out, key=lambda r: r["rms_deg"])


def band_stats(frac, ratio, bands=BANDS):
    """(n, arithmetic mean, geometric mean, min, max) of the finite positive ``ratio`` per band (last closed)."""
    frac, ratio = np.asarray(frac, float), np.asarray(ratio, float)
    out = []
    for k, (lo, hi) in enumerate(bands):
        m = (frac >= lo) & ((frac < hi) if k < len(bands) - 1 else (frac <= hi))
        v = ratio[m]
        v = v[np.isfinite(v) & (v > 0)]
        out.append(None if not v.size else {"n": int(v.size), "mean": float(v.mean()), "geomean": float(np.exp(np.log(v).mean())), "min": float(v.min()), "max": float(v.max())})
    return out


def areal_mass(layup, mats):
    """Mass per area [kg/m^2] of one laminate: sum of density x thickness of its layers."""
    return float(sum(mats[name]["density"] * float(h) for name, h, _ang in layup))


def mesh_arrays(mesh):
    """``(polys, a11eff, rho_areal)`` of every element (NaN where the element has no section)."""
    from run_s1_sectional import laminate_a11_eff

    nd = mesh.numad_mesh_data
    mats = {m["name"]: m for m in nd["materials"]}
    secs = {s["elementSet"]: s for s in nd["sections"]}
    e2s = {}
    for name, es in mesh.element_sets.items():
        for e in es.elements:
            e2s.setdefault(e.id, name)
    a11 = {n: laminate_a11_eff(secs[n]["layup"], mats) for n in set(e2s.values()) if n in secs}
    rho = {n: areal_mass(secs[n]["layup"], mats) for n in set(e2s.values()) if n in secs}
    idx = mesh.node_id_to_index
    x = np.asarray(mesh.coords_array, float)
    polys = [x[[idx[n] for n in e.node_ids]] for e in mesh.elements]
    return polys, np.array([a11.get(e2s.get(e.id), np.nan) for e in mesh.elements]), np.array([rho.get(e2s.get(e.id), np.nan) for e in mesh.elements])


def load_6x6_stations(dirs, length):
    """``(eta, K (n,6,6), M (n,6,6))`` of every single-station ``eta_*/*_BeamDyn_Blade.dat`` under ``dirs`` (first directory wins on a repeated eta), sorted."""
    from l3xm_t2_run import parse_blade

    seen = {}
    for d in dirs:
        for f in sorted(Path(d).glob("eta_*/*_BeamDyn_Blade.dat")):
            eta = round(float(f.parent.name[4:]), 6)
            if eta in seen:
                continue
            st, k, m = parse_blade(f)
            seen[eta] = (k[0], m[0])
    etas = sorted(seen)
    return np.array(etas), np.array([seen[e][0] for e in etas]), np.array([seen[e][1] for e in etas])


def interp_6x6(eta_src, K, M, eta):
    """Linear interpolation of K and M entry by entry at ``eta`` (what BeamDyn does between stations); held constant outside."""
    flat = lambda A: A.reshape(len(A), 36)  # noqa: E731
    k = np.array([np.interp(eta, eta_src, flat(K)[:, j]) for j in range(36)]).T.reshape(-1, 6, 6)
    m = np.array([np.interp(eta, eta_src, flat(M)[:, j]) for j in range(36)]).T.reshape(-1, 6, 6)
    return k, m


def yaml_axes(yaml_file):
    """``(eta -> twist deg, eta -> reference x (flap prebend), eta -> y)`` interpolators of the windIO yaml (twist in degrees, as the reader: windio.py np.deg2rad)."""
    import yaml

    b = yaml.safe_load(Path(yaml_file).read_text())["components"]["blade"]
    tw = b["outer_shape"]["twist"]
    ra = b["reference_axis"]
    f = lambda d: (lambda e: np.interp(e, d["grid"], d["values"]))  # noqa: E731
    return f(tw), f(ra["x"]), f(ra["y"]), f(ra["z"])


# ------------------------------------------------------------------------------------------------ FE side
def shell_s1_full(run):
    """The channels of ``l3xm_shell_s1.compute_s1`` with the FE axial response kept: ``(ident, dict)``.  Same calls, same arguments (the equality with the T13 stored EI / mass is asserted by the caller)."""
    from beam_reference import load_beamdyn_blade, load_beamdyn_load_case
    from l3xm_t3_common import build_mesh
    from tests.support.v2_sectional import V2SectionalExtractor, bay_centres_v2, ea_gj_from_static_response_v2, ring_ids_for_v2_mesh

    blade = run.blade
    bd = load_beamdyn_blade(blade.bd_blade, blade_length=blade.blade_length_m)
    lc = load_beamdyn_load_case(blade.bd_blade, blade_length=blade.blade_length_m)
    mesh, props, ident = build_mesh(run)
    ring = ring_ids_for_v2_mesh(mesh)
    ext = V2SectionalExtractor(mesh, props, ring_ids=ring)
    stations = bay_centres_v2(blade.yaml)
    sec = ext.extract(stations=stations)
    z_static, ei_flap, ei_edge = ext.ei_from_static_response(props, frame="tangent", stations=stations)
    z_eg, ea_resp, gj_static, ea_clt = ea_gj_from_static_response_v2(mesh, props, numad_data=mesh.numad_mesh_data, stations=stations, ring_ids=ring, fit_nodes="box")
    interp = np.interp
    return mesh, ident, {
        "z": z_static, "ei_flap": ei_flap, "ei_edge": ei_edge, "z_mass": sec.z, "mass": sec.mass_dens, "z_eg": z_eg, "gj": gj_static, "ea_clt_s1": ea_clt, "ea_resp": ea_resp,
        "deck_ei_flap_lc": interp(z_static, lc.z, lc.ei_flap_moment), "deck_ei_edge_lc": interp(z_static, lc.z, lc.ei_edge_moment),
        "deck_ei_flap_ec": interp(z_static, bd.z, bd.ei_flap_ec), "deck_ei_edge_ec": interp(z_static, bd.z, bd.ei_edge_ec)}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--sonata-dirs", nargs="+", default=["logs/l3xm/iea34/t16/sonata/base", "logs/l3xm/iea34/sonata/base"])
    ap.add_argument("--render-only", action="store_true", help="re-render table.md from the stored result.json (no mesh, no solve)")
    a = ap.parse_args(argv)
    if a.render_only:
        out = Path(a.out_dir)
        (out / "table.md").write_text(table_md(json.loads((out / "result.json").read_text())))
        print((out / "table.md").read_text())
        return
    run = B.Run.from_args(a)
    blade = run.blade
    t0 = time.time()
    from l3xm_t2_run import parse_blade

    mesh, ident, s1 = shell_s1_full(run)
    print(ident, flush=True)
    length = blade.blade_length_m
    old = json.loads((run.dir("ei_sonata") / "result.json").read_text())
    for key, mine in (("shell", s1["ei_flap"]),):  # the stored T13 shell EI must be this extraction (same mesh, same calls)
        d = np.max(np.abs(np.asarray(old["ei"][key]["flap"]) - mine) / np.abs(mine))
        assert d < 1e-6, f"shell flap EI differs from the stored T13 values by {d:.2e}"
    repo = B.REPO
    eta_s, Ks, Ms = load_6x6_stations([repo / d for d in a.sonata_dirs], length)
    eta_d, Kd, Md = parse_blade(blade.bd_blade)
    twist_f, xref_f, yref_f, _zref_f = yaml_axes(blade.yaml)
    polys, a11, rho = mesh_arrays(mesh)
    z_end = 0.9995 * length

    # ---- station table at the SONATA stations: CLT vs SONATA vs deck (no interpolation of SONATA)
    rows = []
    kd, md = interp_6x6(eta_d, Kd, Md, eta_s)
    for i, e in enumerate(eta_s):
        z = float(e * length)
        c = clt_section(polys, a11, rho, float(np.clip(z, 1e-3, z_end)))
        son, dk = props_6x6(Ks[i], Ms[i]), props_6x6(kd[i], md[i])
        ref = np.array([yref_f(e), xref_f(e)])  # mesh (x, y) of the reference axis: mesh x = yaml y, mesh y = yaml x
        rows.append({"eta": float(e), "z": z, "twist_deg": float(twist_f(e)), "clt": {k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in c.items()},
                     "v_elastic_mesh": (c["elastic_centre"] - ref).tolist(), "v_mass_mesh": (c["mass_centre"] - ref).tolist(),
                     "son": {k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in son.items()}, "deck": {k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in dk.items()}})
    tw = np.array([r["twist_deg"] for r in rows])
    ve = np.array([r["v_elastic_mesh"] for r in rows])
    vm = np.array([r["v_mass_mesh"] for r in rows])
    de = np.array([r["son"]["d_elastic"] for r in rows])
    dm = np.array([r["son"]["d_mass"] for r in rows])
    ds = np.array([r["son"]["d_shear"] for r in rows])
    fm = {"elastic": frame_match(ve, de, tw)[:4], "mass": frame_match(vm, dm, tw)[:4], "shear_vs_elastic_mesh_frame": frame_match(ve, ds, tw)[:2]}
    best = fm["elastic"][0]
    P = np.array(best["perm"], float)
    # the same convention applied to the mass centre (the check of the convention is that it fits a quantity it was not chosen on)
    mass_resid = np.array([np.linalg.norm(v - rot(best["twist_sign"] * t) @ P @ d) for v, d, t in zip(vm, dm, tw, strict=True)])
    ratio = np.array([r["son"]["ei_edge"] / r["son"]["ei_flap"] for r in rows])
    am = angle_match([r["clt"]["angle_thickness_deg"] for r in rows], [r["son"]["angle_flap_deg"] for r in rows], tw, ratio)

    # ---- shell S-1 at the shell stations against SONATA (linear in the 40 stations) and the deck
    z = np.asarray(s1["z"], float)
    eta = z / length
    ks, ms = interp_6x6(eta_s, Ks, Ms, eta)
    kdd, mdd = interp_6x6(eta_d, Kd, Md, eta)
    ps = [props_6x6(k, m) for k, m in zip(ks, ms, strict=True)]
    pd = [props_6x6(k, m) for k, m in zip(kdd, mdd, strict=True)]
    zg = np.asarray(s1["z_eg"], float)
    ksg, msg = interp_6x6(eta_s, Ks, Ms, zg / length)
    kdg, mdg = interp_6x6(eta_d, Kd, Md, zg / length)
    pg_s = [props_6x6(k, m) for k, m in zip(ksg, msg, strict=True)]
    pg_d = [props_6x6(k, m) for k, m in zip(kdg, mdg, strict=True)]
    zm = np.asarray(s1["z_mass"], float)
    ksm, msm = interp_6x6(eta_s, Ks, Ms, zm / length)
    kdm, mdm = interp_6x6(eta_d, Kd, Md, zm / length)
    sh = {
        "z": z.tolist(), "z_eg": zg.tolist(), "z_mass": zm.tolist(),
        "shell": {k: np.asarray(s1[k], float).tolist() for k in ("ei_flap", "ei_edge", "mass", "gj", "ea_clt_s1", "ea_resp")},
        "son_at_shell_z": {"ei_flap_ec": [p["ei_flap"] for p in ps], "ei_edge_ec": [p["ei_edge"] for p in ps], "mass": [m[0, 0] for m in msm], "gj": [p["gj"] for p in pg_s], "ea": [p["ea"] for p in pg_s]},
        "deck_at_shell_z": {"ei_flap_ec": [p["ei_flap"] for p in pd], "ei_edge_ec": [p["ei_edge"] for p in pd], "mass": [m[0, 0] for m in mdm], "gj": [p["gj"] for p in pg_d], "ea": [p["ea"] for p in pg_d]},
        "deck_lc": {"ei_flap": np.asarray(s1["deck_ei_flap_lc"], float).tolist(), "ei_edge": np.asarray(s1["deck_ei_edge_lc"], float).tolist()},
    }
    res = {"blade": blade.key, "chord_divisions": run.n, "mesh": ident, "jobid": os.environ.get("SLURM_JOB_ID"), "blade_length_m": length, "sonata_dirs": a.sonata_dirs, "n_sonata": int(len(eta_s)),
           "rows": rows, "frame_match": fm, "mass_centre_residual_rms_m": float(np.sqrt((mass_resid**2).mean())), "mass_centre_residual_max_m": float(mass_resid.max()),
           "angle_match": am, "shell_s1": sh, "elapsed_s": time.time() - t0}
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "result.json").write_text(json.dumps(res, indent=1) + "\n")
    (out / "table.md").write_text(table_md(res))
    print((out / "table.md").read_text())


# ------------------------------------------------------------------------------------------------ report
def _g(rows, f):
    return np.array([f(r) for r in rows], float)


def table_md(res):
    rows, L = res["rows"], []
    w = L.append
    length = res["blade_length_m"]
    frac = _g(rows, lambda r: r["eta"])
    w(f"# T19 (S15 q1) {res['blade']} N{res['chord_divisions']}: section properties of the mesh against SONATA and the deck")
    w("")
    w(f"mesh: {res['mesh']}")
    w(f"SONATA: {res['n_sonata']} stations ({res['sonata_dirs']}); deck: 21 stations (linear interpolation at the SONATA stations); frames in `frame_match` / `angle_match`.")
    w("")
    w("## frame and sign check")
    w("")
    w("| quantity | best candidate (twist sign, signed permutation) | RMS m | max m | n | next candidate RMS m |")
    w("|---|---|---|---|---|---|")
    for k in ("elastic", "mass", "shear_vs_elastic_mesh_frame"):
        c = res["frame_match"][k]
        w(f"| {k} | {c[0]['twist_sign']:+.0f}, {c[0]['perm']} | {c[0]['rms_m']:.4f} | {c[0]['max_m']:.4f} | {c[0]['n']} | {c[1]['rms_m']:.4f} |")
    w(f"| mass centre with the elastic-centre convention | same | {res['mass_centre_residual_rms_m']:.4f} | {res['mass_centre_residual_max_m']:.4f} | | |")
    w("")
    w("principal-axis angle (thickness direction of the CLT section, mesh frame) against SONATA's flap axis angle, residual of `phi - alpha - offset - sign x twist` (deg, mod 180):")
    w("")
    w("| twist sign | offset deg | RMS deg | max deg | mean deg | n |")
    w("|---|---|---|---|---|---|")
    for c in res["angle_match"]:
        w(f"| {c['twist_sign']:+.0f} | {c['offset_deg']:.0f} | {c['rms_deg']:.2f} | {c['max_deg']:.2f} | {c['mean_deg']:+.2f} | {c['n']} |")
    w("")
    w("## CLT of the mesh / SONATA at the SONATA stations (geometric band mean [min-max]) and SONATA / deck")
    w("")
    names = (("mass", "mass/length"), ("ea", "EA"), ("ei_flap", "EI flap"), ("ei_edge", "EI edge"))
    w("| band | n | " + " | ".join(f"CLT/SON {n}" for _k, n in names) + " | " + " | ".join(f"SON/deck {n}" for _k, n in names) + " | SON/deck GJ |")
    w("|---|---|" + "---|" * (2 * len(names) + 1))
    cols = {}
    for k, _n in names:
        cols[f"c_{k}"] = band_stats(frac, _g(rows, lambda r, k=k: r["clt"][k] / r["son"][k]))
        cols[f"d_{k}"] = band_stats(frac, _g(rows, lambda r, k=k: r["son"][k] / r["deck"][k]))
    cols["gj"] = band_stats(frac, _g(rows, lambda r: r["son"]["gj"] / r["deck"]["gj"]))
    f = lambda s: "-" if s is None else f"{s['geomean']:.3f} [{s['min']:.2f}-{s['max']:.2f}]"  # noqa: E731
    for i, (lo, hi) in enumerate(BANDS):
        n = cols["c_mass"][i]["n"] if cols["c_mass"][i] else 0
        w(f"| {lo:g}-{hi:g} | {n} | " + " | ".join(f(cols[f"c_{k}"][i]) for k, _n in names) + " | " + " | ".join(f(cols[f"d_{k}"][i]) for k, _n in names) + f" | {f(cols['gj'][i])} |")
    w("")
    w("## per SONATA station: offsets (m, magnitude from the reference axis) and angles")
    w("")
    w("| z m | twist deg | CLT/SON EA | CLT/SON EIf | CLT/SON EIe | CLT/SON mass | |elastic| CLT | |elastic| SON | |elastic| deck | |mass| CLT | |mass| SON | |mass| deck | |shear| SON | |shear| deck |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for r in rows:
        n = lambda v: float(np.linalg.norm(v))  # noqa: E731
        w(f"| {r['z']:.2f} | {r['twist_deg']:.2f} | {r['clt']['ea'] / r['son']['ea']:.3f} | {r['clt']['ei_flap'] / r['son']['ei_flap']:.3f} | {r['clt']['ei_edge'] / r['son']['ei_edge']:.3f} | "
          f"{r['clt']['mass'] / r['son']['mass']:.3f} | {n(r['v_elastic_mesh']):.3f} | {n(r['son']['d_elastic']):.3f} | {n(r['deck']['d_elastic']):.3f} | {n(r['v_mass_mesh']):.3f} | "
          f"{n(r['son']['d_mass']):.3f} | {n(r['deck']['d_mass']):.3f} | {n(r['son']['d_shear']):.3f} | {n(r['deck']['d_shear']):.3f} |")
    s = res["shell_s1"]
    z, zg, zm = np.array(s["z"]), np.array(s["z_eg"]), np.array(s["z_mass"])
    w("")
    w("## shell S-1 (FE extraction) / SONATA (linear in the 40 stations) and / deck at the shell stations (geometric band mean [min-max])")
    w("")
    w("| band | n | EI flap sh/SON | EI edge sh/SON | mass sh/SON | EA(resp) sh/SON | EA(CLT S-1) sh/SON | GJ sh/SON | EI flap sh/deck | EI edge sh/deck | mass sh/deck | GJ sh/deck |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|")
    A = lambda d, k: np.asarray(d[k], float)  # noqa: E731
    stat = {
        "ff": (z, A(s["shell"], "ei_flap") / A(s["son_at_shell_z"], "ei_flap_ec")), "fe": (z, A(s["shell"], "ei_edge") / A(s["son_at_shell_z"], "ei_edge_ec")),
        "m": (zm, A(s["shell"], "mass") / A(s["son_at_shell_z"], "mass")), "ea": (zg, A(s["shell"], "ea_resp") / A(s["son_at_shell_z"], "ea")),
        "eac": (zg, A(s["shell"], "ea_clt_s1") / A(s["son_at_shell_z"], "ea")), "gj": (zg, A(s["shell"], "gj") / A(s["son_at_shell_z"], "gj")),
        "ffd": (z, A(s["shell"], "ei_flap") / A(s["deck_at_shell_z"], "ei_flap_ec")), "fed": (z, A(s["shell"], "ei_edge") / A(s["deck_at_shell_z"], "ei_edge_ec")),
        "md": (zm, A(s["shell"], "mass") / A(s["deck_at_shell_z"], "mass")), "gjd": (zg, A(s["shell"], "gj") / A(s["deck_at_shell_z"], "gj"))}
    bs = {k: band_stats(zz / length, rr) for k, (zz, rr) in stat.items()}
    for i, (lo, hi) in enumerate(BANDS):
        n = bs["ff"][i]["n"] if bs["ff"][i] else 0
        w(f"| {lo:g}-{hi:g} | {n} | " + " | ".join(f(bs[k][i]) for k in ("ff", "fe", "m", "ea", "eac", "gj", "ffd", "fed", "md", "gjd")) + " |")
    w("")
    w("## per shell station (EI: z of the EI stations; mass, EA, GJ at their own z)")
    w("")
    w("| z m | EIf sh/SON | EIe sh/SON | z mass | mass sh/SON | z EA/GJ | EA(resp) sh/SON | GJ sh/SON |")
    w("|---|---|---|---|---|---|---|---|")
    for i in range(len(z)):
        w(f"| {z[i]:.2f} | {stat['ff'][1][i]:.3f} | {stat['fe'][1][i]:.3f} | {zm[i]:.2f} | {stat['m'][1][i]:.3f} | {zg[i]:.2f} | {stat['ea'][1][i]:.3f} | {stat['gj'][1][i]:.3f} |")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    main()
