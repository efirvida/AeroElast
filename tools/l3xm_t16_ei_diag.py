"""T16 (odd/tasks/l3-cross-model-multiblade.md, S13 a): where does the shell flap EI of IEA-3.4 N20 lose 0.25-0.63 against BD+SONATA in 0.85-1 L?

    scripts/aeroenv.sh python tools/l3xm_t16_ei_diag.py [--blade iea34 --chord-divisions 20] --out-dir logs/l3xm/iea34/t16/ei

Four independent pieces, all on the mesh of ``l3xm_t3_common.build_mesh`` (identity printed) and the shell EI already stored by T13
(``logs/l3xm/<blade>/N<N>/ei_sonata/result.json``: ``l3xm_shell_s1.compute_s1``, tangent-frame |M| / kappa, local quadratic fit of the rigid section rotation over
+-2 median station spacings):

1. **CLT section stiffness of the mesh** (``section_ei``): the plane z = const cuts the shell elements; each cut segment carries the laminate's axial stiffness
   ``laminate_a11_eff`` (``tools/run_s1_sectional.py``, hoop stress free) times its length, at its mid-surface position; EA, centroid and the principal values
   of the second-moment tensor (smaller = flap, larger = edge) follow.  No FE solve, no extraction: it is what the mesh's geometry and layup say a beam section
   would carry (own-thickness terms ``A11 t^2 / 12`` and the tilt of the skin against the cut plane neglected).
2. **SONATA at the exact stations**: ``load_sonata_stations`` reads every single-station BeamDyn blade file under the given directories (T10c: 21 stations, eta step
   0.05; T16: extra stations) and returns the principal elastic-centre EI of ``beam_reference.load_beamdyn_blade`` (the T13 definition); ``ratio`` against the CLT
   section at the same z needs no interpolation.
3. **Extraction bias** (``synthetic_extraction``): the S-1 extraction applied to a *perfect* Euler-Bernoulli beam: theta(z) = int M / EI ds for a given EI profile, then
   ``aeroelast.postprocess.sectional._local_quadratic`` at the shell stations with the window of ``_ei_tangent_frame``; EI_read = M / kappa.  Ratio to the input EI = the
   bias of the method alone.
4. **EB tips** (``eb_tip_fine``): clamped EB tip deflection of the LC2 flap (scaled) load for each EI profile, on one fine grid and one tip (the blade length),
   so the profiles are comparable.

Chain per station (exact identity, ``chain``): shell_extracted / SON_linear = (SON_fine / SON_linear) x (CLT / SON_fine) x (synthetic(CLT) / CLT) x (shell_extracted / synthetic(CLT)),
i.e. reference sampling, section difference, extraction bias, FE response beyond the beam.  Band means are geometric (they multiply exactly) and arithmetic (the T13 reading).
Writes ``<out-dir>/result.json`` and ``table.md``.  Nothing runs at import.
"""

from __future__ import annotations

import argparse
import json
import os
import time
from pathlib import Path

import l3xm_blade as B
import numpy as np

BANDS = ((0.0, 0.1), (0.1, 0.2), (0.2, 0.5), (0.5, 0.85), (0.85, 1.0))  #: span bands (fractions of the blade length), as T13
N_FINE = 400001  #: EB grid points


# ------------------------------------------------------------------------------------------------ pure functions
def cut_segments(polys, weights, zc):
    """Segments of the plane z = zc through the polygons (one per element: ``polys[k]`` is an (n, 3) array of corner nodes): ``(w, mid, vec)`` with ``w`` = weight x segment length,
    ``mid`` the (x, y) of the segment middle and ``vec`` its (x, y) vector (length = the segment length).  Polygons with a NaN weight are skipped; the half-open rule ``z_min <= zc < z_max`` assigns a plane that lies exactly on a ring of vertices to the element above it (every wall counted once); a polygon cut in other than two points is skipped."""
    w, mid, vec = [], [], []
    for p, wk in zip(polys, weights, strict=True):
        if not np.isfinite(wk) or not (p[:, 2].min() <= zc < p[:, 2].max()):
            continue
        hits = [u + (v - u) * (zc - u[2]) / (v[2] - u[2]) for u, v in zip(p, np.roll(p, -1, axis=0), strict=True) if (u[2] <= zc) != (v[2] <= zc)]
        if len(hits) == 2:
            w.append(wk * float(np.linalg.norm(hits[0] - hits[1])))
            mid.append(0.5 * (hits[0] + hits[1])[:2])
            vec.append((hits[1] - hits[0])[:2])
    return np.asarray(w, float), np.asarray(mid, float).reshape(-1, 2), np.asarray(vec, float).reshape(-1, 2)


def section_moments(w, mid, vec):
    """``(EA, centroid, (I_min, I_max))``: sum of w, its weighted (x, y) centroid and the principal values of the second-moment tensor about it, each segment counted as a line of
    constant stiffness per length (``w d d^T + w l^2 / 12 t t^T``: its position and its own extent along itself)."""
    ea = float(w.sum())
    c = (w[:, None] * mid).sum(axis=0) / ea
    d = mid - c
    inertia = (w[:, None, None] * d[:, :, None] * d[:, None, :]).sum(axis=0) + ((w / 12.0)[:, None, None] * vec[:, :, None] * vec[:, None, :]).sum(axis=0)
    lo, hi = np.linalg.eigvalsh(inertia)
    return ea, c, (float(lo), float(hi))


def section_ei(polys, weights, z_cuts):
    """``(n, 3)`` array of (EA, EI_flap = smaller principal value, EI_edge = larger) at each ``z_cuts``."""
    zlo = np.array([p[:, 2].min() for p in polys])
    zhi = np.array([p[:, 2].max() for p in polys])
    out = []
    for zc in z_cuts:
        k = np.nonzero((zlo <= zc) & (zhi > zc))[0]
        w, mid, vec = cut_segments([polys[i] for i in k], np.asarray(weights, float)[k], zc)
        ea, _c, (lo, hi) = section_moments(w, mid, vec)
        out.append((ea, lo, hi))
    return np.asarray(out, float)


def interp_ei(z_eval, z, ei, mode="lin"):
    """EI at ``z_eval`` from stations ``(z, ei)``: ``lin`` linear in EI (what BeamDyn does between 6x6 stations), ``log`` linear in log EI.  Held constant outside ``z``."""
    z, ei = np.asarray(z, float), np.asarray(ei, float)
    if mode == "lin":
        return np.interp(z_eval, z, ei)
    if mode == "log":
        return np.exp(np.interp(z_eval, z, np.log(ei)))
    raise ValueError(f"mode must be lin or log, got {mode!r}")


def eb_tip_fine(z, ei, load, length, mode="lin", n=N_FINE):
    """Clamped EB tip deflection of a tip force ``load``: int_0^L (L - s) M(s) / EI(s) ds, M = load (L - s), EI interpolated from ``(z, ei)`` (``mode``) on ``n`` points."""
    s = np.linspace(0.0, length, n)
    f = load * (length - s) ** 2 / interp_ei(s, z, ei, mode)
    return float(np.trapezoid(f, s))


def eb_theta(z_eval, z, ei, load, z_tip, mode="lin", n=N_FINE):
    """theta(z_eval) = int_0^z load (z_tip - s) / EI(s) ds on a fine grid (the rotation of an EB beam clamped at 0 under a tip force at ``z_tip``)."""
    s = np.linspace(0.0, z_tip, n)
    kap = load * (z_tip - s) / interp_ei(s, z, ei, mode)
    th = np.concatenate([[0.0], np.cumsum(0.5 * (kap[1:] + kap[:-1]) * np.diff(s))])
    return np.interp(z_eval, s, th)


def synthetic_extraction(z_st, z, ei, load, z_tip, mode="lin"):
    """EI that the S-1 tangent-frame extraction would read on a perfect EB beam with the profile ``(z, ei)``: theta at the stations ``z_st`` from ``eb_theta``, kappa from the
    local quadratic fit over +-2 median spacings (``_ei_tangent_frame``, straight axis), M = load (z_tip - z_st)."""
    from aeroelast.postprocess.sectional import _local_quadratic

    z_st = np.asarray(z_st, float)
    half = 2.0 * float(np.median(np.diff(z_st)))
    kappa = _local_quadratic(z_st, eb_theta(z_st, z, ei, load, z_tip, mode), half, True)
    return load * (z_tip - z_st) / kappa


def chain(shell, son_lin, son_fine, clt, syn_clt):
    """Per-station factors with ``shell / son_lin = f_sampling x f_section x f_method x f_response`` (arrays of one length)."""
    shell, son_lin, son_fine, clt, syn_clt = (np.asarray(a, float) for a in (shell, son_lin, son_fine, clt, syn_clt))
    f = {"sampling": son_fine / son_lin, "section": clt / son_fine, "method": syn_clt / clt, "response": shell / syn_clt}
    f["total"] = shell / son_lin
    return f


def band_means(frac, ratio, bands=BANDS):
    """Per band (the last closed) the station count, arithmetic mean and geometric mean of ``ratio`` (finite positive entries only)."""
    frac, ratio = np.asarray(frac, float), np.asarray(ratio, float)
    out = []
    for k, (lo, hi) in enumerate(bands):
        m = (frac >= lo) & ((frac < hi) if k < len(bands) - 1 else (frac <= hi))
        v = ratio[m]
        v = v[np.isfinite(v) & (v > 0)]
        out.append({"band": [lo, hi], "n": int(v.size), "mean": float(v.mean()) if v.size else None, "geomean": float(np.exp(np.log(v).mean())) if v.size else None})
    return out


def load_sonata_stations(dirs, length):
    """``(z, flap, edge)`` (sorted) of every ``eta_*/*_BeamDyn_Blade.dat`` under the directories ``dirs`` (``beam_reference.load_beamdyn_blade``: principal elastic-centre EI).
    A station present in two directories is taken from the first one."""
    from beam_reference import load_beamdyn_blade

    seen = {}
    for d in dirs:
        for f in sorted(Path(d).glob("eta_*/*_BeamDyn_Blade.dat")):
            eta = round(float(f.parent.name[4:]), 6)
            if eta in seen:
                continue
            bd = load_beamdyn_blade(f, blade_length=length)
            seen[eta] = (float(bd.z[0]), float(bd.ei_flap_ec[0]), float(bd.ei_edge_ec[0]), float(bd.ea[0]))
    etas = sorted(seen)
    arr = np.array([seen[e] for e in etas])
    return np.array(etas), arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3]


# ------------------------------------------------------------------------------------------------ mesh side
def mesh_polys_weights(mesh):
    """``(polys, a11)``: corner coordinates of every element and its ``laminate_a11_eff`` (NaN for an element without a section)."""
    from run_s1_sectional import laminate_a11_eff

    nd = mesh.numad_mesh_data
    mats = {m["name"]: m for m in nd["materials"]}
    secs = {s["elementSet"]: s for s in nd["sections"]}
    e2s = {}
    for name, es in mesh.element_sets.items():
        for e in es.elements:
            e2s.setdefault(e.id, name)
    a11 = {n: laminate_a11_eff(secs[n]["layup"], mats) for n in set(e2s.values()) if n in secs}
    idx = mesh.node_id_to_index
    x = np.asarray(mesh.coords_array, float)
    polys = [x[[idx[n] for n in e.node_ids]] for e in mesh.elements]
    return polys, np.array([a11.get(e2s.get(e.id), np.nan) for e in mesh.elements])


def same_mesh_ignoring_key(a, b):
    """True when two ``mesh_identity`` strings agree except for the ``cache=<key>`` token (the cache key moves with the mesher source digest; counts and sizing must still agree)."""
    import re

    strip = lambda t: re.sub(r"cache=[0-9a-f]+", "cache=*", t)  # noqa: E731
    return strip(a) == strip(b)


def last_bay_z(mesh):
    """Mean z of the nodes of the last ring-to-ring bay (the point the extraction measures its moment arm to)."""
    from tests.support.v2_sectional import ring_ids_for_v2_mesh

    ring = ring_ids_for_v2_mesh(mesh)
    x = np.asarray(mesh.coords_array, float)
    return float(x[ring >= ring.max() - 1, 2].mean())


# ------------------------------------------------------------------------------------------------ report
def table_md(res):
    L = []
    w = L.append
    w(f"# T16 (S13 a) {res['blade']} N{res['chord_divisions']}: shell flap EI chain, SONATA/CLT sections, EB tips")
    w("")
    w(f"mesh: {res['mesh']}")
    w(f"SONATA stations: {res['n_sonata_stations']} ({res['sonata_dirs']}); shell EI: {res['shell_source']}")
    w("")
    w("## chain: shell_extracted / SON_linear = sampling x section x method x response (flap), geometric band mean [arithmetic]")
    w("")
    w("| band (z/L) | n | total | sampling | section | method | response |")
    w("|---|---|---|---|---|---|---|")
    for k, band in enumerate(BANDS):
        row = []
        for f in ("total", "sampling", "section", "method", "response"):
            b = res["chain_bands"][f][k]
            row.append("-" if b["mean"] is None else f"{b['geomean']:.3f} [{b['mean']:.3f}]")
        n = res["chain_bands"]["total"][k]["n"]
        w(f"| {band[0]:g}-{band[1]:g} | {n} | " + " | ".join(row) + " |")
    w("")
    w("## EB tips of the LC2 (scaled) load [m], one grid, tip = blade length")
    w("")
    w("| EI profile | EB tip |")
    w("|---|---|")
    for k, v in res["eb_tips_m"].items():
        w(f"| {k} | {v:.3f} |")
    w("")
    w("## per station (flap)")
    w("")
    w("| z m | shell ext | SON lin | SON fine | CLT | syn(CLT) | total | sampling | section | method | response |")
    w("|---|---|---|---|---|---|---|---|---|---|---|")
    for i, z in enumerate(res["z_m"]):
        c = res["chain"]
        w(f"| {z:.2f} | {res['shell'][i]:.3e} | {res['son_lin'][i]:.3e} | {res['son_fine'][i]:.3e} | {res['clt'][i]:.3e} | {res['syn_clt'][i]:.3e} | "
          f"{c['total'][i]:.3f} | {c['sampling'][i]:.3f} | {c['section'][i]:.3f} | {c['method'][i]:.3f} | {c['response'][i]:.3f} |")
    w("")
    w("## SONATA (base) vs CLT at the SONATA stations (no interpolation)")
    w("")
    w("| z m | SON flap | CLT flap | CLT/SON | SON edge | CLT edge | CLT/SON | SON EA | CLT EA | CLT/SON |")
    w("|---|---|---|---|---|---|---|---|---|---|")
    for r in res["sonata_vs_clt"]:
        w(f"| {r['z']:.2f} | {r['son_flap']:.3e} | {r['clt_flap']:.3e} | {r['clt_flap'] / r['son_flap']:.3f} | {r['son_edge']:.3e} | {r['clt_edge']:.3e} | "
          f"{r['clt_edge'] / r['son_edge']:.3f} | {r['son_ea']:.3e} | {r['clt_ea']:.3e} | {r['clt_ea'] / r['son_ea']:.3f} |")
    return "\n".join(L) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--sonata-dirs", nargs="+", default=None, help="SONATA station directories (first wins on a duplicate eta); default: iea34 = the T16 extra stations then the T10c ones, "
                    "other blades = the blade's registered 'adh' sources (the deck stations only, so the 'sampling' factor there compares a log with a linear interpolation of the same stations)")
    a = ap.parse_args(argv)
    run = B.Run.from_args(a)
    blade = run.blade
    t0 = time.time()
    import l3xm_t3_common as C

    mesh, _props, ident = C.build_mesh(run)
    print(ident, flush=True)
    old = json.loads((run.dir("ei_sonata") / "result.json").read_text())
    if not same_mesh_ignoring_key(old["mesh"], ident):
        raise SystemExit(f"mesh identity of ei_sonata/result.json differs:\n  {old['mesh']}\n  {ident}")
    key_note = None if old["mesh"] == ident else f"cache key differs from the stored EI run ({old['mesh'].split('cache=')[1].split()[0]} vs {ident.split('cache=')[1].split()[0]}); node / element / section counts and sizing equal"
    length = blade.blade_length_m
    load = abs(blade.s2_load_specs()["LC2"]["value"][1])
    z = np.asarray(old["z_m"], float)
    shell = np.asarray(old["ei"]["shell"]["flap"], float)
    son_lin = np.asarray(old["ei"]["adh"]["flap"], float)
    repo = B.REPO
    dirs = a.sonata_dirs or (["logs/l3xm/iea34/t16/sonata/base", "logs/l3xm/iea34/sonata/base"] if blade.key == "iea34" else [str(d) for d in blade.require("sonata")["adh"]["sources"]])
    a.sonata_dirs = dirs
    eta, zs, sflap, sedge, sea = load_sonata_stations([repo / d for d in dirs], length)
    polys, a11 = mesh_polys_weights(mesh)
    z_tip_c = last_bay_z(mesh)
    # CLT on a fine z grid (EI profile for the synthetic extraction and the EB tip) and at the stations
    z_end = z_tip_c - 0.005 * length / 63.0
    zf = np.unique(np.concatenate([np.arange(0.05, 0.992 * length, length / 252.0), np.arange(0.992 * length, z_end, length / 3150.0), [z_end], zs[(zs > 0.0) & (zs < z_end)]]))
    clt_f = section_ei(polys, a11, zf)
    clt_s = section_ei(polys, a11, np.clip(zs, 1e-3, z_end))
    clt_at = np.interp(z, zf, clt_f[:, 1])
    son_fine = interp_ei(z, zs, sflap, "log")
    syn = synthetic_extraction(z, zf, clt_f[:, 1], load, z_tip_c, "log")
    f = chain(shell, son_lin, son_fine, clt_at, syn)
    frac = z / length
    res = {"blade": blade.key, "chord_divisions": run.n, "mesh": ident, "jobid": os.environ.get("SLURM_JOB_ID"), "mesh_key_note": key_note, "blade_length_m": length, "load_N": load, "z_tip_centroid_m": z_tip_c,
           "shell_source": str(run.dir("ei_sonata") / "result.json"), "sonata_dirs": a.sonata_dirs, "n_sonata_stations": int(len(zs)),
           "z_m": z.tolist(), "shell": shell.tolist(), "son_lin": son_lin.tolist(), "son_fine": son_fine.tolist(), "clt": clt_at.tolist(), "syn_clt": syn.tolist(),
           "chain": {k: v.tolist() for k, v in f.items()}, "chain_bands": {k: band_means(frac, v) for k, v in f.items()},
           "sonata_vs_clt": [{"eta": float(e), "z": float(zz), "son_flap": float(sf), "clt_flap": float(c[1]), "son_edge": float(se), "clt_edge": float(c[2]), "son_ea": float(ea), "clt_ea": float(c[0])}
                             for e, zz, sf, se, ea, c in zip(eta, zs, sflap, sedge, sea, clt_s, strict=True)]}
    lo_z, lo_ei = np.concatenate([[0.0], zf]), np.concatenate([[clt_f[0, 1]], clt_f[:, 1]])
    res["eb_tips_m"] = {
        "SON all stations, linear EI": eb_tip_fine(zs, sflap, load, length, "lin"),
        "SON all stations, log EI": eb_tip_fine(zs, sflap, load, length, "log"),
        "CLT of the mesh (fine z)": eb_tip_fine(lo_z, lo_ei, load, length, "lin"),
        "shell extracted (T13 stations, held constant beyond the last)": eb_tip_fine(z, shell, load, length, "lin"),
        "SON linear at the shell stations (T13 'adh')": eb_tip_fine(z, son_lin, load, length, "lin"),
        "synthetic extraction of the CLT beam (stations)": eb_tip_fine(z, syn, load, length, "lin")}
    zd, ed = _deck_stations(eta, zs, sflap)
    if len(zd) >= 10:  # the 0.05-eta grid of the BeamDyn deck (IEA-3.4); other blades' SONATA stations are not on it
        res["eb_tips_m"] = {"SON deck stations (eta step 0.05), linear EI": eb_tip_fine(zd, ed, load, length, "lin"), **res["eb_tips_m"]}
    res["elapsed_s"] = time.time() - t0
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "result.json").write_text(json.dumps(res, indent=1) + "\n")
    (out / "table.md").write_text(table_md(res))
    print((out / "table.md").read_text())


def _deck_stations(eta, zs, sflap):
    """Stations of the deck grid (eta a multiple of 0.05)."""
    eta = np.asarray(eta, float)
    m = np.abs(eta / 0.05 - np.round(eta / 0.05)) < 1e-6
    return np.asarray(zs)[m], np.asarray(sflap)[m]


if __name__ == "__main__":
    main()
