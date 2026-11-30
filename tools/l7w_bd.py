"""T80 / S54 (iv): BeamDyn under the S-7 tip torque, on the official deck 6x6 and on the SONATA 6x6 (the L117 BD(SONATA)), as second beam references.

Harness: ``tools/l7n_bd.py`` (T70 BeamDyn harness of ``tools/l7l_bd.py`` / ``l7c_cone_beamdyn.py``: order 32, trapezoid refine 32, GlbRotBladeT0 True, deck 26 stations, SONATA 2026 + ANBA4 on the
repo yaml at ``logs/l3v2/p7n71/sonata``, station 0.55 interpolated) imported unmodified; ``write_case`` / ``run_batch`` run the cases, this module only builds the load and reads the answer.

Load: the S-7 torque, the vector M n with n the TIP-RING normal of ``tests/validation/blade/v2/test_v2_iea15mw_s7_torsion.py`` (``_tip_ring_normal``, mesh frame), M = 1000 N.m, as ONE tip
moment row [eta = 1, 0 0 0, Mx My Mz] in the BD blade frame (BD x = mesh y = flap, BD y = -mesh x = edge, z = span; ``l7l_bd.unit_rows``), omega 0, central difference over +-M (removes any
gravity / pre-load part).  Reading: the BD nodal rotation vector (Wiener-Milenkovic -> rotation vector, mapped to the mesh frame) projected on the shell's own ring-centroid tangent at the
shell ring z (the quantity ``ring_twists_deg`` reads), plus the BD tip flap / edge displacement.  Variants: ``deck`` (official K), ``son_full`` (SONATA full 6x6, M deck), ``son_K``, ``son_diag``
(deck K scaled to SONATA EA / EI / GJ diagonals; couplings and shear as the deck), ``son_noSC`` (SONATA K, k16 = k26 = 0).

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD V2_BLADE_CHORD_DIVISIONS=20 python -u tools/l7w_bd.py --work <dir> --out <json> [--ntasks N]
"""
from __future__ import annotations

import argparse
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

import l7l_bd as L  # noqa: E402
import l7n_bd as N  # noqa: E402  (installs its write_case with the SONATA variants into l7l_bd)
import twist_p1 as tp  # noqa: E402


def wm_to_rotvec(c):
    """Rotation vector (rad) of Wiener-Milenkovic vectors ``c`` (n, 3): phi = 4 atan(|c| / 4) along c."""
    c = np.atleast_2d(np.asarray(c, float))
    nrm = np.linalg.norm(c, axis=1)
    phi = 4.0 * np.arctan(nrm / 4.0)
    out = np.zeros_like(c)
    ok = nrm > 0
    out[ok] = c[ok] * (phi[ok] / nrm[ok])[:, None]
    return out


def bd_to_mesh(v):
    """BD blade frame (x flap, y -edge, z span) -> mesh frame (x edge, y flap, z span): x_m = -y_bd, y_m = x_bd."""
    v = np.asarray(v, float)
    return np.stack([-v[..., 1], v[..., 0], v[..., 2]], axis=-1)


def mesh_to_bd(v):
    v = np.asarray(v, float)
    return np.stack([v[..., 1], -v[..., 0], v[..., 2]], axis=-1)


def one_d_references(zs, tang, normal, moment):
    """The 1-D twist integral M int (n.t) dz / GJ (the S-7 reference construction, ``l7w_decompose.theta_from_gj_deg``) on the 26 deck stations for three 6x6 sources: the official deck, SONATA
    with its own TE adhesive and SONATA on the yaml as written (no adhesive), each with the raw K66 and with the pure-torque compliance 1/(K^-1)[5,5]."""
    from l7w_decompose import theta_from_gj_deg

    st, kd, _md = tp.parse_blade(N.p.DECK_DIR / "IEA-15-240-RWT_BeamDyn_blade.dat")
    srcs = {"deck": kd, "sonata": N.load_sonata(st)[0], "noadh": N.load_sonata(st, N.NOADH_DIR)[0]}
    z_st = np.asarray(st, float) * 117.0
    out = {}
    for nm, K in srcs.items():
        g66 = K[:, 5, 5]
        glc = 1.0 / np.linalg.inv(K)[:, 5, 5]
        for kind, g in (("K66", g66), ("lc", glc)):
            out[f"{nm}_{kind}"] = {"theta_about_tangent_deg": theta_from_gj_deg(moment, zs, tang, normal, z_st, g, z_cut=111.2).tolist(), "gj_gnm2": (g / 1e9).tolist()}
    out["z_deck_stations"] = z_st.tolist()
    return out


def read_case(case, disc):
    names, data = tp.read_out(Path(case) / "bd_driver.out")
    row = data[0]  # quasi-static initialisation row (l7l_bd.parse_case convention)
    col = {h: i for i, h in enumerate(names)}
    n_out = sum(1 for h in names if h.startswith("N") and h.endswith("_TDxr"))
    td, rd = tp.node_fields(names, row, n_out)
    st = tp.parse_blade(Path(case) / "IEA-15-240-RWT_BeamDyn_blade.dat")[0]
    eta = L.trapezoid_eta(disc["refine"], st)
    if len(eta) != n_out:
        raise RuntimeError(f"{len(eta)} quadrature points expected vs {n_out} written")
    tip = np.array([row[col["TipTDxr"]], row[col["TipTDyr"]], row[col["TipTDzr"]]]) if "TipTDzr" in col else np.array([row[col["TipTDxr"]], row[col["TipTDyr"]], np.nan])
    return {"z": L.z_of_eta(eta), "td": td, "rot": wm_to_rotvec(rd), "tip_td": tip}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--ntasks", type=int, default=8)
    ap.add_argument("--variants", nargs="+", default=["deck", "deck_noSC", "deck_sonSC", "son_full", "son_diag", "son_noSC", "son_deckSC", "noadh_full"], choices=N.VARIANTS)
    ap.add_argument("--quadrature", type=int, default=2)
    ap.add_argument("--order", type=int, default=32)
    ap.add_argument("--refine", type=int, default=32)
    ap.add_argument("--moment", type=float, default=1000.0)
    a = ap.parse_args()
    t0 = time.time()
    stamp = lambda msg: print(f"[{time.time() - t0:6.0f}s] {msg}", flush=True)  # noqa: E731
    logging.getLogger().setLevel(logging.ERROR)
    import aeroelast
    from tests.support.production_rings import production_stations
    from tests.support.v2_blade import build_v2_blade, mesh_identity
    from tests.validation.blade.v2 import test_v2_iea15mw_s7_torsion as s7

    stamp(f"aeroelast.__file__ = {aeroelast.__file__}  SLURM_JOB_ID={os.environ.get('SLURM_JOB_ID')}")
    mesh, _props = build_v2_blade(s7.ELEMENT_SIZE, skin_reference=s7.SKIN_REFERENCE)
    ident = mesh_identity(mesh)
    stamp(ident)
    coords = np.asarray(mesh.coords_array, float)
    idx_of = mesh.node_id_to_index
    tip = np.asarray(sorted(idx_of[nid] for nid in mesh.get_node_set("TipNodes").nodes), dtype=np.intp)
    root = np.asarray(sorted(idx_of[nid] for nid in mesh.get_node_set("RootNodes").nodes), dtype=np.intp)
    normal = s7._tip_ring_normal(coords, tip, coords[tip].mean(axis=0) - coords[root].mean(axis=0))
    stations, rings = production_stations(mesh)
    zs = np.array(sorted(stations))
    cen = np.array([coords[np.asarray(rings[s])].mean(axis=0) for s in sorted(stations)])
    tang = np.gradient(cen, axis=0)
    tang /= np.linalg.norm(tang, axis=1, keepdims=True)
    m_vec_bd = a.moment * mesh_to_bd(normal)
    stamp(f"tip-ring normal (mesh) {normal.round(6).tolist()} -> BD tip moment vector {m_vec_bd.round(4).tolist()} N.m")

    disc = {"quadrature": a.quadrature, "order_elem": a.order, "refine": a.refine}
    e_tip = L.eta_of_z(117.0)
    specs, keys = [], []
    for vn in a.variants:
        for sgn in (1.0, -1.0):
            row = np.array([[e_tip, 0.0, 0.0, 0.0, *(sgn * m_vec_bd)]])
            name = f"s7_{L.disc_label(disc)}_{vn}_{'p' if sgn > 0 else 'm'}"
            specs.append((name, 0.0, row, 0.0, disc, vn))
            keys.append((vn, sgn))
    stamp(f"{len(specs)} BeamDyn cases, eta_tip {e_tip:.6f}, ntasks {a.ntasks}")
    L.run_batch(a.work, specs, a.ntasks)  # runs + prints its own one-line summaries; we re-read the full fields below
    out = {"mesh": ident, "aeroelast_file": aeroelast.__file__, "jobid": os.environ.get("SLURM_JOB_ID"), "disc": disc, "moment_nm": a.moment,
           "normal_mesh": normal.tolist(), "m_vec_bd": m_vec_bd.tolist(), "sonata_dir": str(N.SONATA_DIR), "variants": {}}
    for vn in a.variants:
        rp = read_case(Path(a.work) / f"s7_{L.disc_label(disc)}_{vn}_p", disc)
        rm = read_case(Path(a.work) / f"s7_{L.disc_label(disc)}_{vn}_m", disc)
        z_qp = rp["z"]
        rot_m = bd_to_mesh(0.5 * (rp["rot"] - rm["rot"]))  # rotation vector in the mesh frame, per +M
        td_m = bd_to_mesh(0.5 * (rp["td"] - rm["td"]))
        nonlin = float(np.linalg.norm(rp["td"] + rm["td"]) / max(np.linalg.norm(rp["td"] - rm["td"]), 1e-30))
        # twist about the shell's own ring tangent at the shell ring z (what ring_twists_deg reads)
        th_t = np.array([np.rad2deg(np.interp(zs, z_qp, rot_m[:, k])) for k in range(3)]).T  # (rings, 3)
        th_about_t = np.einsum("ij,ij->i", th_t, tang)
        th_about_n = np.rad2deg(np.interp(zs, z_qp, rot_m @ normal))
        th_about_z = np.rad2deg(np.interp(zs, z_qp, rot_m[:, 2]))
        edge = np.interp(zs, z_qp, td_m[:, 0])
        flap = np.interp(zs, z_qp, td_m[:, 1])
        out["variants"][vn] = {
            "z_ring": zs.tolist(), "theta_about_tangent_deg": th_about_t.tolist(), "theta_about_normal_deg": th_about_n.tolist(), "theta_about_z_deg": th_about_z.tolist(),
            "edge_m": edge.tolist(), "flap_m": flap.tolist(), "z_qp": z_qp.tolist(), "tip_qp_edge_m": float(td_m[-1, 0]), "tip_qp_flap_m": float(td_m[-1, 1]),
            "tip_qp_twist_about_tangent_deg": float(np.rad2deg(rot_m[-1] @ tang[-1])), "nonlinearity_td": nonlin,
        }
        stamp(f"{vn}: tip edge {td_m[-1, 0]:+.4e} flap {td_m[-1, 1]:+.4e} m; twist about tangent at z={zs[-1]:.1f}: {th_about_t[-1]:+.5f} deg (about z {th_about_z[-1]:+.5f}); nonlinearity {nonlin:.2e}")
    out["tang_ring"] = tang.tolist()
    out["oneD"] = one_d_references(zs, tang, normal, a.moment)
    for k, v in out["oneD"].items():
        if not isinstance(v, dict):
            continue
        stamp(f"1-D integral {k}: theta about tangent at the last ring {v['theta_about_tangent_deg'][-1]:+.5f} deg")
    out["elapsed_s"] = time.time() - t0
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out) + "\n")
    stamp(f"written {a.out}")


if __name__ == "__main__":
    main()
