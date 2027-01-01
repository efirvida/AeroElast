"""T66 / S43: closed-form (decoupled Euler-Bernoulli bending + St-Venant torsion) tip response of the production load rows, per property set.

Input: the nodal production load ``npz`` (``X``, ``f_prod``; optionally ``f_wf``) -> the BeamDyn point-load rows of ``l5_oneway_bd_parity.bin_rows``
(F and M about the BD reference-axis point of each 0.5 m bin, BD frame).  Section resultants from the outboard loads about the
reference axis point at z; flap ``w'' = M_y / EI_flap`` (+x), edge ``v'' = -M_x / EI_edge`` (BD +y, edge = -v), twist ``theta' = M_z / GJ``;
stiffness = the deck load-case stiffness ``1/(K^-1)_ii`` (6x6 deck interpolated linearly in eta, as BeamDyn) times the shell/deck ratio table of
``tools/l7k_bd.py`` (variants deck / full / mid / uni and each property alone).  Shear, bending-torsion coupling, the shear-centre offset
and rotation / centrifugal stiffening are NOT in it: the difference to the BeamDyn ``omega = 0`` run with the same 6x6 is the size of those.
Output also the contribution of each eta band (0.1) to the tip response difference shell(full) - deck: where the stiffness gap acts.

``full6`` (the useful one): the same statics but the FULL 6x6 section compliance ``K^-1`` in the section frames of the deck (key-point twist and
tilt: ``twist_p1.section_frames``), force strains (shear included) and curvatures integrated to small rotations and displacements
(``u_x' = theta_y + gamma_x``, ``u_y' = -theta_x + gamma_y``, ``theta_z' = kappa_z``), i.e. the exact linear solution of the BeamDyn deck for the
rows on the straight, non-rotating blade, with every coupling term (twisted principal axes, shear-centre offset, bending-torsion) kept.
Variants scale K as ``tools/l7k_bd.py`` does (``K' = S K S``).

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l7k_closed.py <loads.npz> <out.json>
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l7k_bd as B  # noqa: E402
import twist_p1 as tp  # noqa: E402

L = 117.0


def deck_properties(kp):
    import l5_oneway_bd_parity as p

    st, K, M = tp.parse_blade(p.DECK_DIR / "IEA-15-240-RWT_BeamDyn_blade.dat")
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))])
    z = np.interp(st * arc[-1], arc, kp[:, 2])
    Ki = np.linalg.inv(K)
    return z, {"flap": 1 / Ki[:, 4, 4], "edge": 1 / Ki[:, 3, 3], "gj": 1 / Ki[:, 5, 5]}


def resultants(rows, kp, zg):
    """Outboard force and moment (about the reference-axis point at each grid z) per grid point, BD frame: arrays (n, 3), (n, 3)."""
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))])
    zj = np.interp(rows[:, 0] * arc[-1], arc, kp[:, 2])
    pj = np.column_stack([np.interp(zj, kp[:, 2], kp[:, a]) for a in range(3)])
    pg = np.column_stack([np.interp(zg, kp[:, 2], kp[:, a]) for a in range(3)])
    V = np.zeros((len(zg), 3))
    M = np.zeros((len(zg), 3))
    for i, z in enumerate(zg):
        m = zj >= z
        V[i] = rows[m, 1:4].sum(0)
        M[i] = (np.cross(pj[m] - pg[i], rows[m, 1:4]) + rows[m, 4:7]).sum(0)
    return V, M


def tip_response(zg, M, ei_f, ei_e, gj):
    """Tip flap, edge, twist [m, m, deg] and the per-grid integrands (for the band split)."""
    dz = np.diff(zg)
    kf, ke, tw = M[:, 1] / ei_f, -M[:, 0] / ei_e, M[:, 2] / gj  # curvature, curvature, twist rate

    def tip_defl(curv):  # w(L) = int (L - z) curv dz  (clamped at z = 0)
        g = (L - zg) * curv
        return g, float(np.sum(0.5 * (g[1:] + g[:-1]) * dz))

    gf, flap = tip_defl(kf)
    ge, v = tip_defl(ke)
    gt = tw
    twist = float(np.sum(0.5 * (gt[1:] + gt[:-1]) * dz))
    return (flap, -v, float(np.rad2deg(twist))), (gf, -ge, np.rad2deg(gt))


def full6(kp, rows, kind, props, band=None, nsub=64):
    """(tip flap, tip edge, tip twist deg, profile) of the linear cantilever with the full 6x6 deck compliance, K scaled as l7k_bd does.

    ``band`` = (lo, hi) in eta restricts the K scaling to that band (to split the stiffness effect per band)."""
    import l5_oneway_bd_parity as p

    blade = p.DECK_DIR / "IEA-15-240-RWT_BeamDyn_blade.dat"
    deck = tp.Deck(kp, blade, -tp.twist_deg_of(  # BeamDyn changes the sign of the twist when it reads the file
        (p.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text()))
    eta, arc, K, R = deck.dense(nsub)
    z = np.interp(eta * deck.length, deck.arc_kp, kp[:, 2])
    K = K.copy()
    if kind:
        rt = B.property_ratios(kind)
        for i in range(len(eta)):
            if band is not None and not (band[0] <= eta[i] <= band[1]):
                continue
            s = np.ones(6)
            for pr in props:
                s[B.IDX[pr]] = np.sqrt(B.ratio_at(rt[pr], z[i]))
            K[i] = K[i] * np.outer(s, s)
    # statics about the reference-axis point of each grid z (BD frame), outboard loads
    V, M = resultants(rows, kp, z)
    s_loc = np.concatenate([np.einsum("nji,nj->ni", R, V), np.einsum("nji,nj->ni", R, M)], axis=1)
    e_loc = np.linalg.solve(K, s_loc[..., None])[..., 0]
    gam = np.einsum("nij,nj->ni", R, e_loc[:, :3])
    kap = np.einsum("nij,nj->ni", R, e_loc[:, 3:])
    cum = lambda y: tp.cumtrapz(y, arc)  # noqa: E731
    th = np.column_stack([cum(kap[:, a]) for a in range(3)])
    ux = cum(th[:, 1] + gam[:, 0])
    uy = cum(-th[:, 0] + gam[:, 1])
    return float(ux[-1]), float(-uy[-1]), float(np.rad2deg(th[-1, 2])), {"z": z.tolist(), "twist_deg": np.rad2deg(th[:, 2]).tolist(), "flap": ux.tolist(), "edge": (-uy).tolist()}


def main():
    loads, out_path = Path(sys.argv[1]), Path(sys.argv[2])
    import l5_oneway_bd_parity as p

    z = np.load(loads)
    kp = tp.read_keypoints((p.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    zd, deck = deck_properties(kp)
    zg = np.linspace(0.0, L, 2341)
    out = {"loads": str(loads), "grid_dz_m": float(zg[1] - zg[0]), "sets": {}}
    for key in [k for k in ("f_prod", "f_wf") if k in z.files]:
        rows, *_ = p.bin_rows(z["X"], z[key], kp)
        V, M = resultants(rows, kp, zg)
        # the same moment through the nodal loads directly (static identity of the bin_rows mapping), about the BD root point
        Xm, f = z["X"], z[key]
        r0 = p.ref_axis_mesh(kp, 0.0)[0]
        M_nodal_root = np.cross(Xm - r0, f).sum(0)  # mesh frame (x edge, y flap, z span)
        M_rows_root = M[0] @ tp.MESH_TO_BD  # BD -> mesh: v_mesh = v_bd @ MESH_TO_BD
        rec = {"root_moment_rows_mesh_Nm": M_rows_root.tolist(), "root_moment_nodal_mesh_Nm": M_nodal_root.tolist(),
               "root_force_rows_mesh_N": (V[0] @ tp.MESH_TO_BD).tolist(), "root_force_nodal_N": f.sum(0).tolist(), "variants": {}}
        base = None
        for vn, kind, props in (("deck", None, ()), ("full", "full", ("flap", "edge", "gj")), ("mid", "mid", ("flap", "edge", "gj")), ("uni", "uni", ("flap", "edge", "gj")),
                                ("gj_full", "full", ("gj",)), ("edge_full", "full", ("edge",)), ("flap_full", "full", ("flap",))):
            ei = {k: np.interp(zg, zd, deck[k]) for k in deck}
            if kind:
                rt = B.property_ratios(kind)
                for pr in props:
                    ei[pr] = ei[pr] * B.ratio_at(rt[pr], zg)
            tip, integ = tip_response(zg, M, ei["flap"], ei["edge"], ei["gj"])
            rec["variants"][vn] = {"tip_flap_m": tip[0], "tip_edge_m": tip[1], "tip_twist_deg": tip[2]}
            if vn == "deck":
                base = integ
            if vn == "full":
                bands = []
                for lo in np.arange(0.0, 1.0, 0.1):
                    sel = (zg >= lo * L) & (zg <= (lo + 0.1) * L)
                    dzz = np.diff(zg[sel])
                    bands.append({"eta": [round(float(lo), 1), round(float(lo + 0.1), 1)],
                                  **{n: float(np.sum(0.5 * ((integ[i] - base[i])[sel][1:] + (integ[i] - base[i])[sel][:-1]) * dzz)) for i, n in enumerate(("flap_m", "edge_m", "twist_deg"))}})
                rec["band_contribution_full_minus_deck"] = bands
        rec["full6"] = {}
        for vn, kind, props in (("deck", None, ()), ("full", "full", ("ea", "edge", "flap", "gj")), ("mid", "mid", ("ea", "edge", "flap", "gj")),
                                ("uni", "uni", ("ea", "edge", "flap", "gj")), ("gj_full", "full", ("gj",)), ("edge_full", "full", ("edge",)),
                                ("flap_full", "full", ("flap",)), ("ea_full", "full", ("ea",))):
            fl, ed, tw, prof = full6(kp, rows, kind, props)
            rec["full6"][vn] = {"tip_flap_m": fl, "tip_edge_m": ed, "tip_twist_deg": tw}
            if vn in ("deck", "full"):
                rec["full6"][vn]["profile"] = prof
        d0 = rec["full6"]["deck"]
        bands = []
        for lo in np.arange(0.0, 1.0, 0.1):
            fl, ed, tw, _ = full6(kp, rows, "full", ("ea", "edge", "flap", "gj"), band=(lo, lo + 0.1))
            bands.append({"eta": [round(float(lo), 1), round(float(lo + 0.1), 1)], "flap_m": fl - d0["tip_flap_m"], "edge_m": ed - d0["tip_edge_m"], "twist_deg": tw - d0["tip_twist_deg"]})
        rec["full6_band_contribution_full_minus_deck"] = bands
        out["sets"][key] = rec
        print(f"== {key}: root moment rows vs nodal (mesh frame) {np.round(M_rows_root / 1e6, 5).tolist()} vs {np.round(M_nodal_root / 1e6, 5).tolist()} MN m")
        for vn, v in rec["variants"].items():
            print(f"   {vn:10s} flap {v['tip_flap_m']:8.4f} edge {v['tip_edge_m']:8.4f} twist {v['tip_twist_deg']:8.4f}")
        for vn, v in rec["full6"].items():
            print(f"   full6 {vn:10s} flap {v['tip_flap_m']:8.4f} edge {v['tip_edge_m']:8.4f} twist {v['tip_twist_deg']:8.4f}")
        print("   full6 bands (full - deck): " + " | ".join(f"{b['eta'][0]:.1f}-{b['eta'][1]:.1f} f{b['flap_m']:+.3f} e{b['edge_m']:+.3f} t{b['twist_deg']:+.3f}" for b in rec["full6_band_contribution_full_minus_deck"]))
        print("   bands (full - deck): " + " | ".join(f"{b['eta'][0]:.1f}-{b['eta'][1]:.1f} f{b['flap_m']:+.3f} e{b['edge_m']:+.3f} t{b['twist_deg']:+.3f}" for b in rec["band_contribution_full_minus_deck"]))
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
