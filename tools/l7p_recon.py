"""T72 / S48: unit-tip-load recon of the twist-rate responses D_F, D_E (L117 definitions) from a SECTION compliance (6x6 of the deck / SONATA, or the rows measured on the CalculiX solid).

Frame (mesh): x edge, y flap, z span.  Reference axis tangent t = (0, sin a, cos a), a = atan(dr0y/dz) (prebend), local axes e = x, b = (0, cos a, -sin a), t.  Local loads/strains order
[Fe, Fb, Ft, Me, Mb, Mt] (BeamDyn frame [Fx' Fy' Fz Mx' My' Mz] = [Fb, -Fe, Ft, Mb, -Me, Mt]: ``MESH_TO_BD`` of ``tools/twist_p1.py``).
A unit tip load F at (r0t, z_tip) is transported to the section reference point C(z) (M = r x F, r = tip point - C), resolved on (e, b, t); the section compliance rows give
    kappa_t (twist rate about t), kappa_b (curvature about b);    two reads of the section rotation rate about the GLOBAL z axis (what the shell ring read measures):
    kz  = kappa_t cos a - kappa_b sin a        (``zrot``: rotation about z of the z = const ring)        kt = kappa_t  (``tang``: twist about the reference-axis tangent)
D_F = -k(flap force)/k(torque), D_E = k(edge force)/k(torque).  ``x_sc, y_sc`` are the pure shear-centre coordinates (twist rate of a shear force alone vanishes there).

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l7p_recon.py validate        # deck / SONATA 6x6 recon vs the BeamDyn responses of T71 (axis_rows.json)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import twist_p1 as tp  # noqa: E402

R_BLADE = 117.0
DECK = REPO / "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat"
KP = REPO / "tests/IEA15MW/reference"
P_LOC2BD = np.array([[0, 1, 0, 0, 0, 0], [-1, 0, 0, 0, 0, 0], [0, 0, 1, 0, 0, 0], [0, 0, 0, 0, 1, 0], [0, 0, 0, -1, 0, 0], [0, 0, 0, 0, 0, 1]], float)  # u_BD = P u_loc


def _keypoints():
    import l5_oneway_bd_parity as bp

    kp = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    return bp.ref_axis_mesh, kp


def ref_axis(z):
    f, kp = _keypoints()
    return f(kp, z)[0]


def alpha_at(z, h=1.0):
    f, kp = _keypoints()
    y1, y2 = f(kp, z - h)[0][1], f(kp, z + h)[0][1]
    return float(np.arctan2(y2 - y1, 2 * h))


def recon(St, Sb, C, z, z_tip, r0t, alpha):
    """St, Sb: compliance rows (kappa_t, kappa_b) over [Fe, Fb, Ft, Me, Mb, Mt] about the reference point C=(cx, cy) of the section at z."""
    St, Sb = np.asarray(St, float), np.asarray(Sb, float)
    ca, sa = np.cos(alpha), np.sin(alpha)
    r = np.array([r0t[0] - C[0], r0t[1] - C[1], z_tip - z])

    def loc(F, M):
        F, M = np.asarray(F, float), np.asarray(M, float)
        return np.array([F[0], F[1] * ca - F[2] * sa, F[1] * sa + F[2] * ca, M[0], M[1] * ca - M[2] * sa, M[1] * sa + M[2] * ca])

    def kap(load):
        kt, kb = float(St @ load), float(Sb @ load)
        return kt, kb, kt * ca - kb * sa

    flap = loc([0, 1, 0], np.cross(r, [0, 1, 0]))
    edge = loc([1, 0, 0], np.cross(r, [1, 0, 0]))
    tors = loc([0, 0, 0], [0, 0, 1])
    kF, kE, kM = kap(flap), kap(edge), kap(tors)

    def parts(load, kmz):
        sh = ca * (St[0] * load[0] + St[5] * load[5])
        cp = ca * (St[1] * load[1] + St[2] * load[2] + St[3] * load[3] + St[4] * load[4])
        cv = -sa * float(Sb @ load)
        return {"shear_torque": sh / kmz, "coupling": cp / kmz, "curv": cv / kmz}

    return {"x_sc": float(C[0] - St[1] / St[5]), "y_sc": float(C[1] + St[0] / St[5]), "GJ_eff": float(1.0 / St[5]), "GJ_resp_zrot": float(1.0 / kM[2]), "alpha": float(alpha),
            "D_F": float(-kF[2] / kM[2]), "D_E": float(kE[2] / kM[2]), "D_F_tang": float(-kF[0] / kM[0]), "D_E_tang": float(kE[0] / kM[0]),
            "D_E_parts": parts(edge, kM[2]), "D_F_parts": {k: -v for k, v in parts(flap, kM[2]).items()}}


def rows_from_K(K6):
    """Local-frame compliance rows (St, Sb) from a BeamDyn-frame 6x6 stiffness."""
    S = np.linalg.inv(K6)
    return S[5] @ P_LOC2BD, S[3] @ P_LOC2BD


def interp_K(eta_tab, K, z):
    e = z / R_BLADE
    out = np.zeros((6, 6))
    for i in range(6):
        for j in range(6):
            out[i, j] = np.interp(e, eta_tab, K[:, i, j])
    return out


def sets():
    eta, Kd, _ = tp.parse_blade(DECK)
    P = REPO / "logs/l3v2/p7n71/sections"
    out = {"deck": (eta, Kd)}
    for nm, f in (("sonata_own_adhesive", "sonata_yaml.json"), ("sonata_yaml_as_written", "sonata_noadh.json")):
        d = json.loads((P / f).read_text())
        out[nm] = (np.asarray(d["eta"]), np.asarray(d["K"]))
    return out


def recon_set(K, eta, z, z_tip=117.0):
    """Recon of the unit loads applied at span z_tip (force at the reference-axis point of z_tip; the T71 tip loads for z_tip = 117) read at z."""
    r0 = ref_axis(z)
    rt = ref_axis(z_tip)
    St, Sb = rows_from_K(interp_K(eta, K, z))
    return recon(St, Sb, (r0[0], r0[1]), z, z_tip, (float(rt[0]), float(rt[1])), alpha_at(z))


def validate():
    zs = (40, 55, 70, 85, 100)
    bd = json.loads((REPO / "logs/l3v2/p7n71/axis_rows.json").read_text())
    names = {"deck": "BD deck", "sonata_own_adhesive": "BD son_full", "sonata_yaml_as_written": "BD noadh_full"}
    for nm, (eta, K) in sets().items():
        rows = [recon_set(K, eta, z) for z in zs]
        b = np.array(bd[names[nm]])
        print(f"\n== {nm}: recon vs BeamDyn response (T71 axis_rows) at z = {list(zs)}")
        for key, col, lab in (("D_F", 0, "D_F zrot"), ("D_F_tang", 0, "D_F tang"), ("D_E", 2, "D_E zrot"), ("D_E_tang", 2, "D_E tang")):
            v = np.array([r[key] for r in rows])
            print(f"  {lab:9s} recon " + " ".join(f"{x:+8.3f}" for x in v) + "   BD " + " ".join(f"{x:+8.3f}" for x in b[:, col]) + "   recon-BD " + " ".join(f"{x:+8.3f}" for x in v - b[:, col]))
        print("  GJ_eff 1/S_TT " + " ".join(f"{r['GJ_eff']:.3e}" for r in rows) + "  | BD 1/phi_M' " + " ".join(f"{x:.3e}" for x in b[:, 1]) + "  | recon zrot " + " ".join(f"{r['GJ_resp_zrot']:.3e}" for r in rows))
        print("  x_sc " + " ".join(f"{r['x_sc']:+.3f}" for r in rows) + "  y_sc " + " ".join(f"{r['y_sc']:+.3f}" for r in rows))
        print("  D_E parts (shear-torque, coupling, curvature) " + " | ".join("%+.2f %+.2f %+.2f" % tuple(r["D_E_parts"].values()) for r in rows))


if __name__ == "__main__":
    if sys.argv[1] == "validate":
        validate()
