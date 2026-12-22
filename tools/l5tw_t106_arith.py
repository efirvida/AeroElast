"""L5 two-way T106 stage 1 (login node, stored products only; pre-set ``logs/l5_twoway/t106/README.md``).

Pure parts (tested in ``tools/tests/test_l5tw_t106_arith.py``): ``to_local``, ``strip_moments``, ``predicted_increment``, ``plane_keys``.  The one-off driver ``main``:

* (R) re-reads the stored T105 CalculiX displacement files (levels Z / A / B, twin and tapered) with the thickness-equalised twist read of ``l5tw_t106_core.equalised_twist`` (verifier's
  finding (2) and (3)) and prints the window ratios R, the moment-case ratios and the sequence in the refinement;
* (P) the B predictions of README section 4: the beam statement ``GJ kappa3 = M1 x_sc' + M2 y_sc'`` integrated over the stored production loads (t64) with each locus variant (raw / local
  linear / spline slopes of the 0R table's own shear-centre locus, with the helical term, T99's solid locus, the T105 wall-network torques), at 0.4 .. 0.95 R, beside T105's M4 numbers
  and T102's lever-law value.  Output ``arith.json``.

    IEA15_DECK_DIR=<deck> scripts/aeroenv.sh python tools/l5tw_t106_arith.py [--out logs/l5_twoway/t106]
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t105_core as C5  # noqa: E402
import l5tw_t106_core as C  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
L_BLADE, HUB, R_ROTOR = 117.0, 3.97, 120.97
RADII = (0.4, 0.5, 0.6, 0.7, 0.8, 0.95)


# ---------------------------------------------------------------------------------------------------------------- pure parts
def to_local(v, twist_deg) -> np.ndarray:
    """Components of the in-plane vectors ``v`` (n, 2) in the local section frame, rotated by ``-twist`` from the blade frame (T102: the vector at angle 0 sits at the local angle +twist)."""
    v, a = np.asarray(v, float), np.radians(np.asarray(twist_deg, float))
    return np.column_stack([np.cos(a) * v[:, 0] - np.sin(a) * v[:, 1], np.sin(a) * v[:, 0] + np.cos(a) * v[:, 1]])


def strip_moments(z_grid, z_strips, F, Cpl):
    """Bending resultants ``(M1, M2)`` at ``z_grid`` of the strips outboard of each point: ``M(s) = sum_j [(z_j - s) z_hat x F_j + C_j]``, ``z x F = (-F_y, F_x, 0)`` (BeamDyn axes)."""
    zg, zs = np.asarray(z_grid, float), np.asarray(z_strips, float)
    F, Cpl = np.asarray(F, float), np.asarray(Cpl, float)
    M1, M2 = np.zeros(len(zg)), np.zeros(len(zg))
    for i, s in enumerate(zg):
        m = zs > s
        lev = zs[m] - s
        M1[i] = np.sum(-lev * F[m, 1] + Cpl[m, 0])
        M2[i] = np.sum(lev * F[m, 0] + Cpl[m, 1])
    return M1, M2


def predicted_increment(z, M1, M2, xs_p, ys_p, gj, z_s: float) -> float:
    """``deg(int_0^{z_s} (M1 x' + M2 y') / GJ dz)``: the twist the beam statement adds to a section at ``z_s``."""
    z = np.asarray(z, float)
    m = z <= z_s
    zz = np.append(z[m], z_s) if z[m][-1] < z_s else z[m]
    f = np.interp(zz, z, (np.asarray(M1) * np.asarray(xs_p) + np.asarray(M2) * np.asarray(ys_p)) / np.asarray(gj))
    return float(np.degrees(np.trapezoid(f, zz)))


def plane_keys(level: str, i2, j2) -> np.ndarray:
    """Through-thickness line of every node of a solid section plane (doubled-lattice indices): flange nodes by their x line, vertical-wall nodes by their y line (T105 mesh)."""
    import l5tw_t105_solid as S

    xs, ys, _keep = S.box_grid(level)
    n_le, n_te, n_fl = C5.LEVELS[level]["solid"]
    n_yi = len(ys) - 1 - 2 * n_fl
    i2, j2 = np.asarray(i2), np.asarray(j2)
    key = np.where(j2 <= 2 * n_fl, i2, np.where(j2 >= 2 * (n_fl + n_yi), 10000 + i2, np.where(i2 <= 2 * n_le, 20000 + j2, 30000 + j2)))
    return key.astype(int)


# ---------------------------------------------------------------------------------------------------------------- the driver
def reread_m2(out: dict) -> None:
    import l5tw_t105_report as R5
    import l5tw_t105_solid as S

    scratch = Path(os.environ["SCRATCH"]) / "l5_twoway/t105"
    docs = {}
    for lv in ("Z", "A", "B"):
        for cs in ("taper", "twin"):
            frd = scratch / f"solid_{lv}_{cs}/box.frd"
            m = S.build(lv, cs == "taper")
            U = S.read_frd(frd, 5)
            idx = m["lattice_idx"]
            n_z = len(m["z_rows"]) - 1
            names = [f"F{p:+.2f}" for p in C5.P_POS] + ["M", "T"]
            w = {nm: [] for nm in names}
            for j in range(n_z + 1):
                nodes = np.flatnonzero(idx[:, 2] == 2 * j)
                keys = plane_keys(lv, idx[nodes, 0], idx[nodes, 1])
                for nm, Uc in zip(names, U, strict=True):
                    w[nm].append(C.equalised_twist(m["nodes"][nodes], Uc[nodes + 1], keys))
            docs[(lv, cs)] = {"z": m["z_rows"].tolist(), "w": {k: list(map(float, v)) for k, v in w.items()}, "force": C5.FORCE, "moment": C5.MOMENT}
    sec = C5.section_theory()
    pred = C5.window_predictions(sec["c_sc0"], sec["GJ0"])
    res = {}
    for lv in ("Z", "A", "B"):
        wt, w0 = R5.windows_of(docs[(lv, "taper")]), R5.windows_of(docs[(lv, "twin")])
        p_tw = float(np.mean([w0[k]["p0"] for k in "abc"]))
        res[lv] = {"R": [wt[k]["p0"] / p_tw for k in "abc"], "dphiM_over_M4": [wt[k]["dphiM"] / pred[k]["dphiM_m4"] for k in "abc"], "p0_twin_mean": p_tw,
                   "p0_taper": [wt[k]["p0"] for k in "abc"], "slope_twin_over_bredt": float(np.mean([w0[k]["slope"] for k in "abc"]) / (3.0 / sec["GJ0"])), "dphiM_twin": [w0[k]["dphiM"] for k in "abc"]}
    out["M2_equalised_read"] = res


def production_predictions(out: dict) -> None:
    import l5_oneway_bd_parity as bp
    import l5tw_t14_core as K14
    import l5tw_t5d_core as C5d
    import l5tw_t97_shear_centre as SC
    import twist_p1 as tp

    _h, eta, K, _M = K14.parse_blade((REPO / "logs/l5_twoway/t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat").read_text())
    zst = eta * L_BLADE
    xs_st = np.array([-SC.shear_centre_from_6x6(k)[1] for k in K])
    ys_st = np.array([SC.shear_centre_from_6x6(k)[0] for k in K])
    gj_st = np.array([1.0 / np.linalg.inv(k)[5, 5] for k in K])
    kp = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())
    mz = np.load(REPO / "logs/l5_twoway/t64/long/means.npz")
    Xb = C5d.to_blade_frame_points(mz["X"], -4.0, (0.0, 0.0, -HUB))
    fb = C5d.to_blade_frame_vectors(mz["F"], -4.0)
    _rows, F_all, M_all, z_all = bp.bin_rows(Xb, fb, kp[:, :3])
    MB = tp.MESH_TO_BD
    F_bd, C_bd = F_all @ MB.T, M_all @ MB.T
    zq = np.linspace(0.0, 0.95 * R_ROTOR - HUB, 1901)
    M1g, M2g = strip_moments(zq, z_all, F_bd, C_bd)
    tw = np.interp(zq, kp[:, 2], kp[:, 3])
    Ml = to_local(np.column_stack([M1g, M2g]), tw)
    gj = np.interp(zq, zst, gj_st)
    half = 0.15 * L_BLADE
    slopes = {
        "B2a_central": (C.locus_slope(zst, xs_st, "central"), C.locus_slope(zst, ys_st, "central")),
        "B2b_local_linear": (C.locus_slope(zst, xs_st, "local_linear", half_window=half), C.locus_slope(zst, ys_st, "local_linear", half_window=half)),
        "B2c_spline": (C.locus_slope(zst, xs_st, "spline"), C.locus_slope(zst, ys_st, "spline")),
    }
    xb, yb = slopes["B2b_local_linear"]
    phi_p = -np.gradient(np.interp(zst, kp[:, 2], kp[:, 3]), zst) * np.pi / 180.0  # frame angle -twist [rad]: d/dz
    he = [C.helical_slopes(xs_st[i], ys_st[i], xb[i], yb[i], phi_p[i]) for i in range(len(zst))]
    slopes["B2h_helical"] = (np.array([h[0] for h in he]), np.array([h[1] for h in he]))
    # T99 solid locus (eta 0.25, 0.40, 0.50, 0.60; T99's h axis = T97's: x = -h): piecewise slopes inside, B2b outside
    eta99 = np.array([0.25, 0.40, 0.50, 0.60])
    c99, h99 = np.array([-0.1403, -0.0803, -0.0709, -0.0816]), np.array([-0.0591, -0.0424, -0.0365, -0.0413])
    sx, sy = xb.copy(), yb.copy()
    for i, e in enumerate(eta):
        if 0.25 <= e <= 0.60:
            k = min(int(np.searchsorted(eta99, e, side="right")) - 1, 2)
            sy[i] = (c99[k + 1] - c99[k]) / ((eta99[k + 1] - eta99[k]) * L_BLADE)
            sx[i] = -(h99[k + 1] - h99[k]) / ((eta99[k + 1] - eta99[k]) * L_BLADE)
    slopes["B3_T99_locus"] = (sx, sy)
    blade = json.loads((REPO / "logs/l5_twoway/t105/blade.json").read_text())
    st = blade["variants"]["d0.01"]["stations"]
    ez = np.array([t["eta"] * L_BLADE for t in st])
    slopes["Btau_T105_networks"] = (np.interp(zst, ez, [-t["tau_c"] for t in st]), np.interp(zst, ez, [-t["tau_h"] for t in st]))
    res = {}
    for name, (sxx, syy) in slopes.items():
        xs_p, ys_p = np.interp(zq, zst, sxx), np.interp(zq, zst, syy)
        res[name] = {f"{r}": predicted_increment(zq, Ml[:, 0], Ml[:, 1], xs_p, ys_p, gj, r * R_ROTOR - HUB) for r in RADII}
        res[name]["slopes_stations"] = {"eta": eta.tolist(), "x": np.asarray(sxx).tolist(), "y": np.asarray(syy).tolist()}
    out["B_predictions_deg_aero_only"] = res
    out["locus_stations"] = {"eta": eta.tolist(), "x_sc": xs_st.tolist(), "y_sc": ys_st.tolist(), "gj_eff": gj_st.tolist()}
    out["moments_at_0.6R_MNm"] = {"M1": float(np.interp(0.6 * R_ROTOR - HUB, zq, M1g) / 1e6), "M2": float(np.interp(0.6 * R_ROTOR - HUB, zq, M2g) / 1e6)}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=REPO / "logs/l5_twoway/t106")
    ap.add_argument("--skip-reread", action="store_true")
    a = ap.parse_args(argv)
    out: dict = {}
    if not a.skip_reread:
        reread_m2(out)
    production_predictions(out)
    (a.out / "arith.json").write_text(json.dumps(out, indent=1, default=float) + "\n")
    if "M2_equalised_read" in out:
        for lv, r in out["M2_equalised_read"].items():
            print("M2 equalised", lv, "R", [round(x, 3) for x in r["R"]], "dphiM/M4", [round(x, 3) for x in r["dphiM_over_M4"]], "slope twin/Bredt", round(r["slope_twin_over_bredt"], 3))
    for k, v in out["B_predictions_deg_aero_only"].items():
        print(k, {r: round(x, 3) for r, x in v.items() if r != "slopes_stations"})
    return 0


if __name__ == "__main__":
    sys.exit(main())
