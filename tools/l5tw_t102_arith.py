"""L5 two-way T102 stage 1 (pre-set ``logs/l5_twoway/t102/README.md`` section 3): stored-product arithmetic for the three open steps of T100's budget of the linear twist term of W1.

Pure functions first (tested in ``tools/tests/test_l5tw_t102_arith.py``), then a one-off driver ``main`` that reads stored products only (no solve, no BeamDyn run):

* ``tension_profile``, ``slope_per_force``, ``preload_shift``: the mechanism M_N of README section 2(a).  A beam under the tension N whose axis has the bending slope theta_h carries the
  transverse component N theta_h on the line of the axial stress resultant (the elastic centre ``c_EC``), the shear force V = F - N theta_h on the shear centre ``c_sc``, so the zero of the
  twist rate of a tip force F moves from c_sc by ``rho_N (c_EC - c_sc)``, ``rho_N = N theta_h / F``, ``theta_h = F int_0^{z_s} (z_L - s) c_h(s) ds``;
* ``taper_kappa``: the transverse components of the bending stress resultant on inclined walls (README 2(b) iii).  For a unit lever the zero of the twist rate moves by ``-kappa`` with
  ``kappa = sum ea_i (rel_i . a) [ (c_i - c_sc) dh_i/dz - (h_i - h_sc) dc_i/dz ]``, ``a = B^-1 (0, 1)``, ``rel`` the position from the stiffness centroid, ``B = sum ea rel rel^T`` (T100's
  ``kappa``: ``p0 = e0 - kappa lever``);
* ``relabel_chain``: the T100 chain against the 0R TABLE's offset instead of the BeamDyn tip-force run.

Run (login node): ``IEA15_DECK_DIR=<deck> scripts/aeroenv.sh python tools/l5tw_t102_arith.py --out logs/l5_twoway/t102``.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))

OMEGA = 7.56 * 2.0 * np.pi / 60.0
HUB, L_BLADE, R_ROTOR, CONE_DEG = 3.97, 117.0, 120.97, 4.0
K_DEG_PER_M = 3.64  # T100: deg of twist at 0.6 R per metre of shear-centre offset (T96: -0.424 deg for c = -0.116 m)


# ---------------------------------------------------------------------------------------------------------------- pure functions
def tension_profile(z, mu, omega: float, hub: float, cone_deg: float = 0.0) -> np.ndarray:
    """Centrifugal tension ``N(z) = omega^2 int_z^L mu (hub + s) cos^2(cone) ds`` along the blade axis (trapezoid on the grid ``z``, ``N(L) = 0``)."""
    z, mu = np.asarray(z, float), np.asarray(mu, float)
    f = mu * (hub + z) * np.cos(np.radians(cone_deg)) ** 2 * omega**2
    seg = 0.5 * (f[1:] + f[:-1]) * np.diff(z)
    out = np.zeros_like(z)
    out[:-1] = np.cumsum(seg[::-1])[::-1]
    return out


def slope_per_force(z, compliance, z_s: float, z_load: float) -> float:
    """``theta_h / F = int_0^{z_s} (z_load - s) c_h(s) ds`` for a tip force at ``z_load`` (``z_s <= z_load``); ``c_h`` the bending compliance in the force direction."""
    z, c = np.asarray(z, float), np.asarray(compliance, float)
    m = z <= z_s
    zz = np.append(z[m], z_s) if z[m][-1] < z_s else z[m]
    cc = np.interp(zz, z, c)
    return float(np.trapezoid((z_load - zz) * cc, zz))


def slope_profile(z, compliance, z_load: float) -> np.ndarray:
    """``theta_h(z) / F`` at every grid point (cumulative trapezoid of ``(z_load - s) c_h``)."""
    z, c = np.asarray(z, float), np.asarray(compliance, float)
    f = (z_load - z) * c
    out = np.zeros_like(z)
    out[1:] = np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(z))
    return out


def preload_shift(n: float, theta_per_force: float, c_ec: float, c_sc: float) -> float:
    """``rho_N (c_EC - c_sc)`` with ``rho_N = N theta_h / F``: the move of the zero-twist-rate position under tension N."""
    return float(n * theta_per_force * (c_ec - c_sc))


def weighted_segment_mean(z, f, w, z0: float, z1: float) -> float:
    """``int f w dz / int w dz`` over ``[z0, z1]`` (f and w piecewise linear on the grid): the offset a segment's twist is generated about when ``w = 1 / GJ``."""
    g = np.linspace(z0, z1, 2001)
    fg, wg = np.interp(g, z, f), np.interp(g, z, w)
    return float(np.trapezoid(fg * wg, g) / np.trapezoid(wg, g))


def taper_kappa(pos, ea, dpos_dz, c_sc: float, h_sc: float) -> float:
    """T100's ``kappa`` (``p0 = e0 - kappa lever``) of the transverse components of the bending stress resultant on walls whose positions move with ``dpos_dz`` (rows ``(dc/dz, dh/dz)``).

    ``pos`` (n, 2) the wall points ``(c, h)`` from the reference axis, ``ea`` their axial stiffness ``E t ds``; a flap moment M (about the c axis) gives the axial strain ``rel . a`` with
    ``a = B^-1 (0, 1)``; the force on the outboard body is ``-sigma A (dc/dz, dh/dz)`` and the twist rate vanishes where ``F (p - c_sc) + T_ax = 0``.
    """
    pos, ea, d = np.asarray(pos, float), np.asarray(ea, float), np.asarray(dpos_dz, float)
    ec = (ea[:, None] * pos).sum(0) / ea.sum()
    rel = pos - ec
    B = (ea[:, None] * rel).T @ rel
    a = np.linalg.solve(B, np.array([0.0, 1.0]))
    w = ea * (rel @ a)
    t = w * ((pos[:, 0] - c_sc) * d[:, 1] - (pos[:, 1] - h_sc) * d[:, 0])
    return float(t.sum())


def relabel_chain(chain: dict, c_table: float, deg_per_m: float = K_DEG_PER_M) -> dict:
    """T100's offsets (``chain['offsets_m']``-style keys) against the 0R table's own offset ``c_table`` over the same segment.

    ``BD0R_e`` is BeamDyn ROTATING, loaded at z_L = 100 m, scale 1.0: its distance from the table is BeamDyn's own shift (lever, preload, nonlinearity, geometry).  The shell steps are taken
    against the table; ``shell_total_vs_table - bd_own_shift = total`` (the shell K_eff at z_L = 100 m minus BeamDyn's loaded value: T100's total).
    """
    e_bd, prism = chain["BD0R_e"], chain["prism_section_c"]
    k0, k100, keff100 = chain["blade_K_e0_lever0"], chain["blade_K_e_zL100"], chain["blade_Keff_e_zL100"]
    out = {
        "c_table_m": c_table,
        "table_minus_prism_m": c_table - prism,
        "bd_own_shift_m": e_bd - c_table,
        "shell_lever0_vs_table_m": k0 - c_table,
        "shell_bending_m": k100 - k0,
        "shell_preload_m": keff100 - k100,
        "shell_total_vs_table_m": keff100 - c_table,
        "total_m": keff100 - e_bd,
    }
    for k in [k for k in out if k.endswith("_m")]:
        out[k[:-2] + "_deg"] = deg_per_m * out[k]
    return out


# ---------------------------------------------------------------------------------------------------------------- the driver (stored products only)
def jl(p) -> dict:
    return json.loads(Path(p).read_text())


def table_0r(path: Path) -> dict:
    """The 0R table's per-station quantities in T97's conventions (index 0 / 1 shear x / y, y = c, x = -h): c_sc, h_sc, the elastic centre ``K34 / K33``, GJ, EI block, mass per length."""
    import l5tw_t14_core as K14
    import l5tw_t97_shear_centre as SC

    _h, eta, K, M = K14.parse_blade(Path(path).read_text())
    z = np.asarray(eta) * L_BLADE
    c_sc = np.array([SC.shear_centre_from_6x6(k)[0] for k in K])
    h_sc = np.array([SC.shear_centre_from_6x6(k)[1] for k in K])
    ec_c = np.array([k[3, 2] / k[2, 2] for k in K])
    Cb = np.array([np.linalg.inv(k[3:5, 3:5]) for k in K])
    return {"eta": np.asarray(eta), "z": z, "c_sc": c_sc, "h_sc": h_sc, "ec_c": ec_c, "gj": K[:, 5, 5], "Cb": Cb, "mu": np.array([m[0, 0] for m in M]), "ea": K[:, 2, 2]}


def compliance_along(Cb, angle_deg) -> np.ndarray:
    """Bending compliance of the 2x2 block along the direction at ``angle_deg`` in the section's local (x, y) axes: ``c_yy ux^2 + c_xx uy^2 - 2 c_xy ux uy`` (README derivation)."""
    a = np.radians(np.asarray(angle_deg, float))
    ux, uy = np.cos(a), np.sin(a)
    return Cb[:, 1, 1] * ux**2 + Cb[:, 0, 0] * uy**2 - 2.0 * Cb[:, 0, 1] * ux * uy


def eta_of(frac: float) -> float:
    return (frac * R_ROTOR - HUB) / L_BLADE


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=REPO / "logs/l5_twoway/t102")
    ap.add_argument("--skip-taper", action="store_true", help="skip the section integrals of the taper formula (A3)")
    a = ap.parse_args(argv)
    L5 = REPO / "logs/l5_twoway"
    res = jl(L5 / "t100/result.json")
    doc: dict = {"controls": {}}
    seg = (eta_of(0.5), eta_of(0.6))
    zseg = (seg[0] * L_BLADE, seg[1] * L_BLADE)

    # ---- the 0R table
    tb = table_0r(L5 / "t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat")
    z = tb["z"]
    w = 1.0 / tb["gj"]
    c_tab = weighted_segment_mean(z, tb["c_sc"], w, *zseg)
    stored = res["blade"]["K"]["sweeps"]["zL100"]["reads"]["skin"]["segments"]["0.5-0.6"]["c_0R_table_T99"]
    doc["A1"] = {"segment_eta": list(seg), "c_table_GJ_weighted_this_tool": c_tab, "c_0R_table_T99_stored": stored, "c_table_at_stations": {f"{e:.2f}": float(np.interp(e, tb["eta"], tb["c_sc"])) for e in (0.25, 0.4, 0.5, 0.6)}}
    doc["controls"]["C_c_table_vs_T99"] = abs(c_tab - stored)
    chain = res["chain"]["offsets_m"]
    doc["A1"]["relabelled_chain"] = relabel_chain(chain, stored)
    doc["A1"]["relabelled_chain_this_tool_table"] = relabel_chain(chain, c_tab)
    doc["A1"]["claim_C1"] = {"table_minus_prism_abs_m": abs(stored - chain["prism_section_c"]), "limit_m": 0.005, "bd_own_shift_deg": K_DEG_PER_M * (chain["BD0R_e"] - stored)}

    # ---- A2: the preload mechanism against the stored shell shifts
    import l5_oneway_bd_parity as bp
    import twist_p1 as tp

    kp = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())
    twist_of = lambda zz: float(np.interp(zz, kp[:, 2], kp[:, 3]))  # noqa: E731
    n_z = tension_profile(z, tb["mu"], OMEGA, HUB, CONE_DEG)
    doc["controls"]["N_root_N"] = float(n_z[0])
    doc["controls"]["N_root_BeamDyn_RootFzr_stored_up+4"] = 1306240.62
    rows_K = res["blade"]["K"]["lever"]["skin"]["0.5-0.6"]["rows"]
    rows_E = res["blade"]["Keff"]["lever"]["skin"]["0.5-0.6"]["rows"]
    by = lambda rows: {round(r["z_L"]): r["p0"] for r in rows}  # noqa: E731
    pK, pE = by(rows_K), by(rows_E)
    a2 = {}
    for zl in (72, 78, 85, 100):
        ang = np.array([twist_of(zz) - twist_of(float(zl)) for zz in z])
        ch = compliance_along(tb["Cb"], ang)
        th = slope_profile(z, ch, float(zl))
        shift_z = n_z * th * (tb["ec_c"] - tb["c_sc"])
        pred = weighted_segment_mean(z, shift_z, w, *zseg)
        a2[str(zl)] = {"pred_shift_m": pred, "stored_shell_Keff_minus_K_m": pE[zl] - pK[zl] if zl in pK and zl in pE else None,
                       "rho_N_at_zs": float(np.interp(0.5 * sum(zseg), z, n_z * th)), "N_zs": float(np.interp(0.5 * sum(zseg), z, n_z)), "theta_per_F_zs": float(np.interp(0.5 * sum(zseg), z, th))}
    doc["A2"] = {"by_z_L": a2, "ec_minus_sc_at_zs_m": float(np.interp(0.5 * sum(zseg), z, tb["ec_c"] - tb["c_sc"])),
                 "ec_c_at_stations": {f"{e:.2f}": float(np.interp(e, tb["eta"], tb["ec_c"])) for e in (0.25, 0.4, 0.5, 0.6)}}
    ratios = [a2[k]["pred_shift_m"] / a2[k]["stored_shell_Keff_minus_K_m"] for k in a2 if a2[k]["stored_shell_Keff_minus_K_m"]]
    doc["A2"]["pred_over_stored"] = ratios

    # ---- A4: (c) candidates from stored rows
    rows_all = {op: res["blade"][op]["lever"]["skin"]["0.5-0.6"] for op in ("K", "Keff")}
    doc["A4"] = {op: {"e0": v["e0"], "kappa": v["kappa"], "fit_max_residual": v["fit_max_residual"], "rows": [{"z_L": r["z_L"], "lever": r["lever"], "p0": r["p0"], "usable": r["usable"]} for r in v["rows"]]} for op, v in rows_all.items()}
    pr = res["prism"]
    doc["A4"]["prism_c_sc"] = {k: v["c_sc"] for k, v in pr.items() if k.endswith("P_free")}
    etas = np.array([0.4, 0.5, 0.6])
    cs = np.array([pr["e040_n20_P_free"]["c_sc"], pr["e050_n20_P_free"]["c_sc"], pr["e060_n20_P_free"]["c_sc"]])
    gjs = np.array([pr["e040_n20_P_free"]["GJ_torque"], pr["e050_n20_P_free"]["GJ_torque"], pr["e060_n20_P_free"]["GJ_torque"]])
    doc["A4"]["c1_prism_segment_means"] = {"GJ_weighted_np.interp_clamped": float(np.trapezoid(np.interp(np.linspace(*seg, 2001), etas, cs) / np.interp(np.linspace(*seg, 2001), etas, gjs), np.linspace(*seg, 2001)) / np.trapezoid(1.0 / np.interp(np.linspace(*seg, 2001), etas, gjs), np.linspace(*seg, 2001))),
                                           "unweighted_mean_of_0.5_0.6": float(0.5 * (cs[1] + cs[2])), "min": float(cs.min()), "max": float(cs.max())}

    # ---- A5: production-state prediction of BeamDyn(rot) - BeamDyn(static) at 0.6 R (needs the stored means)
    try:
        import l5tw_t5d_core as C5

        out5 = {}
        for tag, path in (("t64", L5 / "t64/long/means.npz"),):
            mz = np.load(path)
            Xb = C5.to_blade_frame_points(mz["X"], -4.0, (0.0, 0.0, -HUB))
            fb = C5.to_blade_frame_vectors(mz["F"], -4.0)
            rows, F_all, M_all, z_all = bp.bin_rows(Xb, fb, kp[:, :3])
            fh = F_all[:, 1]  # mesh +y = flap (BD +x): the h component
            zl = float(z_all[-1])
            m_h = np.array([np.sum(fh[z_all > zz] * (z_all[z_all > zz] - zz)) for zz in z])
            ang = np.array([twist_of(zz) for zz in z])
            ch = compliance_along(tb["Cb"], ang)
            theta = np.zeros_like(z)
            f = m_h * ch
            theta[1:] = np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(z))
            integrand = n_z * theta * (tb["ec_c"] - tb["c_sc"]) / tb["gj"]
            zq = (0.4 * R_ROTOR - HUB, 0.5 * R_ROTOR - HUB, 0.6 * R_ROTOR - HUB, 0.7 * R_ROTOR - HUB)
            cum = np.zeros_like(z)
            cum[1:] = np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(z))
            out5[tag] = {"delta_twist_deg_at_0.4_0.5_0.6_0.7R": [float(np.degrees(np.interp(q, z, cum))) for q in zq], "tip_flap_load_total_N": float(fh.sum()), "last_strip_z": zl,
                         "theta_h_at_0.6R_rad": float(np.interp(zq[2], z, theta)), "N_at_0.6R": float(np.interp(zq[2], z, n_z))}
        doc["A5"] = out5
    except (OSError, KeyError) as exc:  # stored means not reachable: reported, not hidden
        doc["A5"] = {"missing": str(exc)}

    # ---- A3: the taper formula from the yaml's own sections (T97 network)
    if not a.skip_taper:
        doc["A3"] = taper_driver()
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "arith.json").write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({k: doc[k] for k in ("A1", "A2")}, indent=1)[:6000])
    return 0


def taper_driver() -> dict:
    """kappa of the taper mechanism from the yaml's own sections (T97 wall network): (i) ``fd``: a finite difference of the wall positions between eta -+ 0.01 (every effect of the real
    blade's outline, loft and offset); (ii) ``scaling``: T100's ``taper2`` model (wall positions scaled about the reference axis with the chord's and the relative thickness's slopes at eta,
    ``dc/dz = (c'/c) c_i``, ``dh/dz = (c'/c + r'/r) h_i``): the value to compare with the stored prism lever fit ``kappa`` -0.00523 (eta 0.5)."""
    import yaml
    from scipy.interpolate import PchipInterpolator

    import l5tw_t79_section as S
    import l5tw_t79_yaml as Y
    import l5tw_t97_run as R97
    import l5tw_t97_shear_centre as SC
    import l5tw_t100_prism as P100

    blade = Y.load(R97.YAML)
    os_ = yaml.load(P100.SRC_YAML.read_bytes(), Loader=yaml.Loader)["components"]["blade"]["outer_shape"]

    def rel_rate(key, eta):
        f = PchipInterpolator(os_[key]["grid"], os_[key]["values"])
        return float(f.derivative()(eta)) / P100.BLADE_ETA_LENGTH / float(f(eta))

    def net_at(eta):
        st = Y.station(blade, eta, R97.M_PRIMARY, "linear")
        res = S.integrate(st.outline, st.stacks, st.webs)
        net = SC.network_from_section(st.outline, res, st.webs)
        sol = SC.solve(net)
        return {"pos": np.concatenate([b.pos for b in net.branches]), "ea": np.concatenate([b.ea for b in net.branches]), "c_sc": sol.c_sc, "h_sc": sol.h_sc, "chord": st.chord}

    out: dict = {"eta": {}}
    d = 0.01
    for eta in (0.4, 0.45, 0.5, 0.55, 0.6):
        lo, mid, hi = net_at(eta - d), net_at(eta), net_at(eta + d)
        rec = {"c_sc": mid["c_sc"], "h_sc": mid["h_sc"], "chord": mid["chord"]}
        if lo["pos"].shape == mid["pos"].shape == hi["pos"].shape:
            rec["kappa_fd"] = taper_kappa(mid["pos"], mid["ea"], (hi["pos"] - lo["pos"]) / (2.0 * d * L_BLADE), mid["c_sc"], mid["h_sc"])
        else:
            rec["kappa_fd"] = None
            rec["fd_error"] = "network element counts differ between the stations"
        cr, rr = rel_rate("chord", eta), rel_rate("rthick", eta)
        dpos = np.column_stack([cr * mid["pos"][:, 0], (cr + rr) * mid["pos"][:, 1]])
        rec.update({"chord_rel_rate": cr, "rthick_rel_rate": rr, "kappa_scaling": taper_kappa(mid["pos"], mid["ea"], dpos, mid["c_sc"], mid["h_sc"])})
        out["eta"][f"{eta}"] = rec
    return out


if __name__ == "__main__":
    sys.exit(main())
