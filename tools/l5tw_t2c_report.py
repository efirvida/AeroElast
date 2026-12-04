"""L5 two-way T2 cause: tables of the load-channel split from ``tools/l5tw_t2c_run.py`` JSONs (no ``aeroelast`` import).

    python tools/l5tw_t2c_report.py logs/l5_twoway/t2c/run logs/l5_twoway/t2c            # reads t2c_N*.json, writes summary.json, report.md

Definitions fixed before reading the result (shell twist = mesh sense, nose-up positive about +z, deg; BeamDyn phi_z, same sense):

* value at r/R f: the T2 / L7 convention (``l5tw_t2_verdict.twist_at``): the shell strip read interpolated linearly on the strip radius,
  BeamDyn at the z of that radius.  r/R in (0.6, 0.8, 0.95).  BeamDyn ``lin`` = scale 0.01 rescaled, ``nl`` = scale 1 (geometrically
  nonlinear, the L9 reference); the shell is linear about the rated centrifugal state.
* profile: the 47 strips with r/R <= 0.95 (``l5tw_t2_verdict.profile_metrics``): relative L2 of shell - BD, and the rms in deg.
* gap of a channel X: ``D_X = shell_X - BD_lin_X`` (X = full, a, b) and ``D_c = shell_c`` (BeamDyn has no residual); ``D_full = D_a + D_b + D_c``
  exactly (both models linear in the load).  Share of X: ``<D_X, D_full> / <D_full, D_full>`` over the profile strips.
* realisation spread ``S = shell_full(wall-flow) - shell_full(min-norm)``, split per channel the same way.
* read ambiguity: max - min of the four section reads that are exact for a rigid in-plane rotation (production skin-weighted, plain equal-weight
  affine, tangent-def equal-weight, equal-weight rigid per 0.5 m strip) on the same displacement field; the chord LE-TE read is shown apart.
* torsion check (channel b, parked, no centrifugal state): ``phi_cf(z) = int_0^z T/GJ ds`` with T = sum of the strip moments above ``z`` projected
  on the key-point tangent, GJ the blade file BeamDyn ran (deck or SONATA 6x6 ``K[5,5]``).
* shear-centre cross-check (channel a): ``d phi'/dz = -D V_y(z) / GJ`` for a flap force ``V_y`` at the reference axis, ``D = x_sc - x_ref`` the
  chordwise shear-centre offset of ``l3-v2-closure`` L117/L118 (``D_F``: shell N20 vs SONATA own adhesive at z 55/70/85/100).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import l5tw_t2_verdict as V  # noqa: E402
import l5tw_t2c_core as K  # noqa: E402

FRACTIONS = (0.6, 0.8, 0.95)
REALISATIONS = ("wall_flow", "min_norm")
RIGID_READS = ("production", "plain_equal_affine", "tangent_def_equal", "rigid_bin")
# l3-v2-closure L118: D_F [m] at z = 55, 70, 85, 100 (mesh x, x_sc - x_ref): shell N20 and SONATA with its own TE adhesive
DF_Z = (55.0, 70.0, 85.0, 100.0)
DF_SHELL = (-0.029, -0.009, 0.081, 0.204)
DF_SONATA = (0.053, 0.086, 0.163, 0.141)
MESH_TO_BD = np.array([[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])


def nan_arr(v) -> np.ndarray:
    return np.array([np.nan if x is None else x for x in v], float)


def strips_of(R: dict, y_deg) -> dict:
    return {"z": R["strips"]["z"], "r": R["strips"]["r"], "twist_mesh_deg": list(map(float, nan_arr(y_deg)))}


def shell_y(R: dict, state: str, ch: str, read: str = "production") -> np.ndarray:
    F = R["fields"][state][ch]
    if read == "rigid_bin":  # per 0.5 m strip: interpolate on the ring z of the production strips
        zb, yb = np.array(F["rigid_bin"]["z"]), np.array(F["rigid_bin"]["deg"])
        return np.interp(np.array(R["strips"]["z"]), zb, yb)
    return nan_arr(F["reads_deg"][read])


def bd_y(R: dict, state: str, ch: str, blade: str, scale: str):
    b = R["bd"][state][ch][blade]
    return np.array(b["z"], float), np.array(b[scale]["twist_deg"], float)


def at_fractions(R: dict, y_shell, bd=None, fractions=FRACTIONS) -> dict:
    """Shell (and BeamDyn) value at r/R f, deg."""
    s = strips_of(R, y_shell)
    out = {}
    for f in fractions:
        if bd is None:
            r = np.array(s["r"])
            ok = np.isfinite(s["twist_mesh_deg"])
            out[f] = V.interp(r[ok], np.array(s["twist_mesh_deg"])[ok], f * float(r[-1]))
        else:
            out[f] = V.twist_at(s, bd[0], bd[1], f)["bd_deg"]
    return out


def profile_mask(R: dict, frac_max: float = 0.95) -> np.ndarray:
    r = np.array(R["strips"]["r"], float)
    return r <= frac_max * r[-1] + 1e-9


def on_strips(R: dict, bd) -> np.ndarray:
    return np.interp(np.array(R["strips"]["z"]), bd[0], bd[1])


def profile_vs(R: dict, y_shell, bd) -> dict:
    s = strips_of(R, y_shell)
    return V.profile_metrics(s, bd[0], bd[1])


def share_table(R_wf: dict, R_mn: dict, state: str = "rot") -> dict:
    """Shares of the channels in the gap to BeamDyn (SONATA lin) and in the realisation spread, over the profile strips."""
    out = {"gap": {}, "spread": {}}
    for tag, R in (("wall_flow", R_wf), ("min_norm", R_mn)):
        m = profile_mask(R)
        d = {ch: shell_y(R, state, ch) - (on_strips(R, bd_y(R, state, ch, "sonata", "s0.01")) if ch != "c" else 0.0) for ch in ("full", "a", "b", "c")}
        ok = m & np.all([np.isfinite(v) for v in d.values()], axis=0)
        parts = {k: d[k][ok] for k in ("a", "b", "c")}
        out["gap"][tag] = {"share": K.shares(parts, d["full"][ok]), "rms_full_deg": float(np.sqrt(np.mean(d["full"][ok] ** 2))),
                           "rms_part_deg": {k: float(np.sqrt(np.mean(v**2))) for k, v in parts.items()},
                           "additivity_max_abs_deg": float(np.max(np.abs(d["full"][ok] - sum(parts.values()))))}
    m = profile_mask(R_wf)
    S = {ch: shell_y(R_wf, state, ch) - shell_y(R_mn, state, ch) for ch in ("full", "a", "b", "c")}
    ok = m & np.all([np.isfinite(v) for v in S.values()], axis=0)
    parts = {k: S[k][ok] for k in ("a", "b", "c")}
    out["spread"] = {"share": K.shares(parts, S["full"][ok]), "rms_full_deg": float(np.sqrt(np.mean(S["full"][ok] ** 2))),
                     "rms_part_deg": {k: float(np.sqrt(np.mean(v**2))) for k, v in parts.items()}}
    return out


def channel_table(R: dict, state: str = "rot") -> dict:
    """Shell and BeamDyn values at r/R 0.6 / 0.8 / 0.95 per channel, and the profile L2 vs BeamDyn SONATA lin / nl."""
    t = {}
    for ch in ("full", "a", "b", "c"):
        y = shell_y(R, state, ch)
        row = {"shell": at_fractions(R, y)}
        if ch != "c":
            for blade in ("sonata", "deck"):
                for sc in (("s0.01", "s1") if state == "rot" else ("s0.01",)):
                    bd = bd_y(R, state, ch, blade, sc)
                    row[f"bd_{blade}_{'lin' if sc == 's0.01' else 'nl'}"] = at_fractions(R, y, bd)
            row["profile_vs_sonata_lin"] = profile_vs(R, y, bd_y(R, state, ch, "sonata", "s0.01"))
            if state == "rot":
                row["profile_vs_sonata_nl"] = profile_vs(R, y, bd_y(R, state, ch, "sonata", "s1"))
        t[ch] = row
    return t


def read_table(R: dict, state: str = "rot") -> dict:
    """Value of every read at the fractions per channel, the ambiguity (max - min of the rigid-exact reads) and the profile rms to production."""
    out = {}
    for ch in ("full", "a", "b", "c"):
        ys = {k: shell_y(R, state, ch, k) for k in (*RIGID_READS, "chord_le_te")}
        vals = {k: at_fractions(R, y) for k, y in ys.items()}
        amb = {f: float(max(vals[k][f] for k in RIGID_READS) - min(vals[k][f] for k in RIGID_READS)) for f in FRACTIONS}
        m = profile_mask(R)
        ok = m & np.all([np.isfinite(ys[k]) for k in ys], axis=0)
        rms = {k: float(np.sqrt(np.mean((ys[k][ok] - ys["production"][ok]) ** 2))) for k in ys if k != "production"}
        out[ch] = {"values": vals, "ambiguity_deg": amb, "rms_to_production_deg": rms}
    dz = nan_arr(R["strips"]["chord_dz_over_chord"])
    out["chord_tilt"] = {"max_dz_over_chord": float(np.nanmax(dz)), "median": float(np.nanmedian(dz))}
    return out


def torque_along_tangent(R: dict, kp_bd) -> tuple[np.ndarray, np.ndarray]:
    """``(z_k, T_k)``: the strip moments (mesh frame) projected on the unit tangent of the mesh-frame key-point curve at the strip z."""
    kp = np.asarray(kp_bd, float) @ MESH_TO_BD
    tan = np.gradient(kp, kp[:, 2], axis=0)
    tan /= np.linalg.norm(tan, axis=1, keepdims=True)
    z = np.array(R["load"]["strips_z"], float)
    M = np.array(R["load"]["strips_M_mesh"], float)
    t = np.column_stack([np.interp(z, kp[:, 2], tan[:, a]) for a in range(3)])
    return z, np.sum(M * t, axis=1)


def torsion_check(R: dict, kp_bd) -> dict:
    """Channel b: shell and BeamDyn (parked, lin) vs ``int T / GJ`` with the deck and the SONATA table; rotating / parked ratio."""
    z_k, T_k = torque_along_tangent(R, kp_bd)
    zs = np.array(R["strips"]["z"], float)
    out = {"torque_total_Nm": float(T_k.sum()), "Mxy_over_Mz": float(np.linalg.norm(np.array(R["load"]["strips_M_mesh"])[:, :2]) /
                                                                       np.linalg.norm(np.array(R["load"]["strips_M_mesh"])[:, 2]))}
    for blade in ("deck", "sonata"):
        tab = R["bd_tables"][blade]
        cf = np.rad2deg(K.closed_form_twist(zs, z_k, T_k, tab["z"], tab["GJ"]))
        row = {"closed_form": at_fractions(R, cf)}
        for state in ("parked", "rot"):
            ys = shell_y(R, state, "b")
            bd = bd_y(R, state, "b", blade, "s0.01")
            row[f"shell_b_{state}"] = at_fractions(R, ys)
            row[f"bd_b_{state}"] = at_fractions(R, ys, bd)
            m = profile_mask(R) & np.isfinite(ys)
            bdi = on_strips(R, bd)
            row[f"shell_over_closed_form_{state}"] = float(np.sum(ys[m] * cf[m]) / np.sum(cf[m] ** 2))  # least-squares ratio of the profiles
            row[f"bd_over_closed_form_{state}"] = float(np.sum(bdi[m] * cf[m]) / np.sum(cf[m] ** 2))
            row[f"shell_over_bd_{state}"] = float(np.sum(ys[m] * bdi[m]) / np.sum(bdi[m] ** 2))
        out[blade] = row
    return out


def predicted_dphi(z_eval, z_rows, v_rows, z_gj, gj, d_z, d_delta, hold_inboard: bool = True, hold_outboard: bool = True, n_grid: int = 4001):
    """int_0^z -dD(s) V(s) / GJ(s) ds [rad] with the step shear ``V(s) = sum_{z_k > s} v_k`` and dD(s) linear between ``d_z``.

    Outside ``d_z`` the offset gap is held at its end value (``hold_*`` True) or zero.
    """
    zz = np.linspace(0.0, float(max(np.max(z_eval), np.max(z_rows))), n_grid)
    v_rows = np.asarray(v_rows, float)
    V_s = np.array([v_rows[np.asarray(z_rows) > s].sum() for s in zz])
    dD = np.interp(zz, d_z, d_delta)
    if not hold_inboard:
        dD = np.where(zz < d_z[0], 0.0, dD)
    if not hold_outboard:
        dD = np.where(zz > d_z[-1], 0.0, dD)
    integrand = -dD * V_s / np.interp(zz, z_gj, gj)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (integrand[1:] + integrand[:-1]) * np.diff(zz))])
    return np.interp(np.asarray(z_eval, float), zz, cum)


def shear_centre_check(R: dict, state: str = "parked") -> dict:
    """Channel a: shell minus BeamDyn(SONATA lin) twist vs the twist the L118 shear-centre gap ``D_shell - D_SONATA`` predicts."""
    z_rows = np.array(R["load"]["strips_z"], float)
    v = np.array(R["load"]["strips_F_mesh"], float)[:, 1]
    tab = R["bd_tables"]["sonata"]
    zs = np.array(R["strips"]["z"], float)
    delta = np.array(DF_SHELL) - np.array(DF_SONATA)
    ys, bd = shell_y(R, state, "a"), bd_y(R, state, "a", "sonata", "s0.01")
    meas = ys - on_strips(R, bd)
    out = {"delta_D_m": dict(zip(map(str, DF_Z), delta.tolist(), strict=True)), "measured": at_fractions(R, meas)}
    for name, hi, ho in (("hold_both", True, True), ("zero_outside_55_100", False, False)):
        pred = np.rad2deg(predicted_dphi(zs, z_rows, v, tab["z"], tab["GJ"], DF_Z, delta, hi, ho))
        out[f"predicted_{name}"] = at_fractions(R, pred)
        m = profile_mask(R) & np.isfinite(meas)
        out[f"corr_profile_{name}"] = float(np.corrcoef(pred[m], meas[m])[0, 1])
    return out


def nonlinearity(R: dict) -> dict:
    """BeamDyn nl - lin (SONATA) per channel at the fractions, and the shell - BeamDyn(nl) for the full load."""
    out = {}
    for ch in ("full", "a", "b"):
        lin, nl = bd_y(R, "rot", ch, "sonata", "s0.01"), bd_y(R, "rot", ch, "sonata", "s1")
        y = shell_y(R, "rot", ch)
        out[ch] = {"nl_minus_lin": {f: at_fractions(R, y, nl)[f] - at_fractions(R, y, lin)[f] for f in FRACTIONS}}
    return out


def energy(R: dict, state: str = "rot") -> dict:
    W = R["W_half_fu_J"][state]
    tot = W["full|full"]
    return {"W_full_J": tot, **{f"W_{c}{c}_frac": W[f"{c}|{c}"] / tot for c in "abc"}, "W_ab_frac": 2 * W["a|b"] / tot, "W_ac_frac": 2 * W["a|c"] / tot,
            "W_bc_frac": 2 * W["b|c"] / tot, "tip_flap_edge_full": [R["fields"][state]["full"]["tip_flap_y_m"], R["fields"][state]["full"]["tip_edge_x_m"]]}


def summarise(doc: dict) -> dict:
    Rw, Rm = doc["realisations"]["wall_flow"], doc["realisations"]["min_norm"]
    kp = doc["kp_bd"]
    out = {"N": doc["N"], "mesh": doc["mesh"], "n_nodes": doc["n_nodes"], "channel_table": {}, "reads": {}, "torsion": {}, "shear_centre": {}, "nonlinearity": {},
           "energy": {}, "spread_fractions": {}}
    for tag, R in (("wall_flow", Rw), ("min_norm", Rm)):
        out["channel_table"][tag] = {st: channel_table(R, st) for st in ("rot", "parked")}
        out["reads"][tag] = {st: read_table(R, st) for st in ("rot", "parked")}
        out["torsion"][tag] = torsion_check(R, kp)
        out["shear_centre"][tag] = {st: shear_centre_check(R, st) for st in ("parked", "rot")}
        out["nonlinearity"][tag] = nonlinearity(R)
        out["energy"][tag] = {st: energy(R, st) for st in ("rot", "parked")}
        out["additivity_max_abs_m"] = max(out.get("additivity_max_abs_m", 0.0), R["fields"]["rot"]["additivity_max_abs_m"], R["fields"]["parked"]["additivity_max_abs_m"])
    out["shares"] = {st: share_table(Rw, Rm, st) for st in ("rot", "parked")}
    for ch in ("full", "a", "b", "c"):
        out["spread_fractions"][ch] = {f: at_fractions(Rw, shell_y(Rw, "rot", ch))[f] - at_fractions(Rm, shell_y(Rm, "rot", ch))[f] for f in FRACTIONS}
    z = np.array(Rw["load"]["strips_z"])
    dF = np.abs(np.array(Rw["load"]["strips_F_mesh"]) - np.array(Rm["load"]["strips_F_mesh"])).max()
    dM = np.abs(np.array(Rw["load"]["strips_M_mesh"]) - np.array(Rm["load"]["strips_M_mesh"])).max()
    out["load_resultants"] = {"max_abs_dF_N": float(dF), "max_abs_dM_Nm": float(dM), "n_strips": len(z),
                              "norm_ratio_c_over_full": {t: doc["realisations"][t]["load"]["norm"]["c"] / doc["realisations"][t]["load"]["norm"]["full"] for t in REALISATIONS}}
    return out


def fmt(v, p=3):
    return f"{v:+.{p}f}"


def row3(d: dict) -> str:
    return " / ".join(fmt(d[f]) for f in FRACTIONS)


def markdown(summaries: dict) -> str:
    L = ["# L5 two-way T2 cause: load-channel split, shell vs BeamDyn", ""]
    for key, s in summaries.items():
        L += [f"## {key}  (mesh: {s['mesh']}, {s['n_nodes']} nodes)", ""]
        L += ["Elastic twist, deg, rated (rotating K + K_G + K_SP), at r/R 0.6 / 0.8 / 0.95 (production skin-weighted read).  BD = BeamDyn SONATA blade, lin = scale 0.01, nl = scale 1.", "",
              "| channel | shell wall-flow | shell min-norm | BD SONATA lin | BD SONATA nl | BD deck lin | profile L2 wall-flow / min-norm vs BD SONATA lin |", "|---|---|---|---|---|---|---|"]
        for ch in ("full", "a", "b", "c"):
            w, m = s["channel_table"]["wall_flow"]["rot"][ch], s["channel_table"]["min_norm"]["rot"][ch]
            if ch == "c":
                L.append(f"| c (residual) | {row3(w['shell'])} | {row3(m['shell'])} | - | - | - | - |")
                continue
            pw, pm = w["profile_vs_sonata_lin"], m["profile_vs_sonata_lin"]
            L.append(f"| {ch} | {row3(w['shell'])} | {row3(m['shell'])} | {row3(m['bd_sonata_lin'])} | {row3(m['bd_sonata_nl'])} | {row3(m['bd_deck_lin'])} | "
                     f"{100 * pw['rel_l2']:.1f} % ({pw['rms_delta_deg']:.2f} deg) / {100 * pm['rel_l2']:.1f} % ({pm['rms_delta_deg']:.2f} deg) |")
        sh = s["shares"]["rot"]
        L += ["", "Share of each channel in the gap to BD SONATA lin (profile r/R <= 0.95), and in the wall-flow minus min-norm spread:", "",
              "| | a (force at axis) | b (moment) | c (residual) | rms of the total (deg) |", "|---|---|---|---|---|"]
        for tag in REALISATIONS:
            g = sh["gap"][tag]
            L.append(f"| gap {tag} | {100 * g['share']['a']:.0f} % | {100 * g['share']['b']:.0f} % | {100 * g['share']['c']:.0f} % | {g['rms_full_deg']:.3f} |")
        g = sh["spread"]
        L.append(f"| spread wall-flow - min-norm | {100 * g['share']['a']:.0f} % | {100 * g['share']['b']:.0f} % | {100 * g['share']['c']:.0f} % | {g['rms_full_deg']:.3f} |")
        lr, sf = s["load_resultants"], s["spread_fractions"]
        L += ["", (f"Spread (wall-flow - min-norm) at 0.6/0.8/0.95: full {row3(sf['full'])}, a {row3(sf['a'])}, b {row3(sf['b'])}, c {row3(sf['c'])}.  "
                   f"Strip resultants wall-flow vs min-norm: max |dF| {lr['max_abs_dF_N']:.3g} N, max |dM| {lr['max_abs_dM_Nm']:.3g} N m; "
                   f"|f_c|/|f| = {lr['norm_ratio_c_over_full']['wall_flow']:.3f} (wall-flow), {lr['norm_ratio_c_over_full']['min_norm']:.3f} (min-norm)."), ""]
        L += ["BeamDyn nonlinear minus linear (SONATA), deg: " + "; ".join(f"{ch} {row3(s['nonlinearity']['wall_flow'][ch]['nl_minus_lin'])}" for ch in ("full", "a", "b")), ""]
        L += ["Reads (rated, deg at 0.6/0.8/0.95); ambiguity = max - min of production / plain / tangent / rigid-bin:", "",
              "| realisation / channel | production | plain eq. affine | tangent-def eq. | rigid bin eq. | chord LE-TE | ambiguity |", "|---|---|---|---|---|---|---|"]
        for tag in REALISATIONS:
            for ch in ("full", "a", "b", "c"):
                r = s["reads"][tag]["rot"][ch]
                v = r["values"]
                L.append(f"| {tag} {ch} | {row3(v['production'])} | {row3(v['plain_equal_affine'])} | {row3(v['tangent_def_equal'])} | {row3(v['rigid_bin'])} | "
                         f"{row3(v['chord_le_te'])} | {row3(r['ambiguity_deg'])} |")
        L += ["", f"Chord read: median LE-TE z difference / chord {s['reads']['wall_flow']['rot']['chord_tilt']['median']:.4f}, max {s['reads']['wall_flow']['rot']['chord_tilt']['max_dz_over_chord']:.3f}.", ""]
        t = s["torsion"]["min_norm"]
        L += ["Torsion check, channel b, parked (deg at 0.6/0.8/0.95); T total " + f"{t['torque_total_Nm']:.4g} N m, |M_xy|/|M_z| {t['Mxy_over_Mz']:.3f}:", "",
              "| table | closed form int T/GJ | shell b (min-norm) | BD b | shell / closed form (LSQ) | BD / closed form | shell / BD | same, rated: shell/cf , shell/BD |", "|---|---|---|---|---|---|---|---|"]
        for blade in ("sonata", "deck"):
            b = t[blade]
            L.append(f"| {blade} | {row3(b['closed_form'])} | {row3(b['shell_b_parked'])} | {row3(b['bd_b_parked'])} | {b['shell_over_closed_form_parked']:.3f} | "
                     f"{b['bd_over_closed_form_parked']:.3f} | {b['shell_over_bd_parked']:.3f} | {b['shell_over_closed_form_rot']:.3f} , {b['shell_over_bd_rot']:.3f} |")
        sc = s["shear_centre"]["min_norm"]["parked"]
        L += ["", ("Channel a, parked: shell minus BD(SONATA lin) twist, measured vs predicted by the L118 shear-centre gap (deg at 0.6/0.8/0.95): "
                   f"measured {row3(sc['measured'])}; predicted (gap held outside z 55-100) {row3(sc['predicted_hold_both'])}; predicted (gap zero outside) "
                   f"{row3(sc['predicted_zero_outside_55_100'])}; profile correlation {sc['corr_profile_hold_both']:.2f} / {sc['corr_profile_zero_outside_55_100']:.2f}."), ""]
        e = s["energy"]
        L += ["Work split W = 1/2 f.u (rated): " + "; ".join(
            f"{tag}: aa {100 * e[tag]['rot']['W_aa_frac']:.2f} %, bb {100 * e[tag]['rot']['W_bb_frac']:.3f} %, cc {100 * e[tag]['rot']['W_cc_frac']:.3f} %" for tag in REALISATIONS), ""]
    return "\n".join(L) + "\n"


def trend_markdown(summaries: dict) -> str:
    """Mesh trend of the shell channels (rated, production read), deg at 0.6 / 0.8 / 0.95, and of the gap and spread rms."""
    L = ["## Mesh trend (gmsh chord-scaled N, AR 1)", "",
         "| N (nodes) | a wall-flow | a min-norm | b min-norm | c wall-flow | spread full (wf - mn) | gap rms wf / mn vs BD SONATA lin (deg) | share a / c of the wall-flow gap |",
         "|---|---|---|---|---|---|---|---|"]
    for key, s in summaries.items():
        ct = {t: s["channel_table"][t]["rot"] for t in REALISATIONS}
        g = s["shares"]["rot"]["gap"]
        L.append(f"| {key} ({s['n_nodes']}) | {row3(ct['wall_flow']['a']['shell'])} | {row3(ct['min_norm']['a']['shell'])} | {row3(ct['min_norm']['b']['shell'])} | "
                 f"{row3(ct['wall_flow']['c']['shell'])} | {row3(s['spread_fractions']['full'])} | {g['wall_flow']['rms_full_deg']:.3f} / {g['min_norm']['rms_full_deg']:.3f} | "
                 f"{100 * g['wall_flow']['share']['a']:.0f} % / {100 * g['wall_flow']['share']['c']:.0f} % |")
    return "\n".join(L) + "\n"


def main(argv=None):
    argv = argv or sys.argv[1:]
    run_dir, out_dir = Path(argv[0]), Path(argv[1])
    summaries = {}
    for f in sorted(run_dir.glob("t2c_N*.json")):
        doc = json.loads(f.read_text())
        summaries[f"N{doc['N']}"] = summarise(doc)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "summary.json").write_text(json.dumps({"task": "l5-two-way T2 cause (S2 S5 S6, user L10)", "runs": summaries}, indent=1, default=float) + "\n")
    (out_dir / "tables.md").write_text(markdown(summaries) + "\n" + trend_markdown(summaries))
    print(f"written {out_dir / 'summary.json'} and tables.md for {', '.join(summaries)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
