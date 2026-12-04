"""L5 two-way T2 / S2 S6: the one-way gate verdict, shell vs BeamDyn (official deck blade and SONATA blade) under the same rated loads.

Pure post-processing of ``tools/l5tw_t2_run.py`` (no ``aeroelast`` import): the run JSON (``tools/l7r_run.py`` schema, one entry per
realisation), the BeamDyn side JSON (raw station fields of both blades) and the T20 N20 JSON the shell numbers must reproduce.

Definitions (fixed here, not tuned to the result):

* tip flap / edge: shell = mean over ``TipNodes`` (``tip_flap_y_m`` = mesh y, ``tip_edge_x_m`` = mesh x), BeamDyn = last quadrature node
  (eta = 1), mesh frame; relative difference = shell / BeamDyn - 1.  The reference-axis read of ``l7a_run.analyse`` at ``zq[-1]`` is reported as well.
* twist at r/R f: the shell strip twist (``strips.twist_mesh_deg``, the production estimator on the coupling-mesh rings, the read of
  ``l7a_run``) interpolated linearly on the strip radius ``strips.r`` at r = f R, R = ``strips.r[-1]`` (the T20 / L7 definition); BeamDyn
  twist (WM phi_z, nose-up positive about +z) interpolated at the z of that strip radius.
* twist profile r/R <= 0.95: every strip with r/R <= 0.95 and a finite shell read; BeamDyn interpolated at the strip z; relative L2 norm
  ||shell - BD|| / ||BD||, the ratio of the integrated twists (profile level) and the largest point difference in degrees.
* acceptance: |rel| <= 5 % (S5).  Verdict per quantity over both blades; ``cause_hint`` is a mechanical pointer, the reading is in the report.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

TOL = 0.05
FRACTIONS = (0.3, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95)
BLADES = ("deck", "sonata")
REALISATIONS = ("wall_flow", "min_norm")  # wall-flow primary, min-norm secondary
# T20 mesh band of the twist read at r/R 0.95 (|q(N20) - q(N30)|, deg) and the l3-v2 o3 band at z >= 110 (l3-v2-closure L121/o3).
O3_BAND_DEG = 0.9


def rel(a: float, b: float) -> float:
    return float(a) / float(b) - 1.0


def interp(x, y, x0):
    """Linear interpolation of ``y(x)`` at ``x0``; non-finite samples are dropped, out-of-range raises."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if not (x.min() - 1e-9 <= x0 <= x.max() + 1e-9):
        raise ValueError(f"{x0} outside [{x.min()}, {x.max()}]")
    return float(np.interp(x0, x, y))


def strip_arrays(strips: dict):
    return np.asarray(strips["z"], float), np.asarray(strips["r"], float), np.asarray(strips["twist_mesh_deg"], float)


def twist_at(strips: dict, bd_z, bd_twist_deg, frac: float) -> dict:
    """Shell and BeamDyn twist (deg) at r = frac R."""
    z, r, tw = strip_arrays(strips)
    r0 = frac * float(r[-1])
    z0 = interp(r, z, r0)
    shell = interp(r, tw, r0)
    bd = interp(bd_z, bd_twist_deg, z0)
    return {"r_over_R": frac, "r_m": r0, "z_m": z0, "shell_deg": shell, "bd_deg": bd, "delta_deg": shell - bd, "rel": rel(shell, bd)}


def profile_metrics(strips: dict, bd_z, bd_twist_deg, frac_max: float = 0.95) -> dict:
    """Shell strip twist vs BeamDyn on every strip with r/R <= ``frac_max``."""
    z, r, tw = strip_arrays(strips)
    sel = (r <= frac_max * float(r[-1]) + 1e-9) & np.isfinite(tw)
    zs, ts = z[sel], tw[sel]
    bd = np.interp(zs, np.asarray(bd_z, float), np.asarray(bd_twist_deg, float))
    d = ts - bd
    return {
        "n_strips": int(sel.sum()), "z_min_m": float(zs.min()), "z_max_m": float(zs.max()),
        "rel_l2": float(np.linalg.norm(d) / np.linalg.norm(bd)),
        "integral_ratio": float(np.sum(ts) / np.sum(bd) - 1.0),
        "max_abs_delta_deg": float(np.abs(d).max()), "z_at_max_m": float(zs[np.argmax(np.abs(d))]),
        "rms_delta_deg": float(np.sqrt(np.mean(d**2))),
    }


def verdict(rels: dict, tol: float = TOL, abs_delta_deg: dict | None = None, bands_deg: dict | None = None) -> dict:
    """Per-blade pass/red and the overall verdict for one quantity.

    ``rels``: {blade: relative difference}; ``abs_delta_deg`` / ``bands_deg`` (twist only): the absolute shell - BD difference per
    blade and the band widths {"mesh": .., "o3": ..} it is compared with.
    """
    per = {b: ("pass" if abs(v) <= tol else "red") for b, v in rels.items()}
    n_pass = sum(s == "pass" for s in per.values())
    overall = "pass" if n_pass == len(per) else ("pass vs one blade only" if n_pass else "red")
    out = {"per_blade": per, "overall": overall}
    if abs_delta_deg is not None and bands_deg is not None:
        out["within_band"] = {k: {b: bool(abs(abs_delta_deg[b]) <= w) for b in abs_delta_deg} for k, w in bands_deg.items()}
    if overall == "pass":
        hint = None
    elif overall == "pass vs one blade only":
        hint = "input (deck vs SONATA decides the verdict)"
    elif bands_deg and all(out["within_band"]["mesh"].values()):
        hint = "mesh band (difference inside the N20-N30 scatter of the shell twist read)"
    elif bands_deg and all(out["within_band"]["o3"].values()):
        hint = "model form inside the l3-v2 o3 pointwise band (not separable from the read scatter)"
    else:
        hint = "model form (red against both blades)"
    out["cause_hint"] = hint
    return out


def bd_fields(bd: dict):
    """(z, u (n, 3) in the mesh frame, twist deg) of one raw BeamDyn record."""
    return np.asarray(bd["z"], float), np.asarray(bd["u"], float), np.rad2deg(np.asarray(bd["twist_rad"], float))


def realisation_table(run_r: dict, bd_r: dict, mesh_band_deg: float | None, tol: float = TOL) -> dict:
    """All quantities of one realisation, shell vs each BeamDyn blade."""
    fields = {b: bd_fields(bd_r[b]) for b in BLADES}
    q = {}

    def add(name, shell, bd_by_blade, extra=None, **vk):
        rels = {b: rel(shell, bd_by_blade[b]) for b in BLADES}
        row = {"shell": shell, "bd": dict(bd_by_blade), "rel": rels, "bd_sonata_vs_deck": rel(bd_by_blade["sonata"], bd_by_blade["deck"])}
        row.update(extra or {})
        row["verdict"] = verdict(rels, tol, **vk)
        q[name] = row

    add("tip_flap_m", run_r["tip_flap_y_m"], {b: float(fields[b][1][-1, 1]) for b in BLADES})
    add("tip_edge_m", run_r["tip_edge_x_m"], {b: float(fields[b][1][-1, 0]) for b in BLADES})
    # twist at r/R 0.95
    tw = {b: twist_at(run_r["strips"], fields[b][0], fields[b][2], 0.95) for b in BLADES}
    delta = {b: tw[b]["delta_deg"] for b in BLADES}
    bands = {"o3": O3_BAND_DEG}
    if mesh_band_deg is not None:
        bands = {"mesh": mesh_band_deg, **bands}
    add("twist_095_deg", tw["deck"]["shell_deg"], {b: tw[b]["bd_deg"] for b in BLADES},
        extra={"delta_deg": delta, "r_m": tw["deck"]["r_m"], "z_m": tw["deck"]["z_m"], "bands_deg": bands},
        abs_delta_deg=delta, bands_deg=bands)
    # profile r/R <= 0.95
    prof = {b: profile_metrics(run_r["strips"], fields[b][0], fields[b][2]) for b in BLADES}
    rels = {b: prof[b]["rel_l2"] for b in BLADES}
    q["twist_profile_le_095"] = {"metrics": prof, "rel": rels, "verdict": verdict(rels, tol)}
    q["twist_profile_le_095"]["rel_signed_integral"] = {b: prof[b]["integral_ratio"] for b in BLADES}
    # informational: twist at the other fractions and the tip
    q["twist_fractions"] = {f"{f:g}": {b: twist_at(run_r["strips"], fields[b][0], fields[b][2], f) for b in BLADES} for f in FRACTIONS}
    tip_bd = {b: float(fields[b][2][-1]) for b in BLADES}
    add("tip_twist_deg_informational", run_r["tip_twist_mesh_deg"], tip_bd)
    # l7a_run.analyse definition: shell reference-axis read at zq[-1] (stored by the deck run) vs BeamDyn at the same z
    cmp_ = run_r.get("beamdyn_compare")
    if cmp_:
        zq = np.asarray(cmp_["z"], float)
        ra = {}
        for key, col in (("flap", 1), ("edge", 0)):
            sh = float(cmp_[f"shell_{key}"][-1])
            bd = {b: float(np.interp(zq[-1], fields[b][0], fields[b][1][:, col])) for b in BLADES}
            ra[key] = {"shell": sh, "bd": bd, "rel": {b: rel(sh, bd[b]) for b in BLADES}, "z_m": float(zq[-1])}
        q["reference_axis_at_zq_last"] = ra
    return q


def read_variants(run_r: dict, bd_r: dict) -> dict:
    """Diagnostic (not a verdict): the same twist comparison with the other shell reads stored by ``l7a_run`` (``tangent_reads``).

    ``z_fit`` is the production read (the verdict's); ``tangent_*`` re-read the section rotation about the local tangent of the
    strip-centroid line (reference or deformed).  Per blade: twist at r/R 0.95 (shell, BD, relative) and the profile relative L2 norm.
    """
    fields = {b: bd_fields(bd_r[b]) for b in BLADES}
    out = {}
    base = run_r["strips"]
    for name, th in (("z_fit", base["twist_mesh_deg"]), *((k, v["theta_deg"]) for k, v in run_r["tangent_reads"].items() if isinstance(v, dict) and "theta_deg" in v)):
        strips = {**base, "twist_mesh_deg": th}
        out[name] = {b: {"tw095": twist_at(strips, fields[b][0], fields[b][2], 0.95), "profile": profile_metrics(strips, fields[b][0], fields[b][2])}
                     for b in BLADES}
    leak = run_r.get("bending_leak_rated", {})
    if "max_abs_leak_deg" in leak:
        out["bending_leak_max_abs_deg"] = leak["max_abs_leak_deg"]
    return out


def t20_check(run: dict, t20: dict) -> dict:
    """The shell numbers of the rerun against the T20 N20 JSON: max relative difference per quantity (must be ~0)."""
    out = {"mesh_equal": run["mesh"] == t20["mesh"], "n_nodes": [run["n_nodes"], t20["n_nodes"]], "revision": [run["revision"], t20["revision"]]}
    worst = 0.0
    for tag in REALISATIONS:
        a, b = run["realisations"][tag], t20["realisations"][tag]
        d = {}
        for k in ("tip_flap_y_m", "tip_edge_x_m", "tip_twist_mesh_deg", "work_half_f_u_J", "W_shell"):
            d[k] = abs(a[k] - b[k]) / max(abs(b[k]), 1e-300)
        sa, sb = np.asarray(a["strips"]["twist_mesh_deg"], float), np.asarray(b["strips"]["twist_mesh_deg"], float)
        d["strip_twist_max_abs_deg"] = float(np.nanmax(np.abs(sa - sb)))
        d["torque_deformed"] = abs(a["cases"]["deformed"]["torque"] / b["cases"]["deformed"]["torque"] - 1.0)
        d["load_resultant_max_abs_N"] = float(np.max(np.abs(np.asarray(a["load_resultant_N"]) - np.asarray(b["load_resultant_N"]))))
        out[tag] = d
        worst = max(worst, *(v for k, v in d.items() if not k.endswith("_deg") and not k.endswith("_N")))
    out["max_relative_difference"] = float(worst)
    return out


def mesh_band(t20_summary: dict) -> dict:
    """|tw95(N20) - tw95(N30)| per realisation (deg), the band of the twist read declared at T20."""
    return {t: abs(t20_summary[t]["20"]["tw95"] - t20_summary[t]["30"]["tw95"]) for t in REALISATIONS}


def build(run: dict, bd: dict, t20: dict, t20_summary: dict | None, tol: float = TOL) -> dict:
    band = mesh_band(t20_summary) if t20_summary else dict.fromkeys(REALISATIONS)
    out = {"tolerance": tol, "mesh": run["mesh"], "revision": run["revision"], "jobid": run.get("jobid"),
           "mesh_band_twist_095_deg": band, "o3_band_deg": O3_BAND_DEG, "t20_check": t20_check(run, t20), "realisations": {}}
    for tag in REALISATIONS:
        out["realisations"][tag] = realisation_table(run["realisations"][tag], bd[tag], band[tag], tol)
        out["realisations"][tag]["read_variants"] = read_variants(run["realisations"][tag], bd[tag])
    return out


def _fmt(v, nd=3):
    return "—" if v is None else f"{v:.{nd}f}"


def render_md(s: dict) -> str:
    lines = []
    for tag in REALISATIONS:
        q = s["realisations"][tag]
        lines += [f"### {tag} ({'primary' if tag == 'wall_flow' else 'secondary'})", "",
                  "| quantity | shell | BD deck | BD SONATA | shell/deck-1 | shell/SONATA-1 | SONATA/deck-1 | verdict |", "|---|---|---|---|---|---|---|---|"]
        for name in ("tip_flap_m", "tip_edge_m", "twist_095_deg", "tip_twist_deg_informational"):
            r = q[name]
            lines.append(f"| {name} | {r['shell']:.4f} | {r['bd']['deck']:.4f} | {r['bd']['sonata']:.4f} | {100 * r['rel']['deck']:+.2f} % | "
                         f"{100 * r['rel']['sonata']:+.2f} % | {100 * r['bd_sonata_vs_deck']:+.2f} % | {r['verdict']['overall']} |")
        p = q["twist_profile_le_095"]
        m = p["metrics"]
        lines.append(f"| twist profile r/R<=0.95, rel L2 ({m['deck']['n_strips']} strips) | | | | {100 * p['rel']['deck']:.2f} % | "
                     f"{100 * p['rel']['sonata']:.2f} % | | {p['verdict']['overall']} |")
        lines.append(f"| twist profile, integral ratio - 1 | | | | {100 * p['rel_signed_integral']['deck']:+.2f} % | {100 * p['rel_signed_integral']['sonata']:+.2f} % | | |")
        lines.append(f"| twist profile, max abs point diff (deg) / at z (m) | | | | {m['deck']['max_abs_delta_deg']:.3f} / {m['deck']['z_at_max_m']:.1f} | "
                     f"{m['sonata']['max_abs_delta_deg']:.3f} / {m['sonata']['z_at_max_m']:.1f} | | |")
        t = q["twist_095_deg"]
        bands = ", ".join(f"{k} {v:.2f} deg" for k, v in t["bands_deg"].items())
        lines += ["", (f"twist 0.95 R: shell - BD = {t['delta_deg']['deck']:+.3f} deg (deck), {t['delta_deg']['sonata']:+.3f} deg (SONATA); "
                       f"bands: {bands}; within: {t['verdict'].get('within_band')}"), ""]
    return "\n".join(lines)


def main(argv=None):
    a = sys.argv[1:] if argv is None else argv
    if len(a) != 5:
        raise SystemExit("usage: l5tw_t2_verdict.py <run.json> <bd.json> <t20_N20.json> <t20_summary.json> <out_dir>")
    run, bd, t20, summ = (json.loads(Path(p).read_text()) for p in a[:4])
    out_dir = Path(a[4])
    s = build(run, bd, t20, summ)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "summary.json").write_text(json.dumps(s, indent=1) + "\n")
    (out_dir / "table.md").write_text(render_md(s) + "\n")
    print(render_md(s))
    print("T20 check:", json.dumps(s["t20_check"]["max_relative_difference"]))


if __name__ == "__main__":
    main()
