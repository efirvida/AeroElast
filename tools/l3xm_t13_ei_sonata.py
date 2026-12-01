"""Shell EI vs BeamDyn+SONATA EI per station and the LC2 / LC3 Euler-Bernoulli chain (odd/tasks/l3-cross-model-multiblade.md, T13, S9).

    scripts/aeroenv.sh python tools/l3xm_t13_ei_sonata.py [--blade iea15|iea22|iea34 --chord-divisions 20] [--reuse-shell]

1. Shell EI_flap / EI_edge at the yaml bay stations exactly as ``l3xm_shell_s1.compute_s1`` gives them (``V2SectionalExtractor.ei_from_static_response(frame="tangent")``);
   ``--reuse-shell`` reads the arrays stored in an earlier ``ei_sonata/result.json`` instead of re-running the mesh (the analysis below is then recomputed from them).
2. EI of the BeamDyn deck and of both BeamDyn+SONATA blade files (the files the T2 / T8a runs read), through the SAME loader and columns as the deck column of
   ``compute_s1``: ``beam_reference.load_beamdyn_blade(...).ei_flap_ec / ei_edge_ec`` (elastic-centre principal EI: the Schur complement of K33 on the 2x2 bending block of
   K, its smaller / larger eigenvalue; flap = smaller, edge = larger, by size), interpolated linearly to the shell stations.  The deck's load-case EI of the shell's frame
   (``load_beamdyn_load_case``: 1 / K^-1[3,3], [4,4] of the full 6x6, the S28 column of the S-1 test) is carried along for the frame check.
3. Ratios shell / SONATA and SONATA / deck per station and per span band (fractions of the blade length), flap and edge.
4. Clamped EB tips of ``l3xm_t7_s2_attrib.eb_tip`` for LC2 (flap EI) and LC3 (edge EI) at the blade's T7-scaled loads, with the EI of the shell, the deck and the two SONATA
   variants, all on the shell stations; the per-band split of the EB integral; and the chain
   FE_shell / BD_SONATA = (FE_shell / EB_shell) x (EB_shell / EB_SONATA) x (EB_SONATA / BD_SONATA) against the measured ratio.
Writes ``logs/l3xm/<blade>/N<N>/ei_sonata/{result.json,table.md}``.  Nothing runs at import.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import time
from pathlib import Path

import l3xm_blade as B
import numpy as np

BANDS = ((0.0, 0.1), (0.1, 0.2), (0.2, 0.5), (0.5, 0.85), (0.85, 1.0))  #: span bands, fractions of the blade length
VARIANTS = ("adh", "noadh")  #: BD+SONATA: SONATA's own TE adhesive / the yaml as written
N_GRID = 4000  #: ``eb_tip`` integrates on ``np.linspace(0, L, N_GRID + 1)``

#: BeamDyn+SONATA blade files of the T2 (IEA-15, L5) / T8a (IEA-22) runs, and where the BD tips of those runs live
SONATA_BLADES = {
    "iea15": {"adh": "logs/l3xm/t2/blades/blade_adh.dat", "noadh": "logs/l3xm/t2/blades/blade_noadh.dat"},
    "iea22": {"adh": "logs/l3xm/iea22/bd/iea22/N20/bd_prep/blades/blade_adh.dat", "noadh": "logs/l3xm/iea22/bd/iea22/N20/bd_prep/blades/blade_noadh.dat"},
    # T10c (IEA-3.4, width_m yaml, S11): the blade files that ``report_bd/results.json`` records under modal.<variant>.blade_file (sha256 checked by the tests)
    "iea34": {"adh": "logs/l3xm/iea34/bd/iea34/N20/bd_prep/blades/blade_adh.dat", "noadh": "logs/l3xm/iea34/bd/iea34/N20/bd_prep/blades/blade_noadh.dat"},
}
BD_RESULTS = {"iea15": "logs/l3xm/t2/results.json", "iea22": "logs/l3xm/iea22/bd/iea22/N20/report_bd/results.json",
              "iea34": "logs/l3xm/iea34/bd/iea34/N20/report_bd/results.json"}
LC_EI = {"LC2": "flap", "LC3": "edge"}


# ------------------------------------------------------------------------------------------------ pure functions (no mesh)
def ratio_pct(a, b):
    """100 (a / b - 1), elementwise."""
    return 100.0 * (np.asarray(a, float) / np.asarray(b, float) - 1.0)


def band_stats(frac, ratio, bands=BANDS):
    """Per band ``[lo, hi)`` (the last one closed) of ``frac``: station count and mean / min / max of ``ratio`` (NaN stations skipped, counted in ``n_nan``)."""
    frac = np.asarray(frac, float)
    ratio = np.asarray(ratio, float)
    out = []
    for k, (lo, hi) in enumerate(bands):
        m = (frac >= lo) & ((frac < hi) if k < len(bands) - 1 else (frac <= hi))
        v = ratio[m]
        ok = v[np.isfinite(v)]
        out.append({"band": [lo, hi], "n": int(m.sum()), "n_nan": int(v.size - ok.size),
                    "mean": float(ok.mean()) if ok.size else None, "min": float(ok.min()) if ok.size else None, "max": float(ok.max()) if ok.size else None})
    return out


def eb_cumulative(z, ei, length, lc, load):
    """Grid ``s`` and cumulative trapezoid of the EB tip integrand ``(L - s) M(s) / EI(s)`` of ``l3xm_t7_s2_attrib.eb_tip`` (same grid, same interpolation of EI, held constant
    outside ``z``) for the tip-force cases LC2 / LC3 (M = load (L - s)) and LC4 (M = load (L - s)^2 / 2).  Gravity needs the mass distribution: not offered."""
    s = np.linspace(0.0, length, N_GRID + 1)
    e = np.interp(s, z, ei)
    if lc in ("LC2", "LC3"):
        m = load * (length - s)
    elif lc == "LC4":
        m = load * (length - s) ** 2 / 2.0
    else:
        raise ValueError(f"{lc}: only LC2-LC4 have a closed bending moment here")
    f = (length - s) * m / e
    return s, np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(s))])


def eb_band_contributions(z, ei, length, lc, load, bands=BANDS):
    """EB tip [m] contributed by each span band (fractions of ``length``); they add up to ``eb_tip``."""
    s, cum = eb_cumulative(z, ei, length, lc, load)
    edges = [bands[0][0]] + [b[1] for b in bands]
    at = np.interp(np.asarray(edges) * length, s, cum)
    return np.diff(at)


def chain_factors(fe_shell, eb_shell, eb_sonata, bd_sonata):
    """FE_shell / BD_SONATA = (FE / EB_shell) x (EB_shell / EB_SONATA) x (EB_SONATA / BD_SONATA).  Tips enter as magnitudes (the signs differ between codes).
    ``measured`` is FE / BD from the raw tips, ``product`` the product of the three factors (each from its own pair of numbers)."""
    fe, ebs, ebn, bd = (abs(float(x)) for x in (fe_shell, eb_shell, eb_sonata, bd_sonata))
    f1, f2, f3 = fe / ebs, ebs / ebn, ebn / bd
    product = f1 * f2 * f3
    measured = fe / bd
    return {"shell_only_excess": f1, "ei_side": f2, "beam_model_residual": f3, "product": product, "measured": measured,
            "product_over_measured_minus_1": product / measured - 1.0}


# ------------------------------------------------------------------------------------------------ loaders
def _sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_ei_columns(path, length, z_eval):
    """``{principal: (flap, edge), load_case: (flap, edge), z_native, native: (flap, edge)}`` of one BeamDyn blade file at ``z_eval``: ``load_beamdyn_blade(...).ei_*_ec``
    (the deck column of ``compute_s1``) and ``load_beamdyn_load_case(...).ei_*_moment`` (its ``*_bd_lc`` column), both ``np.interp``-ed to ``z_eval``."""
    from beam_reference import load_beamdyn_blade, load_beamdyn_load_case

    bd = load_beamdyn_blade(path, blade_length=length)
    lc = load_beamdyn_load_case(path, blade_length=length)
    return {"principal": (np.interp(z_eval, bd.z, bd.ei_flap_ec), np.interp(z_eval, bd.z, bd.ei_edge_ec)),
            "load_case": (np.interp(z_eval, lc.z, lc.ei_flap_moment), np.interp(z_eval, lc.z, lc.ei_edge_moment)),
            "z_native": bd.z, "native": (bd.ei_flap_ec, bd.ei_edge_ec)}


def mass_band_table(z, mass_by_model, length, bands=BANDS):
    """Per span band (fractions of ``length``) the mass [kg] of each model's mass-per-length profile (trapezoid between the stations inside the band, the profile
    linearly interpolated to the band edges clipped to the station range) and the ratio ``first_over`` of the first model of ``mass_by_model`` (the shell) to each of the others.  Mass per length is the quantity of the
    layup that does not depend on how a section deforms: a ratio far from 1 in a band says the models do not hold the same material there."""
    z = np.asarray(z, float)
    names = list(mass_by_model)
    rows = []
    for lo, hi in bands:
        a, b = max(lo * length, z[0]), min(hi * length, z[-1])
        zz = np.concatenate([[a], z[(z > a) & (z < b)], [b]]) if b > a else np.array([])
        rec = {"band": [lo, hi], "covered_m": float(max(b - a, 0.0)), "kg": {}}
        for n in names:
            rec["kg"][n] = float(np.trapezoid(np.interp(zz, z, np.asarray(mass_by_model[n], float)), zz)) if zz.size > 1 else None
        ref = rec["kg"][names[0]]
        rec["first_over"] = {n: (None if ref is None or rec["kg"][n] in (None, 0.0) else ref / rec["kg"][n]) for n in names[1:]}
        rows.append(rec)
    return rows


def load_mass_column(path, length, z_eval):
    """Mass per length of one BeamDyn blade file (``load_beamdyn_blade(...).mass_dens``, the deck column of ``compute_s1``) interpolated linearly to ``z_eval``."""
    from beam_reference import load_beamdyn_blade

    bd = load_beamdyn_blade(path, blade_length=length)
    return np.interp(z_eval, bd.z, bd.mass_dens)


def bd_tips(blade_key, root):
    """``{variant: {LC: |tip| [m]}}`` of the BeamDyn runs at the blade's S-2 loads (deck, adh, noadh) and the file they come from.  IEA-15 (T2 / L5): the table rows
    at the nominal load times ``s2_factors`` (all 1); IEA-22 (T8a) and IEA-3.4 (T10c): ``s2_tip_at_scaled_load_m``
    (the ``table`` rows / ``table.md`` of the IEA-3.4 file are at the UNIT load, not at the scaled ones; the shell and CCX S-2 are at the scaled loads, so only this key is comparable)."""
    path = Path(root) / BD_RESULTS[blade_key]
    d = json.loads(path.read_text())
    if "s2_tip_at_scaled_load_m" in d:
        tips = {v: {lc: abs(float(x)) for lc, x in d["s2_tip_at_scaled_load_m"][v].items()} for v in ("deck", *VARIANTS)}
    else:
        f = B.get_blade(blade_key).require("s2_factors")
        rows = {r["quantity"].split()[1]: r for r in d["table"] if r["quantity"].startswith("S-2 LC")}
        tips = {v: {lc: abs(float(rows[lc][v])) * f[lc] for lc in B.LCS} for v in ("deck", *VARIANTS)}
    return tips, str(path)


def fe_tips(run):
    """``{LC: |FE shell tip| [m]}`` and the path of the ``s2_shell/result.json`` they come from (the ring component of each case, as ``l3xm_t7_s2_attrib``)."""
    path = run.dir("s2_shell") / "result.json"
    d = json.loads(path.read_text())
    return {lc: abs(float(d["cases"][lc]["test"]["ring"][d["cases"][lc]["comp"]])) for lc in B.LCS}, str(path), d["mesh"]


# ------------------------------------------------------------------------------------------------ analysis
def analyse(blade, z, ei_shell, ei_cols, fe, bd, loads):
    """The per-station ratios, band tables, EB tips, per-band EB split and chain, from arrays (no mesh).  ``ei_shell = {flap, edge}`` at ``z``; ``ei_cols[variant]`` as
    ``load_ei_columns`` for ``variant in deck / adh / noadh``; ``fe[LC]`` and ``bd[variant][LC]`` tip magnitudes; ``loads[LC]`` the EB load magnitudes."""
    length = blade.blade_length_m
    frac = np.asarray(z, float) / length
    out = {"z_m": [float(x) for x in z], "z_frac": [float(x) for x in frac], "blade_length_m": length}
    ei = {"shell": {k: np.asarray(ei_shell[k], float) for k in ("flap", "edge")}}
    for v, c in ei_cols.items():
        ei[v] = {"flap": c["principal"][0], "edge": c["principal"][1]}
        ei[v + "_lc"] = {"flap": c["load_case"][0], "edge": c["load_case"][1]}
    out["ei"] = {v: {k: [float(x) for x in a] for k, a in d.items()} for v, d in ei.items()}
    pairs = {"shell_over_adh": ("shell", "adh"), "shell_over_noadh": ("shell", "noadh"), "shell_over_deck": ("shell", "deck"),
             "adh_over_deck": ("adh", "deck"), "noadh_over_deck": ("noadh", "deck"),
             "shell_over_adh_lc": ("shell", "adh_lc"), "shell_over_noadh_lc": ("shell", "noadh_lc"), "shell_over_deck_lc": ("shell", "deck_lc")}
    out["ratios"], out["bands"] = {}, {}
    for name, (a, b) in pairs.items():
        out["ratios"][name], out["bands"][name] = {}, {}
        for k in ("flap", "edge"):
            r = ei[a][k] / ei[b][k]
            out["ratios"][name][k] = [float(x) for x in r]
            out["bands"][name][k] = band_stats(frac, r)
    out["eb"] = {}
    for lc, k in LC_EI.items():
        rec = {"load": float(loads[lc]), "ei": k, "tips_m": {}, "band_m": {}, "native_m": {}}
        for v in ("shell", "deck", "adh", "noadh"):
            rec["tips_m"][v] = float(abs(_eb_tip(z, ei[v][k], length, lc, loads[lc])))
            rec["band_m"][v] = [float(x) for x in eb_band_contributions(z, ei[v][k], length, lc, loads[lc])]
            if abs(sum(rec["band_m"][v]) - rec["tips_m"][v]) > 1e-9 * rec["tips_m"][v]:
                raise RuntimeError(f"{lc} {v}: band split {sum(rec['band_m'][v])} != eb_tip {rec['tips_m'][v]}")
        for v, c in ei_cols.items():
            rec["native_m"][v] = float(abs(_eb_tip(c["z_native"], c["native"][0 if k == "flap" else 1], length, lc, loads[lc])))
        rec["fe_shell_m"] = fe[lc]
        rec["bd_m"] = {v: bd[v][lc] for v in ("deck", "adh", "noadh")}
        rec["chain"] = {v: chain_factors(fe[lc], rec["tips_m"]["shell"], rec["tips_m"][v], bd[v][lc]) for v in ("adh", "noadh", "deck")}
        rec["band_delta_m"] = {v: [float(a - b) for a, b in zip(rec["band_m"]["shell"], rec["band_m"][v], strict=True)] for v in ("adh", "noadh", "deck")}
        out["eb"][lc] = rec
    return out


def _eb_tip(z, ei, length, lc, load):
    """``l3xm_t7_s2_attrib.eb_tip`` (reused), lc in LC2 / LC3 so the mass is not read."""
    from l3xm_t7_s2_attrib import eb_tip

    z = np.asarray(z, float)
    return eb_tip(z, np.asarray(ei, float), np.zeros_like(z), length, lc, load)


# ------------------------------------------------------------------------------------------------ report
def _pct(x):
    return "n/a" if x is None else f"{100.0 * (x - 1.0):+.2f}"


def render_table(res):
    """table.md from the result dict (numbers only; the generated lines say what each factor is, not what it means)."""
    L = []
    w = L.append
    w(f"# T13 (S9) shell EI vs BD+SONATA EI, {res['blade']} N{res['chord_divisions']}")
    w("")
    w(f"mesh: {res['mesh']}")
    w(f"shell EI: {res['shell_source']}; blade length {res['blade_length_m']} m; stations {len(res['z_m'])} (z {res['z_m'][0]:.2f}-{res['z_m'][-1]:.2f} m)")
    w(f"axes: {res['axes']}")
    w("")
    for ref, label in (("", "principal (spec)"), ("_lc", "load-case (frame check)")):
        for name, title in (("shell_over_adh", "shell / SONATA-adh"), ("shell_over_noadh", "shell / SONATA-noadh"), ("shell_over_deck", "shell / deck"),
                            ("adh_over_deck", "SONATA-adh / deck"), ("noadh_over_deck", "SONATA-noadh / deck")):
            key = name + ref if ref == "" or name.startswith("shell") else None
            if key is None:
                continue
            w(f"## {title}, {label} columns: band mean (min-max) of the station ratio")
            w("")
            w("| band (z/L) | n | flap | edge |")
            w("|---|---|---|---|")
            for bf, be in zip(res["bands"][key]["flap"], res["bands"][key]["edge"], strict=True):
                def f(b):
                    return "n/a" if b["mean"] is None else f"{b['mean']:.3f} ({b['min']:.3f}-{b['max']:.3f})"
                w(f"| {bf['band'][0]:g}-{bf['band'][1]:g} | {bf['n']} | {f(bf)} | {f(be)} |")
            w("")
    for lc, rec in res["eb"].items():
        w(f"## {lc} ({rec['ei']} EI), load {rec['load']:.6g}: EB tips on the shell stations [m]")
        w("")
        w("| EI of | EB tip | per band (0-.1, .1-.2, .2-.5, .5-.85, .85-1) | EB on native stations |")
        w("|---|---|---|---|")
        for v in ("shell", "deck", "adh", "noadh"):
            nat = rec["native_m"].get(v)
            w(f"| {v} | {rec['tips_m'][v]:.4f} | {', '.join(f'{x:.3f}' for x in rec['band_m'][v])} | {'-' if nat is None else f'{nat:.4f}'} |")
        w("")
        w("per-band EB(shell EI) - EB(other EI) [m] (positive = the shell EI is the more flexible one there):")
        w("")
        for v in ("adh", "noadh", "deck"):
            tot = sum(rec["band_delta_m"][v])
            w(f"- vs {v}: {', '.join(f'{x:+.3f}' for x in rec['band_delta_m'][v])}  (sum {tot:+.3f} m = {rec['tips_m']['shell'] - rec['tips_m'][v]:+.3f})")
        w("")
        w(f"chain FE_shell {rec['fe_shell_m']:.4f} m (`{res['fe_source']}`), BD tips from `{res['bd_source']}`")
        w("")
        w("| vs | FE/EB_shell | EB_shell/EB_X | EB_X/BD_X | product | measured FE/BD | product/measured-1 |")
        w("|---|---|---|---|---|---|---|")
        for v in ("adh", "noadh", "deck"):
            c = rec["chain"][v]
            w(f"| {v} | {c['shell_only_excess']:.4f} ({_pct(c['shell_only_excess'])} %) | {c['ei_side']:.4f} ({_pct(c['ei_side'])} %) | {c['beam_model_residual']:.4f} "
              f"({_pct(c['beam_model_residual'])} %) | {c['product']:.5f} | {c['measured']:.5f} ({_pct(c['measured'])} %) | {c['product_over_measured_minus_1']:.1e} |")
        w("")
    return "\n".join(L) + "\n"


AXES = ("shell: tangent-frame EI = |M| / kappa, with M the moment of the global tip force (+Y flap, +X edge) about the edge axis (global X projected normal to the "
        "station tangent) resp. the flap axis (tangent x edge) and kappa the rate of the station rigid rotation about that axis (twist NOT removed: the axes are the "
        "untwisted global ones); BD deck and SONATA 'principal': ei_flap_ec / ei_edge_ec of beam_reference.load_beamdyn_blade = smaller / larger eigenvalue of K[3:5,3:5] "
        "- k k^T / K33 (k = K[2,3:5]), i.e. the elastic-centre principal bending stiffness of the section frame; 'load_case': 1 / K^-1[4,4] resp. [3,3] of the full 6x6 "
        "(the deck column of the S-1 test's load-case reference).")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument("--reuse-shell", action="store_true", help="read the shell EI arrays from an existing ei_sonata/result.json instead of re-running the mesh")
    ap.add_argument("--mass-profile", action="store_true", help="only: write ei_sonata/mass_profile.json (shell / deck / SONATA mass per span band) from compute_s1; "
                    "result.json and table.md are not touched")
    a = ap.parse_args(argv)
    if a.mass_profile and a.reuse_shell:
        ap.error("--mass-profile cannot be combined with --reuse-shell (the mass profile always re-runs the shell; it is not stored in result.json)")
    run = B.Run.from_args(a)
    blade = run.blade
    if blade.key not in SONATA_BLADES:
        raise SystemExit(f"{blade.key}: no BD+SONATA blade files configured ({', '.join(SONATA_BLADES)})")
    t0 = time.time()
    repo = B.REPO
    out_dir = run.make("ei_sonata")
    if a.mass_profile:
        import l3xm_shell_s1 as S1

        ident, r = S1.compute_s1(run)
        zm = np.asarray(r["z_mass"], float)
        models = {"shell": np.asarray(r["mass"], float), "deck": load_mass_column(blade.bd_blade, blade.blade_length_m, zm)}
        for v in VARIANTS:
            models[v] = load_mass_column(repo / SONATA_BLADES[blade.key][v], blade.blade_length_m, zm)
        rows = mass_band_table(zm, models, blade.blade_length_m)
        doc = {"blade": blade.key, "chord_divisions": run.n, "mesh": ident, "jobid": os.environ.get("SLURM_JOB_ID"), "z_mass_m": [float(x) for x in zm],
               "z_first_m": float(zm[0]), "z_last_m": float(zm[-1]), "blade_length_m": blade.blade_length_m, "bands": rows,
               "mass_per_length": {k: [float(x) for x in v] for k, v in models.items()},
               "note": "mass per length of shell (compute_s1 sec.mass_dens at sec.z) and of the BD deck / SONATA blade files interpolated to the same z; kg per band by trapezoid inside the station range"}
        (out_dir / "mass_profile.json").write_text(json.dumps(doc, indent=1) + "\n")
        for rec in rows:
            print(rec["band"], {k: (None if x is None else round(x, 1)) for k, x in rec["kg"].items()}, rec["first_over"])
        return
    z = None
    if a.reuse_shell:
        old = json.loads((out_dir / "result.json").read_text())
        z, shell, ident, source = np.asarray(old["z_m"], float), old["ei"]["shell"], old["mesh"], f"reused from {out_dir / 'result.json'} (job {old.get('jobid')})"
        jobid = old.get("jobid")
    else:
        import l3xm_shell_s1 as S1

        ident, r = S1.compute_s1(run)
        z, shell = np.asarray(r["z"], float), {"flap": np.asarray(r["ei_flap"], float), "edge": np.asarray(r["ei_edge"], float)}
        source = "l3xm_shell_s1.compute_s1 (tangent frame, ei_from_static_response), run by this tool"
        jobid = os.environ.get("SLURM_JOB_ID")
    cols = {"deck": load_ei_columns(blade.bd_blade, blade.blade_length_m, z)}
    files = {"deck": {"path": str(blade.bd_blade), "sha256": _sha(blade.bd_blade)}}
    for v in VARIANTS:
        p = repo / SONATA_BLADES[blade.key][v]
        cols[v] = load_ei_columns(p, blade.blade_length_m, z)
        files[v] = {"path": str(p), "sha256": _sha(p)}
    loads_spec = blade.s2_load_specs()
    loads = {"LC2": loads_spec["LC2"]["value"][1], "LC3": loads_spec["LC3"]["value"][0]}
    fe, fe_src, fe_mesh = fe_tips(run)
    if fe_mesh != ident:
        raise SystemExit(f"mesh identity of s2_shell differs from the S-1 mesh:\n  {fe_mesh}\n  {ident}")
    bd, bd_src = bd_tips(blade.key, repo)
    res = analyse(blade, z, shell, cols, fe, bd, loads)
    res.update({"blade": blade.key, "chord_divisions": run.n, "mesh": ident, "jobid": jobid, "shell_source": source, "axes": AXES, "bd_files": files,
                "fe_source": fe_src, "bd_source": bd_src, "s2_factors": dict(blade.require("s2_factors")), "elapsed_s": time.time() - t0})
    (out_dir / "result.json").write_text(json.dumps(res, indent=1) + "\n")
    (out_dir / "table.md").write_text(render_table(res))
    print((out_dir / "table.md").read_text())


if __name__ == "__main__":
    main()
