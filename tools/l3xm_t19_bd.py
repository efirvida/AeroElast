"""T19 (odd/tasks/l3-cross-model-multiblade.md, S15, question 2 and 3): OpenFAST BeamDyn on property sets built from the same SONATA 6x6 of IEA-3.4, one substitution at a time.

    scripts/aeroenv.sh python tools/l3xm_t19_bd.py prep                                  # blade files (numpy only) + provenance
    scripts/aeroenv.sh python tools/l3xm_t19_bd.py run --variants son40 son40_clt ...    # parked modal (p20) + static LC1-LC4 (p60, scale 1e-4) per variant
    scripts/aeroenv.sh python tools/l3xm_t19_bd.py report                                # logs/l3xm/t19/bd/report/{results.json,table.md}

Every variant differs from the others ONLY in the distributed properties of the BeamDyn blade file; the harness (primary file, p20 modal / p60 driver, MBC3 post-processing, LC loads and
their S5 scaling) is that of ``l3xm_t2_run`` (the code that produced the deck / SON-a / SON-w columns of the cross-model table), reused unchanged; the control ``deck_rewritten`` is the deck
6x6 through this tool's own writer and must reproduce the recorded deck numbers.  Variants (all SONATA numbers are the own-adhesive variant at the 40 stations of T10c + T16):

  deck_rewritten    the deck 6x6 (21 stations) written by this tool: pipeline control
  son40             SONATA at its 40 stations (21 + 19 extra in eta 0.02-0.13 and 0.875-0.995): reference RESAMPLING against the 21-station SON-a of the table
  son40_clt         son40 with the principal EI of every station scaled to the plane-cut CLT section of the mesh (flap, edge; ``l3xm_t19_sections``): what the mesh's section says a beam carries
  son_shellz        son40 interpolated at the 49 shell stations (+ eta 0 and 1, the first / last factor held): control of the shell-station grid
  son_shellz_m      son_shellz with the shell mass per length (every entry of M scaled)
  son_shellz_ei     son_shellz with the shell S-1 EI: the factor shell / load-case stiffness of the 6x6 (what the S-1 tip-force extraction reads) applied to the principal values of the
                    bending block (T13's first-order map: its principal and load-case ratios differ by <= 0.4 points in the band means)
  son_shellz_ei_b0 / _b1 / _b2   the shell EI only where eta is in 0-0.2 / 0.2-0.85 / 0.85-1 (the factor is 1 elsewhere): where along the span the EI difference acts
  son_shellz_m_ei   both
  son40_gj085 / gj058 / gj050   son40 with the torque load-case stiffness x 0.85 / x 0.584 / x 0.50 (sensitivity: the shell S-1 GJ band mean is -14.8 % of the deck at N20; 0.584 = 1 / 1.712,
                    the N20 S-7 shell / beam twist ratio read as a torsion stiffness)
  son40_ea103         son40 with the EA of the 3.92 % the shell S-1 reads above SONATA (K33 x 1.0392; sensitivity)

S-2 tips are the response per nominal load times ``Blade.s2_factors`` (as ``l3xm_t2_run.report``); modal values are the first four parked frequencies of the p20 linearisation.
Nothing runs at import.  Run through ``scripts/aeroenv.sh``.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l3xm_blade as B  # noqa: E402
import l3xm_t2_run as T2  # noqa: E402
from l3xm_t19_sections import interp_6x6, load_6x6_stations, schur_bending  # noqa: E402

OUT = REPO / "logs/l3xm/t19/bd"
SONATA_DIRS = ("logs/l3xm/iea34/t16/sonata/base", "logs/l3xm/iea34/sonata/base")
SECTIONS = REPO / "logs/l3xm/t19/sections/result.json"
VARIANTS = ("deck_rewritten", "son40", "son40_clt", "son_shellz", "son_shellz_m", "son_shellz_ei", "son_shellz_ei_b0", "son_shellz_ei_b1", "son_shellz_ei_b2", "son_shellz_m_ei",
            "son40_gj085", "son40_gj058", "son40_gj050", "son40_ea103")
BAND_EDGES = (0.0, 0.2, 0.85, 1.0)  #: eta limits of the band-limited substitutions ``_b0`` (0-0.2 L), ``_b1`` (0.2-0.85 L), ``_b2`` (0.85-1 L)
LC_FLAP, LC_EDGE, LC_GJ = 4, 3, 5  # 0-based rows of the 6x6 whose load-case stiffness is the flap EI, the edge EI, GJ


# ------------------------------------------------------------------------------------------------ pure functions
def load_case(K, index):
    """Stiffness of the load case "resultant ``index`` alone" of every 6x6 in ``K`` (n, 6, 6): 1 / (K^-1)[index, index]."""
    return 1.0 / np.linalg.inv(np.asarray(K, float))[..., index, index]


def scale_principal_ei(K, s_flap, s_edge):
    """``K`` (6, 6) with the principal bending stiffnesses of its Schur block (flap = the smaller) multiplied by ``s_flap`` / ``s_edge``: the block ``K[3:5, 3:5]`` changes by
    ``V diag(w_lo (s_flap - 1), w_hi (s_edge - 1)) V^T``; the axial-bending coupling (the elastic-centre offsets), shear, torsion and the principal axes are unchanged."""
    K = np.array(K, float)
    w, v = np.linalg.eigh(schur_bending(K))
    K[3:5, 3:5] += v @ np.diag([w[0] * (s_flap - 1.0), w[1] * (s_edge - 1.0)]) @ v.T
    return K


def scale_gj(K, gj_target_over_lc):
    """``K`` with K66 changed so that the torque load-case stiffness is ``gj_target_over_lc`` times its value."""
    K = np.array(K, float)
    lc = float(load_case(K, LC_GJ))
    K[5, 5] += (gj_target_over_lc - 1.0) * lc
    return K


def station_scales(z_src, ratio, eta, length):
    """``ratio`` (given at the span coordinates ``z_src`` [m]) at ``eta``: linear inside, held constant outside (the first / last station value)."""
    return np.interp(np.asarray(eta, float) * length, np.asarray(z_src, float), np.asarray(ratio, float))


def build_variant(name, sec, eta_s, Ks, Ms, eta_d, Kd, Md, length):
    """``(eta, K, M)`` of the BeamDyn blade of ``name``; ``sec`` = the ``result.json`` of ``l3xm_t19_sections``."""
    if name == "deck_rewritten":
        return eta_d, Kd, Md
    if name == "son40":
        return eta_s, Ks, Ms
    if name == "son40_clt":
        K = np.array([scale_principal_ei(k, r["clt"]["ei_flap"] / r["son"]["ei_flap"], r["clt"]["ei_edge"] / r["son"]["ei_edge"]) for k, r in zip(Ks, sec["rows"], strict=True)])
        return eta_s, K, Ms
    if name in ("son40_gj085", "son40_gj058", "son40_gj050"):
        f = {"son40_gj085": 0.85, "son40_gj058": 1.0 / 1.7123347965034217, "son40_gj050": 0.50}[name]
        return eta_s, np.array([scale_gj(k, f) for k in Ks]), Ms
    if name == "son40_ea103":
        K = np.array(Ks)
        K[:, 2, 2] *= 1.0392
        return eta_s, K, Ms
    if not name.startswith("son_shellz"):
        raise ValueError(name)
    sh = sec["shell_s1"]
    z = np.asarray(sh["z"], float)
    eta = np.concatenate([[0.0], z / length, [1.0]])  # the first / last station values are held to the ends
    K, M = interp_6x6(eta_s, Ks, Ms, eta)
    if name == "son_shellz":
        return eta, K, M
    use_m, use_ei = "_m" in name[10:].replace("_ei_b", "_x"), "_ei" in name
    band = None if "_ei_b" not in name else int(name[-1])
    if use_m:
        zm = np.asarray(sh["z_mass"], float)
        r = np.asarray(sh["shell"]["mass"], float) / np.interp(zm, eta * length, M[:, 0, 0])
        M = M * station_scales(zm, r, eta, length)[:, None, None]
    if use_ei:
        sf = np.asarray(sh["shell"]["ei_flap"], float) / np.interp(z, eta * length, load_case(K, LC_FLAP))
        se = np.asarray(sh["shell"]["ei_edge"], float) / np.interp(z, eta * length, load_case(K, LC_EDGE))
        sf, se = station_scales(z, sf, eta, length), station_scales(z, se, eta, length)
        if band is not None:  # band-limited: the factor 1 outside the band (a station on a band edge belongs to the band above, the last closed)
            inside = (eta >= BAND_EDGES[band]) & ((eta < BAND_EDGES[band + 1]) | (band == 2))
            sf, se = np.where(inside, sf, 1.0), np.where(inside, se, 1.0)
        K = np.array([scale_principal_ei(k, a, b) for k, a, b in zip(K, sf, se, strict=True)])
    return eta, K, M


# ------------------------------------------------------------------------------------------------ run
RUNS = ("runs", "runs_b")  #: output roots searched by ``report`` (a root whose first attempt failed cannot be reused: the harness refuses an existing case directory)


def context(runs="runs"):
    blade = B.get_blade("iea34")
    run = B.Run(blade, 20, OUT / runs)
    sec = json.loads(SECTIONS.read_text())
    eta_s, Ks, Ms = load_6x6_stations([REPO / d for d in SONATA_DIRS], blade.blade_length_m)
    eta_d, Kd, Md = T2.parse_blade(blade.bd_blade)
    return blade, run, sec, (eta_s, Ks, Ms), (eta_d, Kd, Md)


def blade_file(name):
    return OUT / "blades" / f"{name}.dat"


def prep(names):
    blade, _run, sec, (eta_s, Ks, Ms), (eta_d, Kd, Md) = context()
    (OUT / "blades").mkdir(parents=True, exist_ok=True)
    prov = {"yaml_sha256": T2.sha(blade.yaml), "deck": str(blade.bd_blade.relative_to(REPO)), "deck_sha256": T2.sha(blade.bd_blade), "sections_result": str(SECTIONS.relative_to(REPO)),
            "sections_mesh": sec["mesh"], "sonata_dirs": list(SONATA_DIRS), "n_sonata": int(len(eta_s)), "variants": {}}
    for n in names:
        eta, K, M = build_variant(n, sec, eta_s, Ks, Ms, eta_d, Kd, Md, blade.blade_length_m)
        T2.write_blade(blade.bd_blade, blade_file(n), eta, K, M)
        text = blade_file(n).read_text()  # write_blade keeps the deck header: the station count must follow the new station set
        text, hit = re.subn(r"^([ \t]*)\d+([ \t]+station_total)", lambda m: f"{m[1]}{len(eta)}{m[2]}", text, count=1, flags=re.M)
        assert hit == 1, "station_total line not found"
        blade_file(n).write_text(text)
        prov["variants"][n] = {"file": str(blade_file(n).relative_to(REPO)), "sha256": T2.sha(blade_file(n)), "stations": int(len(eta)), "eta_first": float(eta[0]), "eta_last": float(eta[-1])}
    (OUT / "provenance.json").write_text(json.dumps(prov, indent=1) + "\n")
    print(f"{len(names)} blade files written, deck_rewritten control: {'ok' if 'deck_rewritten' in names else 'not requested'}")


def run_variants(names, runs):
    blade, run, *_ = context(runs)
    T2.blade_path = lambda _run, v: blade_file(v)  # the harness reads the blade file through this one function
    for n in names:
        t0 = time.time()
        if not blade_file(n).is_file():
            raise SystemExit(f"{blade_file(n)} missing: run `prep` first")
        T2.modal(run, n)
        T2.static(run, n, [1.0e-4])
        print(f"{n}: done in {time.time() - t0:.0f} s", flush=True)


def collect(run, blade, name):
    m = json.loads((run.dir(f"bd_{name}") / "modal" / f"{name}_0" / "result.json").read_text())
    s = json.loads((run.dir(f"bd_{name}") / "static" / "result.json").read_text())
    tips = {lc: blade.s2_factors[lc] * s["cases"][lc]["0.0001"]["value_m"] for lc in B.LCS}
    return {"modes_hz": m["modes_hz"][:4], "modes_hz_8": m["modes_hz"][:8], "dominant": m["dominant"][:4], "s2_tip_scaled_m": tips, "blade_sha256": m["blade_sha256"]}


def report():
    blade = B.get_blade("iea34")
    ref = json.loads((REPO / "logs/l3xm/iea34/bd/iea34/N20/report_bd/results.json").read_text())
    deck_modes = [r for r in ref["table"] if r["quantity"].startswith("parked")]
    shell_modal = json.loads((REPO / "logs/l3xm/iea34/N20/modal_shell/result.json").read_text())["cases"]["parked"]["families"]
    shell_tip = json.loads((REPO / "logs/l3xm/iea34/N20/s2_shell/result.json").read_text())
    res = {"deck_recorded": {"modes_hz": [r["values"]["deck"] for r in deck_modes], "tips": ref["s2_tip_at_scaled_load_m"]["deck"], "son_a_modes": [r["values"]["adh"] for r in deck_modes],
                             "son_a_tips": ref["s2_tip_at_scaled_load_m"]["adh"], "son_w_modes": [r["values"]["noadh"] for r in deck_modes], "son_w_tips": ref["s2_tip_at_scaled_load_m"]["noadh"]},
           "shell_modes_hz": [shell_modal[k] for k in ("1F", "1E", "2F", "2E")], "shell_s2_source": "logs/l3xm/iea34/N20/s2_shell/result.json (cases.LCn.test.ring[comp])", "variants": {}}
    comp = {lc: shell_tip["cases"][lc]["comp"] for lc in B.LCS}
    res["shell_tips_m"] = {lc: shell_tip["cases"][lc]["test"]["ring"][comp[lc]] for lc in B.LCS}
    for n in VARIANTS:
        res["variants"][n] = None
        for runs in RUNS:
            try:
                res["variants"][n] = {**collect(B.Run(blade, 20, OUT / runs), blade, n), "runs_dir": runs}
                break
            except FileNotFoundError:
                continue
    (OUT / "report").mkdir(parents=True, exist_ok=True)
    (OUT / "report" / "results.json").write_text(json.dumps(res, indent=1) + "\n")
    (OUT / "report" / "table.md").write_text(table_md(res))
    print((OUT / "report" / "table.md").read_text())


def table_md(res):
    """Rows: reference columns of the cross-model table (deck, SON-a, SON-w at 21 stations), every variant, the shell FE; modes in Hz, S-2 tips (scaled loads) in m; % are against the shell FE
    (``variant / shell - 1``, magnitudes) and, in the second table, against the BD deck."""
    d = res["deck_recorded"]
    sh_m, sh_t = res["shell_modes_hz"], {k: abs(v) for k, v in res["shell_tips_m"].items()}
    rows = [("BD deck (21 st, recorded)", d["modes_hz"], [abs(d["tips"][k]) for k in B.LCS]), ("BD SON-a (21 st, recorded)", d["son_a_modes"], [abs(d["son_a_tips"][k]) for k in B.LCS]),
            ("BD SON-w (21 st, recorded)", d["son_w_modes"], [abs(d["son_w_tips"][k]) for k in B.LCS])]
    for n in VARIANTS:
        v = res["variants"][n]
        if v is not None:
            rows.append((n, v["modes_hz"], [abs(v["s2_tip_scaled_m"][k]) for k in B.LCS]))
    rows.append(("shell FE N20", sh_m, [sh_t[k] for k in B.LCS]))
    deck = rows[0]
    L = [f"# T19 BeamDyn property ladder, IEA-3.4 (S-2 tips at the scaled loads; shell FE N20 `{res['shell_s2_source']}`)", ""]
    for title, ref in (("signed % against the shell FE (variant / shell - 1)", rows[-1]), ("signed % against the BD deck (variant / deck - 1)", deck)):
        L += [f"## {title}", "", "| variant | 1F | 1E | 2F | 2E | LC1 | LC2 | LC3 | LC4 |", "|---|---|---|---|---|---|---|---|---|"]
        for name, modes, tips in rows:
            cells = [f"{100 * (x / y - 1):+.2f}" for x, y in zip(list(modes) + list(tips), list(ref[1]) + list(ref[2]), strict=True)]
            L.append(f"| {name} | " + " | ".join(cells) + " |")
        L.append("")
    L += ladder_md(res, rows)
    L += ["## modes 5-8 (Hz; the torsion-containing ones move with GJ)", "", "| variant | m5 | m6 | m7 | m8 |", "|---|---|---|---|---|"]
    for n in VARIANTS:
        v = res["variants"][n]
        if v is not None:
            L.append(f"| {n} | " + " | ".join(f"{x:.4f}" for x in v["modes_hz_8"][4:8]) + " |")
    L += ["", "## absolute values (Hz | m)", "", "| variant | 1F | 1E | 2F | 2E | LC1 | LC2 | LC3 | LC4 |", "|---|---|---|---|---|---|---|---|---|"]
    for name, modes, tips in rows:
        L.append(f"| {name} | " + " | ".join(f"{x:.6f}" for x in modes) + " | " + " | ".join(f"{x:.4f}" for x in tips) + " |")
    return "\n".join(L) + "\n"


def ladder_md(res, rows):
    """Two multiplicative chains per quantity (each factor = ratio of two measured values, the product is the shell FE over BD SON-a exactly):
    (A) SON-a 21 st -> son40 (reference resampling) -> son40_clt (the mesh's CLT section) -> shell FE (what the FE does beyond its own section);
    (B) son40 -> son_shellz (the shell station grid, first / last value held to the ends) -> + shell mass -> + shell EI (S-1) -> shell FE (what is left after the beam carries the shell's EI and mass)."""
    by = {n: (m, t) for n, m, t in rows}
    q = lambda n: list(by[n][0]) + list(by[n][1])  # noqa: E731
    names = ["1F", "1E", "2F", "2E", "LC1", "LC2", "LC3", "LC4"]
    need = ("BD SON-a (21 st, recorded)", "son40", "son40_clt", "son_shellz", "son_shellz_m", "son_shellz_ei", "son_shellz_m_ei", "shell FE N20")
    if any(n not in by for n in need):
        return ["(ladder: variants missing)", ""]
    a, s40, clt, sz, szm, sze, szme, fe = (q(n) for n in need)
    L = ["## ladder A (signed %, each step a ratio of two measured values; the last column is shell FE / BD SON-a 21 st)", "", "| step | " + " | ".join(names) + " |", "|---|" + "---|" * len(names)]
    for label, x, y in (("SON-a 21 st -> son40 (reference resampling)", a, s40), ("son40 -> son40_clt (the mesh's plane-cut CLT EI)", s40, clt), ("son40_clt -> shell FE (the FE beyond its own section)", clt, fe),
                        ("TOTAL shell FE / SON-a 21 st", a, fe)):
        L.append(f"| {label} | " + " | ".join(f"{100 * (v / u - 1):+.2f}" for u, v in zip(x, y, strict=True)) + " |")
    L += ["", "## ladder B (signed %)", "", "| step | " + " | ".join(names) + " |", "|---|" + "---|" * len(names)]
    for label, x, y in (("son40 -> son_shellz (shell station grid, tip value held)", s40, sz), ("son_shellz -> + shell mass", sz, szm), ("son_shellz -> + shell EI (S-1)", sz, sze),
                        ("son_shellz -> + shell mass + EI", sz, szme), ("+ shell mass + EI -> shell FE (remainder: not carried by the beam)", szme, fe), ("TOTAL son40 -> shell FE", s40, fe)):
        L.append(f"| {label} | " + " | ".join(f"{100 * (v / u - 1):+.2f}" for u, v in zip(x, y, strict=True)) + " |")
    L.append("")
    return L


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("action", choices=("prep", "run", "report"))
    ap.add_argument("--variants", nargs="+", default=list(VARIANTS), choices=VARIANTS)
    ap.add_argument("--runs-dir", default="runs", choices=RUNS, help="output root under logs/l3xm/t19/bd for `run`")
    a = ap.parse_args(argv)
    if a.action == "prep":
        prep(a.variants)
    elif a.action == "run":
        run_variants(a.variants, a.runs_dir)
    else:
        report()


if __name__ == "__main__":
    main()
