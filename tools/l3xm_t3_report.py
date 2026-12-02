# ruff: noqa: ISC004
"""Shell vs CalculiX report: assemble the ``s2_shell`` / ``modal_shell`` / ``s2_ccx`` / ``modal_ccx_*`` result files of one run (and the npz
fields/modes in ``$SCRATCH/tmp/l3xm/<blade>/N<N>/``) into one table.

    python tools/l3xm_t3_report.py [--blade iea15 --chord-divisions 20] [--out-root R] [--shell-root S]     (numpy only)

``--shell-root`` reads the shell results from another output root than the CalculiX ones (default: the same ``--out-root``).
Writes ``logs/l3xm/<blade>/N<N>/report_ccx/table.md`` and ``report.json``.  Every measured number in the text is read from the result files
of the run (element counts, clamp-set size, omega^2, preload, force balance, mode identity, the spin-softening comparison); the only fixed text
is the description of the configuration, which carries no measurement.

Columns: quantity | shell | CCX | BD deck | shell/CCX % (signed, shell/CCX - 1) | CCX vs BD % | shell vs BD %.
Mode identity is checked two ways: the beam-projection label of ``classify_modes`` (the S-4 classifier) and the MAC of the nodal translations of
the corner nodes (unweighted) between each CCX family mode and every shell mode of the same case.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import l3xm_blade as B
import l3xm_t3_common as C
import numpy as np


def load(p):
    p = Path(p)
    return json.loads(p.read_text()) if p.exists() else None


def pct(a, b):
    return None if a is None or b is None or b == 0 else (a / b - 1.0) * 100.0


def fmt(v, nd=6):
    return "n/a" if v is None else f"{v:.{nd}f}"


def fp(v):
    return "n/a" if v is None else f"{v:+.3f}"


def mac(a, b):
    a, b = a.reshape(len(a), -1), b.reshape(len(b), -1)
    num = (a @ b.T) ** 2
    return num / (np.einsum("ij,ij->i", a, a)[:, None] * np.einsum("ij,ij->i", b, b)[None, :])


def mode_rows(shell, ccx, bd, shell_extra=None):
    """One row per family: (family, shell, shell without K_SP, CCX, BD, shell/CCX %, CCX/BD %, shell/BD %, shell-noKSP/CCX %)."""
    rows = []
    sf, cf = shell["families"], ccx["families"]
    for fam, _, _ in C.FAMILIES:
        s, c, b = sf.get(fam), cf.get(fam), (bd or {}).get(fam)
        extra = shell_extra["families"].get(fam) if shell_extra else None
        rows.append((fam, s, extra, c, b, pct(s, c), pct(c, b), pct(s, b), pct(extra, c) if shell_extra else None))
    return rows


def identity(shell_npz, ccx_npz, shell_json, ccx_json):
    """For every family mode of CCX: its label, the shell mode of the same family and the best-MAC shell mode."""
    if not (shell_npz.exists() and ccx_npz.exists()):
        return []
    sh, cx = np.load(shell_npz), np.load(ccx_npz)
    m = mac(cx["trans"], sh["trans"])
    out = []
    for fam, direction, order in C.FAMILIES:
        cand = sorted((f, i) for i, (f, lab) in enumerate(zip(ccx_json["freqs_hz"], ccx_json["labels"], strict=True)) if lab == direction)
        scand = sorted((f, i) for i, (f, lab) in enumerate(zip(shell_json["freqs_hz"], shell_json["labels"], strict=True)) if lab == direction)
        if len(cand) < order:
            out.append((fam, None))
            continue
        ci = cand[order - 1][1]
        best = int(np.argmax(m[ci]))
        si = scand[order - 1][1] if len(scand) >= order else None
        out.append((fam, {"ccx_mode": ci + 1, "ccx_label": ccx_json["labels"][ci], "best_shell_mode": best + 1,
                          "best_shell_label": shell_json["labels"][best], "best_shell_Hz": shell_json["freqs_hz"][best],
                          "MAC_best": float(m[ci, best]), "same_family_shell_mode": None if si is None else si + 1,
                          "MAC_same_family": None if si is None else float(m[ci, si]),
                          "freq_pair_pct": pct(ccx_json["freqs_hz"][ci], shell_json["freqs_hz"][best])}))
    return out


def deck_modes(blade, key):
    return blade.bd_modes_parked if key == "parked" else blade.bd_modes_rated


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument("--shell-root", default=None, help="output root of the shell results (modal_shell, s2_shell); default = --out-root")
    args = ap.parse_args(argv)
    run = B.Run.from_args(args)
    shell_run = run if args.shell_root is None else B.Run(run.blade, run.n, Path(args.shell_root))
    blade, n = run.blade, run.n
    sm, ss = load(shell_run.dir("modal_shell") / "result.json"), load(shell_run.dir("s2_shell") / "result.json")
    cp, cr = load(run.dir("modal_ccx_parked") / "result.json"), load(run.dir("modal_ccx_rated") / "result.json")
    cs = load(run.dir("s2_ccx") / "result.json")
    rc = load(run.dir("rootcheck") / "result.json")
    big = run.big()
    L = [f"# {blade.label}: CalculiX vs shell, windIO v2 yaml `{blade.yaml.relative_to(B.REPO)}`, gmsh chord-scaled N{n} AR 1 (same mesh, same material)", ""]
    rep = {"blade": blade.key, "chord_divisions": n}
    mesh_line = (ss or sm or cs or cp or cr or {}).get("mesh")
    L += [f"mesh: `{mesh_line}`", ""]
    ref = cs or cp or cr
    if ref:
        L += [f"CCX element: {ref['element']}; elements {ref['elements']}; ccx binary `{ref['ccx']}`", "",
              f"CCX through-thickness law of the deck writer: `{ref.get('through_thickness', '3d (field absent: a run before the writer option, commit b573879d)')}`", ""]

    # ----------------------------------------------------------------------------------------- modes
    for title, key, ccx, extra, ccx_npz in (
            ("Parked (0 rpm, clamped RootNodes, no gravity)", "parked", cp, None, "ccx_modal_ccx_parked_modes.npz"),
            (f"Rated {blade.rated_rpm:g} rpm (centrifugal prestress)", "rated", cr, "rated_noKSP", "ccx_modal_ccx_rated_modes.npz")):
        if not (sm and ccx and key in sm["cases"]):
            L += [f"## {title}", "", "not available (missing result file)", ""]
            continue
        sh = sm["cases"][key]
        sx = sm["cases"].get(extra) if extra else None
        bd = deck_modes(blade, key)
        rows = mode_rows(sh, ccx, bd, sx)
        L += [f"## {title}", ""]
        if sx:
            L += [f"| mode | shell N{n} (K+KG+KSP) | shell N{n} (K+KG, no KSP) | CCX N{n} | BD deck | shell/CCX % | shell(noKSP)/CCX % | CCX vs BD % | shell vs BD % |",
                  "|---|---|---|---|---|---|---|---|---|"]
            for fam, s, e, c, b, sc, cb, sb, ec in rows:
                L.append(f"| {fam} | {fmt(s)} | {fmt(e)} | {fmt(c)} | {fmt(b, 5)} | {fp(sc)} | {fp(ec)} | {fp(cb)} | {fp(sb)} |")
        else:
            L += [f"| mode | shell N{n} | CCX N{n} | BD deck | shell/CCX % | CCX vs BD % | shell vs BD % |", "|---|---|---|---|---|---|---|"]
            for fam, s, _e, c, b, sc, cb, sb, _ec in rows:
                L.append(f"| {fam} | {fmt(s)} | {fmt(c)} | {fmt(b, 5)} | {fp(sc)} | {fp(cb)} | {fp(sb)} |")
        L.append("")
        rep[key] = {"rows": [list(r) for r in rows]}
        for extra_key, shell_case in [("vs_shell", key)] + ([("vs_shell_noKSP", extra)] if sx else []):
            idr = identity(big / f"shell_modal_{shell_case}_modes.npz", big / ccx_npz, sm["cases"][shell_case], ccx)
            if idr:
                L += [f"Mode identity, CCX {key} vs shell `{shell_case}` (label = S-4 beam-projection classifier; MAC on corner-node translations):", "",
                      "| family | CCX mode # (label) | best-MAC shell mode # (label, Hz) | MAC best | shell mode # of same family | MAC same family | CCX vs best-MAC shell % |",
                      "|---|---|---|---|---|---|---|"]
                for fam, r in idr:
                    if r is None:
                        L.append(f"| {fam} | not found | | | | | |")
                        continue
                    L.append(f"| {fam} | {r['ccx_mode']} ({r['ccx_label']}) | {r['best_shell_mode']} ({r['best_shell_label']}, {r['best_shell_Hz']:.6f}) | "
                             f"{r['MAC_best']:.4f} | {r['same_family_shell_mode']} | {fmt(r['MAC_same_family'], 4)} | {fp(r['freq_pair_pct'])} |")
                L.append("")
                rep[key][extra_key] = idr
        L += [f"CCX labels {ccx['labels']}; CCX freqs {[round(f, 6) for f in ccx['freqs_hz']]}", f"shell labels {sh['labels']}; shell freqs {[round(f, 6) for f in sh['freqs_hz']]}", ""]
        if key == "rated":
            L += [f"CCX preload step (linear *STATIC, *DLOAD CENTRIF omega^2 = {ccx.get('omega2_rad2_s2', float('nan')):.6g} rad^2/s^2): {ccx.get('static_preload')}", ""]

    # ----------------------------------------------------------------------------------------- S-2
    L += ["## S-2 LC1-LC4 tip deflection (linear static, clamped RootNodes, same nodal loads; asserted metric = arc-weighted TipNodes ring mean)", ""]
    if ss and cs:
        factors = ss["s2_factors"]
        L += ["| case (component) | load multiplier | shell [m] | CCX [m] | BD deck at this load [m] | shell/CCX % | CCX vs BD % | shell vs BD % | shell/CCX % (argmax-z node) | shell/CCX % (unweighted ring) |",
              "|---|---|---|---|---|---|---|---|---|---|"]
        rep["s2"] = {}
        for lc, spec in B.S2_CASES.items():
            k = spec["comp"]
            s = ss["cases"][lc]["test"]["ring"][k]
            c = cs["tip"][lc]["ring"][k]
            nominal = (blade.bd_static_nominal or {}).get(lc)
            b = None if nominal is None else nominal * factors[lc]
            sn, cn = ss["cases"][lc]["test"]["node"][k], cs["tip"][lc]["node"][k]
            sp, cpl = ss["cases"][lc]["test"]["ring_plain"][k], cs["tip"][lc]["ring_plain"][k]
            L.append(f"| {lc} {spec['name']} (u{'xy'[k]}) | {factors[lc]:.6g} | {fmt(s)} | {fmt(c)} | {fmt(b)} | {fp(pct(s, c))} | {fp(pct(c, b))} | {fp(pct(s, b))} | {fp(pct(sn, cn))} | {fp(pct(sp, cpl))} |")
            rep["s2"][lc] = {"shell": s, "ccx": c, "bd": b, "factor": factors[lc], "shell_vs_ccx_pct": pct(s, c), "ccx_vs_bd_pct": pct(c, b), "shell_vs_bd_pct": pct(s, b)}
        L.append("")
        shf, ccf = big / "shell_static_fields.npz", big / "ccx_static_LC1_LC2_LC3_LC4_fields.npz"
        if shf.exists() and ccf.exists():
            a, b2 = np.load(shf), np.load(ccf)
            rf = cs.get("rf_total_N", [])
            L += ["Whole-field agreement (all corner nodes): max |u_shell - u_ccx| / max |u_shell|, and the force balance of CCX (reaction at RootNodes + applied resultant, relative to applied):", "",
                  "| case | max-field rel diff | CCX root reaction [N] | applied resultant [N] | (reaction + applied) / applied (dominant axis) |", "|---|---|---|---|---|"]
            for i, lc in enumerate(B.LCS):
                d = float(np.nanmax(np.abs(a[lc] - b2[lc])) / np.abs(a[lc]).max())
                applied = cs["applied_resultant_N"][lc]
                bal = None
                if i < len(rf) and lc != "LC1":
                    k = B.S2_CASES[lc]["comp"]
                    bal = (rf[i][k] + applied[k]) / applied[k] if applied[k] else None
                L.append(f"| {lc} | {d:.3e} | {rf[i] if i < len(rf) else 'n/a'} | {applied} | {'n/a' if bal is None else f'{bal:.3e}'} |")
                rep["s2"][lc]["field_rel_diff"] = d
                rep["s2"][lc]["balance_rel"] = bal
            L.append("")
            if rf and sm and "LC1" in cs.get("loads", {}):
                g = -cs["loads"]["LC1"]["value"][1]
                m_ccx = abs(rf[0][1]) / g
                L += [f"LC1: CCX |RF_y|/g = {m_ccx:.1f} kg vs shell mass {sm['mass_kg']:.1f} kg ({fp(pct(m_ccx, sm['mass_kg']))} %); g = {g:.6g} m/s^2 (the blade's LC1 multiplier).", ""]
                rep["mass"] = {"ccx_kg": m_ccx, "shell_kg": sm["mass_kg"]}
        if rc:
            L += [f"Root check: {rc['LC4_force_on_root_nodes_N']:.1f} N of the {rc['LC4_total_N']:.1f} N LC4 resultant is applied on the {rc['root_nodes']} clamped root nodes "
                  f"(never reaches the structure); the gravity share on the root rows of the shell M is {rc['gravity_on_root_rows_N']:.1f} N "
                  f"({rc['mass_rows_of_root_nodes_kg']:.1f} kg of {rc['mass_total_kg']:.1f} kg).", ""]
    else:
        L += ["not available (missing result file)", ""]

    # ----------------------------------------------------------------------------------------- run times
    L += ["## Runs", "", "| run | job | wall s (ccx / script) | ntasks (OMP) |", "|---|---|---|---|"]
    for nm, j in (("shell static", ss), ("shell modal", sm), ("ccx static", cs), ("ccx parked", cp), ("ccx rated", cr)):
        if j:
            L.append(f"| {nm} | {j.get('jobid')} | {j.get('ccx_wall_s', '-')} / {j.get('elapsed_s', '-')} | {j.get('omp', '-')} |")

    # ----------------------------------------------------------------------------------------- measured facts and configuration
    facts = []
    if ref:
        facts.append(f"- Mesh sizes: {ref['nodes']} corner nodes, elements {ref['elements']}; clamp set = {ref.get('root_corner_nodes', 'n/a')} corner nodes (+ their midside nodes in CCX); "
                     f"tip ring = {ref.get('tip_ring_nodes', 'n/a')} nodes.")
    if cr and sm and "rated" in sm["cases"] and "rated_noKSP" in sm["cases"]:
        s_k, s_n, c_r = sm["cases"]["rated"]["families"].get("1E"), sm["cases"]["rated_noKSP"]["families"].get("1E"), cr["families"].get("1E")
        if None not in (s_k, s_n, c_r):
            nearer = "with" if abs(pct(c_r, s_k)) < abs(pct(c_r, s_n)) else "without"
            facts.append(f"- Spin softening: rated 1E CCX {c_r:.6f} Hz vs shell with K_SP {s_k:.6f} ({fp(pct(s_k, c_r))} %) and without K_SP {s_n:.6f} ({fp(pct(s_n, c_r))} %): "
                         f"CCX is closer to the shell {nearer} K_SP.")
    n_same = n_all = 0
    for key in ("parked", "rated"):
        for kind in ("vs_shell", "vs_shell_noKSP"):
            for _fam, r in rep.get(key, {}).get(kind, []):
                if r is not None:
                    n_all += 1
                    n_same += int(r["best_shell_mode"] == r["same_family_shell_mode"])
    if n_all:
        facts.append(f"- Mode identity: the best-MAC shell mode is the same-family shell mode in {n_same} of {n_all} family pairs.")
    L += ["", "## Measured facts (read from the result files)", ""] + (facts or ["- none: no result file available"])
    L += ["", "## Configuration and differences (read before using the table)", "",
          f"- Mesh: gmsh chord-scaled N={n}, AR=1, min_band 2/1.0, the blade's official windIO v2 yaml, skin on the mid-surface (`build_v2_blade(0.25, skin_reference=\"mid\")` with"
          " `V2_BLADE_CHORD_DIVISIONS=N`, the call of the S-4 and S-2 tests); the S-4 (S-2) numbers are the tests' own code on that mesh.",
          "- CCX element: S8R on quads and S6 on triangles, same corner nodes as the shell (midside nodes added by `write_ccx_mesh(quadratic=True)`),"
          " `*SHELL SECTION, COMPOSITE` per ply from the same `build_rust_properties` laminates; the shell is MITC4/MITC3 on the same corners. S4R was not run.",
          "- Parked modes: clamped RootNodes, no gravity, 12 modes; CCX `*FREQUENCY`.",
          "- Rated modes (CCX): linear `*STATIC` with `*DLOAD CENTRIF` (omega^2 of the rated rpm above), axis +y through the origin, no hub radius, no precone/prebend"
          " (= what the shell S-4 rated case applies: `rotation_center = 0`, `AXIS = +y`), then `*STEP, PERTURBATION` + `*FREQUENCY` (the card sequence of"
          " `tools/t6_ccx_centrifugal_buckling.py`). A `*STEP, NLGEOM` preload diverged on IEA-15 (odd/tasks/l3-cross-model-multiblade.md L6); not attempted here.",
          "- Prestress/linearisation differences vs the shell: shell = K + K_G (membrane stress of a LINEAR static centrifugal solve on the undeformed mesh) + K_SP"
          " (= -w^2 M_perp, written explicitly); CCX linearises on the statically displaced geometry and takes its stiffness from the perturbation step. Neither has Coriolis."
          " Which shell variant CCX follows is in the measured facts above.",
          f"- The reference rotating decks (BD p20 / ED MBC3) carry a hub radius ({blade.hub_radius_m:g} m for this blade) and a precone that neither the shell nor this CCX run has"
          " (S-4 test docstring, K10.4, measured the hub effect on IEA-15).",
          "- BD deck columns: the recorded deck values of the blade configuration (`l3xm_blade.py`; `n/a` where none is recorded). The rated BD 1E is printed-only in the S-4 test"
          " (an in-plane artefact of the BD driver); BD rated modal fails on IEA-15 (BD_CheckRotMat, validation-l3-b3-audit.md:605).",
          "- S-2: loads are those of `Blade.s2_load_specs` (the S-2 test's cases at the blade's load multipliers): LC1 gravity (`*DLOAD GRAV` in CCX, `BodyForce` in the shell), LC2/LC3 a tip force over the"
          " TipNodes ring with the `arc` weights (corner nodes only), LC4 a distributed load over 60 z-slices with `area` shares (all corner nodes). The nodal vectors written into the CCX deck were solved by the shell and"
          " reproduce the test's tip readings (`s2_shell/result.json`: `rel_dev_vector_vs_test`). Reading: arc-weighted TipNodes ring mean of the dominant component (`ring`); the argmax-z node and the unweighted ring are the two other columns."
          " Linear static for both; a large linear tip deflection is a linear-vs-linear stiffness check only, as in the test.",
          "- CCX force balance: the root reaction (`*NODE PRINT, TOTALS=ONLY, RF` at the clamp set) is compared with the applied resultant in the table above; the share applied on the clamped nodes themselves"
          " never reaches the structure (root check, if run).",
          "- Mode identity: label of the S-4 beam-projection classifier on the CCX corner-node translations AND MAC (unweighted, corner-node translations) against every shell mode; the table lists the shell mode with the best MAC."
          " The classifier thresholds were calibrated on IEA-15 (S-4 docstring): on another blade the labels are a finding to read, not a given.",
          ""]
    out = run.make("report_ccx")
    (out / "table.md").write_text("\n".join(L) + "\n")
    (out / "report.json").write_text(json.dumps(rep, indent=1, default=float) + "\n")
    print("\n".join(L))
    B.print_todos(blade)


if __name__ == "__main__":
    main()
