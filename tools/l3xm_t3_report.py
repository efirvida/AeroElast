# ruff: noqa: ISC004
"""T3 report: assemble logs/l3xm/t3/{shell_static,shell_modal}.json, ccx_* results and the npz fields/modes into one table.

    python tools/l3xm_t3_report.py        (numpy only; writes logs/l3xm/t3/table.md and report.json)

Columns: quantity | shell N20 | CCX N20 | BD deck | shell/CCX % (signed, shell/CCX - 1) | CCX vs BD % | shell vs BD %.
Mode identity is checked two ways: the beam-projection label of ``classify_modes`` (the S-4 classifier) and the MAC of the nodal
translations of the 38 485 corner nodes (unweighted) between each CCX family mode and every shell mode of the same case.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l3xm_t3_common as C  # noqa: E402

D = C.OUT_DIR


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


def mode_rows(case, shell, ccx, bd, shell_extra=None):
    rows, ident = [], []
    sf, cf = shell["families"], ccx["families"]
    for fam, _, _ in C.FAMILIES:
        s, c, b = sf.get(fam), cf.get(fam), bd.get(fam)
        extra = shell_extra["families"].get(fam) if shell_extra else None
        rows.append((fam, s, extra, c, b, pct(s, c), pct(c, b), pct(s, b), pct(extra, c) if shell_extra else None))
    return rows, ident


def identity(case_shell, case_ccx, shell_npz, ccx_npz, shell_json, ccx_json):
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


def main():
    sm, ss = load(D / "shell_modal.json"), load(D / "shell_static.json")
    cp, cr = load(D / "modal_parked" / "result.json"), load(D / "modal_rated_7.56rpm" / "result.json")
    cs = load(D / "static_LC1_LC2_LC3_LC4" / "result.json")
    L = ["# T3: CalculiX vs shell, IEA-15 windIO v2, gmsh chord-scaled N20 AR 1 (same mesh, same material)", ""]
    rep = {}
    mesh_line = (ss or sm or cs or cp or cr or {}).get("mesh")
    L += [f"mesh: `{mesh_line}`", ""]
    if cs or cp or cr:
        ref = cs or cp or cr
        L += [f"CCX element: {ref['element']}; elements {ref['elements']}; ccx binary `{ref['ccx']}`", ""]

    # ----------------------------------------------------------------------------------------- modes
    for title, key, ccx, bd, extra in (("Parked (0 rpm, clamped RootNodes, no gravity)", "parked", cp, C.BD_MODES["parked"], None),
                                       ("Rated 7.56 rpm (centrifugal prestress)", "rated", cr, C.BD_MODES["rated"], "rated_noKSP")):
        if not (sm and ccx):
            L += [f"## {title}", "", "not available yet", ""]
            continue
        sh = sm["cases"][key]
        sx = sm["cases"].get(extra) if extra else None
        rows, _ = mode_rows(key, sh, ccx, bd, sx)
        L += [f"## {title}", ""]
        if sx:
            L += ["| mode | shell N20 (K+KG+KSP) | shell N20 (K+KG, no KSP) | CCX N20 | BD deck | shell/CCX % | shell(noKSP)/CCX % | CCX vs BD % | shell vs BD % |",
                  "|---|---|---|---|---|---|---|---|---|"]
            for fam, s, e, c, b, sc, cb, sb, ec in rows:
                L.append(f"| {fam} | {fmt(s)} | {fmt(e)} | {fmt(c)} | {fmt(b, 5)} | {fp(sc)} | {fp(ec)} | {fp(cb)} | {fp(sb)} |")
        else:
            L += ["| mode | shell N20 | CCX N20 | BD deck | shell/CCX % | CCX vs BD % | shell vs BD % |", "|---|---|---|---|---|---|---|"]
            for fam, s, _e, c, b, sc, cb, sb, _ec in rows:
                L.append(f"| {fam} | {fmt(s)} | {fmt(c)} | {fmt(b, 5)} | {fp(sc)} | {fp(cb)} | {fp(sb)} |")
        L.append("")
        rep[key] = {"rows": [list(r) for r in rows]}
        for extra_key, shell_case in ([("vs_shell", key)] + ([("vs_shell_noKSP", extra)] if extra else [])):
            idr = identity(shell_case, key, C.BIG_DIR / f"shell_modal_{shell_case}_modes.npz",
                           C.BIG_DIR / ("ccx_modal_parked_modes.npz" if key == "parked" else "ccx_modal_rated_7.56rpm_modes.npz"),
                           sm["cases"][shell_case], ccx)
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
            L += [f"CCX preload step: {ccx.get('static_preload')}", ""]

    # ----------------------------------------------------------------------------------------- S-2
    L += ["## S-2 LC1-LC4 tip deflection (linear static, clamped RootNodes, same nodal loads; asserted metric = arc-weighted TipNodes ring mean)", ""]
    if ss and cs:
        L += ["| case (component) | shell N20 [m] | CCX N20 [m] | BD p60 [m] | shell/CCX % | CCX vs BD % | shell vs BD % | shell/CCX % (argmax-z node) | shell/CCX % (unweighted ring) |",
              "|---|---|---|---|---|---|---|---|---|"]
        rep["s2"] = {}
        for lc, spec in C.LOADS.items():
            k = spec["comp"]
            s = ss["cases"][lc]["test"]["ring"][k]
            c = cs["tip"][lc]["ring"][k]
            b = C.BD_STATIC[lc]
            sn, cn = ss["cases"][lc]["test"]["node"][k], cs["tip"][lc]["node"][k]
            sp, cpl = ss["cases"][lc]["test"]["ring_plain"][k], cs["tip"][lc]["ring_plain"][k]
            L.append(f"| {lc} {spec['name']} (u{'xy'[k]}) | {fmt(s)} | {fmt(c)} | {fmt(b)} | {fp(pct(s, c))} | {fp(pct(c, b))} | {fp(pct(s, b))} | {fp(pct(sn, cn))} | {fp(pct(sp, cpl))} |")
            rep["s2"][lc] = {"shell": s, "ccx": c, "bd": b, "shell_vs_ccx_pct": pct(s, c), "ccx_vs_bd_pct": pct(c, b), "shell_vs_bd_pct": pct(s, b)}
        L.append("")
        shf, ccf = C.BIG_DIR / "shell_static_fields.npz", C.BIG_DIR / "ccx_static_LC1_LC2_LC3_LC4_fields.npz"
        if shf.exists() and ccf.exists():
            a, b = np.load(shf), np.load(ccf)
            L += ["Whole-field agreement (all corner nodes): max |u_shell - u_ccx| / max |u_shell|, and the force balance of CCX (reaction at RootNodes vs applied):", "",
                  "| case | max-field rel diff | CCX root reaction [N] | applied resultant [N] |", "|---|---|---|---|"]
            rf = cs.get("rf_total_N", [])
            for i, lc in enumerate(C.LOADS):
                d = float(np.nanmax(np.abs(a[lc] - b[lc])) / np.abs(a[lc]).max())
                L.append(f"| {lc} | {d:.3e} | {rf[i] if i < len(rf) else 'n/a'} | {cs['applied_resultant_N'][lc]} |")
                rep["s2"][lc]["field_rel_diff"] = d
            L.append("")
            if rf and sm:
                m_ccx = abs(rf[0][1]) / 9.81
                L += [f"LC1: CCX |RF_y|/g = {m_ccx:.1f} kg vs shell mass {sm['mass_kg']:.1f} kg ({fp(pct(m_ccx, sm['mass_kg']))} %).", ""]
                rep["mass"] = {"ccx_kg": m_ccx, "shell_kg": sm["mass_kg"]}
    else:
        L += ["not available yet", ""]

    # ----------------------------------------------------------------------------------------- run times
    L += ["## Runs", "", "| run | job | wall s (ccx / script) | ntasks (OMP) |", "|---|---|---|---|"]
    for nm, j in (("shell static", ss), ("shell modal", sm), ("ccx static", cs), ("ccx parked", cp), ("ccx rated", cr)):
        if j:
            L.append(f"| {nm} | {j.get('jobid')} | {j.get('ccx_wall_s', '-')} / {j.get('elapsed_s', '-')} | {j.get('omp', '-')} |")
    rc = load(D / "rootcheck.json")
    L += ["", "## Configuration and differences (read before using the table)", "",
          "- Mesh: gmsh chord-scaled N=20, AR=1, min_band 2/1.0, official windIO v2 yaml, skin on the mid-surface (`build_v2_blade(0.25, skin_reference=\"mid\")` with"
          " `V2_BLADE_CHORD_DIVISIONS=20`, the call of the S-4 and S-2 tests); the S-4 (S-2) numbers are the tests' own code on that mesh.",
          "- CCX element: S8R on quads (39485) and S6 on triangles (163), same corner nodes as the shell (midside nodes added by `write_ccx_mesh(quadratic=True)`,"
          " 128 nodes in the clamp set = 64 corner + 64 midside), `*SHELL SECTION, COMPOSITE` per ply from the same `build_rust_properties` laminates;"
          " the shell is MITC4/MITC3 on the same corners. S4R was not run.",
          "- Parked modes: clamped RootNodes, no gravity, 12 modes; CCX `*FREQUENCY`.",
          "- Rated modes (CCX): linear `*STATIC` with `*DLOAD CENTRIF` omega^2 = 0.62676 rad^2/s^2 (7.56 rpm), axis +y through the origin, no hub radius, no precone/prebend"
          " (= what the shell S-4 rated case applies: `rotation_center = 0`, `AXIS = +y`), then `*STEP, PERTURBATION` + `*FREQUENCY` (the card sequence of"
          " `tools/t6_ccx_centrifugal_buckling.py`). The first attempt, `*STEP, NLGEOM` + `*STATIC` (job 11764815), diverged in every cutback and was cancelled after 38 min"
          " (`logs/l3xm/t3/rated_nlgeom_failed/blade.cvg`: attempt 1 residual 8247 -> 123 -> 1237 -> 7.4e6 %, attempt 2 2778 -> 40 -> 6.7 -> 5.2e4 -> 1.2e8 %); null result, cause not diagnosed.",
          "- Prestress/linearisation differences vs the shell: shell = K + K_G (membrane stress of a LINEAR static centrifugal solve on the undeformed mesh) + K_SP"
          " (= -w^2 M_perp, written explicitly); CCX linearises on the statically displaced geometry (preload max |u| 0.411 m, tip u_z 0.030 m) and its stiffness comes from the"
          " perturbation step. Neither has Coriolis. Measured, not assumed: CCX 1E (0.690274) matches the shell WITH K_SP (0.689775, +0.07 %), not the shell without it"
          " (0.700689, +1.5 %), so CCX's perturbation step does carry the centrifugal (spin-softening) term; 1F and 2F are insensitive to K_SP (<= 0.11 %).",
          "- The reference rotating decks (BD p20 / ED MBC3) carry HubRad 3.97 m and precone -4 deg that neither the shell nor this CCX run has (S-4 test docstring, K10.4: hub alone moves 1F +0.214 %, 1E +0.121 %, 2F +0.077 %).",
          "- BD deck columns: parked 1F/1E/2F/2E = 0.507083 / 0.693376 / 1.4809 / 2.13656 Hz as given for this task; rated BD = the S-4 test constants (BD p20 MBC3 collective;"
          " the rated BD 1E is printed-only in the test, an in-plane artefact of the BD driver); no BD rated 2E exists (BD rated fails BD_CheckRotMat, l3-b3-audit.md:605).",
          "- S-2: loads are exactly those of the S-2 test: LC1 gravity (0,-9.81,0) (`*DLOAD GRAV` in CCX, `BodyForce` in the shell), LC2/LC3 1 MN on the TipNodes ring with the `arc` weights"
          " (43 nodes, corner nodes only), LC4 5 kN/m over 60 z-slices with `area` shares (all 38485 corner nodes). The nodal vectors written into the CCX deck were solved by the shell and reproduce the test's"
          " tip readings to 0.0 (`shell_static.json`: `rel_dev_vector_vs_test`). Reading: arc-weighted TipNodes ring mean of the dominant component (`ring`); the argmax-z node and the unweighted ring are the two other columns."
          " Linear static for both; LC2 (85 m on a 117 m blade) is a linear-vs-linear stiffness check only, as in the test.",
          "- CCX force balance: the root reaction (`*NODE PRINT, TOTALS=ONLY, RF` at the clamp set) closes LC2/LC3 to 1e-7 and LC4 exactly once the 654.3 N applied on the clamped root nodes"
          " themselves is added (584453.9 + 654.3 = 585108.2 N)" + (f"; `rootcheck.json`: {rc['LC4_force_on_root_nodes_N']:.1f} N" if rc else "") + ". LC1: |RF_y|/g = 66972 kg vs the shell mass 67104 kg (-0.20 %);"
          " the gravity share that falls on clamped nodes differs between S8R and MITC4 (shell M rows of the root nodes = 3803 N), so this 0.20 % is not resolved further and is not a stiffness difference.",
          "- Mode identity: label of the S-4 beam-projection classifier on the CCX corner-node translations AND MAC (unweighted, corner-node translations) against every shell mode; the table lists the shell mode with the best MAC, which is the same-family mode in all 8 cases.",
          ""]
    (D / "table.md").write_text("\n".join(L) + "\n")
    (D / "report.json").write_text(json.dumps(rep, indent=1, default=float) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
