"""Where does the rated 2E shell/CalculiX gap come from? (odd/tasks/l3-cross-model-multiblade.md, T14, S10).  Read-only analysis.

    scripts/aeroenv.sh python tools/l3xm_t14_rated2e.py [--blades iea22 iea15] [--out-root logs/l3xm/iea22/t14]

Inputs (all written by ``l3xm_t3_shell.py modal`` / ``l3xm_t3_ccx.py modal``; nothing is recomputed):
  shell parked / rated (K + K_G + K_SP) / rated_noKSP (K + K_G): ``<root>/<blade>/N20/modal_shell/result.json`` + ``$SCRATCH/tmp/l3xm/<blade>/N20/
  shell_modal_<case>_modes.npz``; IEA-22 ``rated_noKSP`` comes from ``logs/l3xm/iea22/t14`` (T14 job), everything else from ``logs/l3xm/``.
  CalculiX parked / rated (linear ``*STATIC`` + ``CENTRIF``, ``*STEP, PERTURBATION`` + ``*FREQUENCY``): ``modal_ccx_parked|rated`` result + npz.

Per family 1F/1E/2F/2E the mode of each case is found by MAC against the shell ``rated`` mode of that family (span-profile vector [ux(z), uy(z)] as
``l3xm_t7_labels.py``), not by index, and the MAC of the best and of the runner-up partner is kept so that a coupling with another family shows.
Frequencies are compared through omega^2 (the operator is linear in K, K_G, K_SP, so the shifts add to first order):
    d_KG   = f(rated_noKSP)^2 - f(parked)^2        shell, the centrifugal geometric stiffness K_G
    d_KSP  = f(rated)^2 - f(rated_noKSP)^2         shell, the spin-softening term K_SP = -w^2 M_perp
    d_CCX  = f_ccx(rated)^2 - f_ccx(parked)^2      everything CalculiX's perturbation step does with the preload
Writes ``<out-root>/result.json`` and ``<out-root>/report.md``.  Nothing runs at import.
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import numpy as np

FAMILIES = ("1F", "1E", "2F", "2E")
BINS = 40
N_MODES_COMPARED = 7  # modes 8-12 are mixed / local panel modes: a span-profile MAC does not identify them
BLADE_PATHS = {
    "iea22": {
        "shell": "logs/l3xm/iea22/N20/modal_shell/result.json",
        "noksp": "logs/l3xm/iea22/t14/iea22/N20/modal_shell/result.json",
        "ccx_parked": "logs/l3xm/iea22/N20/ccx/iea22/N20/modal_ccx_parked/result.json",
        "ccx_rated": "logs/l3xm/iea22/N20/ccx/iea22/N20/modal_ccx_rated/result.json",
    },
    "iea15": {
        "shell": "logs/l3xm/iea15/N20/modal_shell/result.json",
        "noksp": "logs/l3xm/iea15/N20/modal_shell/result.json",
        "ccx_parked": "logs/l3xm/iea15/N20/modal_ccx_parked/result.json",
        "ccx_rated": "logs/l3xm/iea15/N20/modal_ccx_rated/result.json",
    },
}


def pct(a, b):
    """Signed % of ``a`` relative to ``b``."""
    return 100.0 * (a - b) / b


def best_partners(mac_row):
    """(best index, best MAC, runner-up index, runner-up MAC) of one MAC row."""
    order = np.argsort(mac_row)[::-1]
    return int(order[0]), float(mac_row[order[0]]), int(order[1]), float(mac_row[order[1]])


def decompose(f_parked, f_noksp, f_ksp, f_ccx_parked, f_ccx_rated, f_rot=1.0):
    """Shifts of one family in omega^2 terms (Hz^2) and the readings built on them (see module docstring).

    ``ccx_vs_shell_ksp_pct``/``ccx_vs_shell_noksp_pct``: CalculiX rated relative to the shell with / without K_SP.  ``ksp_share_of_gap``: the fraction of the
    CalculiX-minus-shell(K+K_G+K_SP) omega^2 gap that removing K_SP would close (1 = the shell's K_SP is the whole gap, 0 = none of it, <0 = removing it
    widens the gap); ``ccx_implied_ksp_over_shell_ksp`` = (d_CCX - d_KG) / d_KSP, the K_SP strength CalculiX would need if its K_G equalled the shell's.
    ``*_over_frot2``: the Hz^2 terms divided by f_rot^2 (``f_rot`` = rpm/60 Hz); a pure in-plane spin softening is -1 in these units."""
    d_kg = f_noksp**2 - f_parked**2
    d_ksp = f_ksp**2 - f_noksp**2
    d_ccx = f_ccx_rated**2 - f_ccx_parked**2
    gap = f_ccx_rated**2 - f_ksp**2
    return {
        "shift_shell_ksp_pct": pct(f_ksp, f_parked),
        "shift_shell_noksp_pct": pct(f_noksp, f_parked),
        "shift_ccx_pct": pct(f_ccx_rated, f_ccx_parked),
        "ccx_vs_shell_ksp_pct": pct(f_ccx_rated, f_ksp),
        "ccx_vs_shell_noksp_pct": pct(f_ccx_rated, f_noksp),
        "d_kg_hz2": d_kg,
        "d_ksp_hz2": d_ksp,
        "d_ccx_hz2": d_ccx,
        "gap_hz2": gap,
        "d_kg_over_frot2": d_kg / f_rot**2,
        "d_ksp_over_frot2": d_ksp / f_rot**2,
        "d_ccx_over_frot2": d_ccx / f_rot**2,
        "gap_over_frot2": gap / f_rot**2,
        "ksp_share_of_gap": (-d_ksp / gap) if gap != 0 else float("nan"),
        "ccx_implied_ksp_over_shell_ksp": ((d_ccx - d_kg) / d_ksp) if d_ksp != 0 else float("nan"),
    }


def _profile(coords, trans, bins=BINS):
    z = coords[:, 2]
    which = np.clip(((z - z.min()) / (z.max() - z.min()) * bins).astype(int), 0, bins - 1)
    cnt = np.maximum(np.bincount(which, minlength=bins).astype(float), 1.0)
    prof = np.array([[np.bincount(which, weights=u[:, d], minlength=bins) / cnt for d in range(3)] for u in trans])
    return prof


def _vec(prof):
    return np.concatenate([prof[:, 0], prof[:, 1]], axis=1)


def mac(pa, pb):
    a, b = _vec(pa), _vec(pb)
    return (a @ b.T) ** 2 / (np.sum(a**2, axis=1)[:, None] * np.sum(b**2, axis=1)[None, :] + 1e-300)


def _root():
    return Path(__file__).resolve().parent.parent


def _big(blade):
    return Path(os.environ.get("SCRATCH", "/tmp")) / "tmp" / "l3xm" / blade / "N20"


def _load(blade, repo):
    """case -> {freqs, labels, trans} for the five cases of ``blade``."""
    p = {k: repo / v for k, v in BLADE_PATHS[blade].items()}
    sh, ns = json.loads(p["shell"].read_text()), json.loads(p["noksp"].read_text())
    cp, cr = json.loads(p["ccx_parked"].read_text()), json.loads(p["ccx_rated"].read_text())
    big = _big(blade)
    mesh = sh["mesh"]
    for name, doc in (("rated_noKSP", ns), ("ccx parked", cp), ("ccx rated", cr)):
        if doc["mesh"] != mesh:
            raise SystemExit(f"{blade} {name}: mesh identity differs from the shell result: {doc['mesh']!r} vs {mesh!r}")
    srcs = {
        "shell_parked": (sh["cases"]["parked"], big / "shell_modal_parked_modes.npz"),
        "shell_rated": (sh["cases"]["rated"], big / "shell_modal_rated_modes.npz"),
        "shell_noksp": (ns["cases"]["rated_noKSP"], big / "shell_modal_rated_noKSP_modes.npz"),
        "ccx_parked": (cp, big / "ccx_modal_ccx_parked_modes.npz"),
        "ccx_rated": (cr, big / "ccx_modal_ccx_rated_modes.npz"),
    }
    out = {}
    for k, (doc, npz) in srcs.items():
        z = np.load(npz)
        freqs = np.asarray(doc["freqs_hz"], float)
        if not np.allclose(np.sort(z["freqs"]), np.sort(freqs), rtol=1e-6):
            raise SystemExit(f"{blade} {k}: npz frequencies differ from the result json ({npz})")
        out[k] = {"freqs": np.asarray(z["freqs"], float), "labels": doc["labels"], "trans": z["trans"]}
    return mesh, out, float(sh["rated_rpm"])


def analyse(blade, repo=None):
    repo = _root() if repo is None else repo
    import sys

    sys.path.insert(0, str(repo / "tools"))
    import l3xm_blade as B
    import l3xm_t3_common as C

    mesh_line, cases, rated_rpm = _load(blade, repo)
    run = B.Run(B.get_blade(blade), 20, None)
    coords = np.asarray(C.build_mesh(run)[0].coords_array, float)
    prof = {k: _profile(coords, v["trans"]) for k, v in cases.items()}
    ref = cases["shell_rated"]
    fam_idx = {}
    for fam, direction, order in C.FAMILIES:
        if fam not in FAMILIES:
            continue
        idx = [i for i, lab in enumerate(ref["labels"]) if lab == direction]
        fam_idx[fam] = int(sorted(idx, key=lambda i: ref["freqs"][i])[order - 1])
    rows = {}
    for fam in FAMILIES:
        r = fam_idx[fam]
        row = {"reference_mode_shell_rated": r + 1}
        for k, v in cases.items():
            m = mac(prof["shell_rated"][r:r + 1], prof[k])[0]
            j, mj, j2, mj2 = best_partners(m)
            row[k] = {"mode": j + 1, "hz": float(v["freqs"][j]), "label": v["labels"][j], "mac": mj, "runner_up_mode": j2 + 1, "runner_up_mac": mj2}
        rows[fam] = row
    for fam in FAMILIES:
        f = {k: rows[fam][k]["hz"] for k in cases}
        rows[fam]["decomposition"] = decompose(f["shell_parked"], f["shell_noksp"], f["shell_rated"], f["ccx_parked"], f["ccx_rated"], rated_rpm / 60.0)
        rows[fam]["shell_vs_ccx_parked_pct"] = pct(f["shell_parked"], f["ccx_parked"])
    # in-plane (edge) share of the displacement profile, rated shell, per family: a coupling indicator
    shares = {}
    for fam in FAMILIES:
        p = prof["shell_rated"][fam_idx[fam]]
        ex, ey = float(np.sum(p[0] ** 2)), float(np.sum(p[1] ** 2))
        shares[fam] = ex / (ex + ey)
    modes = []
    for r in range(N_MODES_COMPARED):
        row = {"mode": r + 1, "label": ref["labels"][r], "shell_rated_hz": float(ref["freqs"][r])}
        for k in ("shell_parked", "shell_noksp", "ccx_parked", "ccx_rated"):
            j, mj, _, _ = best_partners(mac(prof["shell_rated"][r:r + 1], prof[k])[0])
            row[k] = {"mode": j + 1, "hz": float(cases[k]["freqs"][j]), "mac": mj}
        row["ccx_rated_vs_shell_rated_pct"] = pct(row["ccx_rated"]["hz"], row["shell_rated_hz"])
        row["ccx_rated_vs_shell_noksp_pct"] = pct(row["ccx_rated"]["hz"], row["shell_noksp"]["hz"])
        row["ccx_parked_vs_shell_parked_pct"] = pct(row["ccx_parked"]["hz"], row["shell_parked"]["hz"])
        modes.append(row)
    return {"blade": blade, "mesh": mesh_line, "rated_rpm": rated_rpm, "first_modes": modes, "families": rows, "ux_share_R_shell_rated": shares}


def report(results):
    lines = ["# T14 / S10: rated 2E, shell vs CalculiX (N20, same mesh configuration per blade)", ""]
    for res in results:
        b = res["blade"]
        lines += [f"## {b}", "", f"mesh: `{res['mesh']}`", "",
                  "| family | shell parked | shell rated (K+KG+KSP) | shell rated_noKSP | CCX parked | CCX rated | CCX/shell rated % | CCX/shell noKSP % | MAC (CCX rated / noKSP) |",
                  "|---|---|---|---|---|---|---|---|---|"]
        for fam in FAMILIES:
            r = res["families"][fam]
            d = r["decomposition"]
            lines.append(f"| {fam} | {r['shell_parked']['hz']:.6f} | {r['shell_rated']['hz']:.6f} | {r['shell_noksp']['hz']:.6f} | {r['ccx_parked']['hz']:.6f} | "
                         f"{r['ccx_rated']['hz']:.6f} | {d['ccx_vs_shell_ksp_pct']:+.3f} | {d['ccx_vs_shell_noksp_pct']:+.3f} | "
                         f"{r['ccx_rated']['mac']:.4f} / {r['shell_noksp']['mac']:.4f} |")
        lines += ["", f"rated rpm {res['rated_rpm']:.4f}, f_rot = {res['rated_rpm'] / 60.0:.6f} Hz; terms in Hz^2 / f_rot^2 (a pure in-plane spin softening is -1)", "",
                  "| family | rpm shift shell K+KG+KSP % | shell K+KG % | CCX % | d_KG | d_KSP | d_CCX | CCX-shell(K+KG+KSP) | (d_CCX-d_KG)/d_KSP | runner-up MAC (CCX rated) |",
                  "|---|---|---|---|---|---|---|---|---|---|"]
        for fam in FAMILIES:
            r = res["families"][fam]
            d = r["decomposition"]
            lines.append(f"| {fam} | {d['shift_shell_ksp_pct']:+.3f} | {d['shift_shell_noksp_pct']:+.3f} | {d['shift_ccx_pct']:+.3f} | {d['d_kg_over_frot2']:+.3f} | "
                         f"{d['d_ksp_over_frot2']:+.3f} | {d['d_ccx_over_frot2']:+.3f} | {d['gap_over_frot2']:+.3f} | {d['ccx_implied_ksp_over_shell_ksp']:+.2f} | "
                         f"{r['ccx_rated']['runner_up_mac']:.4f} |")
        lines += ["", "First modes of the rated shell paired by MAC with the other cases (all five cases):", "",
                  "| shell rated # | label | shell rated Hz | CCX rated / shell rated % | CCX rated / shell noKSP % | CCX parked / shell parked % | min MAC of the four partners |",
                  "|---|---|---|---|---|---|---|"]
        for m in res["first_modes"]:
            lines.append(f"| {m['mode']} | {m['label']} | {m['shell_rated_hz']:.6f} | {m['ccx_rated_vs_shell_rated_pct']:+.3f} | {m['ccx_rated_vs_shell_noksp_pct']:+.3f} | "
                         f"{m['ccx_parked_vs_shell_parked_pct']:+.3f} | {min(m[k]['mac'] for k in ('shell_parked', 'shell_noksp', 'ccx_parked', 'ccx_rated')):.4f} |")
        lines += ["", "ux share R of the rated shell profile (0 flap, 1 edge): " + ", ".join(f"{k} {v:.3f}" for k, v in res["ux_share_R_shell_rated"].items()), ""]
    return "\n".join(lines) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--blades", nargs="+", default=["iea22", "iea15"], choices=sorted(BLADE_PATHS))
    ap.add_argument("--out-root", default="logs/l3xm/iea22/t14")
    a = ap.parse_args(argv)
    results = [analyse(b) for b in a.blades]
    out = Path(a.out_root)
    out.mkdir(parents=True, exist_ok=True)
    (out / "result.json").write_text(json.dumps(results, indent=1) + "\n")
    text = report(results)
    (out / "report.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
