"""Check of the flap / edge mode labels of a blade other than IEA-15 (odd/tasks/l3-cross-model-multiblade.md, T7, L10: the classifier thresholds of
``tools/run_s4_rotating_modal.py`` were calibrated on IEA-15 only).

    scripts/aeroenv.sh python tools/l3xm_t7_labels.py [--blade iea22] [--ns 15 20 30] [--cases parked rated] [--bins 40]

Reads the shell modes written by ``l3xm_t3_shell.py modal`` (``$SCRATCH/tmp/l3xm/<blade>/N<N>/shell_modal_<case>_modes.npz`` + the labels in
``logs/l3xm/<blade>/N<N>/modal_shell/result.json``) and checks them two ways that do not use the classifier:

1. dominant direction.  Per span bin (``--bins`` equal bins of z) the mean nodal translation (ux, uy, uz); R = sum ux^2 / (sum ux^2 + sum uy^2) of that
   profile (span +z, chord +x, rotation axis +y: flap is uy, edge is ux).  ``dir`` = flap for R < 0.2, edge for R > 0.8, else mixed; ``beam`` = share of
   the mode's translation energy carried by the bin means (low = local / torsion / panel motion).  A mode the classifier labels flap or edge whose
   ``dir`` differs is a mislabel candidate.
2. MAC across meshes.  The profile vector [ux(z), uy(z)] of every mode is compared with every mode of the other N (MAC = (a.b)^2 / (a.a b.b));
   the mode a labelled family frequency belongs to must be the same physical mode at every N (best MAC partner has the same family label).

Writes ``logs/l3xm/<blade>/labels/result.json``.  Nothing runs at import.
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import l3xm_blade as B
import l3xm_t3_common as C
import numpy as np


def profile(coords, trans, bins):
    """(ux, uy, uz) bin means, shape (nm, 3, bins), and the beam share of the translation energy of each mode of ``trans`` (nm, n, 3)."""
    z = coords[:, 2]
    which = np.clip(((z - z.min()) / (z.max() - z.min()) * bins).astype(int), 0, bins - 1)
    cnt = np.bincount(which, minlength=bins).astype(float)
    prof, beam = [], []
    for u in trans:
        m = np.stack([np.bincount(which, weights=u[:, d], minlength=bins) / np.maximum(cnt, 1.0) for d in range(3)])
        prof.append(m)
        total = float(np.sum(u**2))
        beam.append(float(np.sum(cnt * np.sum(m**2, axis=0)) / total) if total > 0 else 0.0)
    return np.array(prof), np.array(beam)


def direction(prof):
    ex, ey = float(np.sum(prof[0] ** 2)), float(np.sum(prof[1] ** 2))
    r = ex / (ex + ey) if ex + ey > 0 else float("nan")
    return r, ("edge" if r > 0.8 else "flap" if r < 0.2 else "mixed")


def mac_matrix(pa, pb):
    a = np.concatenate([pa[:, 0], pa[:, 1]], axis=1)
    b = np.concatenate([pb[:, 0], pb[:, 1]], axis=1)
    num = (a @ b.T) ** 2
    return num / (np.sum(a**2, axis=1)[:, None] * np.sum(b**2, axis=1)[None, :] + 1e-300)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--blade", choices=B.BLADES, default="iea22")
    ap.add_argument("--ns", type=int, nargs="+", default=[15, 20, 30])
    ap.add_argument("--cases", nargs="+", default=["parked", "rated"])
    ap.add_argument("--bins", type=int, default=40)
    ap.add_argument("--out-root", default=None)
    a = ap.parse_args(argv)
    cfg = B.get_blade(a.blade)
    root = None if a.out_root is None else Path(a.out_root)
    data, report = {}, {"blade": a.blade, "bins": a.bins, "cases": {}}
    for case in a.cases:
        for n in a.ns:
            run = B.Run(cfg, n, root)
            npz = run.big() / f"shell_modal_{case}_modes.npz"
            res = run.dir("modal_shell") / "result.json"
            if not (npz.exists() and res.exists()) or case not in json.loads(res.read_text()).get("cases", {}):
                print(f"N{n} {case}: modes not available ({npz})")
                continue
            os.environ.pop("V2_BLADE_CHORD_DIVISIONS", None)  # build_mesh sets the N of this run; a previous N must not stay in force
            coords = np.asarray(C.build_mesh(run)[0].coords_array, float)
            z = np.load(npz)
            labels = json.loads(res.read_text())["cases"][case]["labels"]
            prof, beam = profile(coords, z["trans"], a.bins)
            modes = []
            for k, (f, lab) in enumerate(zip(z["freqs"], labels, strict=True)):
                r, d = direction(prof[k])
                modes.append({"mode": k + 1, "hz": float(f), "classifier_label": lab, "ux_share_R": r, "dir": d, "beam_share": float(beam[k]),
                              "agree": lab == d or lab not in ("flap", "edge")})
            data[(case, n)] = prof
            report["cases"].setdefault(case, {})[f"N{n}"] = {"modes": modes, "mislabel_candidates": [m["mode"] for m in modes if not m["agree"]]}
    for case in a.cases:
        have = [n for n in a.ns if (case, n) in data]
        for i, na in enumerate(have):
            for nb in have[i + 1:]:
                mac = mac_matrix(data[(case, na)], data[(case, nb)])
                la = [m["classifier_label"] for m in report["cases"][case][f"N{na}"]["modes"]]
                lb = [m["classifier_label"] for m in report["cases"][case][f"N{nb}"]["modes"]]
                rows = []
                for k in range(mac.shape[0]):
                    j = int(np.argmax(mac[k]))
                    rows.append({"mode_a": k + 1, "label_a": la[k], "best_mode_b": j + 1, "label_b": lb[j], "mac": float(mac[k, j]),
                                 "same_index": j == k, "same_label": la[k] == lb[j]})
                report["cases"][case][f"mac_N{na}_vs_N{nb}"] = rows
    out = (B.DEFAULT_OUT_ROOT if root is None else root) / a.blade / "labels"
    out.mkdir(parents=True, exist_ok=True)
    (out / "result.json").write_text(json.dumps(report, indent=1) + "\n")
    for case, d in report["cases"].items():
        for name, val in d.items():
            if name.startswith("N"):
                print(f"[{case} {name}] mislabel candidates: {val['mislabel_candidates']}")
                for m in val["modes"]:
                    print(f"  {m['mode']:2d} {m['hz']:.5f} Hz  classifier {m['classifier_label']:8s} dir {m['dir']:5s} R {m['ux_share_R']:.3f} beam {m['beam_share']:.3f}")
            elif name.startswith("mac_"):
                print(f"[{case} {name}]", [(r["mode_a"], r["best_mode_b"], round(r["mac"], 4)) for r in val])


if __name__ == "__main__":
    main()
