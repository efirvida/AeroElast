"""L5 T126 Unit 1 (odd/tasks/l5-two-way.md L275): is the library's flat-cut read T125's read, on the real meshes?  Evidence only: nothing under ``src/`` changes, nothing is solved.

    sbatch scripts/slurm/l5_t126_check.sbatch      # part a and the three participants of part b in parallel, then merge -> logs/l5_twoway/t126/check_t125_equality.{json,out}
    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t126_check.py --part a|b [--which t125_n20 cut_n20 cut_n30] --out FILE
    scripts/aeroenv.sh python tools/l5tw_t126_check.py --merge FILE ... --out FILE

(a) the seven T125 meshes x L0 / L1 x K / Keff: ``section_contour.flat_cut_rotation_operator`` against T123's ``cut_operator`` + ``cut_read`` at every strip height T125 cut (20 < zs < 114), same X, skin
    connectivity, span and height.
(b) the production participant built as T119 / T125 build theirs (the one-way fluid yaml with the mesh's sizing, ``deformed_twist`` on, ``cone_structure`` on) on N20_S20 with ``ring`` and ``flat_cut``, and the
    participants of the coupled cases t126_cut_n20 / t126_cut_n30 (their own yaml): strip centres against ``ref_r - HUB + off``, fallback strips, ``_strip_rotation`` on T125's stored L0 Keff field against
    T125's own reads.

GATES, fixed before the first run of this file:
    A  max |library - T123| <= 1e-9 deg (arithmetic identity, not a physical band)
    B  max |_strip_centres - (ref_r - HUB + off)| <= 1e-6 m over the strips
    Rev 1 (src changed by the parent: a cut contour shorter than the mean edge of the elements it cuts returns None): gate A is judged wherever both reads give a value; every height where only the library returns
    None is listed.  Gate B stays FAILED-AS-WRITTEN (rev 0, parent's decision: the participant's datum is kept); it is still computed and printed.  New: the largest |gain| [1/m] of every strip that reads the cut.
    The participant's strip read against T125's is reported with the same 1e-9 deg beside it (it can only hold where gate B holds to round-off): information, not a gate of the task.
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import sys
import time
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parent
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
sys.path.insert(0, str(REPO))

GATE_A_DEG = 1e-9
GATE_B_M = 1e-6
FR = ("0.6", "0.8", "0.95")


def lib_read(op, U) -> float:
    nodes, gains = op
    return float(np.degrees(np.sum(gains * U[nodes])))


def part_a(say) -> dict:
    import l5tw_t123 as T
    import l5tw_t125 as T125
    import l5tw_t125_read as R

    from aeroelast.solvers.bem import section_contour as S

    out: dict = {"gate_deg": GATE_A_DEG, "library": S.__file__, "meshes": {}}
    stored = np.load(T125.OUT / "profiles.npz")
    for name in T.MESHES:
        m = R.Mesh(name, T125.OUT, T125.OUT / f"fields/rings_{name}.npz")
        zs = m.ref_r - R.T112.HUB
        ops = {k: S.flat_cut_rotation_operator(m.X, m.skin, m.span, float(zs[k] + m.off)) for k in m.cut_strip}
        none = [k for k, o in ops.items() if o is None]
        row: dict = {"n_strips": len(ops), "strips": [min(ops), max(ops)], "none": none, "max_abs_deg": {}, "largest_read_deg": 0.0}
        for ld in R.LOADS:
            for op in R.OPS:
                U = m.field(ld, op)
                t125 = m.strip_read(U, "R1")
                d = [abs(lib_read(o, U) - t125[k]) for k, o in ops.items() if o is not None]
                row["max_abs_deg"][f"{ld}_{op}"] = max(d)
                row["largest_read_deg"] = max(row["largest_read_deg"], float(np.nanmax(np.abs(t125))))
        # the re-computed T125 profile against the stored one, so that "T125's read" is the stored evidence and not only the same function called again
        dev = [float(np.nanmax(np.abs(np.asarray(m.profile(m.field(ld, op), "R1")["values"]) - stored[f"R1_{ld}_{op}_{name}"]))) for ld in R.LOADS for op in R.OPS]
        row["vs_stored_profiles_npz_deg"] = max(dev)
        row["max"] = max(row["max_abs_deg"].values())
        row["pass"] = bool(row["max"] <= GATE_A_DEG)
        row["none_heights"] = [{"strip": k, "height_m": float(zs[k] + m.off)} for k in none]
        out["meshes"][name] = row
        say(f"(a) {name}: {row['n_strips']} strips {row['strips']}, max |library - T123| {row['max']:.2e} deg, stored profile {row['vs_stored_profiles_npz_deg']}, library None where T123 cuts: {row['none_heights']}, {'PASS' if row['pass'] else 'FAIL'}")
    out["max_deg"] = max(r["max"] for r in out["meshes"].values())
    out["pass"] = all(r["pass"] for r in out["meshes"].values())
    return out


class Capture(logging.Handler):
    def __init__(self):
        super().__init__()
        self.lines: list[str] = []

    def emit(self, record):
        msg = record.getMessage()
        if "twist estimator" in msg:
            self.lines.append(f"{record.levelname}: {msg}")


def participants(which: str) -> tuple[dict, dict]:
    """``({estimator: participant}, description)``."""
    import yaml
    import l5_oneway_bd_parity as bp
    import l5tw_t119 as D
    import l7a_common as c
    from aeroelast.cli.run_bem_fsi import _build_mesh

    if which == "t125_n20":
        spec = D.mesh_spec("N20_S20")
        cfg, path = D.cfg_with_sizing(bp.production_cfg(), spec["n"], spec["aspect"]), bp.FLUID_YAML
        cfg["bem"].update(cone_structure=True, deformed_twist=True)  # as l5tw_t98_run.Context (T119 / T125)
        kinds = ("ring", "flat_cut")
    else:
        path = REPO / f"cases/l5_twoway_rated/t126_{which}/fluid.yaml"
        cfg = yaml.safe_load(path.read_text())
        kinds = (cfg["bem"]["twist_estimator"],)
    cmesh, viz, _ep = _build_mesh(cfg, path)
    log = logging.getLogger("aeroelast.solvers.bem.fsi_participant")
    log.setLevel(logging.INFO)
    parts, desc = {}, {"yaml": str(path), "mesh_params": cfg["mesh"]["generator"]["params"], "log": {}}
    for est in kinds:
        cfg["bem"]["twist_estimator"] = est
        h = Capture()
        log.addHandler(h)
        parts[est] = c.make_participant(cfg, cmesh, viz, None)
        log.removeHandler(h)
        desc["log"][est] = h.lines
    return parts, desc


PARTICIPANTS = {"t125_n20": "N20_S20", "cut_n20": "N20_S20", "cut_n30": "N30_S30"}


def part_b(say, which_list=tuple(PARTICIPANTS)) -> dict:
    import l5tw_t123 as T
    import l5tw_t125 as T125
    import l5tw_t125_read as R

    out: dict = {"gate_m": GATE_B_M, "participants": {}}
    for which, mesh in ((w, PARTICIPANTS[w]) for w in which_list):
        parts, desc = participants(which)
        m = R.Mesh(mesh, T125.OUT, T125.OUT / f"fields/rings_{mesh}.npz")
        U = m.field("L0", "Keff")
        t125_cut, t125_ring = m.strip_read(U, "R1"), m.strip_read(U, "R0")
        p = parts["flat_cut"]
        ref_r = np.asarray(p._ref_r, float)
        centres, expect = np.asarray(p._strip_centres, float), ref_r - R.T112.HUB + m.off
        dc = centres - expect
        span = np.asarray(p._mesh_span, float)
        jj = T.match(m.X, p._ref_coords)
        Uc = U[jj]
        tab = p._section_kinematics_table(Uc)
        deg = lambda q, k: float("nan") if (v := q._strip_rotation(Uc, k, tab)) is None else float(np.degrees(v))  # noqa: B023, E731
        n = len(centres)
        cut = np.array([deg(p, k) for k in range(n)])
        ring_p = parts.get("ring")
        own_ring = [np.asarray(r) for r in p._strip_ring_indices]
        ring = np.array([deg(ring_p, k) for k in range(n)]) if ring_p is not None else np.array([np.nan if (v := p._section_rotation(Uc, r, tab)) is None else np.degrees(v) for r in own_ring])
        fb = list(p.flat_cut_fallback_strips)
        both = np.isfinite(t125_cut) & ~np.isin(np.arange(n), fb)
        d_cut, d_ring = np.abs(cut - t125_cut), np.abs(ring - t125_ring)
        row = {**desc, "mesh": mesh, "n_coupling_nodes": len(p._ref_coords), "n_shell_nodes": len(m.X), "off_m": m.off, "n_strips": n, "ref_r_equal_T125_max_m": float(np.abs(ref_r - m.ref_r).max()),
               "centres_max_abs_m": float(np.abs(dc).max()), "pass": bool(np.abs(dc).max() <= GATE_B_M), "mesh_span_range_m": [float(span.min()), float(span.max())],
               "fallback": [{"strip": k, "centre_m": float(centres[k]), "z_m": float(ref_r[k] - R.T112.HUB), "ring_nodes": len(own_ring[k]), "why": "outside the mesh span" if not span.min() < centres[k] <= span.max() else "no usable cut inside the span"} for k in fb],
               "cut_vs_T125_max_deg": float(d_cut[both].max()), "ring_vs_T125_max_deg": float(np.nanmax(d_ring)), "n_compared": int(both.sum()),
               "at": {f: {"flat_cut_participant": R.T112.theta_at_z(ref_r, cut, R.T112.z_of_frac(float(f))), "flat_cut_T125": R.T112.theta_at_z(m.ref_r, t125_cut, R.T112.z_of_frac(float(f))),
                          "ring": R.T112.theta_at_z(ref_r, ring, R.T112.z_of_frac(float(f)))} for f in FR},
               "strips": [{"k": k, "r_m": float(ref_r[k]), "centre_m": float(centres[k]), "d_centre_m": float(dc[k]), "flat_cut_deg": float(cut[k]), "T125_flat_cut_deg": float(t125_cut[k]), "ring_deg": float(ring[k])} for k in range(n)]}
        # near-degenerate cuts: the gains are ~ 1 / section size, so an outlier marks a contour that is not a section
        gain = {k: float(np.abs(op[1]).max()) for k, op in enumerate(p._strip_cut_operators) if op is not None}
        med = float(np.median(list(gain.values())))
        top = sorted(gain, key=gain.get, reverse=True)
        row["gains"] = {"n": len(gain), "median_per_m": med, "ratio_largest_over_median": gain[top[0]] / med, "largest": [{"strip": k, "centre_m": float(centres[k]), "max_gain_per_m": gain[k], "over_median": gain[k] / med} for k in top[:3]],
                        "all_per_m": gain}
        same = [abs(T.cut_read(T.cut_operator(m.X, m.skin, m.span, float(centres[k])), U) - cut[k]) for k in gain]
        row["same_height_vs_T123_max_deg"] = float(max(same))
        out["participants"][which] = row
        say(f"(b) {which} ({mesh}): params {desc['mesh_params']}")
        say(f"    max |centre - (ref_r - HUB + off)| {row['centres_max_abs_m']:.2e} m {'PASS' if row['pass'] else 'FAIL'}; mesh span {row['mesh_span_range_m']}; fallback {row['fallback']}")
        say(f"    participant flat cut vs T125 max {row['cut_vs_T125_max_deg']:.2e} deg over {row['n_compared']} strips; ring vs T125 ring {row['ring_vs_T125_max_deg']:.2e} deg; log {desc['log']}")
        g = row["gains"]
        say(f"    gains: {g['n']} strips, median {g['median_per_m']:.3e} 1/m, largest / median {g['ratio_largest_over_median']:.2f}; three largest " + "; ".join(f"strip {x['strip']} centre {x['centre_m']:.3f} m {x['max_gain_per_m']:.3e} ({x['over_median']:.2f})" for x in g["largest"]))
        say(f"    same height as the participant: vs T123 cut_operator max {row['same_height_vs_T123_max_deg']:.2e} deg")
        for f in FR:
            say(f"    {f} R: " + ", ".join(f"{k} {v:+.4f}" for k, v in row["at"][f].items()))
        if which == "t125_n20" or not row["pass"]:
            for s in row["strips"]:
                say("    strip {k:2d} r {r_m:8.3f} centre {centre_m:8.3f} d {d_centre_m:+.1e} cut {flat_cut_deg:+.5f} T125 {T125_flat_cut_deg:+.5f} ring {ring_deg:+.5f}".format(**s))
    out["pass"] = all(r["pass"] for r in out["participants"].values())
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--part", choices=("a", "b"), default="a")
    ap.add_argument("--which", nargs="+", choices=tuple(PARTICIPANTS), default=tuple(PARTICIPANTS))
    ap.add_argument("--merge", nargs="+", type=Path, default=None)
    ap.add_argument("--out", type=Path, default=REPO / "logs/l5_twoway/t126/check_t125_equality.json")
    a = ap.parse_args(argv)
    t0 = time.time()
    if a.merge:
        docs = [json.loads(p.read_text()) for p in a.merge]
        doc = {k: docs[0][k] for k in ("aeroelast", "job", "gates")}
        doc["a"] = next(d["a"] for d in docs if "a" in d)
        bs = [d["b"] for d in docs if "b" in d]
        doc["b"] = {"gate_m": GATE_B_M, "participants": {k: v for b in bs for k, v in b["participants"].items()}, "pass": all(b["pass"] for b in bs)}
        doc["complete"] = set(doc["b"]["participants"]) == set(PARTICIPANTS)
        a.out.write_text(json.dumps(doc, indent=1) + "\n")
        print(f"MERGED: gate A {'PASS' if doc['a']['pass'] else 'FAIL'} (max {doc['a']['max_deg']:.2e} deg); gate B {'PASS' if doc['b']['pass'] else 'FAIL'}; all participants present: {doc['complete']}")
        return 0

    def say(msg):
        print(f"[{time.time() - t0:5.0f}s] {msg}", flush=True)

    import aeroelast

    doc = {"aeroelast": aeroelast.__file__, "job": os.environ.get("SLURM_JOB_ID"), "gates": {"A_deg": GATE_A_DEG, "B_m": GATE_B_M}}
    say(f"aeroelast {aeroelast.__file__}")
    doc[a.part] = part_a(say) if a.part == "a" else part_b(say, a.which)
    say(f"PART {a.part}: {'PASS' if doc[a.part]['pass'] else 'FAIL'}")
    a.out.write_text(json.dumps(doc, indent=1, default=float) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
