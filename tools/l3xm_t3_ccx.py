"""T3 (odd/tasks/l3-cross-model-multiblade.md, S1 c): CalculiX on the same N20 mesh / material as the shell.

    CCX_BIN=<ccx_i8> OMP_NUM_THREADS=16 CCX_NPROC_EQUATION_SOLVER=16 TMPDIR=$SCRATCH/tmp/<job> \\
        scripts/aeroenv.sh python tools/l3xm_t3_ccx.py static LC1 LC2 LC3 LC4
        scripts/aeroenv.sh python tools/l3xm_t3_ccx.py modal 0          # parked, no gravity, clamped RootNodes
        scripts/aeroenv.sh python tools/l3xm_t3_ccx.py modal 7.56       # linear *STATIC + *CENTRIF, then *STEP,PERTURBATION + *FREQUENCY

Element: S8R (quads) / S6 (triangles) on the SAME nodes (corner nodes = shell nodes, midside nodes inserted by ``write_ccx_mesh
(quadratic=True)``) with ``*SHELL SECTION, COMPOSITE`` per ply, as tools/l7n_ccx.py and tools/l3v2_ccx_s7_parity.py (L117 / T80).
Rotating case = what the shell S-4 rated case applies (tools/run_s4_rotating_modal.py::assemble_rotating): rotation axis +y through the
origin (``rotation_center = 0``: blade root on the axis, no hub radius), no precone/prebend, root clamped, no gravity, no Coriolis;
the shell additionally carries the spin-softening term K_SP = -w^2 M_perp, which CalculiX's *FREQUENCY does not add.
Outputs: logs/l3xm/t3/ccx_<case>.json (+ the .dat and the step cards), fields/modes in $SCRATCH/tmp/l3xm_t3/ (outside the repo).
"""

from __future__ import annotations

import json
import os
import re
import shutil
import sys
import tempfile
import time
from pathlib import Path

import l3xm_t3_common as C
import numpy as np

T0 = time.time()


def stamp(msg):
    print(f"[{time.time() - T0:7.0f}s] {msg}", flush=True)


def parse_totals(dat: Path):
    """Total reaction force of the root set per step from ``*NODE PRINT, TOTALS=ONLY`` / RF: list of (fx, fy, fz)."""
    txt = dat.read_text(errors="replace").splitlines()
    out = []
    for i, ln in enumerate(txt):
        if "total force" in ln.lower():
            for nxt in txt[i + 1:i + 4]:
                vals = re.findall(r"[-+]?\d+\.\d+[EeDd][-+]?\d+", nxt)
                if len(vals) >= 3:
                    out.append([float(v.replace("D", "E")) for v in vals[:3]])
                    break
    return out


def static_steps(mesh, cases):
    tip_label = int(C.tip_indices(mesh)[0]) + 1
    tail = "*BOUNDARY\nNROOTNODES, 1, 6, 0.0\n"
    applied = {}
    for k, lc in enumerate(cases):
        spec = C.LOADS[lc]
        tail += f"**\n** {lc} {spec['name']}\n*STEP\n*STATIC\n"
        if spec["type"] == "gravity":
            tail += C.dload_block("GRAV")
            if k > 0:
                tail += C.cload_block(None, tip_label)
            applied[lc] = [0.0, 0.0, 0.0]  # body force: compared with m g below
        else:
            f3 = C.nodal_forces(mesh, lc)
            if k > 0:
                tail += C.dload_block("GRAV", zero_gravity=True)
            tail += C.cload_block(f3)
            applied[lc] = f3.sum(axis=0).tolist()
        tail += "*NODE FILE, OUTPUT=2D\nU\n*NODE PRINT, NSET=NROOTNODES, TOTALS=ONLY\nRF\n*END STEP\n"
    return tail, applied


def rated_steps(rpm, nlgeom=False):
    """Centrifugal preload then a perturbation frequency step.

    Default (``nlgeom=False``) is the card sequence of the repository's earlier CalculiX centrifugal arbiter
    (tools/t6_ccx_centrifugal_buckling.py): linear ``*STATIC`` + ``*DLOAD CENTRIF``, then ``*STEP, PERTURBATION`` + ``*FREQUENCY``, which
    retains the preload stress state (stress stiffening) in the eigen step.  ``nlgeom=True`` is the first attempt of job 11764815
    (``*STEP, NLGEOM``): its Newton iteration diverged in every attempt (logs/l3xm/t3/rated_nlgeom_failed/)."""
    w2 = (rpm * 2.0 * np.pi / 60.0) ** 2
    head = "*STEP, NLGEOM, INC=100\n*STATIC\n1., 1., 1.e-5, 1.\n" if nlgeom else "*STEP\n*STATIC\n"
    pert = "*STEP\n" if nlgeom else "*STEP, PERTURBATION\n"
    return ("*BOUNDARY\nNROOTNODES, 1, 6, 0.0\n**\n** preload: centrifugal, axis +y through the origin\n" + head + C.dload_block("CENTRIF", w2)
            + "*NODE FILE, OUTPUT=2D\nU\n*END STEP\n**\n** perturbation about the prestressed state\n"
            f"{pert}*FREQUENCY\n{C.N_MODES}\n*NODE FILE, OUTPUT=2D\nU\n*END STEP\n")


def parked_steps():
    return f"*BOUNDARY\nNROOTNODES, 1, 6, 0.0\n*STEP\n*FREQUENCY\n{C.N_MODES}\n*NODE FILE, OUTPUT=2D\nU\n*END STEP\n"


def main():
    mode = sys.argv[1]
    ccx = os.environ.get("CCX_BIN") or shutil.which("ccx")
    if not ccx:
        raise SystemExit("set CCX_BIN")
    import aeroelast
    from tests.support.ccx_io import parse_ccx_frequencies, run_ccx

    mesh, props, ident = C.build_mesh()
    n = mesh.node_count
    stamp(f"aeroelast {aeroelast.__file__}")
    stamp(f"mesh identity: {ident}")
    cnt = C.element_counts(mesh)
    stamp(f"elements {cnt}; ccx binary {ccx}")
    C.OUT_DIR.mkdir(parents=True, exist_ok=True)
    C.BIG_DIR.mkdir(parents=True, exist_ok=True)

    if mode == "static":
        cases = sys.argv[2:] or ["LC1", "LC2", "LC3", "LC4"]
        name = "static_" + "_".join(cases)
        steps, applied = static_steps(mesh, cases)
    else:
        rpm = float(sys.argv[2])
        name = "modal_parked" if rpm == 0.0 else f"modal_rated_{rpm:g}rpm"
        steps, applied = (parked_steps() if rpm == 0.0 else rated_steps(rpm)), None

    out_dir = C.OUT_DIR / name
    out_dir.mkdir(parents=True, exist_ok=True)
    doc = {"case": name, "mesh": ident, "nodes": n, "elements": cnt, "ccx": ccx, "jobid": os.environ.get("SLURM_JOB_ID"),
           "omp": os.environ.get("OMP_NUM_THREADS"), "applied_resultant_N": applied,
           "element": "S8R (quads) / S6 (triangles), *SHELL SECTION COMPOSITE per ply, same corner nodes as the shell"}
    with tempfile.TemporaryDirectory(prefix="l3xm_t3_", dir=os.environ.get("TMPDIR")) as tmp:
        deck = Path(tmp) / "blade.inp"
        prefix = C.deck_prefix(mesh, props, deck)
        doc["label_check_nodes"] = C.check_labels(mesh, deck.with_suffix(".msh"))
        deck.write_text(prefix + "**\n** ===== T3 steps =====\n" + steps)
        (out_dir / "steps.inp").write_text(steps if len(steps) < 3_000_000 else steps[:3_000_000] + "\n** truncated\n")
        stamp(f"deck written ({deck.stat().st_size / 1e6:.0f} MB); labels checked ({doc['label_check_nodes']} nodes); running ccx")
        t1 = time.time()
        proc = run_ccx(deck, ccx)
        doc["ccx_wall_s"] = time.time() - t1
        doc["ccx_returncode"] = proc.returncode
        (out_dir / "ccx_stdout_tail.txt").write_text(proc.stdout[-6000:] + "\n--- stderr ---\n" + proc.stderr[-2000:])
        stamp(f"ccx finished rc={proc.returncode} in {doc['ccx_wall_s']:.0f} s")
        if proc.returncode != 0:
            (out_dir / "result.json").write_text(json.dumps(doc, indent=1) + "\n")
            raise SystemExit(f"ccx failed rc={proc.returncode}; tail in {out_dir}/ccx_stdout_tail.txt")
        dat = deck.with_suffix(".dat")
        shutil.copy(dat, out_dir / "blade.dat")
        blocks = C.parse_frd_disp_blocks(deck.with_suffix(".frd"), n)
        stamp(f"frd DISP blocks: {len(blocks)}")
        doc["frd_blocks"] = len(blocks)

        if mode == "static":
            doc["rf_total_N"] = parse_totals(dat)
            if len(blocks) != len(cases):
                raise SystemExit(f"{len(blocks)} DISP blocks for {len(cases)} steps")
            fields, res = {}, {}
            for lc, u3 in zip(cases, blocks, strict=True):
                fields[lc] = u3
                res[lc] = {"nan_nodes": int(np.isnan(u3).any(axis=1).sum()), **C.tip_readings(mesh, np.nan_to_num(u3)),
                           "comp": C.LOADS[lc]["comp"]}
            doc["tip"] = res
            np.savez(C.BIG_DIR / f"ccx_{name}_fields.npz", **fields)
        else:
            xyz = np.asarray(mesh.coords_array, float)
            modes = blocks[-C.N_MODES:]
            doc["static_tip_extension"] = None
            if rpm != 0.0:
                if len(blocks) != C.N_MODES + 1:
                    raise SystemExit(f"{len(blocks)} DISP blocks, expected {C.N_MODES + 1}")
                s = blocks[0]
                doc["static_preload"] = {"u_max_abs_m": float(np.nanmax(np.abs(s))), "tip_uz_m": float(s[int(np.argmax(xyz[:, 2])), 2]),
                                         "tip_ux_m": float(s[int(np.argmax(xyz[:, 2])), 0])}
            elif len(blocks) != C.N_MODES:
                raise SystemExit(f"{len(blocks)} DISP blocks, expected {C.N_MODES}")
            freqs = parse_ccx_frequencies(dat, C.N_MODES)
            if len(freqs) != C.N_MODES:
                raise SystemExit(f"{len(freqs)} frequencies parsed")
            labels, fracs = [], []
            for m in modes:
                lab, fr = C.classify_translations(xyz, np.nan_to_num(m))
                labels.append(lab)
                fracs.append(fr)
            doc.update(freqs_hz=[float(f) for f in freqs], labels=labels, beam_fraction=fracs,
                       families=C.pick_families(freqs, labels), nan_nodes=[int(np.isnan(m).any(axis=1).sum()) for m in modes])
            np.savez(C.BIG_DIR / f"ccx_{name}_modes.npz", freqs=np.array(freqs), trans=np.stack([np.nan_to_num(m) for m in modes]))
            for f, lab, fr in zip(freqs, labels, fracs, strict=True):
                stamp(f"mode f={f:.6f} Hz {lab} (beam fraction {fr:.2f})")
    doc["elapsed_s"] = time.time() - T0
    (out_dir / "result.json").write_text(json.dumps(doc, indent=1) + "\n")
    stamp(f"written {out_dir}/result.json")


if __name__ == "__main__":
    main()
