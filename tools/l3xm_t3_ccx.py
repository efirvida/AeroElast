"""CalculiX on the same chord-scaled mesh / material as the shell (odd/tasks/l3-cross-model-multiblade.md, T3 and T6, S1 c).

    CCX_BIN=<ccx_i8> OMP_NUM_THREADS=16 CCX_NPROC_EQUATION_SOLVER=16 TMPDIR=$SCRATCH/tmp/<job> \\
        scripts/aeroenv.sh python tools/l3xm_t3_ccx.py [--blade iea15 --chord-divisions 20] static [LC1 LC2 LC3 LC4]
        scripts/aeroenv.sh python tools/l3xm_t3_ccx.py modal 0          # parked, no gravity, clamped RootNodes
        scripts/aeroenv.sh python tools/l3xm_t3_ccx.py modal rated      # the blade's rated rpm: linear *STATIC + *CENTRIF, then *STEP,PERTURBATION + *FREQUENCY
        scripts/aeroenv.sh python tools/l3xm_t3_ccx.py modal 7.56       # an explicit rpm

Element: S8R (quads) / S6 (triangles) on the SAME nodes (corner nodes = shell nodes, midside nodes inserted by ``write_ccx_mesh
(quadratic=True)``) with ``*SHELL SECTION, COMPOSITE`` per ply, as tools/l7n_ccx.py and tools/l3v2_ccx_s7_parity.py (L117 / T80).
Rotating case = what the shell S-4 rated case applies (tools/run_s4_rotating_modal.py::assemble_rotating): rotation axis +y through the
origin (``rotation_center = 0``: blade root on the axis, no hub radius), no precone/prebend, root clamped, no gravity, no Coriolis;
the shell carries the spin-softening term K_SP = -w^2 M_perp.  CalculiX's perturbation *FREQUENCY after the CENTRIF preload carries it too,
measured, not documented in the repo: removing K_SP from the shell moves 1E from +0.07 to +1.5 % (IEA-15) and +0.35 to +2.1 % (IEA-22) off CCX
(odd/tasks/l3-cross-model-multiblade.md T14, L21).
S-2 loads: ``Blade.s2_load_specs`` (the same vectors the shell solves; gravity as ``*DLOAD GRAV`` with the blade's g multiplier).
Outputs: ``logs/l3xm/<blade>/N<N>/s2_ccx/result.json`` and ``.../modal_ccx_parked|modal_ccx_rated/result.json`` (+ the .dat and the step
cards), fields/modes in ``$SCRATCH/tmp/l3xm/<blade>/N<N>/`` (outside the repo).
"""

from __future__ import annotations

import argparse
import inspect
import json
import os
import re
import shutil
import tempfile
import time
from pathlib import Path

import l3xm_blade as B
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


def static_steps(mesh, cases, loads):
    tip_label = int(C.tip_indices(mesh)[0]) + 1
    tail = "*BOUNDARY\nNROOTNODES, 1, 6, 0.0\n"
    applied = {}
    for k, lc in enumerate(cases):
        spec = loads[lc]
        tail += f"**\n** {lc} {spec['name']}\n*STEP\n*STATIC\n"
        if spec["type"] == "gravity":
            tail += C.dload_block("GRAV", -spec["value"][1])
            if k > 0:
                tail += C.cload_block(None, tip_label)
            applied[lc] = [0.0, 0.0, 0.0]  # body force: compared with m g below
        else:
            f3 = C.nodal_forces(mesh, lc, loads)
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


def resolve_rpm(arg: str, rated_rpm: float) -> float:
    """``rated`` -> the blade's rated rpm; anything else is a number in rpm."""
    return rated_rpm if arg == "rated" else float(arg)


def channel_for(mode: str, cases, rpm, rated_rpm):
    """Result channel: ``s2_ccx`` (all four LC; a subset appends the LC names), ``modal_ccx_parked``, ``modal_ccx_rated``
    (the blade's rated rpm) or ``modal_ccx_rpm<x>``."""
    if mode == "static":
        return "s2_ccx" if tuple(cases) == B.LCS else "s2_ccx_" + "_".join(cases)
    if rpm == 0.0:
        return "modal_ccx_parked"
    return "modal_ccx_rated" if rpm == rated_rpm else f"modal_ccx_rpm{rpm:g}"


_CACHE_TOKEN = re.compile(r"cache=[0-9a-f?]+")


def _raw_mesh_arrays_equal(key_a: str, key_b: str, cache_dir) -> None:
    """Stop unless the raw-mesh cache entries of the two cache-key prefixes exist and hold identical arrays (every array of the ``.npz``)."""
    if cache_dir is None:
        from tests.support.v2_blade import cache_dir as _cache_dir

        cache_dir = _cache_dir()
    paths = []
    for key in (key_a, key_b):
        hits = sorted(Path(cache_dir).glob(f"v2blade-{key}*.npz"))
        if len(hits) != 1:
            raise SystemExit(f"cannot verify the raw mesh: {len(hits)} cache entries v2blade-{key}*.npz in {cache_dir}")
        paths.append(hits[0])
    with np.load(paths[0], allow_pickle=False) as za, np.load(paths[1], allow_pickle=False) as zb:
        if sorted(za.files) != sorted(zb.files):
            raise SystemExit(f"raw mesh arrays differ: {paths[0].name} has {sorted(za.files)}, {paths[1].name} has {sorted(zb.files)}")
        bad = [k for k in za.files if not np.array_equal(za[k], zb[k])]
    if bad:
        raise SystemExit(f"raw mesh arrays differ between {paths[0].name} and {paths[1].name}: {bad}")


def check_expected_mesh(ident: str, ref_json, cache_dir=None) -> str:
    """Stop unless the mesh this run built is the mesh recorded in ``ref_json`` (a shell ``result.json``): the CalculiX numbers are
    only comparable to results measured on the same mesh configuration (AGENTS.md rule 9).  Returns the line.

    The identity line carries the cache key, which moves when the mesher sources change (T15) without the mesh changing (T17).  A line
    that differs ONLY in the ``cache=`` token is accepted when the raw-mesh cache entries of both keys hold identical arrays; every other
    difference, a missing cache entry or a differing array stops the run."""
    want = json.loads(Path(ref_json).read_text()).get("mesh")
    if not want:
        raise SystemExit(f"{ref_json} has no 'mesh' field to compare the mesh identity with")
    if ident == want:
        return ident
    got_key, want_key = _CACHE_TOKEN.search(ident), _CACHE_TOKEN.search(want)
    if got_key and want_key and _CACHE_TOKEN.sub("cache=", ident) == _CACHE_TOKEN.sub("cache=", want):
        _raw_mesh_arrays_equal(want_key.group()[len("cache="):], got_key.group()[len("cache="):], cache_dir)
        return ident
    raise SystemExit(f"mesh identity differs from {ref_json}:\n  built    {ident}\n  recorded {want}")


def build_parser():
    ap = argparse.ArgumentParser(description="CalculiX on the shell mesh (S-2 and parked / rated modes)")
    B.add_blade_args(ap)
    ap.add_argument("--expect-mesh", default=None, metavar="RESULT_JSON",
                    help="stop before running ccx unless the built mesh identity equals the 'mesh' field of this shell result.json")
    sub = ap.add_subparsers(dest="mode", required=True)
    st = sub.add_parser("static")
    st.add_argument("cases", nargs="*", choices=B.LCS, metavar="LC", help="load cases (default: all four)")
    md = sub.add_parser("modal")
    md.add_argument("rpm", help="rotor speed in rpm, or 'rated' for the blade's rated rpm (0 = parked)")
    return ap


def main(argv=None):
    args = build_parser().parse_args(argv)
    run = B.Run.from_args(args)
    mode = args.mode
    cases = (args.cases or list(B.LCS)) if mode == "static" else ()
    ccx = os.environ.get("CCX_BIN") or shutil.which("ccx")
    if not ccx:
        raise SystemExit("set CCX_BIN")
    import aeroelast
    from tests.support.ccx_io import parse_ccx_frequencies, run_ccx

    mesh, props, ident = C.build_mesh(run)
    n = mesh.node_count
    stamp(f"aeroelast {aeroelast.__file__}")
    stamp(f"{run.blade.key} mesh identity: {ident}")
    if args.expect_mesh:
        check_expected_mesh(ident, args.expect_mesh)
        stamp(f"mesh identity equals the one recorded in {args.expect_mesh} (same line, or only the cache key moved and the raw arrays are identical)")
    cnt = C.element_counts(mesh)
    stamp(f"elements {cnt}; ccx binary {ccx}")
    run.big(create=True)

    loads = None
    rpm = None
    if mode == "static":
        loads = run.blade.s2_load_specs()
        name = "static_" + "_".join(cases)
        steps, applied = static_steps(mesh, cases, loads)
    else:
        rpm = resolve_rpm(args.rpm, run.blade.rated_rpm)
        name = "modal_parked" if rpm == 0.0 else f"modal_rated_{rpm:g}rpm"
        steps, applied = (parked_steps() if rpm == 0.0 else rated_steps(rpm)), None

    out_dir = run.make(channel_for(mode, cases, rpm, run.blade.rated_rpm))
    root_nodes = mesh.get_node_set("RootNodes").nodes
    doc = {"case": name, "blade": run.blade.key, "chord_divisions": run.n, "mesh": ident, "nodes": n, "elements": cnt, "ccx": ccx,
           "jobid": os.environ.get("SLURM_JOB_ID"), "omp": os.environ.get("OMP_NUM_THREADS"), "applied_resultant_N": applied,
           "root_corner_nodes": len(root_nodes), "tip_ring_nodes": int(len(C.tip_indices(mesh))),
           "through_thickness": inspect.signature(C.deck_prefix).parameters["through_thickness"].default,
           "element": "S8R (quads) / S6 (triangles), *SHELL SECTION COMPOSITE per ply, same corner nodes as the shell"}
    if rpm is not None:
        doc["rpm"] = rpm
        doc["omega2_rad2_s2"] = (rpm * 2.0 * np.pi / 60.0) ** 2
    if loads is not None:
        doc["loads"] = {lc: {"value": list(v["value"]), "type": v["type"]} for lc, v in loads.items() if lc in cases}
    with tempfile.TemporaryDirectory(prefix="l3xm_ccx_", dir=os.environ.get("TMPDIR")) as tmp:
        deck = Path(tmp) / "blade.inp"
        prefix = C.deck_prefix(mesh, props, deck)
        doc["label_check_nodes"] = C.check_labels(mesh, deck.with_suffix(".msh"))
        deck.write_text(prefix + "**\n** ===== cross-model steps =====\n" + steps)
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
                           "comp": loads[lc]["comp"]}
            doc["tip"] = res
            np.savez(run.big() / f"ccx_{name}_fields.npz", **fields)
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
            np.savez(run.big() / f"ccx_{out_dir.name}_modes.npz", freqs=np.array(freqs), trans=np.stack([np.nan_to_num(m) for m in modes]))
            for f, lab, fr in zip(freqs, labels, fracs, strict=True):
                stamp(f"mode f={f:.6f} Hz {lab} (beam fraction {fr:.2f})")
    doc["elapsed_s"] = time.time() - T0
    (out_dir / "result.json").write_text(json.dumps(doc, indent=1) + "\n")
    stamp(f"written {out_dir}/result.json")
    B.print_todos(run.blade)


if __name__ == "__main__":
    main()
