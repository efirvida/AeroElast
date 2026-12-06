"""L5 two-way T10: why CalculiX NLGEOM does not converge on the composite shell blade (diagnostic probes of the first Newton iterations).

    scripts/aeroenv.sh python tools/l5tw_t10_probe.py <workdir of l5tw_t10_run --deck-only> <out.json> [--timeout 240 --parallel 4 --threads 4]

Every probe is the FIRST step of the parked channel-a NLGEOM deck (load factor 0.01 of rated, first increment 0.25 of the step, i.e. 0.0025 of
rated) with one change, run for ``--timeout`` seconds; the recorded quantity is the Newton history: largest correction to displacement per
iteration, its node and dof, and the verdict.  A model that is well posed for NLGEOM shows a correction of the order of the physical response
(0.0025 x 18.7 m tip flap = 0.05 m) shrinking quadratically; the blade shows ~11.7 m at one expanded node and divergence.
Variants: ``base`` (S8R plane-stress law, composite per-element sections, SPOOLES, ccx_i8), ``pardiso`` (same, ccx_i8_pardiso), ``tiny``
(load x 1e-4, SPOOLES) and ``tiny_pardiso``, ``law3d`` (writer 3D law), ``s4`` (S4/S3), ``iso_plies`` (isotropic plies, composite sections),
``iso_sections`` (one isotropic layer of the section's own thickness), ``iso_uniform`` (one isotropic layer of the SAME thickness 0.05 m in every element),
``bc3`` (root translations only).
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import l5tw_t10_core as K10  # noqa: E402

MARK = "** ===== T10 steps"
BIN = Path(os.environ.get("CCX_BIN", "ccx_i8"))


def variants(work: Path) -> dict[str, dict]:
    """``{name: {"text": deck text, "binary": path}}`` from the decks of the deck-only run."""
    base = (work / "s8r_ps" / "s8r_ps_parked_nl_a.inp").read_text()
    pre, steps = base[:base.index(MARK)], base[base.index(MARK):]
    first = K10.first_step_only(base)
    spooles = BIN
    pardiso = BIN.with_name(BIN.name + "_pardiso")

    def other_prefix(variant):
        t = (work / variant / f"{variant}_parked_lin_a.inp").read_text()
        return t[:t.index(MARK)]

    iso_mat = lambda text: K10.define_iso_material(text, 3.0e10, 0.3, 1900.0)  # noqa: E731
    return {
        "base": {"text": first, "binary": spooles, "dir": "s8r_ps"},
        "pardiso": {"text": first, "binary": pardiso, "dir": "s8r_ps"},
        "tiny": {"text": pre + K10.scale_loads(first[len(pre):], 1e-4), "binary": spooles, "dir": "s8r_ps"},
        "tiny_pardiso": {"text": pre + K10.scale_loads(first[len(pre):], 1e-4), "binary": pardiso, "dir": "s8r_ps"},
        "law3d": {"text": K10.first_step_only(other_prefix("s8r_3d") + steps), "binary": spooles, "dir": "s8r_3d"},
        "s4": {"text": K10.first_step_only(other_prefix("s4_ps") + steps), "binary": spooles, "dir": "s4_ps"},
        "iso_plies": {"text": K10.isotropic_plies(first, 3.0e10, 0.3), "binary": spooles, "dir": "s8r_ps"},
        "iso_sections": {"text": K10.iso_sections(iso_mat(first)), "binary": spooles, "dir": "s8r_ps"},
        "iso_uniform": {"text": K10.iso_sections(iso_mat(first), 0.05), "binary": spooles, "dir": "s8r_ps"},
        "bc3": {"text": first.replace("NROOTNODES, 1, 6, 0.0", "NROOTNODES, 1, 3, 0.0"), "binary": spooles, "dir": "s8r_ps"},
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("workdir", type=Path)
    ap.add_argument("out", type=Path)
    ap.add_argument("--timeout", type=float, default=240.0)
    ap.add_argument("--parallel", type=int, default=4)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--only", nargs="*", default=[])
    args = ap.parse_args()
    vs = {k: v for k, v in variants(args.workdir).items() if not args.only or k in args.only}
    env = {**os.environ, "OMP_NUM_THREADS": str(args.threads), "CCX_NPROC_EQUATION_SOLVER": str(args.threads)}
    res, running, queue = {}, {}, list(vs)
    t0 = time.time()
    while queue or running:
        while queue and len(running) < args.parallel:
            name = queue.pop(0)
            v = vs[name]
            d = args.workdir / "probe" / name
            d.mkdir(parents=True, exist_ok=True)
            for fn in ("model.msh", "model.nam"):
                (d / fn).write_text((args.workdir / v["dir"] / fn).read_text())
            (d / "p.inp").write_text(v["text"])
            log = open(d / "p.stdout", "w")
            running[name] = (subprocess.Popen([str(v["binary"]), "p"], cwd=d, stdout=log, stderr=subprocess.STDOUT, env=env), time.time(), log, d)
            print(f"[{time.time() - t0:5.0f}s] start {name}", flush=True)
        time.sleep(3)
        for name in list(running):
            p, t, log, d = running[name]
            if p.poll() is None and time.time() - t > args.timeout:
                p.kill()
                p.wait()
            if p.poll() is not None:
                log.close()
                del running[name]
                hist = K10.newton_corrections((d / "p.stdout").read_text(errors="replace"))
                res[name] = {"rc": p.returncode, "wall_s": time.time() - t, "binary": str(vs[name]["binary"]), "history": hist,
                             "first_correction": hist[0] if hist else None}
                print(f"[{time.time() - t0:5.0f}s] end {name} rc={p.returncode} its={len(hist)} first={hist[0] if hist else None}", flush=True)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(res, indent=1) + "\n")
    print(f"written {args.out}")


if __name__ == "__main__":
    main()
