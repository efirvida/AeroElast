"""L5 two-way T11a (S8 S2): the T10 uniform-thickness isotropic PROXY rotating in CalculiX (linear perturbation and NLGEOM with CENTRIF 7.56 rpm), N8.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD V2_BLADE_MESHER=gmsh CCX_BIN=... CCX_BIN_NL=... python -u tools/l5tw_t11a_ccx.py 8 <out.json> \
        --t10-json logs/l5_twoway/t10/run/t10_N8.json --workdir $SCRATCH/tmp/l5_t11a/work [--lams 0.01 0.1 0.5 1] [--threads 8] [--deck-only]

The decks are REGENERATED with the T10 code (``l5tw_t10_run.write_prefix`` -> ``l5tw_t11a_core.proxy_deck_prefix`` = the ``--proxy`` transformation chain of
``l5tw_t10_run.main`` -> ``l5tw_t10_core.case_steps``), same mesh, clamp, dead min-norm channel-a loads, E from the T10 json.  The regenerated parked linear deck is compared
byte for byte with the T10 deck of the same case (``deck_vs_t10``: the model part identical, the load digits to 1e-9) and its reading with the T10 json: the T10 numbers are reproduced or the run says why not.
Cases: ``uni_parked_lin_a`` (regression), ``uni_rot_lin_a`` (``*STEP, PERTURBATION`` about the centrifugal state) and ``uni_rot_nl_a`` (centrifugal NLGEOM step, then the aero
load factors as NLGEOM steps with the CENTRIF DLOAD kept).  Readings per unit aero load of ``u(lam) - u0`` as ``l5tw_t10_run.read_field``; fields to ``<out>.npz``.
"""

from __future__ import annotations

import argparse
import difflib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import l5tw_t10_core as K10  # noqa: E402
import l5tw_t10_run as R10  # noqa: E402
import l5tw_t11a_core as C11  # noqa: E402
import l5tw_t11a_setup as S11  # noqa: E402

T0 = time.time()


def stamp(msg):
    print(f"[{time.time() - T0:6.0f}s] {msg}", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("N")
    ap.add_argument("out", type=Path)
    ap.add_argument("--t10-json", type=Path, default=None, help="T10 run json of the same N: mesh identity, channel-a load, the parked deck and reading are checked against it (when present)")
    ap.add_argument("--young-json", type=Path, default=None, help="json carrying ``proxy.E_Pa`` (default: --t10-json); T11b uses the N8 proxy for every N")
    ap.add_argument("--cases", nargs="+", default=["uni_parked_lin_a", "uni_rot_lin_a", "uni_rot_nl_a"], choices=["uni_parked_lin_a", "uni_rot_lin_a", "uni_rot_nl_a", "uni_parked_nl_a"])
    ap.add_argument("--workdir", type=Path, required=True)
    ap.add_argument("--lams", nargs="+", type=float, default=[0.01, 0.1, 0.5, 1.0])
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--nl-timeout", type=float, default=None)
    ap.add_argument("--deck-only", action="store_true")
    args = ap.parse_args()
    t10 = json.loads(args.t10_json.read_text()) if args.t10_json else None
    young = float(json.loads((args.young_json or args.t10_json).read_text())["proxy"]["E_Pa"])
    ccx_lin = os.environ.get("CCX_BIN") or ""
    ccx_nl = os.environ.get("CCX_BIN_NL") or ccx_lin
    if not ccx_lin and not args.deck_only:
        raise SystemExit("set CCX_BIN")
    A = S11.import_chain(args.N)
    ctx = S11.load_context(A)
    mesh, props, c = ctx["mesh"], ctx["props"], ctx["c"]
    from tests.support.v2_blade import mesh_identity  # noqa: PLC0415

    ident = mesh_identity(mesh)
    if t10 is not None and ident != t10["mesh"]:
        raise SystemExit(f"mesh differs from the T10 run: {ident!r} vs {t10['mesh']!r}")
    if t10 is not None and not np.allclose(ctx["Fa_total"], np.asarray(t10["load_a_F_total"], float), rtol=1e-9, atol=1e-6):
        raise SystemExit(f"channel-a load differs from the T10 run: {ctx['Fa_total']} vs {t10['load_a_F_total']}")
    n_node, idx, tip, prod, strips_r = ctx["n_node"], ctx["idx"], ctx["tip"], ctx["prod"], ctx["strips_r"]
    omega, hub, bp = ctx["omega"], ctx["hub"], ctx["bp"]

    def read_field(du3):
        deg = np.rad2deg(c.production_twist(prod, du3[idx]))
        rd = K10.shell_reading(strips_r, deg, du3[tip, 1].mean(), du3[tip, 0].mean())
        rd["tip_axial"] = float(du3[tip, 2].mean())
        return rd

    wd = args.workdir
    prefix, nchk = R10.write_prefix(mesh, props, "s8r_ps", wd / "s8r_ps")
    pre = C11.proxy_deck_prefix(prefix, young)
    udir = wd / "uni"
    udir.mkdir(parents=True, exist_ok=True)
    for fn in ("model.msh", "model.nam"):
        (udir / fn).write_text((wd / "s8r_ps" / fn).read_text())
    stamp(f"deck prefix written, {nchk} node labels checked; E = {young:.6e}")
    omega2, point, axis = omega**2, (0.0, 0.0, -hub), tuple(float(x) for x in bp.AXIS)
    spec_all = {"uni_parked_lin_a": ("parked", "lin", [1.0]), "uni_rot_lin_a": ("rot", "lin", [1.0]), "uni_rot_nl_a": ("rot", "nl", list(args.lams)),
                "uni_parked_nl_a": ("parked", "nl", list(args.lams))}
    spec = {k: spec_all[k] for k in args.cases}
    doc = {"N": int(args.N), "mesh": ident, "n_nodes": int(n_node), "E_Pa": young, "omega_rad_s": omega, "lams": args.lams, "ccx_bin": ccx_lin, "ccx_bin_nl": ccx_nl, "jobid": os.environ.get("SLURM_JOB_ID"),
           "cases": {}, "ccx": {}}
    jobs = []
    for name, (state, kind, lams) in spec.items():
        steps, labels = K10.case_steps(state=state, kind=kind, lams=lams, f3=ctx["fa"], omega2=omega2, point=point, axis=axis)
        deck = udir / f"{name}.inp"
        deck.write_text(C11.deck_with_steps(pre, steps))
        doc["cases"][name] = {"state": state, "kind": kind, "lams": lams, "labels": labels, "deck": str(deck)}
        jobs.append((name, deck))
    # the regenerated parked linear deck against the T10 deck of the same case
    old = Path(t10["cases"]["uni_parked_lin_a"]["deck"]) if (t10 and "uni_parked_lin_a" in t10.get("cases", {}) and "uni_parked_lin_a" in spec) else None
    mine = (udir / "uni_parked_lin_a.inp").read_text() if old else ""
    if old is not None and old.exists():
        theirs = old.read_text()
        doc["deck_vs_t10"] = C11.decks_equivalent(mine, theirs)
        if not doc["deck_vs_t10"]["equivalent"]:
            doc["deck_diff_head"] = list(difflib.unified_diff(theirs.splitlines(), mine.splitlines(), "t10", "t11a", lineterm="", n=0))[:20]
    else:
        doc["deck_vs_t10"] = None
    stamp(f"decks written under {udir}; parked linear deck vs the T10 deck: {doc['deck_vs_t10']}")

    def dump():
        doc["elapsed_s"] = time.time() - T0
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(doc) + "\n")

    dump()
    if args.deck_only:
        return
    fields = {}

    def collect(name, rc, wall):
        deck = Path(doc["cases"][name]["deck"])
        cs = doc["cases"][name]
        cs.update(rc=rc, wall_s=wall)
        cs["sta"] = R10.sta_summary(deck.with_suffix(".sta"))
        out_txt = deck.with_suffix(".stdout").read_text(errors="replace")
        cs["newton"] = K10.newton_corrections(out_txt)[-40:]
        cs["stdout_tail"] = out_txt[-1500:]
        if rc != 0 or not deck.with_suffix(".frd").exists():
            stamp(f"  {name}: no result (rc={rc}); sta {cs['sta']}")
            return
        with open(deck.with_suffix(".frd"), errors="replace") as fh:
            blocks = K10.frd_disp_blocks(fh, n_node)
        if len(blocks) != len(cs["labels"]):
            stamp(f"  {name}: {len(blocks)} DISP blocks, expected {len(cs['labels'])}")
            return
        rot = cs["state"] == "rot"
        if rot:
            cs["u0_tip"] = {"tip_flap": float(blocks[0][tip, 1].mean()), "tip_edge": float(blocks[0][tip, 0].mean()), "tip_axial": float(blocks[0][tip, 2].mean())}
        doc["ccx"][name] = {f"{lam:g}": read_field(K10.per_unit(du, lam)) for lam, du in K10.increments(blocks, cs["labels"], rot).items()}
        for lab, b in zip(cs["labels"], blocks, strict=True):
            fields[f"{name}_u_{lab:g}"] = b
        stamp(f"  {name}: {len(blocks)} blocks read, sta {cs['sta']}")

    ccx_of = lambda name: ccx_nl if "_nl_" in name else ccx_lin  # noqa: E731
    timeout_of = lambda name: args.nl_timeout if "_nl_" in name else None  # noqa: E731
    # linear cases first (SPOOLES), then the NLGEOM cases one at a time with every thread
    lin_jobs = [j for j in jobs if "_lin_" in j[0]]
    nl_jobs = [j for j in jobs if "_nl_" in j[0]]
    for batch, par, thr in ((lin_jobs, max(1, len(lin_jobs)), max(1, args.threads // max(1, len(lin_jobs)))), (nl_jobs, 1, args.threads)):
        if not batch:
            continue
        for name, rc, wall in R10.run_ccx_pool(batch, ccx_of, par, thr, timeout_of):
            try:
                collect(name, rc, wall)
            except Exception as exc:  # noqa: BLE001  one unreadable case must not discard the others
                doc["cases"][name]["collect_error"] = repr(exc)
                stamp(f"  {name}: collect failed: {exc!r}")
            dump()
            np.savez_compressed(args.out.with_suffix(".npz"), **fields)
    # regression of the regenerated parked linear case against the T10 json
    reg = doc["ccx"].get("uni_parked_lin_a", {}).get("1")
    if reg is not None and t10 is not None and "uni_parked_lin_a" in t10.get("ccx", {}):
        old_rd = t10["ccx"]["uni_parked_lin_a"]["1"]
        doc["parked_lin_regression"] = {"tip_flap": [reg["tip_flap"], old_rd["tip_flap"]], "tw0.95": [reg["twist"][0.95] if 0.95 in reg["twist"] else reg["twist"]["0.95"], old_rd["twist"]["0.95"]]}
        stamp(f"parked linear regression (new, T10): {doc['parked_lin_regression']}")
    dump()
    stamp("done")


if __name__ == "__main__":
    main()
