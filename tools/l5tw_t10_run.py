"""L5 two-way T10 (S8.2 S2, user L14 item 2): CalculiX linear and NLGEOM on OUR shell model of the rotating IEA-15 blade, vs BeamDyn.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD V2_BLADE_MESHER=gmsh python -u tools/l5tw_t10_run.py <N> <out.json> --sonata <blade.dat> \
        --workdir $SCRATCH/tmp/l5_t10/<job> [--groups study main] [--only <case> ...] [--lams 0.01 0.1 0.5 1] [--parallel 4 --threads 4] [--deck-only]

Same mesh, layup, root clamp and load as ``tools/l5tw_t8_run.py`` (gmsh chord division N, the production min-norm rated load; channel ``a`` = its
strip force at the BeamDyn reference axis, ``full`` = the load itself), nodal dead loads on the nodes the load lives on, rotor speed as ``*DLOAD
CENTRIF`` about +y through (0, 0, -hub) at 7.56 rpm.  The shell setup replicates the first 120 lines of ``l5tw_t8_run.main`` calling the same
functions (mesh, coupling, ``mean_load``, ``split_loads``, ``rotating_keff``, the production strip read); nothing of the load is re-derived.

Reads per case: tip flap / edge at the TipNodes and the production strip twist (``production_twist``) at r/R 0.6 / 0.8 / 0.95, of the aero
increment ``u(lam) - u0`` divided by ``lam``, exactly the T8 reads; the shell linear solves and BeamDyn (SONATA blade, T2/T3 construction) at the same
scales come from the same process.  CalculiX cases are ``<variant>_<state>_<kind>_<channel>`` (core docstring for the step layout).
Variants: ``s8r_ps`` = S8R/S6 with the plane-stress through-thickness law (the writer's ``plane_stress``, S14 of the L3 cross-model campaign: the
same constitutive law as the shell), ``s8r_3d`` = the writer default (E3 / nu13 / nu23 from the cards, 3D), ``s4_ps`` = S4/S3 (linear, ``quadratic=False``).
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import l5tw_t10_core as K10  # noqa: E402

VARIANTS = {"s8r_ps": {"quadratic": True, "through_thickness": "plane_stress"},
            "s8r_3d": {"quadratic": True, "through_thickness": "3d"},
            "s4_ps": {"quadratic": False, "through_thickness": "plane_stress"}}
MAIN_VARIANT = "s8r_ps"
CHANNELS = ("a", "full")
STATES = ("parked", "rot")
BD_LIN_SCALE = 0.01  # BeamDyn's "linear" (T8): the smallest scale, per unit load
T0 = time.time()


def stamp(msg):
    print(f"[{time.time() - T0:6.0f}s] {msg}", flush=True)


def case_list(groups, lams, only):
    """``[(name, variant, state, kind, channel, lams)]``: ``study`` = parked linear on the three variants, ``main`` = the main variant on every state / kind / channel."""
    out = []
    if "study" in groups:
        for v in VARIANTS:
            for ch in CHANNELS:
                out.append((f"{v}_parked_lin_{ch}", v, "parked", "lin", ch, [1.0]))
    if "main" in groups:
        for st in STATES:
            for ch in CHANNELS:
                out.append((f"{MAIN_VARIANT}_{st}_lin_{ch}", MAIN_VARIANT, st, "lin", ch, [1.0]))
                out.append((f"{MAIN_VARIANT}_{st}_nl_{ch}", MAIN_VARIANT, st, "nl", ch, list(lams)))
    seen, uniq = set(), []
    for c in out:
        if c[0] not in seen and (not only or c[0] in only):
            seen.add(c[0])
            uniq.append(c)
    return uniq


def write_prefix(mesh, props, variant, vdir: Path):
    """Model data of the variant (writer deck cut before its ``*BOUNDARY``) in ``vdir``; returns the prefix text and checks the labels."""
    import l3xm_t3_common as C3
    from aeroelast.core.mesh.io.writers import write_ccx_mesh

    vdir.mkdir(parents=True, exist_ok=True)
    deck = vdir / "model.inp"
    v = VARIANTS[variant]
    write_ccx_mesh(mesh, str(deck), properties=props, boundary_nodeset="RootNodes", solver_type="Modal", num_modes=12, quadratic=v["quadratic"],
                   span_direction=(0.0, 0.0, 1.0), through_thickness=v["through_thickness"])
    n = C3.check_labels(mesh, deck.with_suffix(".msh"))
    return K10.cut_before_boundary(deck.read_text()), n


def run_ccx_pool(jobs, ccx_of, parallel, threads, timeout_of=lambda name: None):
    """``jobs`` = [(name, deck_path)]; runs ``parallel`` ccx processes at a time (``threads`` OpenMP / solver threads each, ``ccx_of(name)`` the
    binary); a case running longer than ``timeout_of(name)`` s is killed (rc -9, recorded, never retried).  Yields (name, rc, wall_s)."""
    env = {**os.environ, "OMP_NUM_THREADS": str(threads), "CCX_NPROC_EQUATION_SOLVER": str(threads), "OPENBLAS_NUM_THREADS": "1"}
    running, queue = {}, list(jobs)
    while queue or running:
        while queue and len(running) < parallel:
            name, deck = queue.pop(0)
            log = open(deck.with_suffix(".stdout"), "w")
            stamp(f"ccx start {name} ({Path(ccx_of(name)).name})")
            running[name] = (subprocess.Popen([ccx_of(name), deck.stem], cwd=deck.parent, stdout=log, stderr=subprocess.STDOUT, env=env), time.time(), log)
        time.sleep(5)
        for name in list(running):
            p, t, log = running[name]
            if p.poll() is None and timeout_of(name) and time.time() - t > timeout_of(name):
                p.kill()
                p.wait()
            if p.poll() is not None:
                log.close()
                del running[name]
                stamp(f"ccx end {name} rc={p.returncode} {time.time() - t:.0f} s")
                yield name, p.returncode, time.time() - t


def sta_summary(sta: Path) -> dict:
    """Summary of the ccx ``.sta`` file: rows ``step, increment, attempt, iterations, ...`` (the attempt carries a ``U`` suffix when it was cut back)."""
    return sta_rows_summary(sta.read_text(errors="replace") if sta.exists() else "")


def sta_rows_summary(text: str) -> dict:
    rows = []
    for ln in text.splitlines():
        p = ln.split()
        if len(p) >= 4 and p[0].isdigit() and p[1].isdigit() and p[2].rstrip("U").isdigit() and p[3].isdigit():
            rows.append([int(p[0]), int(p[1]), int(p[2].rstrip("U")), int(p[3]), p[2].endswith("U")])
    return {"rows": len(rows), "steps": sorted({r[0] for r in rows}), "max_attempt": max((r[2] for r in rows), default=0),
            "total_iterations": sum(r[3] for r in rows), "cutbacks": sum(1 for r in rows if r[4]), "last": rows[-1][:4] if rows else None}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("N")
    ap.add_argument("out", type=Path)
    ap.add_argument("--sonata", type=Path, required=True)
    ap.add_argument("--workdir", type=Path, required=True)
    ap.add_argument("--groups", nargs="+", default=["study", "main"], choices=["study", "main"])
    ap.add_argument("--only", nargs="*", default=[])
    ap.add_argument("--lams", nargs="+", type=float, default=[0.01, 0.1, 0.5, 1.0])
    ap.add_argument("--parallel", type=int, default=4)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--ccx-timeout", type=float, default=None, help="kill a composite-model NLGEOM case running longer than this many seconds (recorded, not retried)")
    ap.add_argument("--proxy", action="store_true", help="after the cases: uniform-thickness isotropic proxy (parked), linear and NLGEOM")
    ap.add_argument("--merge-json", type=Path, default=None, help="take shell_lin / shell_cf_lin / bd from this earlier run json of the same N (use with --no-shell --no-bd)")
    ap.add_argument("--no-bd", action="store_true")
    ap.add_argument("--no-shell", action="store_true", help="skip the shell linear solves (K_eff assembly)")
    ap.add_argument("--deck-only", action="store_true", help="write the decks and stop before running ccx")
    ap.add_argument("--t8-json", type=Path, default=None, help="T8 run json of the same N: the channel-a shell linear reads and BeamDyn are cross-checked against it")
    args = ap.parse_args()
    ccx = os.environ.get("CCX_BIN") or ""
    if not ccx and not args.deck_only:
        raise SystemExit("set CCX_BIN")
    sonata_text = args.sonata.read_text()
    sys.argv = [sys.argv[0], args.N]  # l7r_run pops the chord division
    import l7r_run as R  # noqa: PLC0415

    A = R.R
    c, tp = A.c, A.tp
    bp = c.bp
    import l5tw_t2_run as T2  # noqa: PLC0415
    import l5tw_t2c_core as K  # noqa: PLC0415
    import l5tw_t2c_run as T2C  # noqa: PLC0415

    mesh, props, asm = A.build_structure("base")
    from tests.support.v2_blade import mesh_identity  # noqa: PLC0415

    ident = mesh_identity(mesh)
    stamp(f"shell mesh {ident}")
    cfg, cmesh, viz, _ep = c.load_coupling()
    hub, omega = tp.HUB_RADIUS, bp.OMEGA
    n_node, dpn, n_dof = mesh.node_count, asm.dofs_per_node, asm.dofs_count
    X = np.asarray(mesh.coords_array, float)
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    tip = np.array([mesh.node_id_to_index[i] for i in mesh.get_node_set("TipNodes").node_ids])
    r0_of_z = lambda z: bp.ref_axis_mesh(kp_bd, np.array([z]))[0]  # noqa: E731

    def to_dof(f3):
        f = np.zeros(n_dof)
        for d in range(3):
            f[d::dpn] = f3[:, d]
        return f

    prod = c.make_participant(cfg, cmesh, viz, None)  # min-norm production default (L12)
    idx = c.coupling_index(prod, mesh)
    f_cpl, _ = c.mean_load(prod)
    f3 = c.to_full(f_cpl, idx, n_node)
    support = np.zeros(n_node, bool)
    support[idx] = True
    fa, _fb, _fc, _info = K.split_loads(X, f3, support, r0_of_z)
    loads = {"full": f3, "a": fa}
    rows, _F, _M, _z = bp.bin_rows(X, f3, kp_bd)
    strips_r, strips_z = np.asarray(prod._ref_r, float), c.ring_z(prod)
    stamp(f"min-norm load F = {f_cpl.sum(0)}; ccx loads: full {int(np.any(f3 != 0, axis=1).sum())} nodes, a {int(np.any(fa != 0, axis=1).sum())} nodes")

    def read_field(du3):
        """Reading of the aero increment field per unit load (n_node, 3 -> tip + production strip twist)."""
        deg = np.rad2deg(c.production_twist(prod, du3[idx]))
        rd = K10.shell_reading(strips_r, deg, du3[tip, 1].mean(), du3[tip, 0].mean())
        rd["tip_axial"] = float(du3[tip, 2].mean())
        rd["twist_deg_strips"] = [None if not np.isfinite(v) else float(v) for v in deg]
        return rd

    doc = {"N": int(args.N), "mesh": ident, "n_nodes": int(n_node), "rpm": bp.RPM_RATED, "omega_rad_s": omega, "hub_radius": hub, "lams": args.lams,
           "load_F_total": f_cpl.sum(0).tolist(), "load_a_F_total": fa.sum(0).tolist(), "strips": {"r": strips_r.tolist(), "z": strips_z.tolist()},
           "ccx_bin": ccx, "jobid": os.environ.get("SLURM_JOB_ID"), "variants": VARIANTS, "shell_lin": {}, "bd": {}, "ccx": {}, "cases": {}}

    def dump():
        doc["elapsed_s"] = time.time() - T0
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(doc) + "\n")

    if args.merge_json:
        prev = json.loads(args.merge_json.read_text())
        if prev.get("mesh") != ident or int(prev["N"]) != int(args.N):
            raise SystemExit(f"--merge-json is from another mesh: {prev.get('mesh')!r}")
        for key in ("shell_lin", "shell_cf_lin", "bd"):
            if key in prev:
                doc[key] = prev[key]
        doc["merged_from"] = {"json": str(args.merge_json), "jobid": prev.get("jobid")}
        stamp(f"shell / BeamDyn results merged from {args.merge_json}")

    # decks first (cheap, and a label or writer failure should stop before any solve)
    cases = case_list(args.groups, args.lams, set(args.only))
    omega2 = omega**2
    point, axis = (0.0, 0.0, -hub), tuple(float(x) for x in bp.AXIS)
    args.workdir.mkdir(parents=True, exist_ok=True)
    prefixes = {}
    for v in sorted({cs[1] for cs in cases}):
        prefixes[v], nchk = write_prefix(mesh, props, v, args.workdir / v)
        stamp(f"variant {v}: deck prefix written, {nchk} node labels checked")
    jobs = []
    for name, v, st, kind, ch, lams in cases:
        steps, labels = K10.case_steps(state=st, kind=kind, lams=lams, f3=loads[ch], omega2=omega2, point=point, axis=axis)
        deck = args.workdir / v / f"{name}.inp"
        deck.write_text(prefixes[v] + "**\n** ===== T10 steps =====\n*BOUNDARY\nNROOTNODES, 1, 6, 0.0\n" + steps)
        doc["cases"][name] = {"variant": v, "state": st, "kind": kind, "channel": ch, "lams": lams, "labels": labels, "deck": str(deck)}
        jobs.append((name, deck))
    stamp(f"{len(jobs)} decks written under {args.workdir}")
    dump()
    if args.deck_only:
        return

    # shell linear solves (the model-form reference of the same mesh, loads and clamp)
    if not args.no_shell:
        K_rot, free = bp.rotating_keff(asm, mesh, omega, hub)
        K_par = T2C.parked_k(asm)
        import l5tw_t8_core as C8  # noqa: PLC0415
        from scipy.sparse import coo_matrix  # noqa: PLC0415

        mr, _, mv = asm._rust.assemble_m()
        nodal_m = C8.lumped_translational_mass(np.asarray(mr), np.asarray(mv), dpn, n_node)
        kr, kc, kv = (np.asarray(a) for a in C8.ksp_coo(nodal_m, dpn, bp.AXIS, omega))
        K_nosp = (K_rot - coo_matrix((kv, (kr, kc)), shape=(n_dof, n_dof)).tocsr()).tocsr()  # K + K_G: the CalculiX perturbation step has no spin softening
        lin = {"rot": T2C.Factorized(asm, K_rot, free), "parked": T2C.Factorized(asm, K_par, free), "rot_noksp": T2C.Factorized(asm, K_nosp, free)}
        f_cf0 = np.asarray(asm.assemble_centrifugal_load(omega, bp.AXIS, np.array([0.0, 0.0, -hub])), float)
        u_cf = lin["parked"].solve(f_cf0)
        doc["shell_cf_lin"] = {"tip_flap": float(u_cf[1::dpn][tip].mean()), "tip_edge": float(u_cf[0::dpn][tip].mean()), "tip_axial": float(u_cf[2::dpn][tip].mean())}
        for st in (*STATES, "rot_noksp"):
            doc["shell_lin"][st] = {}
            for ch in CHANNELS:
                u = lin[st].solve(to_dof(loads[ch]))
                du3 = np.column_stack([u[d::dpn] for d in range(3)])
                doc["shell_lin"][st][ch] = read_field(du3)
        stamp("shell linear solves done")
        dump()

    # BeamDyn (SONATA) at the same scales, per unit load
    if not args.no_bd:
        rows_case = {"full": rows, "a": rows.copy()}
        rows_case["a"][:, 4:7] = 0.0
        scales = sorted({BD_LIN_SCALE, *args.lams})
        for st in STATES:
            doc["bd"][st] = {}
            for ch in CHANNELS:
                work = Path(tempfile.mkdtemp(prefix=f"bd_t10_{st}_{ch}_", dir=os.environ.get("TMPDIR")))
                bd, _h = T2.run_beamdyn_sonata(bp, work, rows_case[ch], hub, scales, omega if st == "rot" else 0.0, sonata_text)
                doc["bd"][st][ch] = {f"{s:g}": K10.bd_reading(strips_r, strips_z, bd["z"], bd[s]["u"], np.rad2deg(np.asarray(bd[s]["twist"]))) for s in scales}
            stamp(f"BeamDyn {st} done")
        dump()

    # CalculiX
    ccx_nl = os.environ.get("CCX_BIN_NL") or ccx  # NLGEOM decks: PARDISO (the SPOOLES build returns a stalled second iteration, probes)
    ccx_of = lambda name: ccx_nl if "_nl_" in name else ccx  # noqa: E731
    timeout_of = lambda name: args.ccx_timeout if (name.startswith(MAIN_VARIANT) and "_nl_" in name) else None  # noqa: E731

    def collect(name, deck):
        """Read the frd of a finished case into ``doc['ccx'][name]`` (per-unit readings at every load factor)."""
        cs = doc["cases"][name]
        cs["sta"] = sta_summary(deck.with_suffix(".sta"))
        cs["newton"] = K10.newton_corrections(deck.with_suffix(".stdout").read_text(errors="replace"))[-40:]
        cs["stdout_tail"] = deck.with_suffix(".stdout").read_text(errors="replace")[-1500:]
        if cs["rc"] != 0 or not deck.with_suffix(".frd").exists():
            stamp(f"  {name}: no result (rc={cs['rc']}); sta {cs['sta']}")
            dump()
            return
        with open(deck.with_suffix(".frd"), errors="replace") as fh:
            blocks = K10.frd_disp_blocks(fh, n_node)
        cs["n_blocks"] = len(blocks)
        if len(blocks) != len(cs["labels"]):
            stamp(f"  {name}: {len(blocks)} DISP blocks, expected {len(cs['labels'])}")
            dump()
            return
        cs["nan_nodes"] = [int(np.isnan(b).any(axis=1).sum()) for b in blocks]
        rot = cs["state"] == "rot"
        if rot:
            cs["u0_tip"] = {"tip_flap": float(blocks[0][tip, 1].mean()), "tip_edge": float(blocks[0][tip, 0].mean()), "tip_axial": float(blocks[0][tip, 2].mean())}
        doc["ccx"][name] = {f"{lam:g}": read_field(K10.per_unit(du, lam)) for lam, du in K10.increments(blocks, cs["labels"], rot).items()}
        np.savez(args.workdir / f"{name}_fields.npz", labels=np.array(cs["labels"]), **{f"u{i}": b for i, b in enumerate(blocks)})
        stamp(f"  {name}: {len(blocks)} blocks read, sta {cs['sta']}")
        dump()

    def run_jobs(job_list):
        for name, rc, wall in run_ccx_pool(job_list, ccx_of, args.parallel, args.threads, timeout_of):
            doc["cases"][name].update(rc=rc, wall_s=wall)
            try:
                collect(name, Path(doc["cases"][name]["deck"]))
            except Exception as exc:  # noqa: BLE001  one unreadable case must not discard the others
                doc["cases"][name]["collect_error"] = repr(exc)
                stamp(f"  {name}: collect failed: {exc!r}")
                dump()

    run_jobs(jobs)

    # proxy: the same geometry as a UNIFORM-thickness isotropic shell (CalculiX NLGEOM does not converge on the per-element thickness of the
    # composite model, probes), Young's modulus scaled so that its LINEAR parked channel-a tip flap equals the composite model's
    if args.proxy:
        t_uni, e0, nu, rho = 0.05, 3.0e10, 0.3, 1900.0
        base_text = (args.workdir / MAIN_VARIANT / f"{MAIN_VARIANT}_parked_lin_a.inp").read_text()
        pre = K10.define_iso_material(K10.isotropic_plies(K10.iso_sections(base_text[:base_text.index("** ===== T10 steps")], t_uni), e0, nu), e0, nu, rho)
        pdir = args.workdir / "uni"
        pdir.mkdir(exist_ok=True)
        for fn in ("model.msh", "model.nam"):
            (pdir / fn).write_text((args.workdir / MAIN_VARIANT / fn).read_text())

        def proxy_deck(name, state, kind, ch, lams, young):
            text = pre.replace(f"{e0:.6E}, {nu:.6f}", f"{young:.6E}, {nu:.6f}")
            steps, labels = K10.case_steps(state=state, kind=kind, lams=lams, f3=loads[ch], omega2=omega2, point=point, axis=axis)
            deck = pdir / f"{name}.inp"
            deck.write_text(text + "**\n** ===== T10 steps =====\n*BOUNDARY\nNROOTNODES, 1, 6, 0.0\n" + steps)
            doc["cases"][name] = {"variant": "uni", "state": state, "kind": kind, "channel": ch, "lams": lams, "labels": labels, "deck": str(deck)}
            return name, deck

        run_jobs([proxy_deck("uni_parked_lin_a_E0", "parked", "lin", "a", [1.0], e0)])
        f0 = doc["ccx"].get("uni_parked_lin_a_E0", {}).get("1", {}).get("tip_flap")
        if f0:
            target = doc["shell_lin"]["parked"]["a"]["tip_flap"]
            young = e0 * f0 / target
            doc["proxy"] = {"thickness_m": t_uni, "E0_Pa": e0, "E_Pa": young, "nu": nu, "tip_flap_E0": f0, "tip_flap_target": target}
            jl = [proxy_deck(f"uni_parked_lin_{ch}", "parked", "lin", ch, [1.0], young) for ch in CHANNELS]
            jl += [proxy_deck(f"uni_parked_nl_{ch}", "parked", "nl", ch, list(args.lams), young) for ch in CHANNELS]
            run_jobs(jl)
    stamp("done")
    dump()


if __name__ == "__main__":
    main()
