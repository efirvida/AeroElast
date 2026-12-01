"""T16b (odd/tasks/l3-cross-model-multiblade.md, S13 b, step 1-2): which constitutive translation explains the shell-vs-CalculiX LC1 gap of IEA-3.4 N20?

    CCX_BIN=<ccx_i8> OMP_NUM_THREADS=8 CCX_NPROC_EQUATION_SOLVER=8 TMPDIR=$SCRATCH/tmp/<job> \\
        scripts/aeroenv.sh python tools/l3xm_t16b_variants.py ccx   --variant nu_eq12 --out-dir logs/l3xm/iea34/t16b/ccx_nu_eq12
        scripts/aeroenv.sh python tools/l3xm_t16b_variants.py shell --variant core_gts_x10 --out-dir logs/l3xm/iea34/t16b/shell_core_gts_x10
        scripts/aeroenv.sh python tools/l3xm_t16b_variants.py segment --variant base --eta-max 0.2 --chord-divisions 30 --out-dir logs/l3xm/iea34/t16b/segment_N30
        scripts/aeroenv.sh python tools/l3xm_t16b_variants.py report --pair shell:base:ccx:nu_eq12 --pair shell:core_gts_x10:ccx:core_gts_x10 --out-dir logs/l3xm/iea34/t16b/report

Blade: ``--blade iea34`` (default, the blade T16b measured) / ``iea15`` / ``iea22``, chord N from ``--chord-divisions`` (default 20); T17 (user L34) runs the ``e3_soft`` CalculiX variant on the other two:

    scripts/aeroenv.sh python tools/l3xm_t16b_variants.py --blade iea22 ccx --variant e3_soft --cases LC1,LC2 --out-dir logs/l3xm/iea22/t17/ccx_e3_soft
    scripts/aeroenv.sh python tools/l3xm_t16b_variants.py --blade iea22 report --case LC2 --pair shell:base:ccx:e3_soft --out-dir logs/l3xm/iea22/t17/report_LC2

``--cases`` (ccx only, default ``LC1``) puts the listed S-2 steps in one deck; ``report --case`` (default ``LC1``) compares one of them.  A blade whose current mesh cache key differs from the stored S-2 runs
(same counts, sizing and environment) is accepted (``mesh_identity_status``) and the difference is recorded in ``result.json``; ``--variant base`` then reruns the baseline on the current mesh and records its
distance to the stored CalculiX field, which is the node-level identity check.

Diagnosis only: nothing under ``src/`` or ``crates/`` is changed by this tool.  The variant CalculiX deck is the 3D-law deck of the production writer
(``base_deck_prefix`` = ``l3xm_t3_common.deck_prefix(..., through_thickness="3d")``) with the ``*ELASTIC, TYPE=ENGINEERING CONSTANTS`` cards rewritten (``rewrite_elastic_cards``); the shell variant wraps
``_aeroelast.OrthotropicMaterial`` only while ``build_rust_properties`` runs (as ``l3xm_t16_shell_variants.shear_correction`` does for the Laminate).

T18a (S14, user L37): ``deck_prefix`` now defaults to the writer's ``through_thickness="plane_stress"``, which is what ``e3_soft`` rewrites into the cards (E3 x 1e-3,
``E3_FACTOR`` = ``writers.PLANE_STRESS_E3_SCALE``; tested byte for byte).  The tool keeps its 3D base explicit (``BASE_THROUGH_THICKNESS``) so that ``base`` still reproduces the
stored 3D baseline and ``e3_soft`` is applied to it exactly once (never x1e-6); ``--variant e3_soft`` therefore equals the campaign's default deck.

Variants (``VARIANTS``; CCX engineering constants E1 E2 E3 nu12 nu13 nu23 G12 G13 G23, windIO order, 1 = fibre):

* ``base``          the production translation (writer: ``nu13 = nu31 = nu13 E3 / E1``, i.e. the reciprocity-scaled value, in the slot CalculiX reads as nu13).
* ``nu_eq12``       nu13 = nu23 = nu12 (the yaml's own values for every IEA-3.4 material: nu = [x, x, x]).  Shell: nu23 = nu12, nu31 = nu12 E3 / E1.
* ``g_eq12``        G13 = G23 = G12 (a no-op on IEA-3.4: every material has one G).
* ``e3_soft``       E3 x 1e-3 on every material of the CalculiX deck (nu13, nu23 as written): the expanded 3D shell elements then carry sigma33 ~ 0, i.e. plane stress as the
                    shell assumes; the shell side is the identity (T16b step 1b: the nu13 / nu23 change moved CalculiX, so its through-thickness constitutive treatment matters).
* ``e3_soft_1e2`` / ``e3_soft_1e4``  the same with 1e-2 / 1e-4 (convergence of the plane-stress limit); ``e3_soft_core`` / ``e3_soft_rest``  E3 x 1e-3 on the core materials only / on every other material.
* ``core_gts_x10``  the core materials (isotropic, E between 1e7 and 1e9 Pa: balsa and foam, E = 50 MPa) get G13 and G23 x 10, in both models (transverse shear only).

Outputs: ``<out-dir>/result.json``; fields ``$SCRATCH/tmp/l3xm_t16b/<blade>/N<N>/{ccx,shell}_<variant>_fields.npz`` (outside the repository).  ``report`` compares
stored fields pairwise (tip, field, span bands, rotation attribution) and says which share of the baseline gap a variant closes.  Nothing runs at import.
"""

from __future__ import annotations

import argparse
import contextlib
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

DEFAULT_BLADE = "iea34"
HEADER = "*ELASTIC, TYPE=ENGINEERING CONSTANTS"
KEYS = ("e1", "e2", "e3", "nu12", "nu13", "nu23", "g12", "g13", "g23")
CORE_E = (1.0e7, 1.0e9)  #: Young's modulus range [Pa] that selects the core materials (balsa / foam of IEA-3.4: 50 MPa; paint 4.56 MPa and adhesive 4.56 GPa are outside)
CORE_FACTOR = 10.0
E3_FACTORS = {"e3_soft": 1.0e-3, "e3_soft_1e2": 1.0e-2, "e3_soft_1e4": 1.0e-4}  #: E3 multipliers: sigma33 ~ 0 whatever eps33 the 3D elements of CalculiX's expanded shell develop (plane stress)
E3_FACTOR = E3_FACTORS["e3_soft"]
BASE_THROUGH_THICKNESS = "3d"  #: the law of the stored T16b / T17 baseline; the variants rewrite this deck (``deck_prefix`` defaults to plane stress since T18a)


def base_deck_prefix(mesh, props, deck: Path) -> str:
    """The production CalculiX deck prefix under the 3D through-thickness law, the base every ``ccx_variant`` is applied to."""
    return C.deck_prefix(mesh, props, deck, through_thickness=BASE_THROUGH_THICKNESS)


# ------------------------------------------------------------------------------------------------ constitutive variants (pure)
def is_core(e1, e2, e3):
    """Isotropic material with a modulus in ``CORE_E`` (the sandwich core of the IEA-3.4 yaml)."""
    return abs(e1 - e2) <= 1e-9 * e1 and abs(e1 - e3) <= 1e-9 * e1 and CORE_E[0] <= e1 <= CORE_E[1]


def ccx_variant(m: dict, variant: str) -> dict:
    """Engineering constants ``m`` (keys ``KEYS``) after ``variant``; a new dict."""
    out = dict(m)
    if variant == "base":
        return out
    if variant == "nu_eq12":
        out["nu13"] = out["nu23"] = out["nu12"]
    elif variant == "g_eq12":
        out["g13"] = out["g23"] = out["g12"]
    elif variant == "core_gts_x10":
        if is_core(m["e1"], m["e2"], m["e3"]):
            out["g13"] = m["g13"] * CORE_FACTOR
            out["g23"] = m["g23"] * CORE_FACTOR
    elif variant in E3_FACTORS:
        out["e3"] = m["e3"] * E3_FACTORS[variant]
    elif variant in ("e3_soft_core", "e3_soft_rest"):  # E3 x 1e-3 on the core materials only / on every other material
        if is_core(m["e1"], m["e2"], m["e3"]) == (variant == "e3_soft_core"):
            out["e3"] = m["e3"] * E3_FACTOR
    else:
        raise ValueError(f"unknown variant {variant!r}; choose from {sorted(VARIANTS)}")
    return out


def shell_material_args(args: tuple, variant: str) -> tuple:
    """``(E1, E2, E3, G12, G23, G31, nu12, nu23, nu31, rho)`` of ``_aeroelast.OrthotropicMaterial`` after the shell counterpart of ``variant``
    (the same physical change as ``ccx_variant``: nu13 = nu12 means nu31 = nu12 E3 / E1 by reciprocity)."""
    e1, e2, e3, g12, g23, g31, nu12, nu23, nu31, rho = (float(a) for a in args)
    if variant == "nu_eq12":
        nu23, nu31 = nu12, nu12 * e3 / e1
    elif variant == "g_eq12":
        g23 = g31 = g12
    elif variant == "core_gts_x10":
        if is_core(e1, e2, e3):
            g23, g31 = g23 * CORE_FACTOR, g31 * CORE_FACTOR
    elif variant != "base" and variant not in E3_VARIANTS:  # e3_*: the shell is plane stress already (E3 is not an input of its membrane / bending / shear stiffness): identity
        raise ValueError(f"unknown variant {variant!r}; choose from {sorted(VARIANTS)}")
    return (e1, e2, e3, g12, g23, g31, nu12, nu23, nu31, rho)


E3_VARIANTS = (*E3_FACTORS, "e3_soft_core", "e3_soft_rest")
VARIANTS = ("base", "nu_eq12", "g_eq12", "core_gts_x10", *E3_VARIANTS)


def _fmt_card(m: dict) -> str:
    return (f"{m['e1']:.6E}, {m['e2']:.6E}, {m['e3']:.6E}, {m['nu12']:.6f}, {m['nu13']:.6f}, {m['nu23']:.6f}, {m['g12']:.6E}, {m['g13']:.6E}\n{m['g23']:.6E}\n")


def rewrite_elastic_cards(text: str, variant: str):
    """``(new_text, stats)``: every ``*ELASTIC, TYPE=ENGINEERING CONSTANTS`` card of a CalculiX deck (data line of 8 constants + one line with G23, the layout of
    ``write_ccx_mesh``) replaced by ``ccx_variant`` of its constants, written with the writer's formats.  Cards of the same text are rewritten identically; every other line is
    kept byte for byte.  ``stats``: cards seen / changed."""
    lines = text.split("\n")
    out, i, seen, changed = [], 0, 0, 0
    while i < len(lines):
        ln = lines[i]
        if ln.strip() == HEADER and i + 2 < len(lines):
            v = [float(x) for x in (lines[i + 1] + "," + lines[i + 2]).split(",") if x.strip()]
            if len(v) != 9:
                raise ValueError(f"engineering-constants card with {len(v)} values at line {i + 1}")
            m = dict(zip(KEYS, v, strict=True))
            new = ccx_variant(m, variant)
            seen += 1
            if new != m:
                changed += 1
                out.append(ln)
                out.extend(_fmt_card(new).rstrip("\n").split("\n"))
            else:
                out.extend(lines[i:i + 3])
            i += 3
            continue
        out.append(ln)
        i += 1
    return "\n".join(out), {"cards": seen, "changed": changed}


@contextlib.contextmanager
def shell_variant(variant: str):
    """While active, ``_aeroelast.OrthotropicMaterial(...)`` is built with ``shell_material_args(args, variant)`` (``build_rust_properties`` imports the class at call time)."""
    import _aeroelast

    orig = _aeroelast.OrthotropicMaterial
    if variant != "base":
        _aeroelast.OrthotropicMaterial = lambda *a, _o=orig: _o(*shell_material_args(a, variant))
    try:
        yield
    finally:
        _aeroelast.OrthotropicMaterial = orig


# ------------------------------------------------------------------------------------------------ comparison (pure)
def gap_pct(u_a, u_b, comp):
    """100 (|a_tip| / |b_tip| - 1) for the dominant component ``comp`` of two ring-tip vectors."""
    return 100.0 * (abs(u_a[comp]) / abs(u_b[comp]) - 1.0)


def share_closed(gap_base, gap_variant):
    """Fraction of the baseline gap closed by a variant: ``1 - gap_variant / gap_base`` (``None`` for a zero baseline).  Negative: the gap grew."""
    return None if gap_base == 0.0 else 1.0 - gap_variant / gap_base


def compare_fields(mesh, shell_u, ccx_u, comp, axis, length, edges=None):
    """Comparison of two (n, 3) displacement fields of one case: ring tips, ``gap_pct`` of the dominant component, whole-field gap, mean-deflection ratio per span band and the
    attribution of the tip gap to bands through the rigid ring rotations (``l3xm_t16_ccx_gap.tip_gap_by_band``)."""
    import l3xm_t16_ccx_gap as G
    import l3xm_t16_shell_variants as V

    edges = tuple(V.BAND_EDGES if edges is None else edges)
    z = np.asarray(mesh.coords_array, float)[:, 2]
    ts, tc = C.tip_readings(mesh, shell_u)["ring"], C.tip_readings(mesh, ccx_u)["ring"]
    zr, rs = G.ring_rotations(mesh, shell_u)
    _, rc = G.ring_rotations(mesh, ccx_u)
    sign = np.sign(rs[-1, axis]) or 1.0
    att = G.tip_gap_by_band(zr, sign * rs[:, axis], sign * rc[:, axis], edges=edges)
    return {"tip_shell": ts[comp], "tip_ccx": tc[comp], "gap_pct": gap_pct(ts, tc, comp), "gap_m": abs(ts[comp]) - abs(tc[comp]),
            "field": V.field_gap(shell_u, ccx_u), "band_edges": list(edges), "band_gap_pct": V.band_mean_ratio(z, shell_u[:, comp], ccx_u[:, comp], edges=edges, length=length),
            "rotation_attribution": att}


# ------------------------------------------------------------------------------------------------ runs
def _scratch(run):
    return Path(os.environ["SCRATCH"]) / "tmp" / "l3xm_t16b" / run.blade.key / f"N{run.n}"


_CACHE_TOKEN = re.compile(r"\s*cache=[0-9a-f]+")


def mesh_identity_status(now: str, stored: str) -> str:
    """``identical`` (the identity lines are equal), ``cache_key_differs`` (equal once the ``cache=<hash>`` token is dropped: same mesher, counts, sizing and environment, a different cache key, as the
    IEA-22 shell and CalculiX S-2 runs of T7/T8b against the current tree, T16) or ``differs``."""
    if now == stored:
        return "identical"
    return "cache_key_differs" if _CACHE_TOKEN.sub("", now) == _CACHE_TOKEN.sub("", stored) else "differs"


def _check_identity(ident, **stored):
    """``{}`` if ``ident`` equals every stored identity line; else ``{"mesh_identity_status": {name: status}}`` for the ones that differ only by the cache key.  Any other difference stops the run."""
    status = {k: mesh_identity_status(ident, v) for k, v in stored.items()}
    if "differs" in status.values():
        raise SystemExit("mesh identity differs:\n  now   " + ident + "".join(f"\n  {k:5s} {v}" for k, v in stored.items()))
    return {} if all(v == "identical" for v in status.values()) else {"mesh_identity_status": status}


def _stored_base(run, lc="LC1"):
    """Stored ``lc`` fields of the baseline shell and CalculiX (T3) and the identity line both were measured on.  The CalculiX S-2 record lives under ``<blade>/N<N>/ccx/<blade>/N<N>/s2_ccx`` (IEA-22, IEA-3.4)
    or ``<blade>/N<N>/s2_ccx`` (IEA-15)."""
    d = Path(os.environ["SCRATCH"]) / "tmp" / "l3xm" / run.blade.key / f"N{run.n}"
    shell = np.load(d / "shell_static_fields.npz")[lc]
    ccx = np.load(d / "ccx_static_LC1_LC2_LC3_LC4_fields.npz")[lc]
    sdoc = json.loads((run.dir("s2_shell") / "result.json").read_text())
    nested = run.dir("ccx") / run.blade.key / f"N{run.n}" / "s2_ccx" / "result.json"
    cdoc = json.loads((nested if nested.exists() else run.dir("s2_ccx") / "result.json").read_text())
    return shell, ccx, sdoc, cdoc


def run_ccx_variant(a):
    from tests.support.ccx_io import run_ccx

    import l3xm_t3_ccx as T

    run = B.Run.from_args(a)
    ccx = os.environ.get("CCX_BIN") or shutil.which("ccx")
    if not ccx:
        raise SystemExit("set CCX_BIN")
    t0 = time.time()
    mesh, props, ident = C.build_mesh(run)
    n = mesh.node_count
    _, _, sdoc, cdoc = _stored_base(run)
    note = _check_identity(ident, shell=sdoc["mesh"], ccx=cdoc["mesh"])
    cases = parse_cases(a.cases)
    loads = run.blade.s2_load_specs()
    steps, applied = T.static_steps(mesh, cases, loads)
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    doc = {"tool": "l3xm_t16b_variants.py ccx", "variant": a.variant, "rev": os.environ.get("REV"), "blade": run.blade.key, "chord_divisions": run.n, "mesh": ident,
           "jobid": os.environ.get("SLURM_JOB_ID"), "ccx": ccx, "omp": os.environ.get("OMP_NUM_THREADS"), **note}
    if cases != ("LC1",):
        doc["cases"] = list(cases)
    with tempfile.TemporaryDirectory(prefix="t16b_ccx_", dir=os.environ.get("TMPDIR")) as tmp:
        deck = Path(tmp) / "blade.inp"
        prefix = base_deck_prefix(mesh, props, deck)
        doc["label_check_nodes"] = C.check_labels(mesh, deck.with_suffix(".msh"))
        prefix, stats = rewrite_elastic_cards(prefix, a.variant)
        doc["cards"] = stats
        print(f"variant {a.variant}: {stats}", flush=True)
        deck.write_text(prefix + "**\n** ===== cross-model steps =====\n" + steps)
        (out / "steps.inp").write_text(steps)
        t1 = time.time()
        proc = run_ccx(deck, ccx)
        doc["ccx_wall_s"], doc["ccx_returncode"] = time.time() - t1, proc.returncode
        (out / "ccx_stdout_tail.txt").write_text(proc.stdout[-6000:] + "\n--- stderr ---\n" + proc.stderr[-2000:])
        if proc.returncode != 0:
            (out / "result.json").write_text(json.dumps(doc, indent=1) + "\n")
            raise SystemExit(f"ccx failed rc={proc.returncode}; tail in {out}/ccx_stdout_tail.txt")
        blocks = C.parse_frd_disp_blocks(deck.with_suffix(".frd"), n)
        dat = deck.with_suffix(".dat")
        doc["rf_total_N"] = T.parse_totals(dat)
    if len(blocks) != len(cases):
        raise SystemExit(f"{len(blocks)} DISP blocks for {len(cases)} step(s)")
    u = blocks[0]
    big = _scratch(run)
    big.mkdir(parents=True, exist_ok=True)
    np.savez(big / f"ccx_{a.variant}_fields.npz", **dict(zip(cases, blocks, strict=True)))
    doc["tip"] = C.tip_readings(mesh, np.nan_to_num(u))
    doc["nan_nodes"] = int(np.isnan(u).any(axis=1).sum())
    if len(cases) > 1:
        doc["tips"] = {lc: C.tip_readings(mesh, np.nan_to_num(b)) for lc, b in zip(cases, blocks, strict=True)}
    if a.variant == "base" and note:  # node-level identity of the current mesh with the stored runs: the baseline rerun against the stored CalculiX field of the same case
        doc["base_vs_stored_ccx"] = {lc: _vs_stored(run, lc, b) for lc, b in zip(cases, blocks, strict=True)}
    doc["elapsed_s"] = time.time() - t0
    (out / "result.json").write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({"variant": a.variant, "tip_ring": doc["tip"]["ring"], "rf": doc["rf_total_N"]}), flush=True)


def parse_cases(text: str) -> tuple:
    """``("LC1", "LC2")`` from ``"LC1,LC2"``; a case must be one of the S-2 cases, listed once."""
    cases = tuple(c.strip() for c in text.split(",") if c.strip())
    if not cases or len(set(cases)) != len(cases) or any(c not in B.S2_CASES for c in cases):
        raise SystemExit(f"--cases wants distinct S-2 cases of {sorted(B.S2_CASES)}, got {text!r}")
    return cases


def _vs_stored(run, lc, u):
    """Max |difference| [m] and max |stored| [m] of a fresh CalculiX baseline field against the stored one (same node numbering if ~ 0)."""
    stored = _stored_base(run, lc)[1]
    return {"max_abs_diff_m": float(np.nanmax(np.abs(np.nan_to_num(u) - np.nan_to_num(stored)))), "max_abs_stored_m": float(np.nanmax(np.abs(np.nan_to_num(stored))))}


def run_shell_variant(a):
    from aeroelast.models.blade.model import build_rust_properties

    run = B.Run.from_args(a)
    t0 = time.time()
    mesh, props0, ident = C.build_mesh(run)
    _, _, sdoc, _ = _stored_base(run)
    note = _check_identity(ident, shell=sdoc["mesh"])
    loads = run.blade.s2_load_specs()
    with shell_variant(a.variant):
        props = props0 if a.variant == "base" else build_rust_properties(mesh.numad_mesh_data)
    u = _solve_lc1(mesh, props, loads)
    big = _scratch(run)
    big.mkdir(parents=True, exist_ok=True)
    np.savez(big / f"shell_{a.variant}_fields.npz", LC1=u)
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    doc = {"tool": "l3xm_t16b_variants.py shell", "variant": a.variant, "rev": os.environ.get("REV"), "blade": run.blade.key, "chord_divisions": run.n, "mesh": ident,
           "jobid": os.environ.get("SLURM_JOB_ID"), "tip": C.tip_readings(mesh, u), "elapsed_s": time.time() - t0, **note}
    (out / "result.json").write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({"variant": a.variant, "tip_ring": doc["tip"]["ring"]}), flush=True)


def _solve_lc1(mesh, props, loads):
    """(n, 3) translations of the gravity case with the body force of the stored shell run (as ``l3xm_t16_shell_variants.solve_cases`` does for LC1)."""
    from aeroelast.core.bc import BodyForce, DirichletCondition
    from aeroelast.elements import ElementFamily
    from aeroelast.solvers.elasticity.static_linear import StaticLinearSolver

    idx = mesh.node_id_to_index
    cfg = {"solver": {}, "elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}}
    solver = StaticLinearSolver(mesh, cfg)
    dpn = solver.domain.dofs_per_node
    root = sorted(idx[nid] * dpn + d for nid in mesh.get_node_set("RootNodes").nodes for d in range(dpn))
    solver.add_dirichlet_conditions([DirichletCondition(root, 0.0)])
    solver.add_body_forces([BodyForce(list(loads["LC1"]["value"]))])
    return np.asarray(solver.solve()).reshape(-1, 6)[:, :3]

SEG_EDGES = (0.0, 0.25, 0.5, 0.75, 1.0)  #: span bands of a root segment (fractions of its own length)


def build_segment(run, eta_max):
    """``(mesh, properties, identity)`` of the blade root segment ``eta`` in ``[0, eta_max]`` at the run's chord-scaled N (the gmsh mesher's ``eta_bounds``), skin on the mid-surface."""
    from tests.support.v2_blade import build_v2_blade, mesh_identity

    C.configure_mesh_env(run.n)
    mesh, props = build_v2_blade(0.25, skin_reference="mid", yaml_file=run.blade.yaml, eta_bounds=(0.0, float(eta_max)))
    return mesh, props, mesh_identity(mesh)


def run_segment(a):
    """Root segment clamped at eta = 0 and loaded at its free end (LC2 / LC3 tip forces on the cut ring, LC4 distributed, LC1 gravity of the segment itself), shell vs CalculiX S8R on
    the same segment mesh and laminates, optionally with a constitutive ``--variant`` applied to both.  The loads are the S-2 vectors of the blade (linear: only the ratio matters)."""
    import l3xm_t3_ccx as T
    import l3xm_t16_shell_variants as V
    from aeroelast.models.blade.model import build_rust_properties
    from tests.support.ccx_io import run_ccx

    run = B.Run.from_args(a)
    ccx = os.environ.get("CCX_BIN") or shutil.which("ccx")
    if not ccx:
        raise SystemExit("set CCX_BIN")
    t0 = time.time()
    mesh, props0, ident = build_segment(run, a.eta_max)
    n = mesh.node_count
    z = np.asarray(mesh.coords_array, float)[:, 2]
    length = float(z.max())
    loads = run.blade.s2_load_specs()
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    doc = {"tool": "l3xm_t16b_variants.py segment", "variant": a.variant, "eta_max": a.eta_max, "rev": os.environ.get("REV"), "blade": run.blade.key, "chord_divisions": run.n,
           "mesh": ident, "nodes": n, "elements": C.element_counts(mesh), "segment_length_m": length, "jobid": os.environ.get("SLURM_JOB_ID"), "ccx": ccx, "omp": os.environ.get("OMP_NUM_THREADS")}
    with shell_variant(a.variant):
        props = props0 if a.variant == "base" else build_rust_properties(mesh.numad_mesh_data)
    t1 = time.time()
    shell = V.solve_cases(mesh, props, loads)
    doc["shell_wall_s"] = time.time() - t1
    print(f"shell done {doc['shell_wall_s']:.0f} s", flush=True)
    steps, applied = T.static_steps(mesh, list(B.LCS), loads)
    with tempfile.TemporaryDirectory(prefix="t16b_seg_", dir=os.environ.get("TMPDIR")) as tmp:
        deck = Path(tmp) / "blade.inp"
        prefix = base_deck_prefix(mesh, props, deck)
        doc["label_check_nodes"] = C.check_labels(mesh, deck.with_suffix(".msh"))
        prefix, doc["cards"] = rewrite_elastic_cards(prefix, a.variant)
        deck.write_text(prefix + "**\n** ===== cross-model steps =====\n" + steps)
        t1 = time.time()
        proc = run_ccx(deck, ccx)
        doc["ccx_wall_s"], doc["ccx_returncode"] = time.time() - t1, proc.returncode
        (out / "ccx_stdout_tail.txt").write_text(proc.stdout[-6000:] + "\n--- stderr ---\n" + proc.stderr[-2000:])
        if proc.returncode != 0:
            (out / "result.json").write_text(json.dumps(doc, indent=1) + "\n")
            raise SystemExit(f"ccx failed rc={proc.returncode}")
        blocks = C.parse_frd_disp_blocks(deck.with_suffix(".frd"), n)
    if len(blocks) != len(B.LCS):
        raise SystemExit(f"{len(blocks)} DISP blocks for {len(B.LCS)} cases")
    ccx_u = dict(zip(B.LCS, blocks, strict=True))
    big = _scratch(run)
    big.mkdir(parents=True, exist_ok=True)
    np.savez(big / f"segment_{a.eta_max:g}_{a.variant}_shell_fields.npz", **shell)
    np.savez(big / f"segment_{a.eta_max:g}_{a.variant}_ccx_fields.npz", **ccx_u)
    doc["cases"] = {}
    for lc in B.LCS:
        comp = B.S2_CASES[lc]["comp"]
        axis = 0 if comp == 1 else 1
        doc["cases"][lc] = compare_fields(mesh, shell[lc], np.nan_to_num(ccx_u[lc]), comp, axis, length, edges=SEG_EDGES)
    doc["elapsed_s"] = time.time() - t0
    (out / "result.json").write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({"variant": a.variant, "N": run.n, "gap_pct": {lc: round(r["gap_pct"], 3) for lc, r in doc["cases"].items()}}), flush=True)

# ------------------------------------------------------------------------------------------------ 3D constraint of a ply (pure)
def writer_constants(mat: dict) -> dict:
    """``KEYS`` constants the production CalculiX writer gives a windIO material dict (``build_rust_properties`` + ``write_ccx_mesh``): scalar E = isotropic (E3 = E, nu = nu, G = E / 2 (1 + nu), the
    yaml G ignored); list E = orthotropic with G = [G12, G13, G23], nu = [nu12, nu13, nu23] and the slot CalculiX reads as nu13 filled with ``nu13 E3 / E1`` (reciprocity-scaled)."""
    e, nu, g = mat["E"], mat["nu"], mat.get("G")
    if not isinstance(e, (list, tuple)):
        nu = float(nu[0] if isinstance(nu, (list, tuple)) else nu)
        e = float(e)
        gg = e / (2.0 * (1.0 + nu))
        return dict(zip(KEYS, (e, e, e, nu, nu, nu, gg, gg, gg), strict=True))
    e1, e2, e3 = (float(v) for v in e)
    nu12, nu13, nu23 = (float(v) for v in nu)
    g12, g13, g23 = (float(v) for v in g) if g is not None else (e1 / (2 * (1 + nu12)), e1 / (2 * (1 + nu13)), e2 / (2 * (1 + nu23)))
    return dict(zip(KEYS, (e1, e2, e3, nu12, nu13 * e3 / e1, nu23, g12, g13, g23), strict=True))


def constraint_ratio(m: dict):
    """In-plane stiffness of a ply with the thickness strain held at zero (3D stiffness block ``C[:2, :2]``, shear ``G12``) over the plane-stress stiffness (``sigma33 = 0``), element-wise
    ``(C11, C22, C12)`` ratios, for the compliance CalculiX builds from engineering constants (``S12 = -nu12 / E1``, ``S13 = -nu13 / E1``, ``S23 = -nu23 / E2``).
    ``None`` if the 3D compliance is not positive definite.  Isotropic: ``(1 - nu)^2 / (1 - 2 nu)`` on C11 (13.0 at nu = 0.49); E3 -> 0 gives 1 (plane stress)."""
    e1, e2, e3, nu12, nu13, nu23 = (m[k] for k in KEYS[:6])
    S = np.array([[1 / e1, -nu12 / e1, -nu13 / e1], [-nu12 / e1, 1 / e2, -nu23 / e2], [-nu13 / e1, -nu23 / e2, 1 / e3]])
    if np.linalg.eigvalsh(0.5 * (S + S.T)).min() <= 0.0:
        return None
    c3 = np.linalg.inv(0.5 * (S + S.T))
    q = np.linalg.inv(S[:2, :2])
    return (c3[0, 0] / q[0, 0], c3[1, 1] / q[1, 1], c3[0, 1] / q[0, 1] if q[0, 1] != 0.0 else float("nan"))


def run_constraint(a):
    """Table of ``constraint_ratio`` of every material of the IEA-3.4 and IEA-22 yamls (writer constants) and of the three ``e3_*`` variants of the IEA-3.4 ones."""
    import yaml

    rows = []
    for key in ("iea34", "iea22"):
        mats = yaml.safe_load(B.get_blade(key).yaml.read_text())["materials"]
        for mat in mats if isinstance(mats, list) else [{"name": k, **v} for k, v in mats.items()]:
            if "E" not in mat or mat.get("nu") is None:
                continue
            m = writer_constants(mat)
            row = {"blade": key, "material": mat["name"], "constants": m, "ratio_C11_C22_C12": constraint_ratio(m)}
            row["ratio_e3_soft"] = constraint_ratio(ccx_variant(m, "e3_soft"))
            rows.append(row)
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "result.json").write_text(json.dumps({"rows": rows}, indent=1) + "\n")
    f = lambda r: "not PD" if r is None else " / ".join(f"{x:.2f}" for x in r)  # noqa: E731
    L = ["# thickness-constrained (eps33 = 0) over plane-stress in-plane stiffness, C11 / C22 / C12, writer constants", "",
         "| blade | material | E1, E2, E3 GPa | nu12, nu13 slot, nu23 | constrained / plane stress | same with E3 x 1e-3 |", "|---|---|---|---|---|---|"]
    for r in rows:
        m = r["constants"]
        L.append(f"| {r['blade']} | {r['material']} | {m['e1'] / 1e9:.3g}, {m['e2'] / 1e9:.3g}, {m['e3'] / 1e9:.3g} | {m['nu12']:.3f}, {m['nu13']:.3f}, {m['nu23']:.3f} | {f(r['ratio_C11_C22_C12'])} | {f(r['ratio_e3_soft'])} |")
    (out / "table.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


def _field(run, kind, variant, lc="LC1"):
    if variant == "base":
        s, c, _, _ = _stored_base(run, lc)
        return s if kind == "shell" else c
    if variant == "rerun":  # the baseline CalculiX rerun on the current mesh (``ccx --variant base``), not the stored T3 field
        variant = "base"
    return np.load(_scratch(run) / f"{kind}_{variant}_fields.npz")[lc]


def run_report(a):
    run = B.Run.from_args(a)
    mesh, _, ident = C.build_mesh(run)
    lc = a.case
    comp = B.S2_CASES[lc]["comp"]
    axis = 0 if comp == 1 else 1
    pairs = {}
    for spec in a.pair:
        ks, vs, kc, vc = spec.split(":")
        if (ks, kc) != ("shell", "ccx"):
            raise SystemExit(f"--pair wants shell:<variant>:ccx:<variant>, got {spec!r}")
        pairs[spec] = compare_fields(mesh, _field(run, "shell", vs, lc), _field(run, "ccx", vc, lc), comp, axis, run.blade.blade_length_m)
    if "shell:base:ccx:base" not in pairs:
        pairs["shell:base:ccx:base"] = compare_fields(mesh, _field(run, "shell", "base", lc), _field(run, "ccx", "base", lc), comp, axis, run.blade.blade_length_m)
    g0 = pairs["shell:base:ccx:base"]["gap_pct"]
    for r in pairs.values():
        r["share_of_baseline_gap_closed"] = share_closed(g0, r["gap_pct"])
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    doc = {"blade": run.blade.key, "chord_divisions": run.n, "mesh": ident, "rev": os.environ.get("REV"), "pairs": pairs}
    (out / "result.json").write_text(json.dumps(doc, indent=1) + "\n")
    L = [f"# T16b report, {run.blade.key} N{run.n}, {lc} (tip, dominant component {'xy'[comp]})", "", f"mesh: {ident}", "",
         "| pair (shell : ccx) | tip shell m | tip CCX m | gap % | share of baseline gap closed | max field gap |", "|---|---|---|---|---|---|"]
    for k, r in pairs.items():
        sc = r["share_of_baseline_gap_closed"]
        L.append(f"| {k} | {r['tip_shell']:.4f} | {r['tip_ccx']:.4f} | {r['gap_pct']:+.3f} | {'-' if sc is None else f'{100 * sc:.0f} %'} | {r['field']['max_over_max']:.4f} |")
    L += ["", "mean-deflection gap % per span band (z/L edges " + ", ".join(f"{e:g}" for e in pairs[next(iter(pairs))]["band_edges"]) + ")", ""]
    edges = pairs[next(iter(pairs))]["band_edges"]
    L.append("| pair | " + " | ".join(f"{lo:g}-{hi:g}" for lo, hi in zip(edges[:-1], edges[1:], strict=True)) + " |")
    L.append("|---|" + "---|" * (len(edges) - 1))
    for k, r in pairs.items():
        L.append(f"| {k} | " + " | ".join(f"{v:+.2f}" for v in r["band_gap_pct"]) + " |")
    L += ["", "share of the bending part of the tip gap by span band (rotation increments)", ""]
    bands = pairs[next(iter(pairs))]["rotation_attribution"]["bands"]
    L.append("| pair | total bend m | " + " | ".join(f"{b['band'][0]:g}-{b['band'][1]:g}" for b in bands) + " |")
    L.append("|---|---|" + "---|" * len(bands))
    for k, r in pairs.items():
        ra = r["rotation_attribution"]
        L.append(f"| {k} | {ra['total_bend_m']:+.4f} | " + " | ".join("-" if b["share"] is None else f"{100 * b['share']:.0f} %" for b in ra["bands"]) + " |")
    (out / "table.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


def build_parser():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.set_defaults(blade=DEFAULT_BLADE)  # T16b measured IEA-3.4: its commands keep working without --blade
    sub = ap.add_subparsers(dest="mode", required=True)
    for name in ("ccx", "shell"):
        p = sub.add_parser(name)
        p.add_argument("--variant", choices=VARIANTS, required=True)
        p.add_argument("--out-dir", required=True)
        if name == "ccx":
            p.add_argument("--cases", default="LC1", help="comma-separated S-2 cases solved in one deck (default LC1)")
    p = sub.add_parser("constraint")
    p.add_argument("--out-dir", required=True)
    p = sub.add_parser("segment")
    p.add_argument("--variant", choices=VARIANTS, default="base")
    p.add_argument("--eta-max", type=float, default=0.2, help="free end of the root segment as a fraction of the blade (default 0.2)")
    p.add_argument("--out-dir", required=True)
    p = sub.add_parser("report")
    p.add_argument("--pair", action="append", default=[], metavar="shell:V:ccx:V", help="ccx variant 'rerun' = the baseline rerun on the current mesh")
    p.add_argument("--case", default="LC1", choices=sorted(B.S2_CASES), help="S-2 case to compare (default LC1)")
    p.add_argument("--out-dir", required=True)
    return ap


def main(argv=None):
    a = build_parser().parse_args(argv)
    {"ccx": run_ccx_variant, "shell": run_shell_variant, "segment": run_segment, "constraint": run_constraint, "report": run_report}[a.mode](a)


if __name__ == "__main__":
    main()
