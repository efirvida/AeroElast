"""L5 two-way T113 (odd/tasks/l5-two-way.md S5 S6 S12; pre-set ``logs/l5_twoway/t113/README.md``, sha256 in ``preset_sha256.txt``): the BUILDERS and DRIVERS of the unit.  This file is frozen when the jobs are
submitted (every job checks the tool manifest and refuses to run on a mismatch); the gates, A_K tables and the read stage are in ``tools/l5tw_t113_read.py``.

(a) the prism families of the equal-spanwise-spacing design: ``FAMILIES`` = (chord divisions N, span_aspect a), nominal spanwise size ``a c / N``;
(b) the shell runs of T112 with the displacement field STORED (``T112.cmd_shell`` with ``fields``), K and K_eff;
(c) the prism builder for eta > 0.8: the constant-section yaml of a station whose LE and TE reinforcement widths are exactly zero (eta >= 0.82) cannot be read by the legacy NuMAD reader, whose
    ``keypoints.py`` takes ``np.min(np.nonzero(band))`` of the LE and TE band widths.  The legacy arrays are vestigial for the mesh (``generate_mesh_gmsh`` takes ``blade.windio2_topology``, which keeps the TRUE zero
    width); ``legacy_band_floor`` gives an all-zero legacy band a floor of ``BAND_FLOOR_MM`` for the duration of the read, in this process only.  Nothing under ``src/`` is changed.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t113.py mesh-one  --family F20 --eta 0.4 --out <json>      # mesh only: ring counts (the configuration scan, before the pre-set)
    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t113.py prism-one --family F20 --eta 0.4 --out <json>      # one free prism: T100's arrays + sweep through ``family_builder``
    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t113.py shell --n 20 --op K|Keff --kind run|t14 --out <json> --fields <npz>
    scripts/aeroenv.sh python tools/l5tw_t113.py manifest --out <json>                                                     # sha256 / git state of every tool file the drivers import

Existing tools are imported, never edited (T112's tool gained an optional station list, a field writer and a residual: defaults unchanged).
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import importlib
import json
import os
import subprocess
import sys
import time
import traceback
from pathlib import Path
from types import SimpleNamespace

import numpy as np

TOOLS = Path(__file__).resolve().parent
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
T113 = REPO / "logs/l5_twoway/t113"
SRC_YAML = REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"
WORK_ROOT = "l5_twoway/t113"  # under $SCRATCH: the prism work directories (a later unit that reuses the builders sets its own)
MEANS = {20: REPO / "logs/l5_twoway/t64/long/means.npz", 30: REPO / "logs/l5_twoway/t69/long/means.npz"}

# T112's list (0.76 in place of 0.75, whose prism the mesher's quality gate rejects) plus eta 0.38 and 0.42 (user choice L242)
ETAS = [0.25, 0.30, 0.35, 0.38, 0.40, 0.42, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.76, 0.80, 0.90, 0.95]
# family -> (chord divisions N, span_aspect a); nominal spanwise size a c / N
FAMILIES = {
    "F20": (20, 1.0),  # the production blade mesh N20
    "F30": (30, 1.0),  # the production blade mesh N30
    "F20f": (20, 2.0 / 3.0),  # chord N20 at the spanwise size of F30 (c / 30)
    "F30w": (30, 3.0 / 2.0),  # chord N30 at the spanwise size of F20 (c / 20)
    "F30m": (30, 1.2),  # chord N30, span_aspect 1.2: the equal-spacing partner of F20 at eta 0.38 ONLY (265 rings, as F20; the scanned J0b values 1.15 and 1.2 both give 265; F30w has 200 there)
    "F40": (40, 1.0),  # the N40 blade mesh
    "F40w": (40, 2.0),  # chord N40 at the spanwise size c / 20
    "F40x": (40, 4.0 / 3.0),  # chord N40 at the spanwise size c / 30
}
BAND_FLOOR_MM = 1.0e-6  # legacy LE / TE band width [mm] given to an all-zero band (the arrays are mm; 1e-9 m)
RING_TOL = 0.05  # |R_a - R_b| / max(R_a, R_b): two prisms have the same spanwise spacing if their ring counts agree to this


# ---------------------------------------------------------------------------------------------------------------- pure parts
def prism_length(eta: float) -> float:
    """10 chords of the section at ``eta`` [m], rounded to 0.1 m (T100 / T112)."""
    import yaml
    from scipy.interpolate import PchipInterpolator

    chord = yaml.load(SRC_YAML.read_bytes(), Loader=yaml.Loader)["components"]["blade"]["outer_shape"]["chord"]
    return round(10.0 * float(PchipInterpolator(chord["grid"], chord["values"])(eta)), 1)


def prism_name(family: str, eta: float, aspect: float | None = None) -> str:
    """File stem of a prism; an explicit ``aspect`` (the configuration scan) is part of the name."""
    return f"{family}_e{int(round(eta * 100)):03d}" if aspect is None else f"{family}_a{aspect:g}_e{int(round(eta * 100)):03d}"


def ring_comparable(r_a: int, r_b: int, tol: float = RING_TOL) -> bool:
    """Two prisms of the same length have the same spanwise spacing when their ring counts agree to ``tol`` (relative to the larger)."""
    return bool(abs(r_a - r_b) <= tol * max(r_a, r_b))


def floored_band(band, mode: str = "auto") -> np.ndarray:
    """The legacy band array the NuMAD reader sees: ``auto`` floors only an all-zero band, ``force`` floors every entry (the proof that the legacy arrays do not reach the mesh), ``off`` leaves it."""
    if mode not in ("auto", "force", "off"):
        raise ValueError(f"mode {mode!r} not in ('auto', 'force', 'off')")
    b = np.asarray(band, float)
    if mode == "force" or (mode == "auto" and not np.any(b)):
        return np.full_like(b, BAND_FLOOR_MM)
    return b


@contextlib.contextmanager
def legacy_band_floor(mode: str = "auto"):
    """For the duration of the block the legacy reader's LE and TE band arrays are passed through ``floored_band`` (``yaml_to_blade._add_le_bands`` / ``_add_te_bands`` wrapped, restored afterwards)."""
    Y = importlib.import_module("aeroelast.models.blade.numad.io.yaml_to_blade")  # the package attribute of the same name is the function
    orig_le, orig_te = Y._add_le_bands, Y._add_te_bands

    def wrap(orig, attr):
        def patched(definition, blade_structure_dict):
            out = orig(definition, blade_structure_dict)
            setattr(definition, attr, floored_band(getattr(definition, attr), mode))
            return out

        return patched

    Y._add_le_bands, Y._add_te_bands = wrap(orig_le, "leband"), wrap(orig_te, "teband")
    try:
        yield
    finally:
        Y._add_le_bands, Y._add_te_bands = orig_le, orig_te


@contextlib.contextmanager
def family_builder(family: str, floor_mode: str = "auto", aspect: float | None = None):
    """The mesher of T100's ``cmd_arrays`` with the span_aspect of ``family`` (T100 hard-codes 1.0; ``aspect`` overrides the family's, for the configuration scan) and the legacy band floor; both restored afterwards."""
    aspect = FAMILIES[family][1] if aspect is None else float(aspect)
    GL = importlib.import_module("aeroelast.core.mesh.gmsh_blade")
    orig = GL.GmshBladeMesh

    class _Family(orig):
        def __init__(self, *args, **kw):
            kw["span_aspect"] = aspect
            super().__init__(*args, **kw)

    GL.GmshBladeMesh = _Family
    try:
        with legacy_band_floor(floor_mode):
            yield
    finally:
        GL.GmshBladeMesh = orig


# ---------------------------------------------------------------------------------------------------------------- provenance
def _git(args: list[str]) -> subprocess.CompletedProcess | None:
    try:
        return subprocess.run(["git", "-C", str(REPO), *args], capture_output=True, text=True, timeout=60, check=False)
    except (OSError, subprocess.SubprocessError):
        return None  # no git on this node


def _git_out(args: list[str]) -> str | None:
    r = _git(args)
    return r.stdout.strip() if r is not None and r.returncode == 0 else None


def provenance() -> dict:
    """The tool files this process has imported (under ``tools/`` and ``tests/support/``, plus the running script): sha256, whether git tracks the file and whether it differs from HEAD; the git HEAD.  A job
    records it so that the bytes that ran are known (T112's were not recoverable)."""
    roots = (TOOLS.resolve(), (REPO / "tests/support").resolve())
    files = {Path(__file__).resolve()}
    for m in list(sys.modules.values()):
        f = getattr(m, "__file__", None)
        if f and Path(f).suffix == ".py" and any(r in Path(f).resolve().parents for r in roots):
            files.add(Path(f).resolve())
    rows = []
    for f in sorted(files):
        rel = str(f.relative_to(REPO))
        r_ls = _git(["ls-files", "--error-unmatch", rel])
        tracked = bool(r_ls is not None and r_ls.returncode == 0)
        r_diff = _git(["diff", "--quiet", "HEAD", "--", rel]) if tracked else None
        dirty = (r_ls is not None and not tracked) or bool(r_diff is not None and r_diff.returncode == 1)  # untracked, or differs from HEAD (None: git unavailable, unknown -> False, see git_head)
        rows.append({"file": rel, "sha256": hashlib.sha256(f.read_bytes()).hexdigest(), "tracked": tracked, "dirty": dirty, "last_commit": _git_out(["log", "-1", "--format=%h", "--", rel]) if tracked else None})
    return {"git_head": _git_out(["rev-parse", "HEAD"]), "git_head_short": _git_out(["rev-parse", "--short", "HEAD"]), "files": rows}


def sha256_of(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def check_preset() -> str:
    """README.md and every ``README_addendum*.md`` of T113 must match their recorded hashes (exit 3 otherwise); returns the README's hash."""
    pairs = [(T113 / "README.md", T113 / "preset_sha256.txt")]
    pairs += [(p, T113 / f"addendum{p.stem.split('addendum')[-1]}_sha256.txt") for p in sorted(T113.glob("README_addendum*.md"))]
    for doc, h in pairs:
        if not doc.exists() or not h.exists() or hashlib.sha256(doc.read_bytes()).hexdigest() != h.read_text().split()[0]:
            print(f"{doc.name} of T113 is missing or does not match its hash: refusing to run", file=sys.stderr)
            raise SystemExit(3)
    return hashlib.sha256(pairs[0][0].read_bytes()).hexdigest()


# ---------------------------------------------------------------------------------------------------------------- drivers
def _prepare_prism(a, work_name: str):
    """T100's module tables extended for the station and its work directory redirected (T112's ``cmd_prism_one`` does the same); returns ``(P, work, length)``."""
    sys.path.insert(0, str(REPO))
    import l5tw_t100_prism as P

    length = prism_length(a.eta)
    work = Path(os.environ["SCRATCH"]) / WORK_ROOT / work_name
    work.mkdir(parents=True, exist_ok=True)
    P.ETA_LENGTH[a.eta] = length
    P.SOLID[a.eta] = {"c_sc": float("nan"), "h_sc": float("nan"), "GJ": float("nan")}
    P.WORK = work
    return P, work, length


def cmd_mesh_one(a) -> int:
    """The mesh of one prism family at one station and nothing else: ring count and sizes, nodes, elements, the quality-gate verdict.  No solve, no c_sc."""
    n, aspect = FAMILIES[a.family]
    aspect = aspect if a.aspect is None else float(a.aspect)
    t0 = time.time()
    stem = prism_name(a.family, a.eta, a.aspect)
    P, work, length = _prepare_prism(a, f"mesh_{stem}")
    doc: dict = {"family": a.family, "eta": a.eta, "n": n, "span_aspect": aspect, "floor_mode": a.floor, "length_m": length, "build_ok": False, "T113_tool_sha256": sha256_of(Path(__file__)),
                 "env": {k: v for k, v in sorted(os.environ.items()) if k.startswith(("V2_BLADE", "OMP_", "SLURM_JOB_ID"))}}
    arrays = work / "arrays.npz"
    try:
        with family_builder(a.family, a.floor, a.aspect):
            P.cmd_arrays(SimpleNamespace(eta=a.eta, n=n, source_variant=None, out=arrays))
        from aeroelast.core.mesh import gmsh_blade as GL
        from production_rings import mesh_rings

        info = json.loads(arrays.with_suffix(".json").read_text())
        mesh, _ = GL.mesh_from_arrays(P.load_arrays(arrays), "mid", renumber="rcm")
        rings = mesh_rings(mesh)
        z = np.asarray(mesh.coords_array, float)[:, 2]
        doc.update({"build_ok": True, "describe": info["describe"], "n_nodes_raw": info["n_nodes_raw"], "n_elements": info["n_elements"], "n_rings": len(rings), "ring_sizes_min_med_max": [int(min(map(len, rings))), int(np.median([len(g) for g in rings])), int(max(map(len, rings)))],
                    "z_span": [float(z.min()), float(z.max())], "spacing_mean_m": float((z.max() - z.min()) / (len(rings) - 1)), "G_y": info["gates"].get("G-y")})
    except Exception as exc:  # noqa: BLE001  (the scan records a rejected build, e.g. the mesher's quality gate, instead of stopping)
        doc.update({"error_type": type(exc).__name__, "error": str(exc)[:600], "traceback_tail": traceback.format_exc().splitlines()[-6:]})
    doc["elapsed_s"] = time.time() - t0
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc) + "\n")
    print(f"mesh {stem}: " + (f"rings {doc['n_rings']} spacing {doc['spacing_mean_m']:.4f} m, {doc['n_nodes_raw']} nodes" if doc["build_ok"] else f"REJECTED {doc['error_type']}: {doc['error'][:160]}") + f" ({doc['elapsed_s']:.0f} s)", flush=True)
    return 0


def cmd_prism_one(a) -> int:
    """One free prism of a family: T100's ``arrays`` then ``sweep`` (``--inset P --variant free``, read mask ``all``) through ``family_builder``."""
    import l5tw_t112 as T112  # noqa: PLC0415  (prism_sign_gate, the G-T of T112)

    preset = check_preset()
    n, aspect = FAMILIES[a.family]
    t0 = time.time()
    P, work, length = _prepare_prism(a, prism_name(a.family, a.eta))
    arrays = work / "arrays.npz"
    with family_builder(a.family, a.floor):
        P.cmd_arrays(SimpleNamespace(eta=a.eta, n=n, source_variant=None, out=arrays))
        P.cmd_sweep(SimpleNamespace(arrays=arrays, eta=a.eta, inset="P", variant="free", source_variant=None, lever=False, out=a.out))
    doc = json.loads(a.out.read_text())
    doc["t113"] = {"family": a.family, "eta": a.eta, "n": n, "span_aspect": aspect, "floor_mode": a.floor, "length_m": length, "preset_sha256": preset, "elapsed_s": time.time() - t0, "T113_tool_sha256": sha256_of(Path(__file__)),
                   "describe": json.loads(arrays.with_suffix(".json").read_text()).get("describe"), "G_T": T112.prism_sign_gate(doc), "provenance": provenance(),
                   "env": {k: v for k, v in sorted(os.environ.items()) if k.startswith(("V2_BLADE", "OMP_", "SLURM_JOB_ID"))}}
    a.out.write_text(json.dumps(doc) + "\n")
    r = doc["result"]
    print(f"prism {prism_name(a.family, a.eta)}: rings {doc['gates']['G-rings']['n_rings']} c_sc {r['c_sc']:+.5f} h_sc {r['h_sc']:+.5f} GJ {r['GJ_torque']:.5e} G-T {doc['t113']['G_T']['pass']} ({time.time() - t0:.0f} s)", flush=True)
    return 0


def cmd_shell(a) -> int:
    """T112's shell driver with the displacement field stored (``--fields``) and T113's pre-set check; the provenance of the process is appended to the json."""
    import l5tw_t112 as T112

    a.preset_fn = check_preset
    rc = T112.cmd_shell(a)
    doc = json.loads(a.out.read_text())
    doc["t113"] = {"T113_tool_sha256": sha256_of(Path(__file__)), "provenance": provenance()}
    a.out.write_text(json.dumps(doc) + "\n")
    return rc


def cmd_manifest(a) -> int:
    """Import everything the drivers import and write ``provenance()`` (the files a job runs, with sha256, git tracking and dirtiness) to ``--out``."""
    sys.path.insert(0, str(REPO))
    os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
    # the union of what the prism and the shell processes import (the provenance of a smoke run of each, 2026-12-23)
    for mod in ("l5tw_t112", "l5tw_t100_prism", "l5tw_t100_core", "l5tw_t98_run", "l5tw_t98_core", "l5tw_t33_twist_diag", "l5tw_t36_te_mode", "production_rings", "l5_oneway_bd_parity", "l5tw_t14_core", "l5tw_t14_run",
                "l5tw_t35_static_proxy", "l5tw_t41_twist_table", "l5tw_t4_run", "l5tw_t4_shape", "l5tw_t53_core", "l5tw_t5_core", "l5tw_t5d_core", "l5tw_t5d_cross", "l5tw_t5d_defs", "l5tw_t5f_core", "l7a_common", "twist_p1",
                "tests.support.v2_blade"):
        importlib.import_module(mod)
    doc = provenance()
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({"git_head": doc["git_head_short"], "n_files": len(doc["files"]), "dirty_or_untracked": [r["file"] for r in doc["files"] if r["dirty"]]}))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name, fn in (("mesh-one", cmd_mesh_one), ("prism-one", cmd_prism_one)):
        s = sub.add_parser(name)
        s.add_argument("--family", choices=sorted(FAMILIES), required=True)
        s.add_argument("--eta", type=float, required=True)
        s.add_argument("--floor", choices=("auto", "force", "off"), default="auto", help="legacy LE / TE band floor: auto (only an all-zero band), force (every entry: the proof), off")
        if name == "mesh-one":
            s.add_argument("--aspect", type=float, default=None, help="span_aspect other than the family's (the configuration scan only)")
        s.add_argument("--out", type=Path, required=True)
        s.set_defaults(fn=fn)
    s = sub.add_parser("shell")
    s.add_argument("--n", type=int, choices=(20, 30), required=True)
    s.add_argument("--op", choices=("K", "Keff"), required=True)
    s.add_argument("--kind", choices=("run", "t14"), required=True)
    s.add_argument("--out", type=Path, required=True)
    s.add_argument("--fields", type=Path, required=True)
    s.add_argument("--smoke", action="store_true")
    s.set_defaults(fn=cmd_shell)
    s = sub.add_parser("manifest")
    s.add_argument("--out", type=Path, required=True)
    s.set_defaults(fn=cmd_manifest)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
