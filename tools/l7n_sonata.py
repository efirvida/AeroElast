"""T71 / S48 (1): SONATA 2026 + ANBA4 on OUR v2 yaml, full 6x6 (K and M) per deck station, in the BeamDyn frame of the deck.

Runs in the ``sonata`` conda env (no ``aeroelast`` import).  Same settings as SONATA's own ``tests/regression/1_iea15mw`` (mesh 400, windIO ontology, BeamDyn
transform + twist rotation of ``SONATA.utl.beam_struct_eval``, which is the pipeline that wrote the official deck), applied to
``tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml`` (the repo's only blade input; sha256 is printed and stored).  One station per call so that a failing station
is isolated; each writes ``<out>/eta_<eta>/IEA-15-240-RWT_BeamDyn_Blade.dat`` (BeamDyn file, one station) and the merged S14-style table is built by ``tools/l7n_tables.py``.

    export E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig
    python tools/l7n_sonata.py <yaml> <out_dir> <eta,eta,...> [mesh_resolution] [variant] [--cutoff-style N]

``--cutoff-style N`` (``cutoff_style`` of SONATA's ``Blade(...)``, ``SONATA/cbm/topo/cutoff.py``: 0 step, 1 linear, 2 round, 3 Bezier) is ALWAYS passed to SONATA, never left to
SONATA's own default.  Without the option the adopted value ``ADOPTED_CUTOFF_STYLE`` = 0 is passed (odd/tasks/sonata-style0-adoption.md T1: the step style carries the yaml's layer ends,
logs/l5_twoway/t84/RESULT.md); ``--cutoff-style 2`` reproduces the old table (the control, SONATA's former default).  The style used is printed in the run header, stored in
``status.json`` (``cutoff_style``) and in a ``cache_stamp.json`` next to every station file, so a style-0 and a style-2 product cannot be confused.

Output directories are never shared between styles: the run is REFUSED (before SONATA is loaded or anything is written) when ``<out_dir>`` already holds a ``status.json`` or a station
that is not recorded with the requested style.  A product written before the style was recorded (``logs/l3v2/p7n71/sonata*``) is style 2 by SONATA's default but ``unrecorded``:
both styles refuse it, so a stored product is never overwritten; give a new ``<out_dir>`` (``logs/sonata_style0/``).

``variant`` = ``noadh``: the yaml as WRITTEN.  SONATA adds an ``adhesive`` material at the trailing edge that no blade layer of the yaml uses (``IEA-15-240-RWT.yaml:1087``, defined only
as a material; L31/L23 of odd/tasks/l3-outboard-section-stiffness.md); its cells are deleted after meshing (``tools/l3_w1_sonata_variants.py`` procedure: cell deletion only, no ply
data touched) and ANBA4 runs on the edited mesh through the same ``beam_struct_eval``.

The option parsing and the output guards below are shared by ``tools/l3xm_t9_sonata.py``, ``tools/l3_w1_sonata_export.py``, ``tools/l3_w1_sonata_variants.py`` and
``tools/l3_w2_sonata_cap.py``.  Importing this module needs neither SONATA, numpy nor matplotlib (they are loaded in ``load_sonata``).
"""
import glob
import hashlib
import json
import os
import sys
import time
import traceback

CUTOFF_STYLES = (0, 1, 2, 3)  # SONATA/cbm/topo/cutoff.py
ADOPTED_CUTOFF_STYLE = 0  # odd/tasks/sonata-style0-adoption.md T1
STAMP = "cache_stamp.json"
OPTION = "--cutoff-style"


def parse_cutoff_style(value):
    """``value`` (int or its decimal text) as one of ``CUTOFF_STYLES``; ``ValueError`` otherwise (``4``, ``-1``, ``x``, ``1.5``, ``True``)."""
    if isinstance(value, bool):
        raise ValueError(f"cutoff_style {value!r} is not one of the styles of cutoff.py {CUTOFF_STYLES}")
    try:
        style = int(str(value).strip())
    except ValueError:
        raise ValueError(f"cutoff_style {value!r} is not one of the styles of cutoff.py {CUTOFF_STYLES}") from None
    if style not in CUTOFF_STYLES:
        raise ValueError(f"cutoff_style {value!r} is not one of the styles of cutoff.py {CUTOFF_STYLES}")
    return style


def split_cutoff_style(argv, default=ADOPTED_CUTOFF_STYLE):
    """``(positionals, style)`` of an argument list: ``--cutoff-style N`` / ``--cutoff-style=N`` anywhere, given at most once; every other ``--`` argument is refused (a typo such as
    ``--cutoff_style`` must not be taken for a positional).  ``SystemExit`` with the reason on an invalid style, so nothing has run when it fires."""
    rest, given, it = [], None, iter(list(argv))
    for a in it:
        if a == OPTION or a.startswith(OPTION + "="):
            if given is not None:
                raise SystemExit(f"{OPTION} given twice")
            if a == OPTION:
                a = next(it, None)
                if a is None:
                    raise SystemExit(f"{OPTION} needs a value (one of {CUTOFF_STYLES})")
            else:
                a = a.split("=", 1)[1]
            try:
                given = parse_cutoff_style(a)
            except ValueError as e:
                raise SystemExit(f"{OPTION}: {e}") from None
        elif a.startswith("--"):
            raise SystemExit(f"unknown option {a!r} (the only option is {OPTION} N)")
        else:
            rest.append(a)
    return rest, (default if given is None else given)


def json_cutoff_style(path):
    """The ``cutoff_style`` a json file records, ``None`` when it records none (or is unreadable)."""
    try:
        with open(path) as fh:
            return json.load(fh).get("cutoff_style")
    except (OSError, ValueError, AttributeError):
        return None


def refuse_unless_style(what, recorded, style):
    """``SystemExit`` unless ``recorded`` (the style ``what`` was built with, ``None`` = not recorded) is ``style``: a product is only ever rewritten by its own style."""
    if recorded == style:
        return
    has = "unrecorded (written before cutoff_style was recorded; SONATA's default 2 applied)" if recorded is None else f"cutoff_style {recorded}"
    raise SystemExit(f"refusing to write {what}: it is recorded as {has}, this run is cutoff_style {style}; use a new output path (stored products are never overwritten)")


def check_output_dir(out_dir, style):
    """Refuse (``SystemExit``) when ``out_dir`` holds a ``status.json`` or a station (``eta_*`` with a stamp or a ``*_BeamDyn_Blade.dat``) not recorded with ``style``."""
    status = os.path.join(out_dir, "status.json")
    if os.path.exists(status):
        refuse_unless_style(status, json_cutoff_style(status), style)
    for d in sorted(glob.glob(os.path.join(out_dir, "eta_*"))):
        stamp = os.path.join(d, STAMP)
        if os.path.exists(stamp):
            refuse_unless_style(stamp, json_cutoff_style(stamp), style)
        elif glob.glob(os.path.join(d, "*_BeamDyn_Blade.dat")):
            refuse_unless_style(d, None, style)


def load_sonata():
    """``(Blade, beam_struct_eval, numpy)`` of the ``sonata`` env; the only place SONATA is imported (the test boundary)."""
    import matplotlib

    matplotlib.use("Agg")
    import numpy as np
    from SONATA.classBlade import Blade
    from SONATA.utl.beam_struct_eval import beam_struct_eval

    return Blade, beam_struct_eval, np


def main(argv=None):
    argv, style = split_cutoff_style(sys.argv[1:] if argv is None else argv)
    if len(argv) < 3:
        raise SystemExit(__doc__)
    yaml_path, out_dir = os.path.abspath(argv[0]), os.path.abspath(argv[1])
    etas = [float(s) for s in argv[2].split(",")]
    res = int(argv[3]) if len(argv) > 3 else 400
    variant = argv[4] if len(argv) > 4 else "base"
    check_output_dir(out_dir, style)
    Blade, beam_struct_eval, np = load_sonata()
    os.makedirs(out_dir, exist_ok=True)
    sha = hashlib.sha256(open(yaml_path, "rb").read()).hexdigest()
    print("yaml", yaml_path, "sha256", sha[:12], "mesh", res, "variant", variant, "cutoff_style", style, flush=True)
    mu = np.array([1e-3] * 6)  # BeamDyn damping line only (irrelevant here, the harness uses its own damping)
    status = {}
    for eta in etas:
        d = os.path.join(out_dir, f"eta_{eta:.6f}")
        os.makedirs(d, exist_ok=True)
        if os.path.exists(os.path.join(d, "IEA-15-240-RWT_BeamDyn_Blade.dat")):
            status[f"{eta:.6f}"] = "cached"  # same style: check_output_dir refused every station not recorded with it
            continue
        with open(os.path.join(d, STAMP), "w") as fh:
            json.dump({"yaml_sha256": sha, "mesh_resolution": res, "variant": variant, "cutoff_style": style}, fh, indent=1)
        t0 = time.time()
        try:
            flags = {"flag_wt_ontology": True, "flag_ref_axes_wt": True, "attribute_str": "MatID", "flag_plotDisplacement": False, "flag_plotTheta11": False,
                     "flag_wf": False, "flag_lft": False, "flag_topo": True, "mesh_resolution": res, "flag_recovery": False, "c2_axis": False}
            job = Blade(name="IEA-15-240-RWT", filename=yaml_path, flags=flags, stations=[eta], cutoff_style=style)
            job.blade_gen_section(topo_flag=True, mesh_flag=True, **({"split_quads": True} if variant != "base" else {}))
            if variant == "noadh":
                cs = job.sections[0][1]
                adh = {getattr(m, "name", k): k for k, m in job.materials.items()}["adhesive"]
                n0 = len(cs.mesh)
                cs.mesh = [c for c in cs.mesh if c.MatID != adh]
                print(f"noadh: cells {n0} -> {len(cs.mesh)}", flush=True)
            fd = dict(flags, flag_csv_export=False, flag_DeamDyn_def_transform=True, flag_write_BeamDyn=True, flag_write_BeamDyn_unit_convert="")
            beam_struct_eval("IEA-15-240-RWT", fd, {"Forces": [1.0, 1.0, 1.0], "Moments": [1.0, 1.0, 1.0]}, [eta], job, d, "IEA-15-240-RWT", mu)
            status[f"{eta:.6f}"] = f"ok {time.time() - t0:.0f}s"
        except Exception as e:  # noqa: BLE001
            traceback.print_exc()
            status[f"{eta:.6f}"] = f"FAILED {type(e).__name__}: {str(e)[:120]}"
        print(f"eta {eta:.6f}: {status[f'{eta:.6f}']}", flush=True)
    json.dump({"yaml": yaml_path, "sha256": sha, "mesh_resolution": res, "variant": variant, "cutoff_style": style, "status": status},
              open(os.path.join(out_dir, "status.json"), "w"), indent=1)
    print("done", flush=True)


if __name__ == "__main__":
    main()
