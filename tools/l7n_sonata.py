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
both styles refuse it, so a stored product is never overwritten; give a new ``<out_dir>`` (``logs/sonata_style0/``).  The stamp also keys the yaml sha256, the mesh resolution and the
variant: a directory whose stations were stamped with another key is REFUSED too (one directory = one product; before, a ``.dat`` that existed was served as ``cached`` whatever its variant or
mesh).  A station is written to ``eta_*/.partial`` and moved next to its stamp only when complete (the stamp first, the ``.dat`` last), so an interrupted run leaves no unrecorded ``.dat``
and is resumed by its own style only (the other style, and a different key, are refused).

After each station is meshed the style is READ BACK from what SONATA built (``Blade`` keeps none: ``CBM.cutoff_style`` is the value it was given, ``SegmentLst[*].LayerLst[*].cutoff_style``
the effective one, which SONATA sets to 2 for a missing or non-int value); a mismatch or an absent attribute (an older ``Blade`` that ignores the keyword) stops the run with exit 1, naming
requested and actual, before anything of that station is written.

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
import shutil
import sys
import time
import traceback

CUTOFF_STYLES = (0, 1, 2, 3)  # SONATA/cbm/topo/cutoff.py
ADOPTED_CUTOFF_STYLE = 0  # odd/tasks/sonata-style0-adoption.md T1
STAMP = "cache_stamp.json"
PARTIAL = ".partial"  # where a station is written until it is complete (see ``publish_station``)
OPTION = "--cutoff-style"
_ABSENT = object()  # an attribute SONATA did not set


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


def cache_key(yaml_sha256, mesh_resolution, variant, cutoff_style):
    """What a station result depends on besides the station itself: the yaml bytes, the mesh resolution, the variant and the SONATA ``cutoff_style`` (required: no silent default)."""
    return {"yaml_sha256": str(yaml_sha256), "mesh_resolution": int(mesh_resolution), "variant": str(variant), "cutoff_style": parse_cutoff_style(cutoff_style)}


def cache_status(station_dir, name, key):
    """``(valid, reason)`` of the cached station in ``station_dir``: valid only when the ``.dat`` exists and its stamp equals ``key``."""
    dat = os.path.join(station_dir, f"{name}_BeamDyn_Blade.dat")
    if not os.path.exists(dat):
        return False, "no .dat"
    stamp = os.path.join(station_dir, STAMP)
    if not os.path.exists(stamp):
        return False, "no stamp (result of an unkeyed run)"
    try:
        with open(stamp) as fh:
            have = json.load(fh)
    except (OSError, ValueError):
        return False, "unreadable stamp"
    diff = sorted(k for k in key if have.get(k) != key[k])
    if diff:
        return False, "stamp differs in " + ", ".join(f"{k} ({have.get(k)!r} != {key[k]!r})" for k in diff)
    return True, "stamp matches"


def check_station_keys(out_dir, key, name):
    """Refuse (``SystemExit``) when a station of ``out_dir`` that has a ``<name>_BeamDyn_Blade.dat`` is not stamped with ``key``: one directory holds one (yaml, mesh, variant, style) product,
    so a run is never served by stations of another one (``cache_status`` is the rule of ``tools/l3xm_t9_sonata.py``, which recomputes instead; this driver has no ``.stale`` machinery)."""
    for d in sorted(glob.glob(os.path.join(out_dir, "eta_*"))):
        if os.path.exists(os.path.join(d, f"{name}_BeamDyn_Blade.dat")):
            valid, reason = cache_status(d, name, key)
            if not valid:
                raise SystemExit(f"refusing to write {out_dir}: station {os.path.basename(d)}: {reason}; one output directory holds one (yaml, mesh, variant, cutoff_style) product, use a new output directory")


def start_partial(station_dir):
    """A fresh, empty ``<station_dir>/.partial`` (what an interrupted run left there is discarded): the station files are written there, not into the station directory."""
    partial = os.path.join(station_dir, PARTIAL)
    shutil.rmtree(partial, ignore_errors=True)
    os.makedirs(partial)
    return partial


def publish_station(station_dir, key, partial):
    """Make a finished station visible: the stamp first, then the files of ``partial`` (the ``*_BeamDyn_Blade.dat`` last).  A stamp without a ``.dat`` is harmless (``cache_status``: ``no .dat``);
    a ``.dat`` never appears without its stamp, so an interrupted write cannot leave an unrecorded product that ``check_output_dir`` would have to refuse."""
    with open(os.path.join(station_dir, STAMP), "w") as fh:
        json.dump(key, fh, indent=1)
    for n in sorted(os.listdir(partial), key=lambda n: n.endswith("_BeamDyn_Blade.dat")):
        os.replace(os.path.join(partial, n), os.path.join(station_dir, n))
    os.rmdir(partial)


def verify_cutoff_style(job, style, eta):
    """Read the style back from what SONATA built at ``eta`` (``job.sections[0][1]``, after ``blade_gen_section``) and stop (``SystemExit``) unless it is ``style``.

    ``Blade`` itself keeps no ``cutoff_style`` (it is in its ``__slots__`` but never assigned: checked in c067e7a, ``classBlade.py``); the section (``CBM.cutoff_style``) holds the value it was
    GIVEN and every layer (``SegmentLst[*].LayerLst[*].cutoff_style``) the EFFECTIVE one, where ``layer.py`` turns a missing or non-int value into 2.  An older ``Blade`` that ignores the
    keyword leaves the section attribute absent / None; a non-int leaves the layers at 2.  Both are caught here instead of being recorded as ``style`` in the product."""
    def show(v):
        return "absent" if v is _ABSENT else repr(v)

    sec = job.sections[0][1]
    seen = [("section", getattr(sec, "cutoff_style", _ABSENT))]
    for si, seg in enumerate(getattr(sec, "SegmentLst", ())):
        seen.extend((f"segment {si} layer {getattr(layer, 'ID', '?')}", getattr(layer, "cutoff_style", _ABSENT)) for layer in seg.LayerLst)
    bad = [(w, v) for w, v in seen if not (type(v) is int and v == style)]
    if bad:
        actual = "/".join(sorted({show(v) for _, v in bad}))
        where = "; ".join(f"{w}: {show(v)}" for w, v in bad[:3]) + (" ..." if len(bad) > 3 else "")
        raise SystemExit(f"SONATA did not take cutoff_style at eta {eta:.6f}: requested {style}, actual {actual} ({where}); nothing was written")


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
    sha = hashlib.sha256(open(yaml_path, "rb").read()).hexdigest()
    key = cache_key(sha, res, variant, style)
    check_station_keys(out_dir, key, "IEA-15-240-RWT")
    Blade, beam_struct_eval, np = load_sonata()
    os.makedirs(out_dir, exist_ok=True)
    print("yaml", yaml_path, "sha256", sha[:12], "mesh", res, "variant", variant, "cutoff_style", style, flush=True)
    mu = np.array([1e-3] * 6)  # BeamDyn damping line only (irrelevant here, the harness uses its own damping)
    status = {}
    for eta in etas:
        d = os.path.join(out_dir, f"eta_{eta:.6f}")
        os.makedirs(d, exist_ok=True)
        if cache_status(d, "IEA-15-240-RWT", key)[0]:
            status[f"{eta:.6f}"] = "cached"  # check_output_dir / check_station_keys refused every station not stamped with this key
            continue
        t0 = time.time()
        partial = None
        try:
            flags = {"flag_wt_ontology": True, "flag_ref_axes_wt": True, "attribute_str": "MatID", "flag_plotDisplacement": False, "flag_plotTheta11": False,
                     "flag_wf": False, "flag_lft": False, "flag_topo": True, "mesh_resolution": res, "flag_recovery": False, "c2_axis": False}
            job = Blade(name="IEA-15-240-RWT", filename=yaml_path, flags=flags, stations=[eta], cutoff_style=style)
            job.blade_gen_section(topo_flag=True, mesh_flag=True, **({"split_quads": True} if variant != "base" else {}))
            verify_cutoff_style(job, style, eta)
            if variant == "noadh":
                cs = job.sections[0][1]
                adh = {getattr(m, "name", k): k for k, m in job.materials.items()}["adhesive"]
                n0 = len(cs.mesh)
                cs.mesh = [c for c in cs.mesh if c.MatID != adh]
                print(f"noadh: cells {n0} -> {len(cs.mesh)}", flush=True)
            fd = dict(flags, flag_csv_export=False, flag_DeamDyn_def_transform=True, flag_write_BeamDyn=True, flag_write_BeamDyn_unit_convert="")
            partial = start_partial(d)
            beam_struct_eval("IEA-15-240-RWT", fd, {"Forces": [1.0, 1.0, 1.0], "Moments": [1.0, 1.0, 1.0]}, [eta], job, partial, "IEA-15-240-RWT", mu)
            publish_station(d, key, partial)
            status[f"{eta:.6f}"] = f"ok {time.time() - t0:.0f}s"
        except Exception as e:  # noqa: BLE001
            traceback.print_exc()
            status[f"{eta:.6f}"] = f"FAILED {type(e).__name__}: {str(e)[:120]}"
        finally:
            if partial is not None:
                shutil.rmtree(partial, ignore_errors=True)  # nothing of an unfinished station stays (also on KeyboardInterrupt)
        print(f"eta {eta:.6f}: {status[f'{eta:.6f}']}", flush=True)
    json.dump({"yaml": yaml_path, "sha256": sha, "mesh_resolution": res, "variant": variant, "cutoff_style": style, "status": status},
              open(os.path.join(out_dir, "status.json"), "w"), indent=1)
    print("done", flush=True)


if __name__ == "__main__":
    main()
