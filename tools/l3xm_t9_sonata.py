"""L3 cross-model T9: SONATA 2026 + ANBA4 on ONE blade yaml (IEA-22 windIO 2.0, IEA-3.4 windIO 2.1.1, IEA-15), full 6x6 per station.

Generalised copy of ``tools/l7n_sonata.py`` (which is hard-wired to IEA-15): the yaml and the blade name come from the arguments, the
output file is ``<name>_BeamDyn_Blade.dat`` per station, and a ``status.json`` with the sha256 of the yaml, the wall time per station,
the cell counts and the materials seen is written.  Same settings as SONATA's ``tests/regression/1_iea15mw`` (mesh 400, windIO ontology,
BeamDyn transform + twist rotation of ``SONATA.utl.beam_struct_eval``).  Runs in the ``sonata`` conda env (no ``aeroelast`` import).

    export E=$SCRATCH/conda-envs/sonata; export PATH=$E/bin:$PATH PKG_CONFIG_PATH=$E/lib/pkgconfig
    python tools/l3xm_t9_sonata.py <yaml> <out_dir> <eta,eta,...> [mesh_resolution] [variant] [--cutoff-style N]

``--cutoff-style N`` (``cutoff_style`` of SONATA's ``Blade(...)``: 0 step, 1 linear, 2 round, 3 Bezier; ``SONATA/cbm/topo/cutoff.py``) is ALWAYS passed to SONATA, never left to its own default.
Without the option the adopted value 0 is passed (odd/tasks/sonata-style0-adoption.md T1); ``--cutoff-style 2`` is the control (SONATA's former default, the style of the stored sets
``logs/l3xm/*/sonata*``).  It is printed in the run header, part of the station cache key and stored in ``status.json`` and in every ``cache_stamp.json``.  The run is REFUSED, before SONATA is
loaded or anything is written, when ``<out_dir>`` already holds a ``status.json`` or a station not recorded with the requested style; the stored sets predate the record (``unrecorded``, style 2 by
default), so they are never overwritten by either style: give a new ``<out_dir>``.  Option parsing and guards: ``tools/l7n_sonata.py``.

``variant`` = ``base``: SONATA as it meshes the yaml (its own TE adhesive, when the yaml defines an ``adhesive`` material);
``noadh``: the yaml as WRITTEN, the adhesive cells deleted after meshing (``tools/l3_w1_sonata_variants.py`` procedure: cell deletion
only, no ply data touched) and ANBA4 runs on the edited mesh through the same ``beam_struct_eval``.  If the yaml defines no
``adhesive`` material (any capitalisation), ``noadh`` deletes nothing (``info.adhesive_material`` false) and the base result stands for both.

Station cache (L12 advisory R3-sonata-stale-cache): a station is skipped only when its ``<name>_BeamDyn_Blade.dat`` exists AND the stamp file
``cache_stamp.json`` next to it records the same yaml sha256, mesh resolution and variant as this run (``cache_key`` / ``cache_status``).  A
``.dat`` without a stamp (written before the stamp existed) or with a different key is moved aside to ``<dat>.stale`` and the station is
recomputed; a recompute that fails therefore leaves no ``.dat`` for the readers (``tools/l3xm_t2_run.sonata_tables``) to pick up.  (``main`` never gets there for a product of another style
or an unrecorded one: ``check_output_dir`` refuses first, so nothing stored is moved aside.)
Importing this module needs neither SONATA nor windIO (they are imported in ``main``).
"""
import hashlib
import json
import os
import sys
import time
import traceback

from l7n_sonata import STAMP, check_output_dir, split_cutoff_style
from l7n_sonata import parse_cutoff_style as _parse_style


def cache_key(yaml_sha256, mesh_resolution, variant, cutoff_style):
    """What a station result depends on besides the station itself: the yaml bytes, the mesh resolution, the variant and the SONATA ``cutoff_style`` (required: no silent default)."""
    return {"yaml_sha256": str(yaml_sha256), "mesh_resolution": int(mesh_resolution), "variant": str(variant), "cutoff_style": _parse_style(cutoff_style)}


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


def invalidate(station_dir, name):
    """Move a stale ``.dat`` and its stamp aside (``.stale``) so that a failed recompute leaves nothing a reader could take for a result."""
    for fn in (f"{name}_BeamDyn_Blade.dat", STAMP):
        path = os.path.join(station_dir, fn)
        if os.path.exists(path):
            os.replace(path, path + ".stale")


def run_stations(etas, out_dir, name, key, compute):
    """Run ``compute(eta, station_dir) -> info or None`` on every station whose cache is not valid for ``key``.

    Returns ``(status, seconds, info, why)``: ``status[eta]`` is ``cached`` / ``ok <s>s`` / ``FAILED <Type>: <msg>``, ``why[eta]`` the reason a
    cached station was recomputed.  The stamp is written only after ``compute`` succeeded."""
    status, seconds, info, why = {}, {}, {}, {}
    for eta in etas:
        tag = f"{eta:.6f}"
        d = os.path.join(out_dir, f"eta_{tag}")
        os.makedirs(d, exist_ok=True)
        valid, reason = cache_status(d, name, key)
        if valid:
            status[tag] = "cached"
            continue
        if reason != "no .dat":
            why[tag] = reason
            print(f"eta {tag}: recompute, {reason}", flush=True)
        invalidate(d, name)
        t0 = time.time()
        try:
            extra = compute(eta, d)
            if extra is not None:
                info[tag] = extra
            seconds[tag] = round(time.time() - t0, 1)
            status[tag] = f"ok {time.time() - t0:.0f}s"
            with open(os.path.join(d, STAMP), "w") as fh:
                json.dump(key, fh, indent=1)
        except Exception as e:  # noqa: BLE001
            traceback.print_exc()
            status[tag] = f"FAILED {type(e).__name__}: {str(e)[:120]}"
        print(f"eta {tag}: {status[tag]}", flush=True)
    return status, seconds, info, why


def load_sonata():
    """``(Blade, beam_struct_eval, numpy)`` of the ``sonata`` env; the only place SONATA and windIO are imported (the test boundary)."""
    import matplotlib

    matplotlib.use("Agg")
    import numpy as np
    import windIO

    # windIO.validate defaults to restrictive=True (no property outside the schema).  The official IEA-22 (windIO 2.0) and IEA-3.4
    # (windIO 2.1.1) yamls carry keys outside the turbine schema of the installed windIO 2.1.1 (IEA-22: control.max_allowable_blade_tip_speed,
    # control.peak_thrust_shaving; IEA-3.4: the same tip-speed key plus ~50 generator design keys under components.drivetrain.generator), none of
    # them in the blade.  Validation stays on (required keys, types, enums) with restrictive=False; the yaml is read as is, nothing is edited.
    _validate = windIO.validate
    windIO.validate = lambda *a, **k: _validate(*a, **{**k, "restrictive": False})
    from SONATA.classBlade import Blade
    from SONATA.utl.beam_struct_eval import beam_struct_eval

    return Blade, beam_struct_eval, np


def main(argv=None):
    argv, style = split_cutoff_style(sys.argv[1:] if argv is None else argv)
    if len(argv) < 3:
        raise SystemExit(__doc__)
    yaml_path, out_dir = os.path.abspath(argv[0]), os.path.abspath(argv[1])
    name = os.path.basename(yaml_path).rsplit(".", 1)[0]
    etas = [float(s) for s in argv[2].split(",")]
    res = int(argv[3]) if len(argv) > 3 else 400
    variant = argv[4] if len(argv) > 4 else "base"
    check_output_dir(out_dir, style)
    Blade, beam_struct_eval, np = load_sonata()
    os.makedirs(out_dir, exist_ok=True)
    with open(yaml_path, "rb") as fh:
        sha = hashlib.sha256(fh.read()).hexdigest()
    print("yaml", yaml_path, "sha256", sha[:12], "mesh", res, "variant", variant, "cutoff_style", style, flush=True)
    mu = np.array([1e-3] * 6)  # BeamDyn damping line only (irrelevant here, the harness uses its own damping)

    def compute(eta, d):
        flags = {"flag_wt_ontology": True, "flag_ref_axes_wt": True, "attribute_str": "MatID", "flag_plotDisplacement": False, "flag_plotTheta11": False,
                 "flag_wf": False, "flag_lft": False, "flag_topo": True, "mesh_resolution": res, "flag_recovery": False, "c2_axis": False}
        job = Blade(name=name, filename=yaml_path, flags=flags, stations=[eta], cutoff_style=style)
        job.blade_gen_section(topo_flag=True, mesh_flag=True, **({"split_quads": True} if variant != "base" else {}))
        extra = None
        if variant == "noadh":
            cs = job.sections[0][1]
            ids = {getattr(m, "name", k): k for k, m in job.materials.items()}
            n0 = len(cs.mesh)
            adh = [k for n, k in ids.items() if str(n).lower() == "adhesive"]   # 'adhesive' (IEA-15, IEA-3.4) or 'Adhesive' (IEA-22)
            if adh:
                cs.mesh = [c for c in cs.mesh if c.MatID != adh[0]]
            print(f"noadh: materials {sorted(ids)}; cells {n0} -> {len(cs.mesh)}", flush=True)
            extra = {"cells": n0, "cells_after": len(cs.mesh), "adhesive_material": bool(adh)}
        fd = dict(flags, flag_csv_export=False, flag_DeamDyn_def_transform=True, flag_write_BeamDyn=True, flag_write_BeamDyn_unit_convert="")
        beam_struct_eval(name, fd, {"Forces": [1.0, 1.0, 1.0], "Moments": [1.0, 1.0, 1.0]}, [eta], job, d, name, mu)
        return extra

    status, seconds, info, why = run_stations(etas, out_dir, name, cache_key(sha, res, variant, style), compute)
    with open(os.path.join(out_dir, "status.json"), "w") as fh:
        json.dump({"yaml": yaml_path, "sha256": sha, "mesh_resolution": res, "variant": variant, "cutoff_style": style, "status": status, "seconds": seconds, "info": info,
                   "recomputed_because": why, "name": name}, fh, indent=1)
    print("done", flush=True)


if __name__ == "__main__":
    main()
