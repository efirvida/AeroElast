"""L5 two-way T116 (odd/tasks/l5-two-way.md; ``logs/l5_twoway/t116/``): the all-zero LE / TE reinforcement band in the legacy NuMAD keypoints.

    scan    read the official blade and the constant-section yaml of every station; outcome of the read, band widths, reinforcement in the legacy stack database
    build   mesh the official blade with the arguments of the L5 coupled runs (t126 fluid.yaml), store the arrays and their hashes;
            ``--poison`` destroys every legacy product (bands, keypoints, bill of materials, stacks) after the read and before the mesher
    compare byte comparison of stored builds; compare-scan the same for two scans (before, after)

The package imported is the one on PYTHONPATH (``aeroelast.__file__`` is stored); no file under ``src/`` is touched.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path("/scratch/leahk/eduardo.donestevez/fem-shell")
SRC_YAML = ROOT / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"
REINF = ("LE_reinforcement", "TE_reinforcement_SS", "TE_reinforcement_PS")
MESHES = {"N20_S20": 20, "N30_S30": 30}
sys.path.insert(0, str(Path(__file__).resolve().parent))


def package() -> dict:
    import aeroelast
    from aeroelast.models.blade.numad.objects import keypoints

    return {"aeroelast": aeroelast.__file__, "keypoints_sha256": hashlib.sha256(Path(keypoints.__file__).read_bytes()).hexdigest()}


def digest(a) -> str:
    a = np.ascontiguousarray(a)
    return hashlib.sha256(str((a.shape, a.dtype.str)).encode() + a.tobytes()).hexdigest()


def read_blade(path, floor_mm: float | None = None):
    """Read a yaml; ``floor_mm`` applies T113's tool-side floor to an all-zero band."""
    import l5tw_t113 as T113

    from aeroelast.models.blade.numad.objects.blade import Blade

    blade = Blade()
    if floor_mm is None:
        blade.read_yaml(str(path))
    else:
        with T113.legacy_band_floor("auto"):
            blade.read_yaml(str(path))
    return blade


def legacy(blade) -> dict:
    """Digests of the legacy arrays and the reinforcement the legacy stacks hold: per layer, sum over regions of thickness x region area [m^3]."""
    kp = blade.keypoints
    out = {k: digest(getattr(kp, k)) for k in ("key_points", "key_arcs", "key_cpos", "key_areas", "le_bond", "te_bond")}
    for k in ("web_arcs", "web_cpos", "web_points", "web_areas", "web_width", "web_bonds"):
        out[k] = digest(np.concatenate([np.ravel(w) for w in getattr(kp, k)]) if getattr(kp, k) else np.zeros(0))
    vol = dict.fromkeys(REINF, 0.0)
    stacks = blade.stackdb.stacks
    for (r, s), stack in np.ndenumerate(stacks):
        for p in stack.plygroups:
            if p.component in vol:
                vol[p.component] += float(p.nPlies * p.thickness * 1e-3 * kp.key_areas[r, s])
    out["stacks"] = hashlib.sha256(json.dumps([[(p.component, p.nPlies, p.thickness) for p in st.plygroups] for st in stacks.flat]).encode()).hexdigest()
    out["finite"] = bool(all(np.isfinite(getattr(kp, k)).all() for k in ("key_points", "key_arcs", "key_cpos", "key_areas")))
    out["reinforcement_m3"] = vol
    # LE region width per side [m] and TE region widths at the first station
    a = kp.key_arcs[:, 0]
    out["region_width_m"] = {"le_hp": a[6] - a[5], "le_lp": a[7] - a[6], "te_hp": a[2] - a[0], "te_lp": a[12] - a[10]}
    return out


def cmd_scan(a):
    import yaml

    import l5tw_t100_core as C100

    src = yaml.load(SRC_YAML.read_bytes(), Loader=yaml.Loader)
    structure = src["components"]["blade"]["structure"]
    layers = {x["name"]: x for x in structure["layers"]}
    grid = layers[REINF[0]]["thickness"]["grid"]
    doc = {**package(), "stations": []}
    b = read_blade(SRC_YAML)
    d = b.definition
    doc["blade"] = {"eta": list(b.ispan / b.ispan[-1]), "leband_mm_after_read": list(d.leband), "teband_mm_after_read": list(d.teband), **legacy(b)}
    work = Path(a.work)
    work.mkdir(parents=True, exist_ok=True)
    for eta in sorted({*map(float, grid), 0.80, 0.82, 0.90, 0.95}):
        out = C100.constant_section_source(src, eta, 30.0)
        p = work / f"cs_{eta:.4f}_{a.tag}.yaml"
        p.write_text(yaml.safe_dump(out, sort_keys=False))
        row = {"eta": eta, "thickness_m": {n: float(np.interp(eta, layers[n]["thickness"]["grid"], layers[n]["thickness"]["values"])) for n in REINF}}
        for key, floor in (("plain", None), ("floor", 1e-6)):
            try:
                bl = read_blade(p, floor)
                row[key] = {"ok": True, "leband_mm": float(bl.definition.leband[0]), "teband_mm": float(bl.definition.teband[0]), **legacy(bl)}
            except Exception as e:  # noqa: BLE001  (the outcome is the measurement)
                import traceback

                f = traceback.extract_tb(e.__traceback__)
                own = [x for x in f if "keypoints.py" in x.filename]
                row[key] = {"ok": False, "error": f"{type(e).__name__}: {e}", "line": own[-1].lineno if own else None}
        doc["stations"].append(row)
        r, fl = row["plain"], row["floor"]
        print(f"eta {eta:.4f} t_LE {row['thickness_m'][REINF[0]]*1e3:.3f} t_TE {row['thickness_m'][REINF[1]]*1e3:.3f} mm | plain {'ok LE %.3f TE %.3f mm' % (r['leband_mm'], r['teband_mm']) if r['ok'] else r['error'][:60] + ' line %s' % r['line']}"
              f" | floor {'ok reinf m3 ' + ' '.join('%.3e' % v for v in fl['reinforcement_m3'].values()) if fl['ok'] else fl['error'][:60]}", flush=True)
    Path(a.out).write_text(json.dumps(doc, indent=1))


def cmd_build(a):
    from aeroelast.core.mesh import gmsh_blade as GB
    from aeroelast.models.blade.numad.mesh_gen import gmsh_skin

    orig, seen = gmsh_skin.generate_mesh_gmsh, {}
    m = GB.GmshBladeMesh(yaml_file=str(SRC_YAML), chord_divisions=MESHES[a.mesh], span_aspect=1.0, h_range=(0.05, 0.25), skin_reference="mid", web_min_thickness=0.001)

    def spy(topology, *args, **kw):
        d = topology._definition
        seen["kwargs"] = repr((args, kw))
        seen["nonzero_le_te"] = [int(np.count_nonzero(d.leband)), int(np.count_nonzero(d.teband))]
        if a.poison:
            d.leband = d.teband = None
            b = m.numad_blade
            b.definition.leband = b.definition.teband = None
            b.keypoints = b.bill_of_materials = b.stackdb = b.materialdb = None
        return orig(topology, *args, **kw)

    gmsh_skin.generate_mesh_gmsh = spy
    t0 = time.time()
    kept, orig_mfa = {}, GB.mesh_from_arrays

    def keep(arrays, *args, **kw):  # the arrays after the web floor and the tip cap, as production converts them
        kept.update(arrays)
        return orig_mfa(arrays, *args, **kw)

    GB.mesh_from_arrays = keep
    mesh = m.generate(renumber=None)
    arrays = {k: v for k, v in kept.items() if isinstance(v, np.ndarray)}
    arrays["model_coords"] = np.asarray(mesh.coords_array, float)
    np.savez(a.out + ".npz", **arrays)
    doc = {**package(), "mesh": a.mesh, "poison": a.poison, "describe": m.describe(), **seen, "nodes": len(arrays["nodes"]), "elements": len(arrays["elements"]),
           "sha256": {k: digest(v) for k, v in arrays.items()}, "elapsed_s": time.time() - t0}
    Path(a.out + ".json").write_text(json.dumps(doc, indent=1))
    print(json.dumps({k: v for k, v in doc.items() if k != "sha256"}))


def cmd_compare(a):
    ref = json.loads(Path(a.files[0]).read_text())
    bad = 0
    for f in a.files[1:]:
        d = json.loads(Path(f).read_text())
        diff = [k for k in sorted({*ref["sha256"], *d["sha256"]}) if ref["sha256"].get(k) != d["sha256"].get(k)]
        bad += bool(diff)
        print(f"{Path(a.files[0]).name} vs {Path(f).name}: nodes {ref['nodes']} / {d['nodes']}, elements {ref['elements']} / {d['elements']}; {len(d['sha256'])} arrays, different: {diff or 'none'}; keypoints.py {ref['keypoints_sha256'][:8]} / {d['keypoints_sha256'][:8]}")
    return int(bad > 0)


def cmd_compare_scan(a):
    b, c = (json.loads(Path(f).read_text()) for f in a.files)
    skip = {"leband_mm", "teband_mm"}
    same = lambda x, y: all(x[k] == y[k] for k in {*x, *y} - skip)  # noqa: E731
    print("official blade, every legacy digest and band:", "identical" if b["blade"] == c["blade"] else "DIFFERENT")
    bad = b["blade"] != c["blade"]
    groups: dict = {}
    for x, y in zip(b["stations"], c["stations"], strict=True):
        assert x["eta"] == y["eta"]
        p, f, q = x["plain"], x["floor"], y["plain"]
        if p["ok"]:
            key = "read before: after identical" if p == q else "read before: after DIFFERENT"
        elif q["ok"]:
            key = f"failed before (line {p['line']}): after reads, " + ("identical to T113's floor" if f["ok"] and same(q, f) else "DIFFERENT from T113's floor") + f", bands {q['leband_mm']:g} / {q['teband_mm']:g} mm, reinforcement {sum(q['reinforcement_m3'].values()):g} m3"
        else:
            key = f"failed before ({p['error'][:40]}, line {p['line']}): still fails ({q['error'][:60]})"
        bad |= "DIFFERENT" in key
        groups.setdefault(key, []).append(x["eta"])
    for k, v in groups.items():
        print(f"{len(v):3d} stations, eta {min(v):.4f} - {max(v):.4f}: {k}")
    return int(bad)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    q = p.add_subparsers(dest="cmd", required=True)
    s = q.add_parser("scan")
    s.add_argument("--work", required=True)
    s.add_argument("--tag", required=True)
    s.add_argument("--out", required=True)
    s = q.add_parser("build")
    s.add_argument("--mesh", choices=MESHES, required=True)
    s.add_argument("--poison", action="store_true")
    s.add_argument("--out", required=True)
    s = q.add_parser("compare")
    s.add_argument("files", nargs="+")
    s = q.add_parser("compare-scan")
    s.add_argument("files", nargs=2)
    a = p.parse_args()
    return {"scan": cmd_scan, "build": cmd_build, "compare": cmd_compare, "compare-scan": cmd_compare_scan}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
