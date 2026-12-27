"""T138 item 1a: structural diff of the official windIO yaml against the resampled one.

Run: scripts/aeroenv.sh python logs/l5_twoway/t138/yaml_diff.py
Writes logs/l5_twoway/t138/yaml_diff.json. Reads only; no number of the closure is touched.
"""
import hashlib
import json
from pathlib import Path

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[3]
OFF = ROOT / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"
RES = ROOT / "logs/l5_twoway/t92/reference_inputs/IEA-15-240-RWT_resampled.yaml"
OUT = Path(__file__).with_name("yaml_diff.json")


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def walk(a, b, path, diffs, counts):
    """Compare two loaded yaml objects key path by key path."""
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b), key=str):
            p = f"{path}/{k}"
            if k not in a or k not in b:
                diffs.append({"path": p, "kind": "key only in " + ("official" if k in a else "resampled")})
                continue
            walk(a[k], b[k], p, diffs, counts)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            diffs.append({"path": path, "kind": "list length", "official": len(a), "resampled": len(b)})
            return
        for i, (x, y) in enumerate(zip(a, b)):
            walk(x, y, f"{path}[{i}]", diffs, counts)
    else:
        counts["leaves"] += 1
        if type(a) is not type(b) or a != b:
            diffs.append({"path": path, "kind": "value", "official": repr(a)[:60], "resampled": repr(b)[:60]})


def seg_dist(p, a, b):
    """Distance of points p (n,2) to the segments a->b (m,2): (n,) minimum."""
    ab = b - a
    l2 = np.maximum((ab**2).sum(1), 1e-300)
    t = np.clip(((p[:, None, :] - a[None]) * ab[None]).sum(2) / l2[None], 0.0, 1.0)
    proj = a[None] + t[..., None] * ab[None]
    return np.sqrt(((p[:, None, :] - proj) ** 2).sum(2)).min(1)


def polyline_dev(xa, ya, xb, yb):
    pa = np.column_stack([xa, ya])
    pb = np.column_stack([xb, yb])
    a2b = seg_dist(pa, pb[:-1], pb[1:]).max()
    b2a = seg_dist(pb, pa[:-1], pa[1:]).max()
    return float(a2b), float(b2a)


def thickness(x, y):
    """Maximum thickness of an outline (TE upper -> LE -> TE lower or reverse), per chord."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    i = int(np.argmin(x))
    xs = np.linspace(x.min() + 1e-4, min(x[0], x[-1]) - 1e-4, 2001)
    s1 = np.interp(xs, x[: i + 1][::-1], y[: i + 1][::-1])
    s2 = np.interp(xs, x[i:], y[i:])
    return float(np.abs(s1 - s2).max()), i


def main():
    off = yaml.safe_load(OFF.read_text())
    res = yaml.safe_load(RES.read_text())
    diffs, counts = [], {"leaves": 0}
    walk(off, res, "", diffs, counts)
    # group the differing paths by their parent container
    groups = {}
    for d in diffs:
        key = d["path"].rsplit("[", 1)[0] if d["kind"] == "value" else d["path"]
        groups.setdefault(key, []).append(d["kind"])
    outside = [d for d in diffs if not d["path"].startswith("/airfoils[")
               or "/coordinates/" not in d["path"]]
    airfoils = []
    for ao, ar in zip(off["airfoils"], res["airfoils"]):
        co, cr = ao["coordinates"], ar["coordinates"]
        o2r, r2o = polyline_dev(co["x"], co["y"], cr["x"], cr["y"])
        to, io = thickness(co["x"], co["y"])
        tr, ir = thickness(cr["x"], cr["y"])
        other = {k: (ao[k] == ar[k]) for k in ao if k != "coordinates"}
        airfoils.append({
            "name": ao["name"], "n_official": len(co["x"]), "n_resampled": len(cr["x"]),
            "le_index_official": io, "le_index_resampled": ir,
            "max_dev_official_pts_to_resampled_polyline_chord": o2r,
            "max_dev_resampled_pts_to_official_polyline_chord": r2o,
            "tc_official": to, "tc_resampled": tr, "tc_rel_diff": (tr - to) / to,
            "rthick_yaml": ao.get("rthick", ao.get("relative_thickness")),
            "all_non_coordinate_keys_equal": all(other.values()),
        })
    out = {
        "official": {"path": str(OFF.relative_to(ROOT)), "sha256": sha(OFF)},
        "resampled": {"path": str(RES.relative_to(ROOT)), "sha256": sha(RES)},
        "n_leaves_compared_equal_structure": counts["leaves"],
        "n_differences": len(diffs),
        "difference_groups": {k: {"n": len(v), "kinds": sorted(set(v))} for k, v in groups.items()},
        "differences_outside_airfoil_coordinates": outside,
        "top_level_keys_equal": {k: off[k] == res.get(k) for k in off},
        "airfoils": airfoils,
    }
    OUT.write_text(json.dumps(out, indent=1))
    print("leaves compared", counts["leaves"], "differences", len(diffs))
    for k, v in out["difference_groups"].items():
        print("  ", k, v)
    print("outside airfoils[*]/coordinates:", len(outside), outside[:5])
    print("top-level equal:", out["top_level_keys_equal"])
    for a in airfoils:
        print("  %-16s n %3d -> %3d  LE %3d -> %3d  dev o->r %.2e r->o %.2e  t/c %.5f -> %.5f (%+.2e)  other keys equal %s" % (
            a["name"], a["n_official"], a["n_resampled"], a["le_index_official"], a["le_index_resampled"],
            a["max_dev_official_pts_to_resampled_polyline_chord"],
            a["max_dev_resampled_pts_to_official_polyline_chord"],
            a["tc_official"], a["tc_resampled"], a["tc_rel_diff"], a["all_non_coordinate_keys_equal"]))


if __name__ == "__main__":
    main()
