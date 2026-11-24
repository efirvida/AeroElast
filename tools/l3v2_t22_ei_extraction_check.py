"""L3 v2 closure T22: is the S-1 EI extraction itself ~4 % soft?  (odd/tasks/l3-v2-closure.md, Log L28)

The BeamDyn run on the shell's own S-1 sections deflects ~4 % MORE than the 3D shell under every flap load (B ~ -4 %).
Either the reduction to a beam adds compliance, or the S-1 static-response extraction reads the shell's EI too low.
This compares the S-1 extraction with a section integral of the same yaml layup on the same raw N20 mesh
(``l3_w6_scale.thin_wall``: EA-weighted thin-wall EI about the modulus-weighted centroid, principal axes, Bredt GJ),
which never touches the FE response.  Station by station, EA, EI_flap, EI_edge, GJ: shell/thin-wall - 1.

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l3v2_t22_ei_extraction_check.py logs/l3v2/bd_variants/shell_s1_raw.json
"""

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tools"))


def main():
    shell = json.loads(Path(sys.argv[1]).read_text())
    import l3_w6_scale as sc

    from tests.support.v2_blade import _inset

    raw = sc.raw_case()  # gmsh chord-scaled N20, es_range 0.05-0.25: the mesh the shell numbers came from
    tables = json.loads(bytes(raw["tables_json"]).decode())
    X = _inset(raw)
    Xo = np.asarray(raw["nodes"], float)
    zmin, zmax = float(Xo[:, 2].min()), float(Xo[:, 2].max())
    lid = np.asarray(raw["layup_id"])
    ones = np.ones(len(lid))
    t2, l2 = sc.expand_tables(tables, lid, ones, ones)
    etas = [round(e, 3) for e in np.arange(0.2, 0.951, 0.05)]
    tw = sc.thin_wall(raw, t2, l2, zmin, zmax, etas, X)
    z_tw = zmin + np.array(etas) * (zmax - zmin)
    rows = []
    for name, key_tw, z_key in (("EA", "EA", "z"), ("EI_flap", "EI_flap", "z"), ("EI_edge", "EI_edge", "z"),
                                ("GJ", "GJ", "z")):
        sh = np.interp(z_tw, np.asarray(shell[z_key]), np.asarray(shell[name.lower() if name != "EA" else "ea"]))
        ref = np.array([tw[e][key_tw] for e in etas])
        rel = 100 * (sh / ref - 1)
        rows.append((name, rel))
    print("eta    " + "  ".join(f"{e:>6.2f}" for e in etas))
    for name, rel in rows:
        print(f"{name:7s}" + "  ".join(f"{v:+6.1f}" for v in rel))
    mid = (np.array(etas) >= 0.2) & (np.array(etas) <= 0.85)
    print("mean shell/thin-wall - 1 over eta 0.2-0.85 [%]: "
          + ", ".join(f"{n} {np.mean(r[mid]):+.2f}" for n, r in rows), flush=True)
    out = Path(sys.argv[1]).with_name("t22_ei_extraction.json")
    out.write_text(json.dumps({"eta": etas, "rows": {n: r.tolist() for n, r in rows}}, indent=1))


if __name__ == "__main__":
    main()
