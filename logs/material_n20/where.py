"""Material fidelity of a cached v2 skin mesh against the windIO YAML laminate (odd/tasks/gmsh-store-campaign.md, R2).

The assigned areal mass per material (the layup of each element) is compared with the YAML laminate sampled on a 3x3 grid
inside every skin element at the element's own chart points, so the reference does not depend on how the mesher snapped
or merged the layer boundaries.  Same measurement as ``logs/check/gmsh_merge/matbal.py`` (the numbers of
gmsh-validation-15-22 L23), packaged for the tests.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

_GRID = [(a, b) for a in (1 / 6, 0.5, 5 / 6) for b in (1 / 6, 0.5, 5 / 6)]


def skin_material_balance(raw: dict, yaml_file) -> dict:
    """``{"mass_src_kg", "mass_asg_kg", "per_material": {name: (src_kg, asg_kg)}, "frac_gt5": fraction of skin elements whose
    assigned areal mass differs from the sampled source by more than 5 %}``."""
    from aeroelast.models.blade.numad.mesh_gen.gmsh_skin import lookup_cells
    from aeroelast.models.blade.numad.objects.blade import Blade

    blade = Blade()
    blade.read_yaml(str(Path(yaml_file)))
    topology = blade.windio2_topology
    tables = json.loads(bytes(raw["tables_json"]).decode())
    rho = {n: float(np.mean(np.asarray(m["rho"], float))) for n, m in tables["materials"].items()}
    mats = sorted(rho)
    skin = np.nonzero(np.asarray(raw["surfaces"]) == "skin")[0]
    pts, own = [], []
    for k in skin:
        e, p = raw["elements"][k], raw["params"][k]
        for a, b in _GRID:
            if e[3] >= 0:
                w = np.array([(1 - a) * (1 - b), a * (1 - b), a * b, (1 - a) * b])
                pts.append(w @ p[:4])
            else:
                w = np.array([1 - a * 0.5 - b * 0.5, a * 0.5, b * 0.5])
                pts.append(w @ p[:3])
            own.append(k)
    pts = np.array(pts)
    cells = lookup_cells(topology, "skin", pts[:, 0], np.clip(pts[:, 1], 0, 1))

    def areal(layers):
        v = dict.fromkeys(mats, 0.0)
        for name, thickness in layers:
            v[name] += rho[name] * thickness
        return v

    src = [areal([(s.material_name, s.thickness_m) for s in c.layers]) for c in cells]
    ne = len(skin)
    S = np.array([[s[m] for m in mats] for s in src]).reshape(ne, len(_GRID), len(mats)).mean(1)
    layups = tables["layups"]
    A = np.array([[areal([(n, th) for n, th, _ in layups[i]])[m] for m in mats] for i in raw["layup_id"][skin]])
    area = np.asarray(raw["areas"])[skin]
    tot_s, tot_a = (S * area[:, None]).sum(0), (A * area[:, None]).sum(0)
    dev = np.abs(A.sum(1) - S.sum(1)) / np.maximum(S.sum(1), 1e-9)
    signed = (A.sum(1) - S.sum(1)) / np.maximum(S.sum(1), 1e-9)
    detail = dict(k=skin, dev=signed, S=S * area[:, None], A=A * area[:, None], area=area, mats=mats, xyz=np.array([np.mean(np.asarray(raw["nodes"])[raw["elements"][k][raw["elements"][k] >= 0]], axis=0) for k in skin]), eta=np.array([raw["params"][k][:, 0].mean() for k in skin]), s=np.array([raw["params"][k][:, 1].mean() for k in skin]))
    return {"detail": detail, "mass_src_kg": float(tot_s.sum()), "mass_asg_kg": float(tot_a.sum()),
            "per_material": {m: (float(a), float(b)) for m, a, b in zip(mats, tot_s, tot_a, strict=True)},
            "frac_gt5": float((dev > 0.05).mean())}


def main():
    import sys
    from tests.support.v2_blade import load_raw
    y = "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"
    n = sys.argv[1]
    raw = load_raw(0.25, yaml_file=Path(y).resolve(), es_range=(0.05, 0.25), chord_divisions=None if n == "h0.25" else int(n))
    r = skin_material_balance(raw, y); d = r["detail"]; bad = np.abs(d["dev"]) > .05
    print(f"\n#### {n}: {len(d['dev'])} skin elements, >5 %: {bad.sum()} = {100*bad.mean():.2f} % by count, {100*d['area'][bad].sum()/d['area'].sum():.2f} % by area; mass {100*(r['mass_asg_kg']/r['mass_src_kg']-1):+.4f} %; signed dev of the bad: mean {100*d['dev'][bad].mean():+.1f} %, min {100*d['dev'].min():+.0f}, max {100*d['dev'].max():+.0f}")
    z = d["xyz"][:, 2]
    print(" z range [m] : bad elements / all, strip mass error %, strip per-material error % (materials with > 5 % of the strip)")
    for a in range(0, 120, 10):
        q = (z >= a) & (z < a + 10)
        if not q.any(): continue
        sm, am = d["S"][q].sum(0), d["A"][q].sum(0)
        print(f" {a:3d}-{a+10:3d}: {(bad&q).sum():4d} / {q.sum():5d}  {100*(am.sum()/sm.sum()-1):+7.3f}  " + ", ".join(f"{m} {100*(y_/x-1):+.2f}" for m, x, y_ in zip(d["mats"], sm, am) if x > .05*sm.sum()))
    # around the section: which arc position
    h, e = np.histogram(d["s"][bad], bins=np.linspace(0, 1, 21)); print(" arc position histogram (0 = TE one side, 1 = TE other side):", h.tolist())
    q = np.argsort(-np.abs(d["dev"]))[:5]; print(" worst:", [(d["xyz"][i].round(2).tolist(), round(float(d["s"][i]), 3), f"{100*d['dev'][i]:+.0f} %") for i in q])


if __name__ == "__main__":
    main()
