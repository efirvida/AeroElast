"""Trailing panels near the blade tip under air load, linear against geometrically nonlinear (logs/tip_panel/PRESET.md).

    python tools/tip_panel.py write BUILD_DIR OUT_DIR held|free cp|proj lin|tiny|gate|static|dyn     (BUILD_DIR: a segment of tools/l7p_solid.py build)
    python tools/tip_panel.py read OUT_DIR
"""
import json
import re
import sys
from pathlib import Path

import numpy as np

Q = 4621.0
XC = [0.55, 0.70, 0.85, 0.95]  # chord fraction from the nose; Cp of logs in odd L309 (panel method, cl 0.83)
CP = {"suction": [-0.72, -0.36, -0.01, 0.16], "pressure": [-0.06, 0.22, 0.33, 0.28]}
PROJ = 1250.0
RHO = {"Gelcoat": 1235, "glass_triax": 1940, "CarbonUD": 1220, "glass_biax": 1940, "medium_density_foam": 130, "adhesive": 1100}
FACES = {1: (0, 1, 2, 3, 8, 9, 10, 11), 2: (4, 7, 6, 5, 15, 14, 13, 12), 3: (0, 4, 5, 1, 16, 12, 17, 8), 4: (1, 5, 6, 2, 17, 13, 18, 9), 5: (2, 6, 7, 3, 18, 14, 19, 10), 6: (3, 7, 4, 0, 19, 15, 16, 11)}


def parse(path):
    """Blocks of the deck as (keyword line, data lines)."""
    blocks = []
    for line in open(path):
        if line.startswith("**"):
            continue
        if line.startswith("*"):
            blocks.append((line.strip(), []))
        elif blocks:
            blocks[-1][1].append(line)
    return blocks


def write(build, out, ends, load, kind):
    out.mkdir(parents=True, exist_ok=True)
    meta = json.load(open(build / "meta.json"))
    blocks = parse(build / "mesh.inp")
    X = {}
    for r in (l.split(",") for l in next(b for k, b in blocks if k.startswith("*NODE"))):
        X[int(r[0])] = np.array([float(v) for v in r[1:4]])
    numbers = [int(v) for l in next(b for k, b in blocks if k.startswith("*ELEMENT")) for v in l.replace("\n", "").split(",") if v.strip()]
    E = {r[0]: r[1:] for r in np.array(numbers).reshape(-1, 21).tolist()}
    half = max(z for z in {round(float(x[2]), 6) for x in X.values()} & {round(v, 6) for v in meta["zs_levels"]} if z <= 0.5 * meta["L"] + 1e-6)  # the mesh plane nearest to mid-length
    E = {e: c for e, c in E.items() if max(X[i][2] for i in c) <= half + 1e-5}
    used = sorted({i for c in E.values() for i in c})
    top = max(X[i][2] for i in used)
    assert abs(top - half) < 1e-5, (top, half)
    corner = np.array(meta["corner_xy"])
    outline = corner[meta["oml_ids"]]  # 0-based
    x_te, x_nose = corner[:, 0].min(), corner[:, 0].max()
    inner = np.array([np.hypot(*(outline - q).T).min() for q in corner]) > 0.08  # only web nodes are that far from the outline
    x_web = corner[inner, 0].min() - 0.010  # aft face of the rear web, with the skin column glued to it
    chord = x_nose - x_te
    on_outline = lambda q: np.hypot(*(outline - q[:2]).T).min() < 2e-6  # noqa: E731
    # outer faces of the trailing panels
    pressure, nodal, area = [], {}, {"suction": 0.0, "pressure": 0.0}
    for e, c in E.items():
        for f, loc in FACES.items():
            ids = [c[k] for k in loc]
            p = np.array([X[i] for i in ids[:4]])
            if np.ptp(p[:, 2]) < 1e-6 or p[:, 0].max() > x_web + 1e-6 or not all(on_outline(q) for q in p):
                continue
            centre, n = p.mean(0), 0.5 * np.cross(p[2] - p[0], p[3] - p[1])
            body = np.mean([X[i] for i in c], axis=0)
            n = n if n @ (centre - body) > 0 else -n
            side = "suction" if n[1] > 0 else "pressure"
            area[side] += np.linalg.norm(n)
            pressure.append((e, f, Q * np.interp((x_nose - centre[0]) / chord, XC, CP[side])))
            for k, i in enumerate(ids):  # consistent load of an 8-node face, dead, flap direction
                nodal[i] = nodal.get(i, 0.0) + PROJ * np.linalg.norm(n) * (-1 / 12 if k < 4 else 1 / 3)
    wetted = {k: v / half / (x_web - x_te) for k, v in area.items()}
    assert all(0.9 < v < 1.15 for v in wetted.values()), wetted  # each panel is about as long as its projection on the chord
    force = sum(nodal.values()) if load == "proj" else None
    held = [i for i in used if X[i][0] >= x_web - 1e-6]
    end = [i for i in used if X[i][2] < 1e-6 and X[i][0] < x_web - 1e-6]
    sym = [i for i in used if abs(X[i][2] - half) < 1e-5]
    # read: outline corner nodes at the symmetry plane
    flat = np.array([X[i][:2] for i in sym])
    near = [np.hypot(*(flat - q).T) for q in outline]
    assert max(d.min() for d in near) < 2e-6
    line = [sym[int(d.argmin())] for d in near]
    rows = lambda ids: "".join(", ".join(map(str, ids[k : k + 12])) + ",\n" for k in range(0, len(ids), 12))  # noqa: E731
    with open(out / "run.inp", "w") as g:
        g.write("*NODE, NSET=ALLN\n" + "".join(f"{i}, {X[i][0]:.12g}, {X[i][1]:.12g}, {X[i][2]:.12g}\n" for i in used))
        g.write("*ELEMENT, TYPE=C3D20R, ELSET=ALLE\n" + "".join(f"{e}, " + ", ".join(map(str, c[:10])) + ",\n" + ", ".join(map(str, c[10:])) + "\n" for e, c in E.items()))
        empty = set()
        for key, data in blocks:
            if key.startswith(("*NODE", "*ELEMENT", "*NSET", "*RIGID", "*BOUNDARY")):
                continue
            if key.startswith("*ELSET"):
                ids = [int(v) for l in data for v in l.split(",") if v.strip()]
                ids = [e for e in ids if e in E]
                if not ids:
                    empty.add(key.split("ELSET=")[1].strip())
                    continue
                g.write(key + "\n" + rows(ids))
            elif key.startswith("*SOLID SECTION") and re.search(r"ELSET=([^,\s]+)", key).group(1) in empty:
                continue
            else:
                g.write(key + "\n" + "".join(data))
                if key.startswith("*ELASTIC"):
                    g.write(f"*DENSITY\n{RHO[name]}\n")
                if key.startswith("*MATERIAL"):
                    name = key.split("NAME=")[1].strip()
        for name, ids in (("HELD", held), ("ENDP", end), ("SYM", sym), ("LINE", line)):
            g.write(f"*NSET, NSET={name}\n" + rows(ids))
        g.write("*BOUNDARY\nHELD, 1, 3\nSYM, 3, 3\n" + ("ENDP, 1, 3\n" if ends == "held" else "ENDP, 3, 3\n"))
        g.write("*AMPLITUDE, NAME=RAMP\n0., 0., 4., 1., 100., 1.\n")
        scale = {"gate": 0.01, "tiny": 1e-4}.get(kind, 1.0)
        head = {"lin": "*STEP\n*STATIC\n", "gate": "*STEP, NLGEOM, INC=100\n*STATIC\n1., 1.\n", "tiny": "*STEP, NLGEOM, INC=100\n*STATIC\n1., 1.\n", "static": "*STEP, NLGEOM, INC=400\n*STATIC\n0.01, 1., 1.E-6, 0.05\n",
                "dyn": "*STEP, NLGEOM, INC=4000\n*DYNAMIC, ALPHA=-0.3\n0.02, 6., 1.E-7, 0.04\n"}[kind]
        amp = ", AMPLITUDE=RAMP" if kind == "dyn" else ""
        g.write(head)
        if load == "cp":
            g.write(f"*DLOAD{amp}\n" + "".join(f"{e}, P{f}, {scale * p:.8g}\n" for e, f, p in pressure))
        else:
            g.write(f"*CLOAD{amp}\n" + "".join(f"{i}, 2, {scale * v:.8g}\n" for i, v in sorted(nodal.items())))
        g.write("*NODE PRINT, NSET=LINE\nU\n*END STEP\n")
    json.dump({"ends": ends, "load": load, "kind": kind, "scale": scale, "z": meta["z"], "h": meta["h"], "x_web": x_web, "chord": chord, "area": area, "force_flap": force, "elements": len(E), "nodes": len(used), "half": half,
               "line": line, "w": meta["oml_w"], "xy": [X[i][:2].tolist() for i in line]}, open(out / "case.json", "w"))
    print(out.name, "elements", len(E), "nodes", len(used), "x_web %.3f chord %.3f" % (x_web, chord), "panel area per m", {k: round(v / half, 3) for k, v in area.items()}, "held", len(held))


def read(out):
    c = json.load(open(out / "case.json"))
    xy, w = np.array(c["xy"]), np.array(c["w"])
    q = xy - w @ xy / w.sum()
    J = w @ (q**2).sum(1)
    te, free = int(np.argmin(xy[:, 0])), xy[:, 0] < c["x_web"] - 1e-6
    table, t, U = [], None, {}

    def close():
        if len(U) == len(set(c["line"])):
            u = np.array([U[i] for i in c["line"]]) / c["scale"]
            k = int(np.argmax(np.abs(u[:, 1]) * free))
            table.append([t, 1e3 * u[te, 1], 1e3 * u[k, 1], float(np.degrees(w @ (q[:, 0] * u[:, 1] - q[:, 1] * u[:, 0]) / J)), float(xy[k, 0])])

    for l in open(out / "run.dat"):
        if "time" in l:
            close()
            t, U = float(l.split()[-1]), {}
        elif len(l.split()) == 4:
            p = l.split()
            U[int(p[0])] = [float(v) for v in p[1:4]]
    close()
    rec = {k: c[k] for k in ("ends", "load", "kind", "z", "h")} | {"columns": ["time", "te_mm", "max_mm", "rotation_deg", "x_of_max"], "rows": table}
    json.dump(rec, open(out / "read.json", "w"))
    return rec


if __name__ == "__main__":
    if sys.argv[1] == "write":
        write(Path(sys.argv[2]), Path(sys.argv[3]), *sys.argv[4:7])
    else:
        r = read(Path(sys.argv[2]))
        for row in r["rows"][:: max(1, len(r["rows"]) // 12)] + r["rows"][-1:]:
            print("t %.4f  TE %+8.1f mm  max %+8.1f mm  rotation %+7.3f deg  (max at x %.2f)" % tuple(row))
