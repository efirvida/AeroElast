"""sonata-style0-adoption T2 part B (record, read-only): tables of the mesh / style test (README.md sections 4-5).  scripts/aeroenv.sh python logs/sonata_style0/t2/mesh05/analyze.py

Writes series.md / series.json (K11..K66 and M11 per station, style and mesh, steps, descriptors), areas.md / areas.json (material areas, CarbonUD against the yaml, sum(rho A) against M11 and the yaml mass), readback.json.
"""
import json
import sys
from pathlib import Path

import numpy as np
import yaml

REPO = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t84_cap as CAP  # noqa: E402
import l5tw_t84_gate as G  # noqa: E402
import sonata_style0_t2 as S  # noqa: E402

M05 = S.T2 / "mesh05"
ETAS = (0.45, 0.5, 0.55, 0.555, 0.6, 0.65)
MESHES = (200, 300, 400, 500, 600, 800)
STYLES = (0, 2)
Q = S.QUANTITIES
YAML = S.YAML
sha = S._sha256(YAML)


def fmt(e):
    return f"{e:g}"


# ---- read-back
rb = {}
for st in STYLES:
    for m in MESHES:
        d = M05 / f"s{st}" / f"m{m}"
        r = S.readback(d, style=st, variant="base", mesh=m, yaml_sha=sha, etas=ETAS)
        status = json.loads((d / "status.json").read_text())["status"]
        failed = sorted(k for k, v in status.items() if v.startswith("FAILED"))
        # the problems that are only the listed FAILED stations are expected content of the test (reported, not retried); anything else is a gate failure
        other = [p for p in r["problems"] if not any(k in p for k in failed)]
        rb[f"s{st}/m{m}"] = {"failed_stations": failed, "problems_not_explained_by_failed_stations": other, "n_built": len(ETAS) - len(failed)}
(M05 / "readback.json").write_text(json.dumps(rb, indent=1) + "\n")
print("read-back (failed stations are listed, not retried):")
for k, v in rb.items():
    print(f"  {k}: built {v['n_built']}/6, failed {v['failed_stations']}, other problems {v['problems_not_explained_by_failed_stations']}")

# ---- series
ser = {}
for st in STYLES:
    for e in ETAS:
        row = {}
        for m in MESHES:
            try:
                k, mm = S.load_station_dir(M05 / f"s{st}" / f"m{m}", [e])[e]
                row[m] = [float(k[i, i]) for i in range(6)] + [float(mm[0, 0])]
            except FileNotFoundError:
                row[m] = None
        ser[(st, e)] = row
lines = ["| style | eta | quantity | " + " | ".join(f"N={m}" for m in MESHES) + " | steps (200>300, 300>400, 400>500, 500>600, 600>800) |", "|---|---|---|" + "---|" * (len(MESHES) + 1)]
out = {}
desc_lines = []
for (st, e), row in ser.items():
    for qi, q in enumerate(Q):
        vals = [None if row[m] is None else row[m][qi] for m in MESHES]
        steps = [None if a is None or b is None else b / a - 1.0 for a, b in zip(vals[:-1], vals[1:], strict=True)]
        cells = ["fail" if v is None else f"{v:.5e}" for v in vals]
        lines.append(f"| {st} | {fmt(e)} | {q} | " + " | ".join(cells) + " | " + " ".join("n/a" if s is None else f"{s * 100:+.2f}%" for s in steps) + " |")
        out[f"s{st}/{fmt(e)}/{q}"] = {"values": dict(zip(MESHES, vals, strict=True)), "steps": steps}
    # descriptors: E_head = max_q |200->400| (needs 200 and 400), E_tail = max_q |400 -> last mesh that built|
    ok = [m for m in MESHES if row[m] is not None]
    if 200 in ok and 400 in ok:
        eh = max(abs(row[400][i] / row[200][i] - 1) for i in range(7))
        last = max(m for m in ok if m >= 400)
        et = max(abs(row[last][i] / row[400][i] - 1) for i in range(7)) if last > 400 else None
        signs = {}
        for q in ("K44", "K66", "M11"):
            qi = Q.index(q)
            seq = [row[m][qi] for m in ok]
            stp = [b / a - 1 for a, b in zip(seq[:-1], seq[1:], strict=True)]
            nch = sum(1 for a, b in zip(stp[:-1], stp[1:], strict=True) if a * b < 0)
            signs[q] = {"sign_changes": nch, "abs_steps_nonincreasing": all(abs(b) <= abs(a) + 1e-15 for a, b in zip(stp[:-1], stp[1:], strict=True))}
        desc_lines.append(f"| {st} | {fmt(e)} | built meshes {ok} | E_head(200>400) {eh * 100:.3f}% | E_tail(400>{last}) " + ("n/a" if et is None else f"{et * 100:.3f}%") + " | " + "; ".join(f"{q}: changes {v['sign_changes']}, contracting {v['abs_steps_nonincreasing']}" for q, v in signs.items()) + " |")
    else:
        desc_lines.append(f"| {st} | {fmt(e)} | built meshes {ok} | descriptors need 200 and 400: n/a | | |")
(M05 / "series.json").write_text(json.dumps(out, indent=1) + "\n")
(M05 / "series.md").write_text("\n".join(lines) + "\n\n### descriptors (README section 5)\n\n| style | eta | meshes | E_head | E_tail | K44 / K66 / M11 sequences |\n|---|---|---|---|---|---|\n" + "\n".join(desc_lines) + "\n")
print("\n".join(desc_lines))

# ---- areas
y = yaml.safe_load(YAML.read_text())
rho = {m["name"]: float(m["rho"]) for m in y["materials"]}
ar = {}
for st in STYLES:
    for m in (200, 400):
        d = json.loads((M05 / f"areas_s{st}_m{m}.json").read_text())
        assert d["cutoff_style"] == st and d["mesh_resolution"] == m
        for key, rec in d["stations"].items():
            ar[(st, m, float(key))] = rec
mats = sorted({k for rec in ar.values() if "areas" in rec for k in rec["areas"]})
yaml_mass = {e: float(G.yaml_mass(y, [e])[0]) for e in ETAS}
a_off = {e: CAP.station_caps(y, e)["carbonud_a_off"] for e in ETAS}
al = [f"materials with cells: {mats}", "", "| style | mesh | eta | " + " | ".join(mats) + " | sum rho A [kg/m] | M11 (same mesh build) | sum/M11 - 1 | yaml mass | M11/yaml - 1 | CarbonUD vs yaml a_off |", "|---|---|---|" + "---|" * (len(mats) + 6)]
res = {}
for (st, m, e), rec in sorted(ar.items()):
    if "areas" not in rec:
        al.append(f"| {st} | {m} | {fmt(e)} | " + rec["status"][:60] + " |" + " |" * (len(mats) + 5))
        continue
    a = rec["areas"]
    mass = sum(rho[k] * v for k, v in a.items())
    row = ser[(st, e)][m]
    m11 = None if row is None else row[6]
    cu = a.get("CarbonUD", 0.0)
    al.append(f"| {st} | {m} | {fmt(e)} | " + " | ".join(f"{a.get(k, 0.0):.5f}" for k in mats) + f" | {mass:.2f} | " + ("fail" if m11 is None else f"{m11:.2f} | {mass / m11 - 1:+.4f}") + (" | " if m11 is None else "") + f" | {yaml_mass[e]:.2f} | " + ("n/a" if m11 is None else f"{m11 / yaml_mass[e] - 1:+.4f}") + f" | {cu / a_off[e] - 1:+.4f} |")
    res[f"s{st}/m{m}/{fmt(e)}"] = {"areas": a, "mass_from_areas": mass, "M11": m11, "yaml_mass": yaml_mass[e], "carbonud_vs_yaml": cu / a_off[e] - 1}
(M05 / "areas.json").write_text(json.dumps(res, indent=1) + "\n")
(M05 / "areas.md").write_text("\n".join(al) + "\n")
print("\n".join(al))

# ---- (a) the mesh-400 builds of this part against what already existed (noise floor / identity): style 0 vs T2 replicate 1, style 2 vs the stored A01 / A02
print("\nmesh 400 of this part against stored builds (max |dX|/max|X_ref|, K and M):")
cmp400 = {}
for e in ETAS:
    for st, refs in ((0, [S.T2 / "base/r1"]), (2, [REPO / "logs/l3v2/p7n71/sonata", REPO / "logs/l3v2/p7n71/sonata_extra"])):
        if ser[(st, e)][400] is None:
            cmp400[f"s{st}/{fmt(e)}"] = "not built in this part"
            continue
        new = S.load_station_dir(M05 / f"s{st}" / "m400", [e])[e]
        ref = None
        for r in refs:
            try:
                ref = S.load_station_dir(r, [e])[e]
                break
            except FileNotFoundError:
                continue
        cmp400[f"s{st}/{fmt(e)}"] = None if ref is None else {"K": S.rel(new[0], ref[0]), "M": S.rel(new[1], ref[1])}
        print(f"  style {st} eta {fmt(e)}: {cmp400[f's{st}/{fmt(e)}']}")
(M05 / "mesh400_vs_stored.json").write_text(json.dumps(cmp400, indent=1) + "\n")

# ---- (b) D: a flat hand estimate of the glass_uni area of the yaml (TE and LE reinforcement), caveat: the two TE layers overlap near the TE, so it is an upper reference, not an arbiter
print("\nD: flat hand estimate of the glass_uni area of the yaml (t x arc width x S; TE_reinforcement_SS/PS + LE_reinforcement) against SONATA:")
st_yaml = y["components"]["blade"]["structure"]
anchors = {a["name"]: a for a in st_yaml["anchors"]}


def val(spec, eta):
    if "grid" in spec:
        return float(np.interp(eta, spec["grid"], spec["values"]))
    a = spec["anchor"]
    return val(anchors[a["name"]][a["handle"]], eta)


flat = {}
for e in ETAS:
    Sx = CAP.station_caps(y, e)["S"]
    tot = 0.0
    for L in st_yaml["layers"]:
        if L["material"] == "glass_uni":
            tot += val(L["thickness"], e) * (val(L["end_nd_arc"], e) - val(L["start_nd_arc"], e)) * Sx
    flat[fmt(e)] = tot
    row = f"  eta {fmt(e)}: flat {tot:.5f} m2;"
    for st in STYLES:
        for m in (200, 400):
            rec = ar.get((st, m, e))
            if rec and "areas" in rec:
                row += f" s{st}/m{m} {rec['areas'].get('glass_uni', 0.0):.5f} ({rec['areas'].get('glass_uni', 0.0) / tot - 1:+.1%});"
    print(row)
(M05 / "glass_uni_flat.json").write_text(json.dumps(flat, indent=1) + "\n")

# ---- the literal letter of reading rules 1-2 (README section 5) per style, station and quantity K44 / K66 / M11 (steps in percent; tail = the steps after N = 400)
rl = ["| style | eta | quantity | 200>300 | 300>400 | tail steps (400>500, 500>600, 600>800 where built) | any tail step >= the 300>400 step (rule 1: contradicts H1) | sign changes along the sequence | max tail step vs max head step |", "|---|---|---|---|---|---|---|---|---|"]
for (st, e), row in ser.items():
    for q in ("K44", "K66", "M11"):
        qi = Q.index(q)
        v = {m: (None if row[m] is None else row[m][qi]) for m in MESHES}
        if v[200] is None or v[300] is None or v[400] is None:
            rl.append(f"| {st} | {fmt(e)} | {q} | not built | | | | | |")
            continue
        s1, s2 = v[300] / v[200] - 1, v[400] / v[300] - 1
        tail, prev = [], 400
        for m in (500, 600, 800):
            if v[m] is None:
                break
            tail.append(v[m] / v[prev] - 1)
            prev = m
        seq = [s1, s2, *tail]
        nch = sum(1 for a, b in zip(seq[:-1], seq[1:], strict=True) if a * b < 0)
        ge = any(abs(t) >= abs(s2) for t in tail)
        mh = max(abs(s1), abs(s2))
        mt = max((abs(t) for t in tail), default=None)
        rl.append(f"| {st} | {fmt(e)} | {q} | {s1 * 100:+.2f} | {s2 * 100:+.2f} | " + (" ".join(f"{t * 100:+.2f}" for t in tail) if tail else "none (next mesh failed)") + f" | {'yes' if ge else 'no'} | {nch} | " + ("n/a" if mt is None else f"{mt * 100:.2f} vs {mh * 100:.2f}") + " |")
(M05 / "rules.md").write_text("\n".join(rl) + "\n")
print("\n".join(rl))
