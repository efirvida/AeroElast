"""L3 cross-model T10a: does our shell mesher read the official IEA-3.4 TE_reinforcement layers faithfully? (odd/tasks/l3-cross-model-multiblade.md, L22, S3/S4/S6)

    scripts/aeroenv.sh python tools/l3xm_t10a_tewidth_gate.py convention      # width [m] / perimeter check on the yaml's own explicit anchors
    scripts/aeroenv.sh python tools/l3xm_t10a_tewidth_gate.py derive          # write the width-honoured yaml (third reading)
    scripts/aeroenv.sh python tools/l3xm_t10a_tewidth_gate.py measure --label official|derived|width_m
    scripts/aeroenv.sh python tools/l3xm_t10a_tewidth_gate.py report

The official windIO 2.1.1 file defines TE_reinforcement_PS/SS by ``width`` 0.4 + ``defines`` and ALSO carries placeholder explicit arcs
(PS ``start_nd_arc`` is the YAML alias of a fibre-orientation dictionary, values 0.0; SS ``end_nd_arc`` values 1.0).  Three readings are measured on the
same chord-scaled gmsh mesh configuration (N20, AR 1, skin mid), each against the BeamDyn deck and the ElastoDyn blade file:

* ``official``  the official file unmodified (what the mesher read: the explicit arrays, ``width``/``defines`` unused).  Since S12 the mesher rejects this
  file, so ``measure --label official`` no longer runs; its stored results stay as the record;
* ``derived``   T9's copy (PS start 0.6, SS end 0.4 in nd_arc units, as the repo's windIO 2.0 file read it);
* ``width_m``   width 0.4 honoured as the windIO 2.1.1 schema defines it: metres of arc, ``nd = 0.4 / P(eta)`` with P the full TE-to-TE outer perimeter
  (PS start = 1 - 0.4/P, SS end = 0.4/P), on the thickness grid of the layer.

Mass per element is sum(rho t) A on the mid-surface mesh (checked against the x-x block of the assembled M); the per-layer attribution looks every
element centroid up in the source laminate exactly as the mesher does (``gmsh_skin.lookup_cells``) and reports how well it reproduces the element's own
stack.  Nothing here touches the mesher, ``tools/l3xm_blade.py``, ``src/`` or ``tests/``; results go to ``logs/l3xm/iea34/t10a/<label>/``.
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import os
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
for _p in (ROOT, ROOT / "tools"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

OUT = ROOT / "logs/l3xm/iea34/t10a"
OFFICIAL = ROOT / "tests/IEA34/reference/upstream/IEA-3.4-130-RWT.yaml"
DERIVED = ROOT / "logs/l3xm/t9/yaml/IEA-3.4-130-RWT_tewidth.yaml"
WIDTH_M_YAML = OUT / "yaml/IEA-3.4-130-RWT_tewidth_m.yaml"
YAMLS = {"official": OFFICIAL, "derived": DERIVED, "width_m": WIDTH_M_YAML}
N_CHORD = 20
TE_WIDTH_M = 0.4
TE_LAYERS = ("TE_reinforcement_PS", "TE_reinforcement_SS")
BAND_EDGES = (0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)
EXTENT_ETAS = (0.2, 0.4, 0.6, 0.75)
EXTENT_WINDOW = 0.004  # half the eta height of a mesh row at N20 (c/20 / 63 m ~ 0.003)


# ----------------------------------------------------------------------------------------------------------------------
# pure helpers (unit tested, no mesh)
def band_integral(x, y, a, b):
    """Exact integral of the piecewise-linear (x, y) over [a, b] (x increasing; outside [x0, xn] the end values are held)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    pts = np.union1d(np.array([a, b], float), x[(x > a) & (x < b)])
    return float(np.trapezoid(np.interp(pts, x, y), pts))


def band_table(edges, per_length_fn, length):
    """[(lo, hi, mass kg, mass per length kg/m)] of a model given as a per-length curve over eta (``per_length_fn(a, b)`` = integral of kg/m over eta)."""
    rows = []
    for a, b in zip(edges[:-1], edges[1:], strict=True):
        m = length * per_length_fn(a, b)
        rows.append((a, b, m, m / (length * (b - a))))
    return rows


def shell_bands(z, mass, edges, length):
    """Element masses ``mass`` at centroid heights ``z`` into the eta bands ``edges`` (eta = z / length): [(lo, hi, mass, kg/m)]."""
    eta = np.asarray(z, float) / length
    rows = []
    for k, (a, b) in enumerate(zip(edges[:-1], edges[1:], strict=True)):
        sel = (eta >= a) & ((eta < b) if k < len(edges) - 2 else (eta <= b))
        m = float(np.asarray(mass)[sel].sum())
        rows.append((a, b, m, m / (length * (b - a))))
    return rows


def merge_intervals(pairs, tol=1e-9):
    """Union of (lo, hi) intervals, touching within ``tol`` merged: [(lo, hi)]."""
    out = []
    for lo, hi in sorted(pairs):
        if out and lo <= out[-1][1] + tol:
            out[-1][1] = max(out[-1][1], hi)
        else:
            out.append([lo, hi])
    return [tuple(p) for p in out]


def te_width_arrays(perimeter, width_m=TE_WIDTH_M):
    """(PS start_nd_arc, SS end_nd_arc) for a TE reinforcement of ``width_m`` metres of arc about the TE on a section of outer perimeter ``perimeter`` [m]
    (windIO 2.1.1: nd_arc 0 = TE suction, 1 = TE pressure; width in metres, ``defines`` start for PS / end for SS)."""
    p = np.asarray(perimeter, float)
    return 1.0 - width_m / p, width_m / p


_PS_OLD = ("                  end_nd_arc:\n                      anchor:\n                          name: TE\n                          handle: end_nd_arc\n"
           "                  start_nd_arc: *id003\n")
_SS_OLD = "                  end_nd_arc:\n                      grid: [0.1, 0.8]\n                      values: [1.0, 1.0]\n"


def _arr(grid, values):
    return f"                      grid: {json.dumps([float(g) for g in grid])}\n                      values: {json.dumps([float(v) for v in values])}\n"


def replace_te_anchors(text, grid, ps_start, ss_end):
    """The official yaml text with exactly the PS ``start_nd_arc`` alias and the SS ``end_nd_arc`` [1, 1] replaced by explicit arrays (each asserted to match once)."""
    assert text.count(_PS_OLD) == 1, "PS anchor placeholder not found exactly once"
    text = text.replace(_PS_OLD, _PS_OLD.replace("start_nd_arc: *id003\n", "start_nd_arc:\n") + _arr(grid, ps_start))
    i = text.index("-  name: TE_reinforcement_SS", text.index("            anchors:"))
    head, tail = text[:i], text[i:]
    assert tail.count(_SS_OLD) == 1, "SS anchor placeholder not found exactly once"
    return head + tail.replace(_SS_OLD, "                  end_nd_arc:\n" + _arr(grid, ss_end))


# ----------------------------------------------------------------------------------------------------------------------
# yaml / topology access
def _topology(yaml_path):
    import warnings

    warnings.filterwarnings("ignore")
    from aeroelast.models.blade.numad.io.yaml_to_blade import yaml_to_blade
    from aeroelast.models.blade.numad.objects.blade import Blade

    b = Blade()
    # the official file is inspected as data here (its placeholder arcs contradict its width, which the mesher path rejects since S12)
    yaml_to_blade(b, str(yaml_path), check_width=False)
    return b.windio2_topology


def perimeter(topology, eta):
    """Full TE-to-TE polyline length [m] of the outer section at ``eta`` (the arc length ``nd_arc`` is normalised by, ``skin_points``)."""
    arc, _ = topology._skin_interpolator(float(eta))
    return float(arc[-1] - arc[0])


def _layer_arrays(yaml_path):
    import yaml

    data = yaml.load(Path(yaml_path).read_bytes(), Loader=yaml.Loader)
    s = data["components"]["blade"]["structure"]
    return data, s


def convention_check(topology, source):
    """(end - start) * P / width for the yaml's own explicit anchors that carry a width (LE_reinf, spar caps): 1.0 means nd_arc is the outer-perimeter fraction and
    ``width`` is metres of arc."""
    s = source["components"]["blade"]["structure"]
    rows = []
    for layer in s["layers"]:
        if layer["name"] not in ("LE_reinf", "Spar_Cap_SS", "Spar_Cap_PS"):
            continue
        for eta in (0.15, 0.3, 0.5, 0.7, 0.78):
            pos = topology._positions(eta, "skin")
            lo, hi = pos[("layer", layer["name"], "start_nd_arc")], pos[("layer", layer["name"], "end_nd_arc")]
            w = float(np.interp(eta, layer["width"]["grid"], layer["width"]["values"])) if "width" in layer else None
            anchors = {a["name"]: a for a in s["anchors"]}
            if w is None and layer["name"] in anchors and "width" in anchors[layer["name"]]:
                wd = anchors[layer["name"]]["width"]
                w = float(np.interp(eta, wd["grid"], wd["values"]))
            p = perimeter(topology, eta)
            rows.append({"layer": layer["name"], "eta": eta, "start": lo, "end": hi, "perimeter_m": p, "arc_m": abs(hi - lo) * p, "width_m": w,
                         "ratio": None if w is None else abs(hi - lo) * p / w})
    return rows


# ----------------------------------------------------------------------------------------------------------------------
def cmd_convention(_a):
    topo = _topology(OFFICIAL)
    _, s = _layer_arrays(OFFICIAL)
    src = {"components": {"blade": {"structure": s}}}
    rows = convention_check(topo, src)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "convention.json").write_text(json.dumps(rows, indent=1) + "\n")
    for r in rows:
        print(f"{r['layer']:12s} eta {r['eta']:.2f} nd [{r['start']:.4f}, {r['end']:.4f}] P {r['perimeter_m']:.3f} m arc {r['arc_m']:.4f} m width {r['width_m']} ratio {r['ratio']}")


def cmd_derive(_a):
    topo = _topology(OFFICIAL)
    data, s = _layer_arrays(OFFICIAL)
    te = next(layer for layer in s["layers"] if layer["name"] == "TE_reinforcement_PS")
    grid = np.asarray(te["thickness"]["grid"], float)
    p = np.array([perimeter(topo, e) for e in grid])
    ps_start, ss_end = te_width_arrays(p)
    text = replace_te_anchors(OFFICIAL.read_text(), grid, ps_start, ss_end)
    WIDTH_M_YAML.parent.mkdir(parents=True, exist_ok=True)
    WIDTH_M_YAML.write_text(text)
    (OUT / "width_m_arrays.json").write_text(json.dumps({"grid": grid.tolist(), "perimeter_m": p.tolist(), "ps_start": ps_start.tolist(), "ss_end": ss_end.tolist()}, indent=1) + "\n")
    print("wrote", WIDTH_M_YAML, "P range", p.min(), p.max(), "ps_start range", ps_start.min(), ps_start.max(), "ss_end range", ss_end.min(), ss_end.max())


def cmd_measure(a):
    import l3xm_blade as B
    import l3xm_t1_ed_eb_check as ed
    import l3xm_t3_common as C
    import l3xm_t3_shell as shell
    from aeroelast.models.blade.numad.mesh_gen.gmsh_skin import lookup_cells
    from tests.support import v2_blade as v2

    yaml_path = YAMLS[a.label]
    if a.label == "official":
        # S12 (odd/tasks/l3-cross-model-multiblade.md T15): the mesher stops on the official file's placeholder arcs, so this reading can no longer be
        # rebuilt.  The numbers of the run that read it silently stay in logs/l3xm/iea34/t10a/official/ and table.md; do not overwrite them with a failure.
        print("official reading is rejected by the mesher (WindIOWidthError, S12); stored results in", OUT / "official", "are kept, nothing written")
        return
    blade = dataclasses.replace(B.IEA34, yaml=yaml_path)
    run = B.Run(blade, N_CHORD, OUT / a.label)
    doc = {"label": a.label, "yaml": str(yaml_path.relative_to(ROOT)), "chord_divisions": N_CHORD}
    try:
        mesh, props, ident = C.build_mesh(run)
    except Exception as exc:  # the quality gate / mesher rejects, never repairs: that is the result
        doc["mesh"] = f"FAILED: {type(exc).__name__}: {exc}"
        _write(a.label, doc)
        print(doc["mesh"])
        return
    doc["mesh"] = ident
    raw = v2.load_raw(0.25, yaml_file=yaml_path)
    tables = json.loads(bytes(raw["tables_json"]).decode())
    rho = {k: m["rho"] for k, m in tables["materials"].items()}
    areal = np.array([sum(rho[m] * t for m, t, _ in lay) for lay in tables["layups"]])[raw["layup_id"]]
    x = v2._inset(raw)
    el = np.asarray(raw["elements"])
    area = v2._element_areas(x, el)
    m_el = areal * area
    z_c = np.array([x[e[e >= 0], 2].mean() for e in el])
    surf = np.array([str(s) for s in raw["surfaces"]])
    length_z = float(np.asarray(raw["nodes"])[:, 2].max())
    doc["z_tip_m"] = length_z
    doc["shell_mass_assembled_kg"] = shell.shell_mass(shell.make_assembler(mesh, props))
    doc["shell_mass_sum_rho_t_A_kg"] = float(m_el.sum())
    doc["skin_kg"], doc["webs_kg"] = float(m_el[surf == "skin"].sum()), float(m_el[surf != "skin"].sum())
    doc["shell_bands"] = shell_bands(z_c, m_el, BAND_EDGES, length_z)

    # deck and ElastoDyn, same bands
    from beam_reference import load_beamdyn_blade
    import l3xm_t2_run as t2

    deck = load_beamdyn_blade(blade.bd_blade, blade_length=1.0)
    l_axis, _, _ = t2.ref_axis_length(blade)
    doc["bd_axis_length_m"] = l_axis
    doc["bd_mass_kg"] = l_axis * band_integral(deck.z, deck.mass_dens, 0.0, 1.0)
    doc["bd_bands"] = band_table(BAND_EDGES, lambda a_, b_: band_integral(deck.z, deck.mass_dens, a_, b_), l_axis)
    edd = ed.read_blade(blade.ed_blade)
    doc["ed_mass_kg"] = blade.blade_length_m * band_integral(edd[:, 0], edd[:, 3], 0.0, 1.0)
    doc["ed_blade_length_m"] = blade.blade_length_m
    doc["ed_bands"] = band_table(BAND_EDGES, lambda a_, b_: band_integral(edd[:, 0], edd[:, 3], a_, b_), blade.blade_length_m)

    # per-layer attribution of the skin (source laminate lookup at the element centroid, as the mesher)
    topo = _topology(yaml_path)
    sk = np.nonzero(surf == "skin")[0]
    par = np.asarray(raw["params"], float)
    eta_c = np.array([np.nanmean(par[k, :, 0]) for k in sk])
    nd_c = np.array([np.nanmean(par[k, :, 1]) for k in sk])
    cells = lookup_cells(topo, "skin", eta_c, nd_c, length_z, 0.02)
    by_layer, mismatch_mass, rel = {}, 0.0, []
    in_te = {n: [] for n in TE_LAYERS}
    for k, c in zip(sk, cells, strict=True):
        a_cell = 0.0
        for s_ in c.layers:
            if s_.thickness_m <= 0:
                continue
            r = float(np.mean(np.asarray(s_.material["rho"], float))) * s_.thickness_m
            a_cell += r
            by_layer[s_.name] = by_layer.get(s_.name, 0.0) + r * area[k]
            if s_.name in in_te:
                in_te[s_.name].append(k)
        d = abs(a_cell - areal[k])
        mismatch_mass += d * area[k]
        rel.append(d / max(areal[k], 1e-300))
    rel = np.array(rel)
    doc["layer_mass_kg"] = dict(sorted(by_layer.items(), key=lambda kv: -kv[1]))
    doc["layer_attribution"] = {"elements": int(len(sk)), "frac_elements_rel_diff_gt_1e-3": float((rel > 1e-3).mean()),
                                "abs_areal_diff_x_area_kg": float(mismatch_mass), "of_skin_kg": doc["skin_kg"]}

    # arc extent of each TE layer as meshed (merged nd extent of the elements carrying it), and as the topology places it
    ext = {}
    for name in TE_LAYERS:
        ks = np.array(in_te[name], dtype=int)
        rows = []
        for eta0 in EXTENT_ETAS:
            sel = ks[np.abs(np.array([np.nanmean(par[k, :, 0]) for k in ks]) - eta0) < EXTENT_WINDOW] if len(ks) else ks
            spans = merge_intervals([(float(np.nanmin(par[k, :, 1])), float(np.nanmax(par[k, :, 1]))) for k in sel], tol=1e-6)
            pos = topo._positions(eta0, "skin")
            lo, hi = pos[("layer", name, "start_nd_arc")], pos[("layer", name, "end_nd_arc")]
            p = perimeter(topo, eta0)
            rows.append({"eta": eta0, "meshed_nd_intervals": spans, "topology_start": lo, "topology_end": hi,
                         "topology_nd_width": (hi - lo) if hi >= lo else (1.0 - lo + hi), "perimeter_m": p,
                         "meshed_arc_m": sum(b - a_ for a_, b in spans) * p, "n_elements": int(len(sel))})
        ext[name] = {"elements_total": int(len(ks)), "mass_kg": by_layer.get(name, 0.0), "at": rows}
    doc["te_layers"] = ext
    # the two fillers whose bounds are the TE anchors, at the extent stations
    fill = []
    for eta0 in EXTENT_ETAS:
        pos = topo._positions(eta0, "skin")
        fill.append({"eta": eta0, **{n: [pos[("layer", n, "start_nd_arc")], pos[("layer", n, "end_nd_arc")]] for n in ("TE_PS_filler", "TE_SS_filler")}})
    doc["fillers"] = fill
    _write(a.label, doc)
    print(ident)
    print(f"{a.label}: shell assembled {doc['shell_mass_assembled_kg']:.1f} kg, sum rho t A {doc['shell_mass_sum_rho_t_A_kg']:.1f} kg, BD {doc['bd_mass_kg']:.1f}, ED {doc['ed_mass_kg']:.1f}")


def _write(label, doc):
    d = OUT / label
    d.mkdir(parents=True, exist_ok=True)
    (d / "result.json").write_text(json.dumps(doc, indent=1, default=float) + "\n")


def pct(a, b):
    return 100.0 * (a / b - 1.0)


def cmd_report(_a):
    docs = {k: json.loads((OUT / k / "result.json").read_text()) for k in YAMLS if (OUT / k / "result.json").exists()}
    ok = {k: d for k, d in docs.items() if "shell_mass_assembled_kg" in d}
    lines = ["# IEA-3.4 T10a: shell mass of the three TE_reinforcement readings (chord-scaled gmsh N20, AR 1, skin mid)", ""]
    for k, d in docs.items():
        lines.append(f"- {k}: `{d['yaml']}`; mesh: {d['mesh']}")
    first = next(iter(ok.values()))
    lines += [
        "",
        (f"BeamDyn deck mass {first['bd_mass_kg']:.1f} kg (M11 over the {first['bd_axis_length_m']:.3f} m axis); ElastoDyn blade file {first['ed_mass_kg']:.1f} kg "
         f"({pct(first['ed_mass_kg'], first['bd_mass_kg']):+.2f} % vs deck)."),
        "",
        "| reading | shell mass [kg] (assembled M) | sum rho t A | vs deck [%] | vs ED [%] | skin [kg] | webs [kg] |",
        "|---|---|---|---|---|---|---|",
    ]
    for k, d in ok.items():
        m = d["shell_mass_assembled_kg"]
        lines.append(f"| {k} | {m:.1f} | {d['shell_mass_sum_rho_t_A_kg']:.1f} | {pct(m, d['bd_mass_kg']):+.2f} | {pct(m, d['ed_mass_kg']):+.2f} | {d['skin_kg']:.1f} | {d['webs_kg']:.1f} |")
    lines += ["", "Mass per length by span band [kg/m], shell / deck / ED and shell-vs-deck [%]:", ""]
    hdr = "| eta band | deck | ED | " + " | ".join(f"{k} | {k} vs deck %" for k in ok) + " |"
    lines += [hdr, "|" + "---|" * (3 + 2 * len(ok))]
    for i, (a_, b_, _m, pl_bd) in enumerate(first["bd_bands"]):
        row = f"| {a_:.2f}-{b_:.2f} | {pl_bd:.2f} | {first['ed_bands'][i][3]:.2f} |"
        for d in ok.values():
            pl = d["shell_bands"][i][3]
            row += f" {pl:.2f} | {pct(pl, pl_bd):+.1f} |"
        lines.append(row)
    lines += ["", "Skin mass by source layer [kg] (top 14 of the official reading, then the same layers in the others):", ""]
    names = list(first["layer_mass_kg"])[:14] if "official" not in ok else list(ok["official"]["layer_mass_kg"])[:14]
    lines += ["| layer | " + " | ".join(ok) + " |", "|" + "---|" * (1 + len(ok))]
    for n in names:
        lines.append(f"| {n} | " + " | ".join(f"{d['layer_mass_kg'].get(n, 0.0):.1f}" for d in ok.values()) + " |")
    lines += ["", "TE_reinforcement arc extent as meshed (nd_arc intervals of the elements carrying the layer; topology start/end; physical arc width in m):", ""]
    for k, d in ok.items():
        for name, e in d["te_layers"].items():
            for r in e["at"]:
                iv = ", ".join(f"[{lo:.3f}, {hi:.3f}]" for lo, hi in r["meshed_nd_intervals"]) or "none"
                lines.append(f"- {k} {name} eta {r['eta']:.2f}: meshed {iv} (arc {r['meshed_arc_m']:.2f} m of P {r['perimeter_m']:.2f} m); topology start {r['topology_start']:.4f} end {r['topology_end']:.4f}")
    lines += ["", "Fillers that end at the TE anchors (topology start/end; start > end wraps through the TE in the laminate lookup):", ""]
    for k, d in ok.items():
        for f in d["fillers"]:
            lines.append(f"- {k} eta {f['eta']:.2f}: TE_PS_filler {f['TE_PS_filler'][0]:.4f}->{f['TE_PS_filler'][1]:.4f}, TE_SS_filler {f['TE_SS_filler'][0]:.4f}->{f['TE_SS_filler'][1]:.4f}")
    for k, d in docs.items():
        if k not in ok:
            lines.append(f"\n{k}: {d['mesh']}")
    (OUT / "table.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("convention").set_defaults(fn=cmd_convention)
    sub.add_parser("derive").set_defaults(fn=cmd_derive)
    m = sub.add_parser("measure")
    m.add_argument("--label", choices=list(YAMLS), required=True)
    m.set_defaults(fn=cmd_measure)
    sub.add_parser("report").set_defaults(fn=cmd_report)
    a = ap.parse_args(argv)
    os.environ.setdefault("V2_BLADE_CHORD_DIVISIONS", str(N_CHORD))
    a.fn(a)


if __name__ == "__main__":
    main()
