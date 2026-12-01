"""T16 (odd/tasks/l3-cross-model-multiblade.md, S13 b): where does the shell-vs-CalculiX S-2 gap of IEA-3.4 (LC1 +1.77, LC3 +1.52, LC4 +1.30, LC2 +0.52 %) come from?

    scripts/aeroenv.sh python tools/l3xm_t16_ccx_gap.py [--blade iea34 --chord-divisions 20] --out-dir logs/l3xm/iea34/t16/ccx_gap

Three checks on the stored fields (``$SCRATCH/tmp/l3xm/<blade>/N<N>/{shell,ccx}_static_*fields.npz``, node order of ``l3xm_t3_common.build_mesh``), no new solve:

1. **Input identity** (``deck_vs_mesh``): the CalculiX deck of ``l3xm_t3_common.deck_prefix`` is rewritten from the current mesh and properties into a temporary directory (outside the
   repository) and read back: every element's corner nodes and element set, every set's ply count, thicknesses and the engineering constants of every ply material are compared with
   the shell's laminate (``Laminate.plies``: thickness, E1, E2, G12, nu12 of each ply).  The raw cache arrays of two mesh cache keys can be compared with ``raw_identity``.
2. **Where the tip gap accumulates** (``tip_gap_by_band``): the rigid section rotation of every ring (``station_rigid_rotation``) of both fields; a rotation increment d(theta) at z adds
   d(theta) (z_tip - z) to a clamped beam's tip deflection, so the difference of the increments per span band, weighted that way, attributes the (bending part of the) tip gap to
   bands; the remainder against the ring-tip difference is the part rotations do not carry (shear and section deformation).
3. **Thickness against size** (``thickness_stats``): per span band the laminate thickness, the element edge length and their ratio, the local section depth (flap extent of the ring).
Writes ``<out-dir>/result.json`` and ``table.md``.  Nothing runs at import.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import tempfile
import time
from pathlib import Path

import l3xm_blade as B
import numpy as np

BANDS = (0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)  #: span band edges (fractions of the blade length)
AXIS = {"LC1": 0, "LC2": 0, "LC3": 1, "LC4": 0}  #: rotation component that bends the case (flap: about x; edge: about y)


# ------------------------------------------------------------------------------------------------ pure functions
def tip_gap_by_band(z, th_a, th_b, edges=BANDS, length=None):
    """Attribution of ``tip_a - tip_b`` (bending part) to span bands.

    ``z`` ascending ring positions (the first one is the clamp or next to it), ``th_a`` / ``th_b`` the section rotation (the same sign convention, positive towards the tip
    deflection) of the two fields.  An increment ``d theta`` between rings ``i`` and ``i + 1`` contributes ``d theta (z_tip - z_mid)``; the clamp (theta = 0 at z = 0) is
    the first node.  Returns per band the contribution ``bend_m`` of a - b and the band's share, plus ``total_bend_m``."""
    z = np.concatenate([[0.0], np.asarray(z, float)])
    d = np.diff(np.concatenate([[0.0], np.asarray(th_a, float)]) - np.concatenate([[0.0], np.asarray(th_b, float)]))
    z_tip = z[-1] if length is None else float(length)
    mid = 0.5 * (z[1:] + z[:-1])
    contrib = d * (z_tip - mid)
    out = []
    for k, (lo, hi) in enumerate(zip(edges[:-1], edges[1:], strict=True)):
        lo_m, hi_m = lo * z_tip, hi * z_tip
        m = (mid >= lo_m) & ((mid < hi_m) if k < len(edges) - 2 else (mid <= hi_m))
        out.append({"band": [lo, hi], "bend_m": float(contrib[m].sum())})
    total = float(contrib.sum())
    for r in out:
        r["share"] = None if total == 0.0 else r["bend_m"] / total
    return {"bands": out, "total_bend_m": total}


def parse_deck(inp_text, msh_text):
    """``(elements, set_of, plies, materials)`` of a CalculiX deck written by ``write_ccx_mesh`` (quadratic): the model data (``blade.inp``: sections and materials) and the mesh file
    (``blade.msh``: the ``*ELEMENT, TYPE=.., ELSET=ESEC<k>`` blocks).
    ``elements[eid] = corner node labels`` (the first four of an S8R, the first three of an S6), ``set_of[eid] = element set name``, ``plies[elset] = [(thickness, material)...]``
    from the ``*SHELL SECTION, ELSET=.., COMPOSITE`` cards, ``materials[name] = (E1, E2, E3, nu12, nu13, nu23, G12, G13, G23)`` of the engineering-constants cards."""
    elements, set_of, plies, mats = {}, {}, {}, {}
    cur = None
    for ln in msh_text.splitlines():
        if ln.startswith("*ELEMENT"):
            typ = re.search(r"TYPE=([A-Z0-9]+)", ln).group(1)
            cur = (re.search(r"ELSET=([A-Za-z0-9_]+)", ln).group(1), 4 if typ == "S8R" else 3)
        elif ln.startswith("*"):
            cur = None
        elif cur is not None and ln.strip():
            v = [int(x) for x in ln.split(",") if x.strip()]
            elements[v[0]] = tuple(v[1:1 + cur[1]])
            set_of[v[0]] = cur[0]
    lines = inp_text.splitlines()
    i = 0
    while i < len(lines):
        ln = lines[i]
        if ln.startswith("*SHELL SECTION") and "COMPOSITE" in ln:
            name = re.search(r"ELSET=([A-Za-z0-9_]+)", ln).group(1)
            i += 1
            rows = []
            while i < len(lines) and not lines[i].startswith("*") and lines[i].strip():
                p = [x.strip() for x in lines[i].split(",")]
                rows.append((float(p[0]), p[2]))
                i += 1
            plies[name] = rows
            continue
        if ln.startswith("*MATERIAL"):
            name = re.search(r"NAME=([A-Za-z0-9_]+)", ln).group(1)
            j = i + 1
            while j < len(lines) and not lines[j].startswith("*MATERIAL"):
                if lines[j].startswith("*ELASTIC") and "ENGINEERING" in lines[j]:
                    mats[name] = tuple(float(x) for x in (lines[j + 1] + "," + lines[j + 2]).split(",") if x.strip())
                    break
                j += 1
        i += 1
    return elements, set_of, plies, mats


def compare_plies(deck_plies, deck_mats, laminate_plies, rtol=1e-5):
    """Differences between a deck section (``[(thickness, material name)]``) and the shell laminate (``Laminate.plies``): ply count, thickness, E1, E2, G12 and nu12 per ply.
    Returns a list of strings (empty = equal to ``rtol``)."""
    bad = []
    if len(deck_plies) != len(laminate_plies):
        return [f"ply count {len(deck_plies)} != {len(laminate_plies)}"]
    for k, ((t, mname), p) in enumerate(zip(deck_plies, laminate_plies, strict=True)):
        m = p["material"]
        e1, e2, _e3, nu12, _nu13, _nu23, g12, _g13, _g23 = deck_mats[mname]
        for what, a, b in (("t", t, p["thickness"]), ("E1", e1, m["e1"]), ("E2", e2, m["e2"]), ("G12", g12, m["g12"]), ("nu12", nu12, m["nu12"])):
            if abs(a - b) > rtol * max(abs(b), 1e-30):
                bad.append(f"ply {k} {what}: deck {a:.6g} shell {b:.6g}")
    return bad


# ------------------------------------------------------------------------------------------------ mesh side
def raw_identity(path_a, path_b):
    """``{array: max |a - b| (0.0 = identical; None = shapes differ)}`` of two ``v2blade-*.npz`` cache files (numeric arrays; the ``tables_json`` bytes by equality)."""
    a, b = np.load(path_a, allow_pickle=True), np.load(path_b, allow_pickle=True)
    out = {}
    for k in sorted(set(a.files) | set(b.files)):
        if k not in a.files or k not in b.files or a[k].shape != b[k].shape:
            out[k] = None
        elif a[k].dtype.kind in "fiu":
            out[k] = float(np.max(np.abs(a[k].astype(float) - b[k].astype(float)))) if a[k].size else 0.0
        else:
            out[k] = 0.0 if bool(np.all(a[k] == b[k])) else None
    return out


def element_set_names(mesh):
    """``{element id: 'SEC<k>'}`` of the laminate sets of ``mesh``."""
    out = {}
    for name, es in mesh.element_sets.items():
        if name.startswith("SEC"):
            for e in es.elements:
                out[e.id] = name
    return out


def deck_vs_mesh(mesh, props):
    """Rewrite the deck of the current mesh into a temporary directory and compare it with the mesh and the shell laminates (module docstring, check 1): returns the counts of
    differences (corner nodes, element sets, plies per section; the first few ply differences are listed)."""
    import l3xm_t3_common as C

    idx = mesh.node_id_to_index
    with tempfile.TemporaryDirectory(prefix="t16_deck_", dir=os.environ.get("TMPDIR")) as tmp:
        deck = Path(tmp) / "blade.inp"
        text = C.deck_prefix(mesh, props, deck)
        labels = C.check_labels(mesh, deck.with_suffix(".msh"))
        elements, set_of, plies, mats = parse_deck(text, deck.with_suffix(".msh").read_text())
    e2s = element_set_names(mesh)
    bad_nodes = bad_sets = 0
    seen, bad_ply = set(), []
    for k, e in enumerate(mesh.elements, start=1):
        corners = tuple(idx[n] + 1 for n in e.node_ids)
        bad_nodes += tuple(elements[k]) != corners
        want = "E" + e2s[e.id]
        if set_of.get(k) != want:
            bad_sets += 1
            continue
        if want not in seen:
            seen.add(want)
            diff = compare_plies(plies[want], mats, list(props[e2s[e.id]].plies))
            if diff:
                bad_ply.append({want: diff})
    return {"node labels checked against the mesh": labels, "deck elements": len(elements), "deck sections": len(plies), "deck materials": len(mats),
            "elements whose corner nodes differ": int(bad_nodes), "elements whose element set differs": int(bad_sets), "sections compared": len(seen),
            "sections with a ply difference": len(bad_ply), "first ply differences": bad_ply[:5]}


def thickness_stats(mesh, props, edges=BANDS):
    """Per span band (fractions of the blade length): median / max laminate thickness [m], median element edge length sqrt(area) [m], median and max thickness / edge."""
    x = np.asarray(mesh.coords_array, float)
    idx = mesh.node_id_to_index
    e2s = element_set_names(mesh)
    zc, t, ell = [], [], []
    for e in mesh.elements:
        p = x[[idx[n] for n in e.node_ids]]
        area = 0.5 * np.linalg.norm(np.cross(p[2] - p[0], p[1] - p[0])) + (0.5 * np.linalg.norm(np.cross(p[3] - p[0], p[2] - p[0])) if len(p) == 4 else 0.0)
        zc.append(p[:, 2].mean())
        t.append(float(props[e2s[e.id]].total_thickness))
        ell.append(np.sqrt(area))
    zc, t, ell = np.asarray(zc), np.asarray(t), np.asarray(ell)
    length = float(x[:, 2].max())
    out = []
    for k, (lo, hi) in enumerate(zip(edges[:-1], edges[1:], strict=True)):
        m = (zc >= lo * length) & ((zc < hi * length) if k < len(edges) - 2 else (zc <= hi * length))
        r = t[m] / ell[m]
        out.append({"band": [lo, hi], "n": int(m.sum()), "t_median_m": float(np.median(t[m])), "t_max_m": float(t[m].max()), "edge_median_m": float(np.median(ell[m])),
                    "t_over_edge_median": float(np.median(r)), "t_over_edge_max": float(r.max())})
    return out


def ring_rotations(mesh, u3):
    """``(z, rot)``: mean z and the rigid-fit rotation vector of every ring of ``ring_ids_for_v2_mesh`` for the (n, 3) translation field ``u3``."""
    from aeroelast.postprocess.sectional import station_rigid_rotation
    from tests.support.v2_sectional import ring_ids_for_v2_mesh

    ring = ring_ids_for_v2_mesh(mesh)
    x = np.asarray(mesh.coords_array, float)
    nodes = [np.nonzero(ring == r)[0] for r in range(int(ring.max()) + 1)]
    return np.array([x[n, 2].mean() for n in nodes]), np.array([station_rigid_rotation(x, n, u3) for n in nodes])


# ------------------------------------------------------------------------------------------------ report
def table_md(res):
    L = []
    w = L.append
    w(f"# T16 (S13 b) {res['blade']} N{res['chord_divisions']}: shell vs CalculiX S-2")
    w("")
    w(f"mesh: {res['mesh']}")
    w("")
    w("## tip gap (shell - CCX, ring tip, dominant component) attributed to span bands through the rigid rotation increments, metres")
    w("")
    hdr = "| LC | tip shell | tip CCX | gap m | gap % | bending (sum) | not bending |"
    w(hdr)
    w("|---|---|---|---|---|---|---|")
    for lc, r in res["tip_gap"].items():
        w(f"| {lc} | {r['tip_shell']:.4f} | {r['tip_ccx']:.4f} | {r['gap_m']:+.4f} | {r['gap_pct']:+.2f} | {r['total_bend_m']:+.4f} | {r['gap_m'] - r['total_bend_m']:+.4f} |")
    w("")
    w("share of the bending part by span band (z/L edges " + ", ".join(f"{e:g}" for e in BANDS) + ")")
    w("")
    w("| LC | " + " | ".join(f"{b['band'][0]:g}-{b['band'][1]:g}" for b in next(iter(res["tip_gap"].values()))["bands"]) + " |")
    w("|---|" + "---|" * len(next(iter(res["tip_gap"].values()))["bands"]))
    for lc, r in res["tip_gap"].items():
        w(f"| {lc} | " + " | ".join("-" if b["share"] is None else f"{100 * b['share']:.0f} %" for b in r["bands"]) + " |")
    w("")
    w("## laminate thickness against element size, per span band")
    w("")
    w("| band | n | t median mm | t max mm | edge median mm | t/edge median | t/edge max |")
    w("|---|---|---|---|---|---|---|")
    for r in res["thickness"]:
        w(f"| {r['band'][0]:g}-{r['band'][1]:g} | {r['n']} | {1e3 * r['t_median_m']:.1f} | {1e3 * r['t_max_m']:.1f} | {1e3 * r['edge_median_m']:.0f} | {r['t_over_edge_median']:.4f} | {r['t_over_edge_max']:.3f} |")
    w("")
    w("## input identity")
    w("")
    for k, v in res["identity"].items():
        w(f"- {k}: {v}")
    return "\n".join(L) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--raw-compare", nargs=2, metavar=("CACHE_A", "CACHE_B"), help="two v2blade-*.npz cache files to compare (e.g. the two IEA-3.4 N20 keys)")
    a = ap.parse_args(argv)
    run = B.Run.from_args(a)
    t0 = time.time()
    import l3xm_t3_common as C

    mesh, props, ident = C.build_mesh(run)
    print(ident, flush=True)
    scratch = Path(os.environ["SCRATCH"]) / "tmp" / "l3xm" / run.blade.key / f"N{run.n}"
    shell = np.load(scratch / "shell_static_fields.npz")
    ccx = np.load(scratch / "ccx_static_LC1_LC2_LC3_LC4_fields.npz")
    stored = json.loads((run.dir("s2_shell") / "result.json").read_text())
    ccx_doc = json.loads((run.dir("ccx") / run.blade.key / f"N{run.n}" / "s2_ccx" / "result.json").read_text())
    identity = {"shell s2 mesh == ccx s2 mesh == current": bool(stored["mesh"] == ident == ccx_doc["mesh"]), "mesh": ident}
    if a.raw_compare:
        identity["raw cache arrays max abs difference (A vs B)"] = raw_identity(*a.raw_compare)
    identity["deck rewritten from the current mesh and compared"] = deck_vs_mesh(mesh, props)
    gap = {}
    for lc in B.LCS:
        k = B.S2_CASES[lc]["comp"]
        zr, rs = ring_rotations(mesh, shell[lc])
        _, rc = ring_rotations(mesh, ccx[lc])
        ax = AXIS[lc]
        sign = np.sign(rs[-1, ax]) or 1.0
        att = tip_gap_by_band(zr, sign * rs[:, ax], sign * rc[:, ax])
        tip_s, tip_c = stored["cases"][lc]["test"]["ring"][k], ccx_doc["tip"][lc]["ring"][k]
        att.update({"tip_shell": tip_s, "tip_ccx": tip_c, "gap_m": abs(tip_s) - abs(tip_c), "gap_pct": 100.0 * (abs(tip_s) / abs(tip_c) - 1.0), "rot_component": ax})
        gap[lc] = att
    res = {"blade": run.blade.key, "chord_divisions": run.n, "mesh": ident, "jobid": os.environ.get("SLURM_JOB_ID"), "identity": identity, "tip_gap": gap,
           "thickness": thickness_stats(mesh, props), "elapsed_s": time.time() - t0}
    out = Path(a.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "result.json").write_text(json.dumps(res, indent=1) + "\n")
    (out / "table.md").write_text(table_md(res))
    print((out / "table.md").read_text())


if __name__ == "__main__":
    main()
