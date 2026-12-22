"""L5 two-way T100, T-a: the shear centre of the shell on a straight, untwisted prism of one blade section, through the mesher's own functions (README sections 2 - 5).

    scripts/aeroenv.sh env PYTHONPATH=$PWD V2_BLADE_CACHE_DIR=$SCRATCH/l5_twoway/t100/cache python -u tools/l5tw_t100_prism.py arrays --eta 0.5 --n 20 --out <npz>
    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t100_prism.py sweep --arrays <npz> --eta 0.5 --inset P|Q --variant free|rigid|web --out <json>
    scripts/aeroenv.sh python tools/l5tw_t100_prism.py verify --out <json>

Pure parts (tested): ``expected_membrane``, ``web_cavity``, ``scale_web_layups``, ``eps_P``, ``decide_D1``.  Existing code imported, never edited: ``GmshBladeMesh._arrays`` /
``mesh_from_arrays`` / ``inset`` (production), ``tests.support.v2_blade.mesh_from_raw`` / ``_inset`` (the test-support builder of the T14 / T98 ``A_t14`` shell),
``tools/production_rings.mesh_rings``, ``l5tw_t98_core`` (rigid in-plane rings, exact elimination, factored solver), ``l5tw_t100_core`` (this unit).
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
TOOLS = Path(__file__).resolve().parent
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
SCRATCH = Path(os.environ.get("SCRATCH", ""))
T100 = REPO / "logs/l5_twoway/t100"
WORK = SCRATCH / "l5_twoway/t100"
SRC_YAML = REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"
ETA_LENGTH = {0.5: 42.0, 0.4: 47.0, 0.6: 37.0}  # 10 chords of the section (4.154 m, 4.700 m, about 3.7 m)
LEVER_FRACTIONS = (0.5, 0.65, 0.8, 1.0)  # loaded rings of the lever sweep (fractions of the length); the twist is read in LEVER_WINDOW
LEVER_WINDOW = (0.30, 0.45)
C_POSITIONS = (-0.30, -0.20, -0.12, -0.06, 0.0, 0.06, 0.12)
H_POSITIONS = (-0.15, -0.10, -0.05, 0.0, 0.05, 0.10)
SOLID = {  # T99 (b3_secfem, variant Y, bonded TE), RESULT.md section 3: c_sc, h_sc [m], GJ [N m^2]
    0.5: {"c_sc": -0.0709, "h_sc": -0.0365, "GJ": 2.151e8},
    0.4: {"c_sc": -0.0803, "h_sc": -0.0424, "GJ": 3.569e8},
    0.6: {"c_sc": -0.0816, "h_sc": -0.0413, "GJ": 1.232e8},
}
H_SIGN = -1.0  # T79 / T99's h axis is the OPPOSITE of the mesher's +y (suction) axis: the elastic centre is ec_h = -0.0062 m there (T99 G-F) and +0.0055 m in the mesher frame (addendum 2)
BLADE_ETA_LENGTH = 117.0  # the reference-axis length used to turn d chord / d eta into m / m (the axis is 117.0 m in z)
EPS_S = 0.0048
EPS_VER_MAX = 0.01


# ---------------------------------------------------------------------------------------------------------------
# pure parts
# ---------------------------------------------------------------------------------------------------------------
def expected_membrane(layup, materials) -> dict:
    """``A11, A22, A66`` of a laminate of 0 degree plies from the yaml constants: ``sum t E1 / (1 - nu12 nu21)``, ``sum t E2 / (1 - nu12 nu21)``, ``sum t G12`` (``nu21 = nu12 E2 / E1``).

    ``materials[name]`` = ``{E, nu, G}`` as in the mesher tables (``E`` scalar or ``[E1, E2, E3]``, ``G`` None, scalar or ``[G12, G13, G23]``); an isotropic material has ``G = E / (2 (1 + nu))``.
    """
    a11 = a22 = a66 = 0.0
    for name, t, angle in layup:
        if abs(float(angle)) > 1e-12:
            raise ValueError("expected_membrane is the 0 deg closed form")
        m = materials[name]
        E = np.atleast_1d(np.asarray(m["E"], float))
        nu = np.atleast_1d(np.asarray(m["nu"], float))
        G = m.get("G")
        e1, e2, nu12 = float(E[0]), float(E[1 if len(E) > 1 else 0]), float(nu[0])
        g12 = float(np.atleast_1d(np.asarray(G, float))[0]) if G is not None else e1 / (2.0 * (1.0 + nu12))
        nu21 = nu12 * e2 / e1
        den = 1.0 - nu12 * nu21
        a11 += t * e1 / den
        a22 += t * e2 / den
        a66 += t * g12
    return {"A11": a11, "A22": a22, "A66": a66}


def web_cavity(P0, P1, half0: float, half1: float, n0, n1) -> dict:
    """The web between two caps: OML feet ``P0``, ``P1``, half cap thicknesses ``half0``, ``half1`` (the mid-plane offsets of the nodes) and the inward unit normals ``n0``, ``n1`` (the inset
    direction).  ``h_mid`` = distance of the mid-surface end nodes (the shell web), ``h_cavity`` = the OML distance minus the two FULL cap thicknesses projected on the web
    (``2 half |n . u|``) = the height a solid web occupies, ``ratio = h_cavity / h_mid``."""
    P0, P1, n0, n1 = (np.asarray(v, float) for v in (P0, P1, n0, n1))
    h_oml = float(np.linalg.norm(P1 - P0))
    u = (P1 - P0) / h_oml
    h_mid = float(np.linalg.norm((P1 + half1 * n1) - (P0 + half0 * n0)))
    h_cav = h_oml - 2.0 * half0 * abs(float(n0 @ u)) - 2.0 * half1 * abs(float(n1 @ u))
    return {"h_oml": h_oml, "h_mid": h_mid, "h_cavity": h_cav, "ratio": h_cav / h_mid}


def scale_web_layups(tables: dict, layup_surface: dict, factors: dict) -> dict:
    """A copy of the mesher tables whose layups used only by webs have every ply thickness multiplied by the mean factor of their webs; ``ValueError`` for a layup shared by the skin and a web."""
    out = copy.deepcopy(tables)
    for i, surfaces in layup_surface.items():
        webs = [s for s in surfaces if s != "skin"]
        if not webs:
            continue
        if "skin" in surfaces:
            raise ValueError(f"layup {i} is used by the skin and a web ({sorted(surfaces)}): no unambiguous web scaling")
        f = float(np.mean([factors[w] for w in webs]))
        for ply in out["layups"][i]:
            ply[1] = ply[1] * f
    return out


def eps_P(eps_ver: float, c_n14: float, c_n20: float, read_values, eps_S: float = EPS_S) -> float:
    """README section 5: ``eps_ver + |c_P(N20) - c_P(N14)| + (max - min of the reads) + eps_S``."""
    r = np.asarray(read_values, float)
    return float(eps_ver + abs(c_n20 - c_n14) + (r.max() - r.min()) + eps_S)


def decide_D1(c_P: float, c_S: float, eps_P: float, variants: dict) -> dict:
    """D1: ``|c_P - c_S| <= eps_P`` -> H1 excluded; else SECTION MODEL (H1) with the variants that bring ``c`` back inside ``eps_P`` as the sub-cause (possibly none)."""
    delta = c_P - c_S
    if abs(delta) <= eps_P:
        return {"class": "H1 EXCLUDED", "delta": delta, "sub_cause": []}
    return {"class": "SECTION MODEL (H1)", "delta": delta, "sub_cause": sorted(k for k, v in variants.items() if abs(v - c_S) <= eps_P)}


# ---------------------------------------------------------------------------------------------------------------
# helpers on the mesher arrays
# ---------------------------------------------------------------------------------------------------------------
def load_arrays(path: Path) -> dict:
    z = np.load(path, allow_pickle=False)
    return {k: z[k] for k in z.files}


SOURCE_VARIANTS = ("taper", "taper2", "twist", "both")  # chord + rthick | chord + rthick + offset proportional to the chord | the blade's twist rate | taper2 + twist


def derived_source(eta0: float, taper=False) -> tuple[dict, Path]:
    """The constant-section source of ``eta0`` (written to ``$SCRATCH/l5_twoway/t100/prism_eta<NNN>[_<variant>].yaml``).

    ``taper`` (False, True = ``"taper"``, or one of ``SOURCE_VARIANTS``): ``taper`` = chord and rthick vary linearly with the blade's own slopes at ``eta0``; ``taper2`` = the same with the section
    offset proportional to the chord (the reference axis stays at the blade's fraction of the chord); ``twist`` = the blade's twist rate only; ``both`` = ``taper2`` and ``twist``.
    """
    import yaml
    from scipy.interpolate import PchipInterpolator

    import l5tw_t100_core as C100

    variant = "taper" if taper is True else (None if taper is False else taper)
    src = yaml.load(SRC_YAML.read_bytes(), Loader=yaml.Loader)
    kw = {}
    if variant is not None:
        os_ = src["components"]["blade"]["outer_shape"]
        d = {k: float(PchipInterpolator(os_[k]["grid"], os_[k]["values"]).derivative()(eta0)) / BLADE_ETA_LENGTH for k in ("chord", "rthick", "twist")}
        v = {k: float(PchipInterpolator(os_[k]["grid"], os_[k]["values"])(eta0)) for k in ("chord", "section_offset_y")}
        if variant in ("taper", "taper2", "both"):
            kw.update(chord_slope=d["chord"], rthick_slope=d["rthick"])
        if variant in ("taper2", "both"):
            kw["offset_slope"] = v["section_offset_y"] / v["chord"] * d["chord"]
        if variant in ("twist", "both"):
            kw["twist_slope"] = d["twist"]
    out = C100.constant_section_source(src, eta0, ETA_LENGTH[eta0], **kw)
    WORK.mkdir(parents=True, exist_ok=True)
    path = WORK / f"prism_eta{int(round(eta0 * 100)):03d}{'' if variant is None else '_' + variant}.yaml"
    path.write_text(yaml.safe_dump(out, sort_keys=False))
    return out, path


def web_geometry(arrays: dict, inset_fn) -> dict:
    """Per web: mean (over the rows away from the ends) of the OML foot distance, the shell web height (mid-surface feet), the cavity height and their ratio, from the mesher arrays
    and the inset of the builder (``inset_fn(arrays)`` -> mid-surface coordinates).  Feet = web-element nodes shared with skin elements, paired by row (the chart ``eta``)."""
    nodes = np.asarray(arrays["nodes"], float)
    mid = inset_fn(arrays)
    surfaces = [str(s) for s in arrays["surfaces"]]
    els, par = np.asarray(arrays["elements"]), np.asarray(arrays["params"])
    skin_nodes = {int(i) for k, e in enumerate(els) if surfaces[k] == "skin" for i in e[e >= 0]}
    out = {}
    for web in sorted({s for s in surfaces if s not in ("skin", "tip_cap")}):
        feet = {0.0: {}, 1.0: {}}
        for k in np.flatnonzero(np.array(surfaces) == web):
            for j, i in enumerate(els[k][els[k] >= 0]):
                q = float(par[k, j, 1])
                if q in feet and int(i) in skin_nodes:
                    feet[q][int(i)] = float(par[k, j, 0])
        rows = []
        for i0, e0 in feet[0.0].items():
            if not 0.15 < e0 < 0.85:
                continue
            i1 = min(feet[1.0], key=lambda j: abs(feet[1.0][j] - e0))
            if abs(feet[1.0][i1] - e0) > 1e-9:
                continue
            d0, d1 = mid[i0] - nodes[i0], mid[i1] - nodes[i1]
            h0, h1 = float(np.linalg.norm(d0)), float(np.linalg.norm(d1))
            if h0 < 1e-12 or h1 < 1e-12:
                continue
            rows.append(web_cavity(nodes[i0], nodes[i1], h0, h1, d0 / h0, d1 / h1))
        if rows:
            out[web] = {"n_rows": len(rows), **{k: float(np.mean([r[k] for r in rows])) for k in ("h_oml", "h_mid", "h_cavity", "ratio")}, "ratio_min": float(np.min([r["ratio"] for r in rows])),
                        "ratio_max": float(np.max([r["ratio"] for r in rows]))}
    return out


def layup_surfaces(arrays: dict) -> dict:
    """``{layup index: set of surface names}`` of the mesher arrays."""
    out: dict = {}
    for lid, s in zip(np.asarray(arrays["layup_id"]), arrays["surfaces"], strict=True):
        out.setdefault(int(lid), set()).add(str(s))
    return out


def laminate_audit(arrays: dict, props: dict) -> list[dict]:
    """Per layup: the shell's ``Laminate.a_matrix`` A11, A22, A66 against :func:`expected_membrane` of the yaml materials (all plies 0 deg; an isotropic dict property: ``t E / (1 - nu^2)``)."""
    tables = json.loads(bytes(arrays["tables_json"]).decode())
    rows = []
    for i, layup in enumerate(tables["layups"]):
        p = props.get(f"SEC{i}")
        if p is None:
            continue
        exp = expected_membrane(layup, tables["materials"])
        if isinstance(p, dict):
            t, e, nu = float(p["thickness"]), float(p["e"]), float(p["nu"])
            got = {"A11": t * e / (1 - nu * nu), "A22": t * e / (1 - nu * nu), "A66": t * e / (2 * (1 + nu))}
        else:
            a = np.asarray(p.a_matrix(), float).reshape(3, 3)
            got = {"A11": float(a[0, 0]), "A22": float(a[1, 1]), "A66": float(a[2, 2])}
        rows.append({"layup": i, "t_total": float(sum(pl[1] for pl in layup)), "materials": sorted({pl[0] for pl in layup}), **{f"{k}_shell": got[k] for k in got}, **{f"{k}_yaml": exp[k] for k in exp},
                     **{f"{k}_ratio": got[k] / exp[k] for k in exp}})
    return rows


def petsc_solver(asm):
    from l5tw_t98_core import FactoredSolver

    def make(KB, free):
        return FactoredSolver(asm, KB, free).solve

    return make


def check_preset() -> str:
    for p in [T100 / "README.md", *sorted(T100.glob("README_addendum*.md"))]:
        h = T100 / ("preset_sha256.txt" if p.name == "README.md" else f"addendum{p.stem.split('addendum')[-1]}_sha256.txt")
        if hashlib.sha256(p.read_bytes()).hexdigest() != h.read_text().split()[0]:
            print(f"{p.name} of T100 does not match its hash: refusing to run", file=sys.stderr)
            raise SystemExit(3)
    return hashlib.sha256((T100 / "README.md").read_bytes()).hexdigest()


# ---------------------------------------------------------------------------------------------------------------
# commands
# ---------------------------------------------------------------------------------------------------------------
def cmd_arrays(a) -> int:
    """The mesher arrays of the prism (production mesher call), the gate G-y of the derived source, and the gate G-ax."""
    sys.path.insert(0, str(REPO))
    check_preset()

    import l5tw_t100_core as C100
    from aeroelast.core.mesh.gmsh_blade import GmshBladeMesh
    from aeroelast.models.blade.numad.objects.blade import Blade

    t0 = time.time()
    src, path = derived_source(a.eta, taper=a.source_variant or False)
    doc: dict = {"eta": a.eta, "n": a.n, "source_variant": a.source_variant, "length": ETA_LENGTH[a.eta], "yaml": str(path), "yaml_sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "gates": {}}
    b0, b1 = Blade(), Blade()
    b0.read_yaml(str(SRC_YAML))
    b1.read_yaml(str(path))
    t0o, t1o = b0.windio2_topology, b1.windio2_topology
    s0, s1 = t0o.section(a.eta), t1o.section(0.5)
    nd = np.linspace(0.0, 1.0, 400)

    def outline(t, e):
        arc, pf = t._skin_interpolator(e)
        return pf(arc[0] + (1.0 - nd) * (arc[-1] - arc[0]))

    P0, P1 = outline(t0o, a.eta), outline(t1o, 0.5)
    doc["gates"]["G-y"] = {"outline_max_diff_m": float(np.abs((P0 - P0.mean(0))[:, :2] - (P1 - P1.mean(0))[:, :2]).max()),
                           "skin_cell_thickness_max_diff": float(max(abs(x.thickness_m - y.thickness_m) for x, y in zip(s0.skin_cells, s1.skin_cells, strict=True))),
                           "web_cell_thickness_max_diff": float(max(abs(x.thickness_m - y.thickness_m) for x, y in zip(s0.web_cells, s1.web_cells, strict=True))),
                           "nd_arc_max_diff": float(max(abs(x.nd_arc - y.nd_arc) for x, y in zip(s0.points, s1.points, strict=True))), "n_points": [len(s0.points), len(s1.points)]}
    twist = float(src["components"]["blade"]["outer_shape"]["twist"]["values"][0])
    ch = src["components"]["blade"]["outer_shape"]["chord"]["values"]
    chord = float(0.5 * (ch[0] + ch[1]))  # the chord at the middle of the prism (= the station's chord, tapered or not)
    off = float(src["components"]["blade"]["outer_shape"]["section_offset_y"]["values"][0])
    c_hat, h_hat = C100.axes_from_twist(twist)
    ref = C100.reference_xy(src)
    cc = (P1[:, :2] - ref) @ c_hat[:2]
    doc["gates"]["G-ax"] = {"c_min": float(cc.min()), "c_max": float(cc.max()), "c_min_expected": -off, "c_max_expected": chord - off, "twist_deg": twist, "chord": chord, "offset": off, "ref_xy": ref.tolist(),
                            "c_hat": c_hat.tolist(), "h_hat": h_hat.tolist()}
    gm = GmshBladeMesh(yaml_file=str(path), chord_divisions=float(a.n), span_aspect=1.0, tip_cap=False, skin_reference="mid")
    arrays = gm._arrays()
    doc["describe"] = gm.describe()
    doc["n_nodes_raw"], doc["n_elements"] = int(len(arrays["nodes"])), int(len(arrays["elements"]))
    doc["seconds_mesher"] = time.time() - t0
    a.out.parent.mkdir(parents=True, exist_ok=True)
    np.savez(a.out, **{k: (np.asarray(v) if not isinstance(v, np.ndarray) else v) for k, v in arrays.items()})
    a.out.with_suffix(".json").write_text(json.dumps(doc) + "\n")
    print(json.dumps({k: doc[k] for k in ("describe", "n_nodes_raw", "n_elements", "seconds_mesher")}), flush=True)
    print(json.dumps(doc["gates"]), flush=True)
    return 0


def cmd_sweep(a) -> int:
    sys.path.insert(0, str(REPO))
    preset = check_preset()
    import l5tw_t98_core as C98
    import l5tw_t100_core as C100
    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.core.mesh import gmsh_blade as GL
    from aeroelast.elements import ElementFamily
    from aeroelast.models.blade.model import build_rust_properties
    from production_rings import mesh_rings
    from tests.support import v2_blade as V2

    t0 = time.time()

    def stamp(msg):
        print(f"[{time.time() - t0:6.0f}s] {msg}", flush=True)

    src, _path = derived_source(a.eta, taper=a.source_variant or False)
    arrays = load_arrays(a.arrays)
    twist = float(src["components"]["blade"]["outer_shape"]["twist"]["values"][0])
    c_hat, h_hat = C100.axes_from_twist(twist)
    ref = C100.reference_xy(src)
    L = ETA_LENGTH[a.eta]
    gates: dict = {}
    # the two builders on the SAME arrays
    arr_q = dict(arrays)
    arr_q["key"] = "t100"
    xp, xq = GL.inset(arrays), V2._inset(arr_q)
    skin_ids = np.array(sorted({int(i) for k, e in enumerate(arrays["elements"]) if str(arrays["surfaces"][k]) == "skin" for i in e[e >= 0]}))
    web_only = np.setdiff1d(np.arange(len(xp)), skin_ids)
    gates["G-mesh"] = {"n_nodes": int(len(xp)), "n_web_only": int(len(web_only)), "skin_nodes_max_diff_PQ_m": float(np.abs(xp[skin_ids] - xq[skin_ids]).max()),
                       "web_only_diff_PQ_max_m": float(np.linalg.norm(xp[web_only] - xq[web_only], axis=1).max()), "web_only_diff_PQ_mean_m": float(np.linalg.norm(xp[web_only] - xq[web_only], axis=1).mean())}
    if a.inset == "P":
        mesh, props = GL.mesh_from_arrays(arrays, "mid", renumber="rcm")
    else:
        mesh, props = V2.mesh_from_raw(arr_q, "mid")
    tables = json.loads(bytes(arrays["tables_json"]).decode())
    wg = web_geometry(arrays, GL.inset)
    audit = laminate_audit(arrays, props)
    variant_info: dict = {}
    if a.variant == "web":
        factors = {w: v["ratio"] for w, v in wg.items()}
        scaled = scale_web_layups(tables, layup_surfaces(arrays), factors)
        props = build_rust_properties(GL.numad_data(scaled, [f"SEC{i}" for i in range(len(scaled["layups"]))]))
        variant_info = {"web_factors": factors}
    stamp(f"mesh {a.inset}: {mesh.node_count} nodes {mesh.elements_count} elements; variant {a.variant}")
    X = np.asarray(mesh.coords_array, float)
    asm = MeshAssembler(mesh, {"elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}})
    import scipy.sparse as sp

    r, c, v = asm._rust.assemble_k()
    K = sp.coo_matrix((np.asarray(v), (np.asarray(r), np.asarray(c))), shape=(asm.dofs_count, asm.dofs_count)).tocsr()
    rings = mesh_rings(mesh)
    def ids_of(name):
        return np.array(sorted(mesh.node_id_to_index[i] for i in mesh.get_node_set(name).node_ids))

    root_ids, tip_ids = ids_of("RootNodes"), ids_of("TipNodes")
    gates["G-rings"] = {"n_rings": len(rings), "ring_sizes_min_med_max": [int(min(map(len, rings))), int(np.median([len(g) for g in rings])), int(max(map(len, rings)))],
                        "root_ring_is_RootNodes": bool(np.array_equal(np.sort(rings[0]), root_ids)), "tip_ring_is_TipNodes": bool(np.array_equal(np.sort(rings[-1]), tip_ids)),
                        "z_span_min_max": [float(X[:, 2].min()), float(X[:, 2].max())]}
    skin_idx, all_web = ids_of("allOuterShellNods"), ids_of("allWebNods")
    web_idx = np.setdiff1d(all_web, skin_idx)
    cc = (X[:, :2] - ref) @ c_hat[:2]
    c_w = (float(cc[web_idx].min()), float(cc[web_idx].max()))
    skin_mask = np.zeros(len(X), bool)
    skin_mask[skin_idx] = True
    box_mask = (cc >= c_w[0] - 1e-6) & (cc <= c_w[1] + 1e-6)
    masks = {"all": np.ones(len(X), bool), "skin": skin_mask, "box": box_mask}
    gates["G-ax"] = {"c_min": float(cc.min()), "c_max": float(cc.max()), "web_c_range": c_w, "te_at_plus_c": bool(cc.max() > abs(cc.min()))}
    groups = None
    if a.variant == "rigid":
        gs = [g for g in rings[1:-1] if len(g) >= 8]
        groups, conflicts = C98.claim_nodes(gs)
        groups = [g for g in groups if len(g) >= 3]
        variant_info = {"n_rigid_groups": len(groups), "n_claim_conflicts": int(conflicts)}
    pr = {"X": X, "K": K, "rings": rings, "length": float(X[:, 2].max() - X[:, 2].min()), "asm": asm}
    lever_res = None
    if a.lever:
        n_ring = len(rings) - 1
        levels = [int(f * n_ring) for f in LEVER_FRACTIONS]
        lever_res = C100.lever_sweep_prism(pr, c_hat, h_hat, ref, C_POSITIONS, levels, window=LEVER_WINDOW, solver=petsc_solver(asm), masks=masks, inplane_rigid_groups=groups)
        res = {"c_sc": lever_res["e0"], "c_sc_mid": lever_res["levels"][-1]["p0"], "h_sc": float("nan"), "GJ_torque": lever_res["levels"][-1]["reads"]["all"]["GJ"], "GJ_from_sweep": float("nan"), "kappa": lever_res["kappa"],
               "bend_twist_c": float("nan"), "bend_twist_h": float("nan"), "reads": {k: {"c_sc": v["p0"], "h_sc": float("nan"), "GJ_torque": v["GJ"]} for k, v in lever_res["levels"][-1]["reads"].items()}}
        gates["G-lin"] = {"max_linearity": float(max(lv["max_residual"] / max(abs(lv["slope"]) * 0.7, 1e-300) for lv in lever_res["levels"]))}
    else:
        res = C100.sweep_prism(pr, c_hat, h_hat, ref, C_POSITIONS, H_POSITIONS, solver=petsc_solver(asm), masks=masks, inplane_rigid_groups=groups)
        gates["G-lin"] = {"max_linearity": float(max(res["reads"][k][f"linearity_{t}"] for k in res["reads"] for t in ("c", "h")))}
    doc = {"config": {"eta": a.eta, "inset": a.inset, "variant": a.variant, "source_variant": a.source_variant, "lever": bool(a.lever), "n": json.loads(a.arrays.with_suffix(".json").read_text())["n"], "preset_sha256": preset, "length": L, "twist_deg": twist, "ref_xy": ref.tolist(),
                      "c_hat": c_hat.tolist(), "h_hat": h_hat.tolist(), "aeroelast": sys.modules["aeroelast"].__file__, "arrays": str(a.arrays), "arrays_sha256": hashlib.sha256(a.arrays.read_bytes()).hexdigest()},
           "gates": gates, "result": res, "lever": lever_res, "variant_info": variant_info, "web_geometry": wg, "laminate_audit": audit, "solid": SOLID[a.eta], "timing": {"elapsed_s": time.time() - t0}}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc) + "\n")
    stamp(f"c_sc {res['c_sc']:+.4f} (mid {res['c_sc_mid']:+.4f}) h_sc {res['h_sc']:+.4f} GJ {res['GJ_torque']:.4e}; solid c {SOLID[a.eta]['c_sc']:+.4f}")
    return 0


def cmd_verify(a) -> int:
    """V1 / V2 / V2b: the procedure on the tube and the single-cell box with the same shell element (README section 3)."""
    sys.path.insert(0, str(REPO))
    sys.path.insert(0, str(TOOLS / "tests"))
    check_preset()
    import l5tw_t100_core as C100
    from test_l5tw_t97_shear_centre import ref_box_single

    t0 = time.time()
    out: dict = {}
    n = 40
    tube = C100.thin_wall_prism(np.array([[0.5 * np.cos(x), 0.5 * np.sin(x)] for x in 2 * np.pi * np.arange(n) / n]), [0.005] * n, 1, 10.0, 100, 70e9, 0.3)
    e1, e2 = np.array([1.0, 0, 0]), np.array([0.0, 1, 0])
    res = C100.sweep_prism(tube, e1, e2, np.zeros(2), [-0.2, -0.1, 0.0, 0.1, 0.2], [-0.2, -0.1, 0.0, 0.1, 0.2])
    gj = 2 * np.pi * 0.5**3 * 0.005 * tube["G"]
    out["V1_tube"] = {"c_sc": res["c_sc"], "h_sc": res["h_sc"], "GJ_torque": res["GJ_torque"], "GJ_sweep": res["GJ_from_sweep"], "GJ_ref_circle": gj, "kappa": res["kappa"], "bend_twist": [res["bend_twist_c"], res["bend_twist_h"]]}
    b, aa, tl, tr, tf = 1.0, 0.5, 0.008, 0.002, 0.004
    nb, na = 20, 10
    pts, thk = [], []
    for i in range(nb):
        pts.append([-b / 2 + b * i / nb, -aa / 2]), thk.append(tf)
    for i in range(na):
        pts.append([b / 2, -aa / 2 + aa * i / na]), thk.append(tr)
    for i in range(nb):
        pts.append([b / 2 - b * i / nb, aa / 2]), thk.append(tf)
    for i in range(na):
        pts.append([-b / 2, aa / 2 - aa * i / na]), thk.append(tl)
    box = C100.thin_wall_prism(np.array(pts), thk, 1, 10.0, 100, 70e9, 0.3)
    args = {"positions_c": [-0.3, -0.2, -0.1, 0.0, 0.1], "positions_h": [-0.1, -0.05, 0.0, 0.05, 0.1]}
    free = C100.sweep_prism(box, e1, e2, np.zeros(2), **args)
    rings = box["rings"]
    rigid = C100.sweep_prism(box, e1, e2, np.zeros(2), **args, inplane_rigid_groups=[rings[k] for k in range(1, len(rings) - 1)])
    ref = ref_box_single(b, aa, tl, tr, tf)
    am, s = b * aa, 2 * b / tf + aa / tr + aa / tl
    out["V2_box"] = {"ref_c_sc": ref, "free": {k: free[k] for k in ("c_sc", "h_sc", "GJ_torque", "kappa")}, "rigid": {k: rigid[k] for k in ("c_sc", "h_sc", "GJ_torque", "kappa")}, "GJ_bredt": 4 * am**2 * box["G"] / s}
    out["eps_ver"] = float(max(abs(out["V1_tube"]["c_sc"]), abs(out["V1_tube"]["h_sc"]), abs(rigid["c_sc"] - ref), abs(rigid["h_sc"])))
    out["accepted"] = bool(out["eps_ver"] <= EPS_VER_MAX)
    out["seconds"] = time.time() - t0
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(out) + "\n")
    print(json.dumps({"eps_ver": out["eps_ver"], "accepted": out["accepted"], "box_free": free["c_sc"], "box_rigid": rigid["c_sc"], "ref": ref}), flush=True)
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("arrays")
    s.add_argument("--eta", type=float, required=True)
    s.add_argument("--n", type=int, required=True)
    s.add_argument("--source-variant", choices=SOURCE_VARIANTS, default=None, help="taper / twist variants of the derived source (T-c')")
    s.add_argument("--out", type=Path, required=True)
    s.set_defaults(fn=cmd_arrays)
    s = sub.add_parser("sweep")
    s.add_argument("--arrays", type=Path, required=True)
    s.add_argument("--eta", type=float, required=True)
    s.add_argument("--inset", choices=("P", "Q"), default="P")
    s.add_argument("--variant", choices=("free", "rigid", "web"), default="free")
    s.add_argument("--source-variant", choices=SOURCE_VARIANTS, default=None, help="the arrays are those of this variant of the derived source")
    s.add_argument("--lever", action="store_true", help="the lever sweep (a rigid ring at several spans, fixed read window) instead of the tip sweep")
    s.add_argument("--out", type=Path, required=True)
    s.set_defaults(fn=cmd_sweep)
    s = sub.add_parser("verify")
    s.add_argument("--out", type=Path, required=True)
    s.set_defaults(fn=cmd_verify)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
