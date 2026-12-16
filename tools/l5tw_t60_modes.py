"""L5 two-way T60 (README Parts 2, 4, 5): linear buckling of our shell under the rated centrifugal pre-stress on one mesh, with the lobe of every mode, the K_G work per stress component, the
stack of the meshed TE panel against the windIO yaml, and (N20 only) the three origin estimates of the shear.

One job per mesh: ``chord_divisions`` N is the only field of the run's own ``case/solid.yaml`` that changes (written as ``logs/l5_twoway/t60/cases/<tag>/case/solid.yaml``); the mesh is built by
``l5tw_t5f_cross.build_shell_from_run_case``.  Pieces reused, not edited: ``l5tw_t39_prestress`` (``operators``, ``element_stress_table``, ``mode_report``, ``te_node_set``, ``yaml_layers``, ``layup_at``),
``l5tw_t40_arbiter`` (``ours_prestress``, ``_layups``), ``l5tw_t36_te_mode`` (``Solver``, ``region_of``), ``l5tw_t56_kg`` (``widen_t39``, ``eigen_modes``, ``mode_summary``).

    scripts/aeroenv.sh python -u tools/l5tw_t60_modes.py run --tag n20 --chord-divisions 20 --base-case <run>/case/solid.yaml --snap <snap> [--q2a]

Writes ``logs/l5_twoway/t60/modes/modes_<tag>.json`` and ``modes_<tag>.npz`` (the translational shape of the lowest modes on the nodes of z >= 88 m, float32).
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.sparse import csr_matrix

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t33_twist_diag as T33  # noqa: E402
import l5tw_t36_te_mode as T36M  # noqa: E402
import l5tw_t39_prestress as T39P  # noqa: E402
import l5tw_t40_arbiter as T40  # noqa: E402
import l5tw_t56_kg as T56K  # noqa: E402
import l5tw_t60_core as C  # noqa: E402

OUT = REPO / "logs/l5_twoway/t60/modes"
CASES = REPO / "logs/l5_twoway/t60/cases"
NEV = 8
STATIONS = {"z95": (95.0, 95.6), "z113": (112.0, 114.5)}  # README Part 5
Q2A_WINDOWS = {"z95": (94.5, 96.0), "z111": (110.0, 112.0), "z113": (112.0, 114.0)}  # README Part 4 (2)
CUTS = (95.0, 95.5, 111.0, 112.0)


def jsonable(o):
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.bool_):
        return bool(o)
    raise TypeError(type(o))


def make_case(tag: str, n: int, base: Path, web_floor: float | None = None) -> Path:
    """Copy of the base run case ``solid.yaml`` with only ``mesh.generator.params.chord_divisions`` replaced (and ``web_min_thickness`` when ``web_floor`` is given: the variant of README amendment A7)."""
    import yaml

    cfg = yaml.safe_load(base.read_text())
    cfg["mesh"]["generator"]["params"]["chord_divisions"] = n
    if web_floor is not None:
        cfg["mesh"]["generator"]["params"]["web_min_thickness"] = web_floor
    d = CASES / tag / "case"
    d.mkdir(parents=True, exist_ok=True)
    (d / "solid.yaml").write_text(yaml.safe_dump(cfg))
    return d / "solid.yaml"


def to_csr(mat, shape) -> csr_matrix:
    ai, aj, av = mat.getValuesCSR()
    return csr_matrix((av, aj, ai), shape=shape)


class Geometry:
    """Per element of ``asm.elements``: node indices, element axes (``e1`` = first edge projected, ``e3`` the normal, the convention of ``element_stress_table``), area, centroid; node normals and node regions."""

    def __init__(self, mesh, asm, Xc, span, frames, outer, zn, web_nodes, lc):
        self.ids, self.e1, self.e3, self.area, self.cent = [], [], [], [], []
        for e in asm.elements:
            ids = [mesh.node_id_to_index[n] for n in e.node_ids]
            P = Xc[ids]
            n3 = np.cross(P[2] - P[0], P[3] - P[1]) if len(ids) == 4 else np.cross(P[1] - P[0], P[2] - P[0])
            self.area.append(0.5 * np.linalg.norm(n3))
            n3 = n3 / np.linalg.norm(n3)
            a = P[1] - P[0]
            a = a - (a @ n3) * n3
            self.ids.append(ids)
            self.e3.append(n3)
            self.e1.append(a / np.linalg.norm(a))
            self.cent.append(P.mean(axis=0))
        self.e1, self.e3, self.area, self.cent = (np.array(v) for v in (self.e1, self.e3, self.area, self.cent))
        self.zc = self.cent @ span
        self.span, self.Xc, self.asm, self.mesh, self.lc = span, Xc, asm, mesh, lc
        web_ids = {x.id for x in mesh.element_sets["allWebEls"].elements}
        self.is_web = np.array([e.id in web_ids for e in asm.elements])
        n = len(Xc)
        self.web_mask = np.zeros(n, bool)
        self.web_mask[web_nodes] = True
        # node normals: outer-shell elements for the outer nodes, web elements for the nodes that only a web uses
        acc = {"outer": np.zeros((n, 3)), "web": np.zeros((n, 3))}
        for i, ids in enumerate(self.ids):
            acc["web" if self.is_web[i] else "outer"][ids] += self.e3[i] * self.area[i]
        self.n_outer = acc["outer"] / np.maximum(np.linalg.norm(acc["outer"], axis=1), 1e-300)[:, None]
        self.n_web = acc["web"] / np.maximum(np.linalg.norm(acc["web"], axis=1), 1e-300)[:, None]
        self.has_outer = np.linalg.norm(acc["outer"], axis=1) > 0
        # node regions (the recipe of ``l5tw_t56_kg.mode_summary``)
        region = np.full(n, "other", dtype=object)
        last = None
        for z0, fr in sorted(frames.items()):
            sel = outer[(zn[outer] >= z0) & (zn[outer] < z0 + 1.0)]
            if fr is None:
                region[sel] = "beyond_web_end"
                continue
            last = (z0, fr)
            c = (Xc[sel] - np.outer(zn[sel], span)) @ fr["e1"]
            region[sel] = T36M.region_of(c, fr)
        region[self.web_mask] = "web_junction"
        self.region, self.last_frame = region, last
        self.frames = frames

    def element_region(self, i: int) -> str:
        """``web`` / ``te`` / ``cap`` / ``le`` of element ``i`` (slab frame of its centroid; beyond the web end the last frame's trailing-web coordinate, flagged by the caller through ``zc``)."""
        if self.is_web[i]:
            return "web"
        fr = self.frames.get(np.floor(self.zc[i]))
        if fr is None:
            if self.last_frame is None:
                return "other"
            fr = self.last_frame[1]
        c = float((self.cent[i] - self.zc[i] * self.span) @ fr["e1"])
        return str(T36M.region_of(np.array([c]), fr)[0])

    def normal_displacement(self, full: np.ndarray, dpn: int) -> np.ndarray:
        u = full.reshape(-1, dpn)[:, :3]
        return np.where(self.has_outer, (u * self.n_outer).sum(1), (u * self.n_web).sum(1))


def element_table(geo: Geometry, sigma: np.ndarray, h: np.ndarray, window=(88.0, 118.0)) -> dict:
    """Per element with centroid z in ``window``: z, region, thickness, ``N_ss`` / ``N_cc`` / ``N_sc`` [N/m] (``sigma`` [sxx, syy, sxy] Pa times ``h``), area."""
    rows = [i for i in range(len(geo.zc)) if window[0] <= geo.zc[i] < window[1]]
    comp = np.array([C.component_values(sigma[i], geo.e1[i], geo.e3[i], geo.span) for i in rows])
    return {"idx": np.array(rows), "z": geo.zc[rows], "region": np.array([geo.element_region(i) for i in rows]), "h": h[rows], "area": geo.area[rows], "N_ss": comp[:, 0] * h[rows], "N_cc": comp[:, 1] * h[rows], "N_sc": comp[:, 2] * h[rows]}


def window_medians(tab: dict, windows: dict, regions=("te",)) -> dict:
    out = {}
    for name, (lo, hi) in windows.items():
        for reg in regions:
            m = (tab["z"] >= lo) & (tab["z"] < hi) & (tab["region"] == reg)
            if not m.any():
                continue
            row = {"n": int(m.sum())}
            for k in ("N_ss", "N_cc", "N_sc"):
                row[k] = float(np.median(tab[k][m]))
            n1, n2, ang = C.principal(row["N_ss"], row["N_cc"], row["N_sc"])
            row.update({"N1": n1, "N2": n2, "angle_of_N2_to_span_deg": ang, "ratio_sc_over_ss": row["N_sc"] / row["N_ss"]})
            out[f"{name} {reg}"] = row
    return out


def kg_parts(asm, geo: Geometry, sigma: np.ndarray, shape, Kg_prod: csr_matrix) -> dict:
    """K_G of each stress component (``ss``, ``cc``, ``sc``) and of the whole production field through ``assemble_geometric_stiffness(stress_field=...)``, with the two controls of README Part 4 (1)."""
    stress = {k: {} for k in ("ss", "cc", "sc", "all")}
    for i, e in enumerate(asm.elements):
        p = C.split_components(sigma[i], geo.e1[i], geo.e3[i], geo.span)
        for k in ("ss", "cc", "sc"):
            stress[k][e.id] = p[k]
        stress["all"][e.id] = sigma[i]
    mats = {k: to_csr(asm.assemble_geometric_stiffness(stress_field=v), shape) for k, v in stress.items()}
    nrm = lambda m: float(abs(m).sum(axis=1).max())  # noqa: E731  (max absolute row sum, a matrix norm)
    ref = nrm(Kg_prod)
    ctl = {"all_vs_production_rel": nrm(mats["all"] - Kg_prod) / ref, "sum_of_parts_vs_all_rel": nrm(mats["ss"] + mats["cc"] + mats["sc"] - mats["all"]) / ref}
    ctl["passed"] = bool(max(ctl.values()) <= 1e-6)
    return {"mats": mats, "control": ctl}


def mode_extras(full, dpn, geo: Geometry, K: csr_matrix, Kg: csr_matrix, parts, summary: dict, zn: np.ndarray) -> tuple[dict, dict]:
    t = (full.reshape(-1, dpn)[:, :3] ** 2).sum(axis=1)
    web_share = float(t[geo.web_mask].sum() / t.sum())
    fam_in = {"web_share": web_share, "z_largest": summary["z_of_largest_node"], "te_share": summary["te_nodes_share"]}
    un = geo.normal_displacement(full, dpn)
    peak = int(np.argmax(np.abs(un)))
    n = geo.n_outer[peak] if geo.has_outer[peak] else geo.n_web[peak]
    s = geo.span - (geo.span @ n) * n
    s = s / np.linalg.norm(s)
    chord = np.cross(n, s)
    lobe = C.lobe_extent(geo.Xc, un, geo.ids, peak, geo.span, chord, region=geo.region)
    lobe_out = {k: v for k, v in lobe.items() if k != "nodes"}
    lobe_out["peak_node_z"] = float(zn[peak])
    out = {"web_share": web_share, "family": C.family_of(fam_in), "lobe": lobe_out,
           "edge_wavelength": T40.edge_wavelength(full, geo.lc, geo.mesh, dpn, summary["z_of_largest_node"])}
    if parts is not None:
        kphi = float(full @ (K @ full))
        w = {k: float(full @ (parts["mats"][k] @ full)) for k in ("ss", "cc", "sc")}
        out["kg_work"] = {"phi_K_phi": kphi, "phi_Kg_phi": float(full @ (Kg @ full)), "w": w}
        try:
            out["kg_work"].update(C.kg_work_fractions(w, kphi))
        except ValueError as exc:
            out["kg_work"]["error"] = str(exc)
    return out, lobe


def lobe_layups(geo: Geometry, lobe_nodes: np.ndarray, layup_of: dict, asm, materials: dict) -> dict:
    """The laminates of the elements that touch the lobe nodes (not the web elements): stack summary, area-weighted median CLT bending rigidities ``D_11`` (span) and ``D_22`` (chord) [N m]
    and the area share whose laminate admits the specially orthotropic closed form (``laminate_flags``): the plate of README Part 3 (amendment A1)."""
    inside = np.zeros(len(geo.Xc), bool)
    inside[lobe_nodes] = True
    els = [i for i, ids in enumerate(geo.ids) if inside[ids].any() and not geo.is_web[i]]
    if not els:
        return {"n_elements": 0}
    lays = [layup_of[asm.elements[i].id] for i in els]
    d11, d22, ok = [], [], []
    for lay in lays:
        abd = C.laminate_abd([C.ply_from_material(materials[m], t, ang) for m, t, ang in lay])
        d11.append(abd["D"][0, 0])
        d22.append(abd["D"][1, 1])
        ok.append(C.laminate_flags(abd, sum(t for _m, t, _a in lay))["closed_form_available"])
    w = geo.area[els]
    return {"n_elements": len(els), "stack": C.stack_summary(lays, w), "areas_m2_sum": float(w.sum()), "d11_median_Nm": C.weighted_quantile(d11, w, 0.5), "d22_median_Nm": C.weighted_quantile(d22, w, 0.5),
            "closed_form_area_share": float(w[np.array(ok)].sum() / w.sum())}


def mesh_stack(geo: Geometry, layup_of: dict, asm, window) -> dict:
    """README Part 5, mesh side: laminates of the TE-region outer-shell elements with centroid z in ``window`` (area weighted); region by the slab frame (beyond the web end by the last frame's trailing-web coordinate)."""
    els = [i for i in range(len(geo.zc)) if window[0] <= geo.zc[i] < window[1] and not geo.is_web[i] and geo.element_region(i) == "te"]
    if not els:
        return {"n_elements": 0}
    out = C.stack_summary([layup_of[asm.elements[i].id] for i in els], geo.area[els])
    beyond = [i for i in els if geo.frames.get(np.floor(geo.zc[i])) is None]
    out["elements_classified_with_the_last_frame"] = len(beyond)
    out["_z"], out["_area"] = geo.zc[els].tolist(), geo.area[els].tolist()
    return out


def yaml_stack(zs, weights=None, n_arc: int = 261) -> dict:
    """README Part 5, yaml side: laminates over the arcs behind the trailing web (web1) at every ``z`` of ``zs`` (uniform in arc; each z carries ``weights[i]``, 1 by default), per-material sums by the yaml layer's ``material``.
    With ``zs`` = 5 stations uniform in the window it is the pre-set station read; with ``zs`` = the centroids of the meshed TE elements and their areas it is the z-matched diagnostic (the yaml sampled at the same
    span positions as the mesh)."""
    y = T39P.yaml_layers()
    mat_of = {layer["name"]: layer["material"] for layer in y["layers"]}
    web = y["webs"][1]
    w_in = np.ones(len(zs)) if weights is None else np.asarray(weights, float)
    lays, wts, names = [], [], {}
    lo = hi = None
    for z, wz in zip(zs, w_in, strict=True):
        eta = z / y["length"]
        lo, hi = y["arc"](web["start_nd_arc"], eta), y["arc"](web["end_nd_arc"], eta)
        for a in np.concatenate([np.linspace(0.0, lo, n_arc), np.linspace(hi, 1.0, n_arc)]):
            stack = T39P.layup_at(y, eta, a)
            lays.append([(mat_of[nm], t, 0.0) for nm, t in stack])
            wts.append(wz / (2 * n_arc))
            for nm, t in stack:
                names.setdefault(nm, []).append(t * 1e3)
    out = C.stack_summary(lays, wts)
    out["per_layer_name_max_mm"] = {k: float(max(v)) for k, v in names.items()}
    out["web1_arcs_last_station"] = [float(lo), float(hi)]
    return out


def web_stack(geo: Geometry, layup_of: dict, asm) -> dict:
    """Web laminates of the mesh by z bin against the yaml web totals (README Part 5 (d)); ``floor_valued`` = elements whose total thickness equals the 1 mm floor."""
    import yaml

    y = yaml.safe_load(T39P.YAML.read_text())
    st = y["components"]["blade"]["structure"]
    length = float(y["components"]["blade"]["reference_axis"]["z"]["values"][-1])
    out = {"bins": {}}
    for lo, hi in ((110.0, 111.0), (111.0, 111.5), (111.5, 112.0), (112.0, 112.3)):
        els = [i for i in range(len(geo.zc)) if geo.is_web[i] and lo <= geo.zc[i] < hi]
        if not els:
            continue
        h = np.array([sum(t for _m, t, _a in layup_of[asm.elements[i].id]) * 1e3 for i in els])
        z_mid = 0.5 * (lo + hi)
        yaml_tot = {}
        for w in st["webs"]:
            yaml_tot[w["name"]] = float(sum(np.interp(z_mid / length, layer["thickness"]["grid"], layer["thickness"]["values"]) for layer in st["layers"] if layer.get("web") == w["name"]) * 1e3)
        ymin = min(yaml_tot.values())
        out["bins"][f"{lo}-{hi}"] = {"n": len(els), "mesh_total_mm_min_median_max": [float(h.min()), float(np.median(h)), float(h.max())], "yaml_total_mm_by_web_at_bin_centre": yaml_tot,
                                      "floor_valued_elements": int((np.abs(h - 1.0) < 1e-6).sum()), "floor_rule_on_thinnest": bool(C.web_floor_acts_only_below_1mm(ymin, float(h.min())))}
    web_nodes = np.flatnonzero(geo.web_mask)
    out["web_end_z_m_mesh"] = float((geo.Xc[web_nodes] @ geo.span).max())
    z_dense = np.linspace(105.0, 115.0, 2001)
    out["yaml_web_total_mm_zero_beyond_m"] = {w["name"]: float(next((z for z in z_dense if sum(np.interp(z / length, layer["thickness"]["grid"], layer["thickness"]["values"]) for layer in st["layers"] if layer.get("web") == w["name"]) * 1e3 < 1e-6), np.nan)) for w in st["webs"]}
    return out


def tip_cap(geo: Geometry, layup_of: dict, asm, zmax: float) -> dict:
    els = [i for i in range(len(geo.zc)) if (geo.Xc[geo.ids[i]] @ geo.span).min() > zmax - 0.02]
    return {"n_elements": len(els), "stack": C.stack_summary([layup_of[asm.elements[i].id] for i in els], geo.area[els]) if els else None, "zmax_m": zmax}


def build_context(snap: Path, tag: str, n: int, base: Path, web_floor: float | None = None) -> SimpleNamespace:
    """Snapshot on the path, T39 window widened (README Part 1), the mesh of ``chord_divisions = n`` built from the patched run case: ``mesh, asm, info, dpn, Xc, span, lc, case``."""
    T33.use_snapshot(snap)
    T56K.widen_t39()
    import l5tw_t5f_cross as X5F
    from aeroelast.core.mesh.cone import cone_directions

    case = make_case(tag, n, base, web_floor)
    mesh, asm, info = X5F.build_shell_from_run_case(case, X5F.CONE)
    Xc = np.asarray(mesh.coords_array, float)
    span = np.asarray(cone_directions(X5F.CONE, (0.0, 0.0, 1.0))[0], float)
    return SimpleNamespace(mesh=mesh, asm=asm, info=info, dpn=asm.dofs_per_node, Xc=Xc, span=span, lc=T39P.light_case(mesh, asm, Xc, span), case=case)


def stack_block(geo: Geometry, layup_of: dict, asm) -> dict:
    """README Part 5 at both stations: mesh, yaml at 5 uniform stations of the window (the pre-set read, ``match``), and the z-matched yaml (``yaml_zmatched`` / ``match_zmatched``, a diagnostic added after the first N20
    read showed the pre-set per-material median of the foam 0.17 mm below the yaml's while the means agree)."""
    out = {}
    for name, w in STATIONS.items():
        mesh = mesh_stack(geo, layup_of, asm, w)
        row = {"window_m": list(w), "mesh": {k: v for k, v in mesh.items() if not k.startswith("_")}, "yaml": yaml_stack(np.linspace(w[0], w[1], 5))}
        if mesh.get("n_elements"):
            pick = lambda d: {"median_total_mm": d["median_total_mm"], "per_material_mm": d["per_material_mm"]}  # noqa: E731
            row["match"] = C.stack_match(pick(row["mesh"]), pick(row["yaml"]))
            row["yaml_zmatched"] = yaml_stack(mesh["_z"], mesh["_area"], n_arc=65)
            row["match_zmatched"] = C.stack_match(pick(row["mesh"]), pick(row["yaml_zmatched"]))
        out[name] = row
    return out


def cmd_stack(a) -> int:
    """Only the Part 5 comparison (mesh build + stack), written to ``modes_<tag>_stack.json``."""
    ctx = build_context(a.snap, a.tag, a.chord_divisions, a.base_case, a.web_floor)
    mesh, asm, Xc, span, lc = ctx.mesh, ctx.asm, ctx.Xc, ctx.span, ctx.lc
    outer = np.unique([mesh.node_id_to_index[n] for e in mesh.element_sets["allOuterShellEls"].elements for n in e.node_ids])
    zn = Xc @ span
    frames = T39P.slab_frames(lc, outer, zn[outer])
    web_nodes = np.unique([mesh.node_id_to_index[n] for e in mesh.element_sets["allWebEls"].elements for n in e.node_ids])
    geo = Geometry(mesh, asm, Xc, span, frames, outer, zn, web_nodes, lc)
    layup_of = {e.id: lay for e, lay in zip(mesh.elements, T40._layups(mesh), strict=True)}
    doc = {"tag": a.tag, "chord_divisions": a.chord_divisions, "web_floor_override": a.web_floor, "mesh": ctx.info, "stack": stack_block(geo, layup_of, asm), "web_stack": web_stack(geo, layup_of, asm), "tip_cap": tip_cap(geo, layup_of, asm, float(zn.max()))}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"modes_{a.tag}_stack.json").write_text(json.dumps(doc, indent=1, default=jsonable) + "\n")
    print("stack written", flush=True)
    return 0


def cmd_run(a) -> int:
    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    ctx = build_context(a.snap, a.tag, a.chord_divisions, a.base_case, a.web_floor)
    mesh, asm, info, dpn, Xc, span, lc, case = ctx.mesh, ctx.asm, ctx.info, ctx.dpn, ctx.Xc, ctx.span, ctx.lc, ctx.case
    stamp(f"{info['describe']} -> nodes {info['nodes']} elements {info['elements']} dofs {asm.dofs_count}")
    OUT.mkdir(parents=True, exist_ok=True)
    doc = {"tag": a.tag, "chord_divisions": a.chord_divisions, "web_floor_override": a.web_floor, "mesh": info, "case_yaml": str(case.relative_to(REPO)), "aeroelast": sys.modules["aeroelast"].__file__, "nev": NEV}

    def save():
        (OUT / f"modes_{a.tag}.json").write_text(json.dumps(doc, indent=1, default=jsonable) + "\n")

    K, Kg, free, f_cf, sigma, outer, zn, frames = T40.ours_prestress(asm, mesh, lc, Xc, span)
    web_nodes = np.unique([mesh.node_id_to_index[n] for e in mesh.element_sets["allWebEls"].elements for n in e.node_ids])
    geo = Geometry(mesh, asm, Xc, span, frames, outer, zn, web_nodes, lc)
    layup_of = {e.id: lay for e, lay in zip(mesh.elements, T40._layups(mesh), strict=True)}
    materials = {m["name"]: m for m in mesh.numad_mesh_data["materials"]}
    h_el = np.array([sum(t for _m, t, _a in layup_of[e.id]) for e in asm.elements])
    stamp("operators, pre-stress and geometry ready")
    doc["web_end_z_m"] = float(zn[web_nodes].max())
    doc["zmax_m"] = float(zn.max())

    # README Part 4 (1): K_G of the three stress components, with controls
    parts = kg_parts(asm, geo, sigma, K.shape, Kg)
    doc["kg_parts_control"] = parts["control"]
    stamp(f"K_G parts control {parts['control']}")
    if not parts["control"]["passed"]:
        parts = None
    save()

    te_nodes, te_pos = T39P.te_node_set(lc, outer, zn, frames)
    shapes, lobes = [], []

    def summarise(full):
        rep = T56K.mode_summary(full, dpn, lc, frames, outer, zn, te_nodes, te_pos)
        extra, lobe = mode_extras(full, dpn, geo, K, Kg, parts, rep, zn)
        shapes.append(full)
        lobes.append(lobe)
        return {**rep, **extra}

    res = T56K.eigen_modes(K, Kg, free, dpn, NEV, summarise)
    for m, lobe, full in zip(res["modes"], lobes, shapes, strict=True):
        if m["lambda"] is not None and "kg_work" in m and "lambda" in m["kg_work"]:
            m["kg_work"]["lambda_from_work_vs_eigenvalue"] = [m["kg_work"]["lambda"], m["lambda"]]
        if m["family"] == "te_95" or m is res["modes"][0]:
            m["lobe_layups"] = lobe_layups(geo, lobe["nodes"], layup_of, asm, materials)
    res["lambdas"] = [m["lambda"] for m in res["modes"] if m["lambda"] is not None]
    doc["modes"] = res
    stamp(f"lambda {np.round(res['lambdas'], 3).tolist()}; families {[m['family'] for m in res['modes']]}")
    keep = zn >= 88.0
    np.savez_compressed(OUT / f"modes_{a.tag}.npz", node_index=np.flatnonzero(keep), z=zn[keep].astype(np.float32), shapes=np.array([s.reshape(-1, dpn)[keep, :3] for s in shapes[:4]], dtype=np.float32))
    save()

    # README Part 5: the stack as meshed against the yaml
    doc["stack"] = stack_block(geo, layup_of, asm)
    doc["web_stack"] = web_stack(geo, layup_of, asm)
    doc["tip_cap"] = tip_cap(geo, layup_of, asm, doc["zmax_m"])
    stamp("stack read")
    save()

    if a.q2a:
        # README Part 4 (2) and (3)
        tab = element_table(geo, sigma, h_el)
        doc["Q2a_state"] = window_medians(tab, Q2A_WINDOWS)
        f3 = f_cf.reshape(-1, dpn)[:, :3]
        ax = (f3 @ span)[:, None] * span[None, :]
        f_ax = np.zeros_like(f_cf).reshape(-1, dpn)
        f_ax[:, :3] = ax
        f_ax = f_ax.ravel()
        f_tr = f_cf - f_ax
        sol = T36M.Solver(asm, K, free)
        sig = {}
        for name, f in (("total", f_cf), ("axial", f_ax), ("transverse", f_tr)):
            sig[name] = np.asarray(asm._rust.compute_prestress_field(sol.solve(f)))
        del sol
        dev = float(np.abs(sig["axial"] + sig["transverse"] - sig["total"]).max() / np.abs(sig["total"]).max())
        doc["Q2a_E2"] = {"superposition_max_rel_dev": dev, "fields": {nm: window_medians(element_table(geo, s_, h_el), Q2A_WINDOWS) for nm, s_ in sig.items()}}
        doc["Q2a_E2"]["reading"] = {}
        for key in doc["Q2a_E2"]["fields"]["total"]:
            f = doc["Q2a_E2"]["fields"]
            doc["Q2a_E2"]["reading"][key] = C.e2_reading(f["total"][key]["N_sc"], f["axial"][key]["N_sc"], f["transverse"][key]["N_sc"])
        # E1: inclination of the trailing-edge line
        te_pts = {}
        for z0, fr in frames.items():
            if fr is None:
                continue
            sel = outer[(zn[outer] >= z0) & (zn[outer] < z0 + 1.0)]
            c = (Xc[sel] - np.outer(zn[sel], span)) @ fr["e1"]
            te_pts[z0] = Xc[sel[int(np.argmin(c))]]
        e1 = {}
        for name, (lo, hi) in {"z95": (93.0, 98.0), "z111": (108.0, 112.0)}.items():
            pts = np.array([p for z0, p in sorted(te_pts.items()) if lo <= z0 < hi])
            alpha = C.line_inclination(pts, span)
            state = doc["Q2a_state"].get(f"{'z95' if name == 'z95' else 'z111'} te")
            e1[name] = {"alpha_deg": float(np.degrees(alpha)), "n_points": len(pts), **(C.e1_reading(state["ratio_sc_over_ss"], alpha) if state else {})}
        doc["Q2a_E1"] = e1
        # E3 (amendment A2): section force, transverse force and torque of the cut, equivalent offset of the pull
        tab39 = T39P.element_stress_table(lc, asm, mesh, T39P.local_resultant(sigma), frames)
        e3 = {}
        for zc in CUTS:
            slab = outer[(zn[outer] >= zc - 0.5) & (zn[outer] < zc + 0.5)]
            origin = Xc[slab].mean(axis=0)
            r = C.cut_resultants(tab39["corners"], tab39["e3"], tab39["N"], span, zc, origin)
            fr = T36M.section_frame(lc, slab)
            e3[f"{zc}"] = {"F_span_N": r["F_span"], "F_transverse_N": float(np.linalg.norm(r["F_transverse"])), "M_span_Nm": r["M_span"], "n_cut": r["n_cut"],
                           "offset_m": r["M_span"] / r["F_span"] if r["F_span"] else None, "chord_m": float(np.ptp(fr["c"])) if fr else None}
        doc["Q2a_E3"] = e3
        stamp("Q2a estimates done")
        save()
    doc["elapsed_s"] = time.time() - t0
    save()
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--tag", required=True)
    r.add_argument("--chord-divisions", type=int, required=True)
    r.add_argument("--base-case", type=Path, required=True)
    r.add_argument("--snap", type=Path, required=True)
    r.add_argument("--web-floor", type=float, default=None, help="web_min_thickness override (variant of amendment A7)")
    r.add_argument("--q2a", action="store_true", help="README Part 4 (2)-(3): stress state, E1-E3 (N20)")
    r.set_defaults(fn=cmd_run)
    st = sub.add_parser("stack")
    st.add_argument("--tag", required=True)
    st.add_argument("--chord-divisions", type=int, required=True)
    st.add_argument("--base-case", type=Path, required=True)
    st.add_argument("--snap", type=Path, required=True)
    st.add_argument("--web-floor", type=float, default=None)
    st.set_defaults(fn=cmd_stack)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
