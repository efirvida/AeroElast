"""T72 / S48: clone of ``tools/l7n_unit.py`` (T71) with a reference-surface switch (``mid`` | ``oml``, argv[3], default mid) and ONLY the non-rotating K0 state: the unit tip loads of the shell
with the laminates lumped at the stack mid-surface (production) or at the OML (the extreme offset, t/2 outward), for the mid-surface-offset test of the D_F gap.
Original docstring: shell unit TIP loads (flap force, edge force, torque) -> flap / edge / twist profile at EVERY physical ring, K0 (non-rotating) and K2 (rated K_eff).

The response-based elastic axis of a cantilever needs the twist RATE along the span (``tools/l7n_report.py``): the T67 compliance blocks read only 9 stations.  Same
construction as ``tools/l7l_comp.py`` (production minimum-norm distribution on the TipNodes set, force at the BeamDyn reference-axis point r0 with no couple about it;
gmsh chord-scaled mid-surface at chord division N; ``l7l_rings`` frozen ring helpers) but the read is the whole ring list:

  twist  ``eq``  / ``skin``  in-plane affine-fit rotation about +z of the ring's skin nodes (``ring_section_rotation``; equal / skin wall-length weights),
  flap / edge  mean nodal displacement of the ring.

By linearity a force F at offset d from r0 gives phi_F + d phi_M: the zero-twist (elastic-axis) point of every station follows from these three responses.

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python -u tools/l7n_unit.py <N> <out.json>
"""
from __future__ import annotations

import json
import logging
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l7k_shell as S  # noqa: E402
import twist_p1 as tp  # noqa: E402

bp = S.bp
REPO = S.REPO
LOADS = ("flap", "edge", "tors")


def unit(load):
    F, M = np.zeros(3), np.zeros(3)
    if load == "flap":
        F[1] = 1.0
    elif load == "edge":
        F[0] = 1.0
    else:
        M[2] = 1.0
    return F, M


def te_raw(raw, floor, stamp, s_band=0.12, eta_lo=0.25, eta_hi=0.97, d_eta=0.0125):
    """Copy of the raw mesh arrays in which every skin element within ``s_band`` (nd_arc) of the TE gets its laminate thickness (all plies) and mid-plane offset scaled by
    f = clip(tt / (D_ss + D_ps), floor, 1): tt = distance from the OML point to the opposite OML along the inward normal (``l3_solid_section_ccx.ray_partner``), D the total stack depth of the
    two sides at the ray ends.  This is the room rule of the CalculiX solid (``tip_setup``: where the two inward stacks do not fit between the OML surfaces, both are scaled to fit, f_min = floor);
    f is evaluated on a coarse eta grid (``d_eta``) and the nearest section is used for every element."""
    import json as _json

    import l3_solid_section_ccx as LS

    tables = _json.loads(bytes(raw["tables_json"]).decode())
    layups = [list(map(list, l)) for l in tables["layups"]]
    eta_el = np.nanmean(raw["params"][:, :, 0], axis=1)
    s_el = np.nanmean(raw["params"][:, :, 1], axis=1)
    skin = np.asarray(raw["surfaces"]) == "skin"
    band = skin & ((s_el < s_band) | (s_el > 1 - s_band)) & (eta_el > eta_lo) & (eta_el < eta_hi)
    grid = np.arange(eta_lo, eta_hi + 1e-9, d_eta)
    prof = {}
    for e in grid:
        sec = LS.blade_section(float(e))
        ss = np.linspace(0.0, s_band, 241)[1:]
        sp, f = [], []
        for x in ss:
            r = LS.ray_partner(sec, float(x))
            if r is None:
                f.append(floor)
                sp.append(1.0 - x)
                continue
            f.append(float(np.clip(r[1] / (sec.depth_total(float(x)) + sec.depth_total(r[0])), floor, 1.0)))
            sp.append(r[0])
        prof[float(e)] = (ss, np.asarray(sp), np.asarray(f))
    stamp(f"TE room profiles on {len(grid)} sections eta {grid[0]:.3f}..{grid[-1]:.3f}; elements in the band {int(band.sum())}")
    layup_id = np.array(raw["layup_id"]).copy()
    offsets = np.array(raw["offsets"]).copy()
    fs, newid = [], {}
    for k in np.nonzero(band)[0]:
        e = grid[int(np.argmin(np.abs(grid - eta_el[k])))]
        ss, sp, f = prof[float(e)]
        s = s_el[k]
        if s < 0.5:
            fk = float(np.interp(s, ss, f))
        else:
            o = np.argsort(sp)
            fk = float(np.interp(s, sp[o], f[o]))
        if fk >= 0.9999:
            continue
        fs.append(fk)
        key = (int(layup_id[k]), round(fk, 4))
        if key not in newid:
            newid[key] = len(layups)
            layups.append([[m, t * key[1], a] for m, t, a in layups[key[0]]])
        layup_id[k] = newid[key]
        offsets[k] *= key[1]
    out = dict(raw)
    out["layup_id"], out["offsets"] = layup_id, offsets
    out["tables_json"] = np.frombuffer(_json.dumps({**tables, "layups": layups}).encode(), dtype=np.uint8)
    fs = np.asarray(fs)
    return out, {"elements_scaled": int(len(fs)), "f_mean": float(fs.mean()) if len(fs) else 1.0, "f_min": float(fs.min()) if len(fs) else 1.0, "floor": floor, "new_layups": len(newid)}


def scale_te_raw(raw, f, s_band=0.02, eta_lo=0.25, eta_hi=0.97):
    """Dose-response of the shell to the TE closure: the skin elements of the LAST row before the TE (nd_arc < ``s_band`` or > 1 - ``s_band``, ~0.19 m of chord at z 55) get all plies and the
    mid-plane offset scaled by ``f`` (f = 1 reproduces the production mesh)."""
    import json as _json

    tables = _json.loads(bytes(raw["tables_json"]).decode())
    layups = [list(map(list, l)) for l in tables["layups"]]
    par = np.asarray(raw["params"])
    eta_el, s_el = np.nanmean(par[:, :, 0], axis=1), np.nanmean(par[:, :, 1], axis=1)
    band = (np.asarray(raw["surfaces"]) == "skin") & ((s_el < s_band) | (s_el > 1 - s_band)) & (eta_el > eta_lo) & (eta_el < eta_hi)
    layup_id, offsets, newid = np.array(raw["layup_id"]).copy(), np.array(raw["offsets"]).copy(), {}
    for k in np.nonzero(band)[0]:
        key = int(layup_id[k])
        if key not in newid:
            newid[key] = len(layups)
            layups.append([[m, t * f, a] for m, t, a in layups[key]])
        layup_id[k] = newid[key]
        offsets[k] *= f
    out = dict(raw)
    out["layup_id"], out["offsets"] = layup_id, offsets
    out["tables_json"] = np.frombuffer(_json.dumps({**tables, "layups": layups}).encode(), dtype=np.uint8)
    return out, {"elements_scaled": int(band.sum()), "f": f, "s_band": s_band, "new_layups": len(newid)}


def open_te_raw(raw, s_tol=1e-6, eta_lo=0.0, eta_hi=1.0):
    """Copy of the raw mesh arrays with the TE seam OPENED: every node on the TE line (nd_arc 0 or 1) that is shared between suction-side and pressure-side skin elements is duplicated and the
    pressure-side elements are re-pointed at the copy (web elements keep the original).  The shell then has no connection between the two skins at the TE (aft cell open): the shell analogue
    of the solid's yaml-as-written TE, whose closure is only the contact sliver."""
    nodes = np.array(raw["nodes"], float)
    el = np.array(raw["elements"]).copy()
    par = np.asarray(raw["params"])
    skin = np.asarray(raw["surfaces"]) == "skin"
    s_el = np.nanmean(par[:, :, 1], axis=1)
    eta_el = np.nanmean(par[:, :, 0], axis=1)
    on_te = lambda k, j: (par[k, j, 1] < s_tol) or (par[k, j, 1] > 1 - s_tol)  # noqa: E731
    ss_nodes, ps_nodes = set(), set()
    for k in np.nonzero(skin)[0]:
        for j in range(el.shape[1]):
            n = el[k, j]
            if n >= 0 and on_te(k, j):
                (ss_nodes if s_el[k] < 0.5 else ps_nodes).add(int(n))
    shared = sorted(ss_nodes & ps_nodes)
    new = {n: len(nodes) + i for i, n in enumerate(shared)}
    nodes = np.vstack([nodes, nodes[shared]]) if shared else nodes
    cnt = 0
    for k in np.nonzero(skin & (s_el > 0.5) & (eta_el >= eta_lo) & (eta_el <= eta_hi))[0]:
        for j in range(el.shape[1]):
            if el[k, j] in new:
                el[k, j] = new[int(el[k, j])]
                cnt += 1
    out = dict(raw)
    out["nodes"], out["elements"] = nodes, el
    return out, {"te_nodes_duplicated": len(shared), "pressure_side_refs_repointed": cnt}


def main():
    N = float(sys.argv[1])
    out_path = Path(sys.argv[2])
    t0 = time.time()
    stamp = lambda msg: print(f"[{time.time() - t0:6.0f}s] {msg}", flush=True)  # noqa: E731
    logging.getLogger().setLevel(logging.ERROR)
    import aeroelast
    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.elements import ElementFamily
    from aeroelast.solvers.bem.section_contour import ring_section_rotation, ring_tributary_lengths
    from l7l_rings import mesh_rings, skin_wall_edges
    from tests.support.v2_blade import build_v2_blade, mesh_identity

    stamp(f"aeroelast.__file__ = {aeroelast.__file__}")
    SKIN = sys.argv[3] if len(sys.argv) > 3 else "mid"
    if SKIN.startswith("te"):  # TE overlap experiment: laminate thickness scaled to the room the airfoil has (tools/l7p_shell.py te_raw); the skin reference stays mid
        from tests.support import v2_blade as V

        mesh0, _ = build_v2_blade(0.25, skin_reference="mid", mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=N)
        raw = V.load_raw(0.25, None, (0.0, 1.0), mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=N)
        if SKIN == "teopen":
            raw2, info = open_te_raw(raw)
        elif SKIN.startswith("tes"):
            raw2, info = scale_te_raw(raw, float(SKIN[3:]))
        else:
            raw2, info = te_raw(raw, float(SKIN[2:] or 0.25), stamp)
        mesh, props = V.mesh_from_raw(raw2, "mid")
        mesh.v2_info.update({k: v for k, v in mesh0.v2_info.items() if k not in ("cache_key",)})
        stamp(f"TE overlap shell: {info}")
    else:
        mesh, props = build_v2_blade(0.25, skin_reference=SKIN, mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=N)
    key = (getattr(mesh, "v2_info", {}) or {}).get("cache_key", "?")
    stamp(f"shell mesh identity: {mesh_identity(mesh)}; nodes {mesh.node_count}; cache key {key}; chord_divisions {N:g}")
    span = np.array([0.0, 0.0, 1.0])
    asm = MeshAssembler(mesh, {"elements": {"element_family": ElementFamily.SHELL, "span_direction": tuple(span), "properties": props}})
    X = np.asarray(mesh.coords_array, float)
    n_full = mesh.node_count
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    edges = skin_wall_edges(mesh)
    skin = np.unique(edges)
    if SKIN == "teopen":  # the topological ring rule needs the closed section: take the rings of the closed mesh (same raw arrays) and map them by position (both copies of a TE node)
        from scipy.spatial import cKDTree

        X0 = np.asarray(mesh0.coords_array, float)
        sk0 = np.unique(skin_wall_edges(mesh0))
        rings0 = [r[np.isin(r, sk0)] for r in mesh_rings(mesh0)]
        tree = cKDTree(X)
        rings = []
        for r0 in rings0:
            d, j = tree.query(X0[r0], k=2)
            sel = set(j[:, 0].tolist()) | {int(jj) for jj, dd in zip(j[:, 1], d[:, 1]) if dd < 0.08}  # the two copies of a TE node are inset separately (<= ~0.03 m apart); the ring spacing is >= 0.2 m
            rings.append(np.array(sorted(sel)))
        rings = [r[np.isin(r, skin)] for r in rings]
    else:
        rings = [r[np.isin(r, skin)] for r in mesh_rings(mesh)]
    rings = [r for r in rings if len(r) >= 8]
    zb = np.array([X[r, 2].mean() for r in rings])
    wsk = [ring_tributary_lengths(r, edges, X) for r in rings]
    tipset = np.array([mesh.node_id_to_index[i] for i in mesh.get_node_set("TipNodes").node_ids])
    z_tip = float(X[tipset, 2].mean())
    r0t = bp.ref_axis_mesh(kp_bd, z_tip)[0]
    stamp(f"{len(rings)} physical rings (>= 8 skin nodes), z {zb.min():.2f}..{zb.max():.2f}; ring node count min/max {min(map(len, rings))}/{max(map(len, rings))}; tip z {z_tip:.3f}")

    def vec(f3):
        f = np.zeros(asm.dofs_count)
        for d in range(3):
            f[d::6] = f3[:, d]
        return f

    cols = []
    for load in LOADS:
        F, M = unit(load)
        f3 = np.zeros((n_full, 3))
        f3[tipset] = S.min_norm(X[tipset] - r0t, F, M)
        cols.append(vec(f3))
    K, Kg, Ksp, free = S.stiffness_pieces(asm, mesh, bp.OMEGA, float(bp.tp.HUB_RADIUS))
    stamp(f"stiffness pieces assembled; free dofs {len(free)}")
    doc = {"N": N, "cache_key": key, "skin_reference": SKIN, "n_nodes": int(n_full), "aeroelast_file": aeroelast.__file__, "jobid": os.environ.get("SLURM_JOB_ID"), "z_tip": z_tip,
           "z_ring": zb.tolist(), "ring_n_nodes": [len(r) for r in rings], "loads": list(LOADS),
           "units": "flap/edge m per N (N m for tors), twist rad per N (N m); profile[state][load][read] over the rings", "profile": {}}
    for kn, mat in (("K0", K),):
        st = S.Static(asm, mat, free)
        stamp(f"{kn} factorised")
        rec = {}
        for load, f in zip(LOADS, cols):
            u = st.solve(f)
            U = np.column_stack([u[d::6] for d in range(3)])
            eq, sk, fl, ed = [], [], [], []
            for r, w in zip(rings, wsk):
                a = ring_section_rotation(X[r], U[r], span)
                b = ring_section_rotation(X[r], U[r], span, weights=w)
                eq.append(np.nan if a is None else float(a))
                sk.append(np.nan if b is None else float(b))
                fl.append(float(U[r, 1].mean()))
                ed.append(float(U[r, 0].mean()))
            rec[load] = {"twist_eq": eq, "twist_skin": sk, "flap": fl, "edge": ed}
            stamp(f"{kn}/{load}: tip-nearest ring flap {fl[-1]:.4e} edge {ed[-1]:.4e} twist eq {eq[-1]:.4e} skin {sk[-1]:.4e}")
        doc["profile"][kn] = rec
        del st
    doc["elapsed_s"] = time.time() - t0
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(doc) + "\n")
    stamp(f"written {out_path}")


if __name__ == "__main__":
    main()
