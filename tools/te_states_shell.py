"""Trailing-edge states of the shell blade: open, as produced, and glued (logs/te_states/PRESET_shell.md).

    scripts/aeroenv.sh python tools/te_states_shell.py open|base|soft|glue|hard N [--mesh-only]

The glued states join the two skins along the first row of nodes ahead of the trailing edge with a strip of adhesive shells. The strip is as thick as that row is
wide (5 to 10 cm), so its stiffness against relative sliding of the skins, G * width / gap, is that of the block of adhesive it stands for. ``soft`` and ``hard``
multiply the adhesive moduli by 0.01 and 100. A sensitivity variant only: the production mesh and the blade file are untouched.
"""
import json
import os
import sys
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "tools")]

import numpy as np  # noqa: E402

FACTOR = {"soft": 0.01, "glue": 1.0, "hard": 100.0}
SIZING = dict(mesher="gmsh", es_range=(0.05, 0.25))


def glue_raw(raw, factor, eta_min=0.2, min_gap=1e-3):
    from tests.support.v2_blade import _inset

    x, el, par = _inset(raw), np.asarray(raw["elements"]), np.asarray(raw["params"])
    skin = np.asarray(raw["surfaces"]) == "skin"
    rows = {}
    for k in np.nonzero(skin & (el >= 0).all(axis=1))[0]:
        te = (par[k, :, 1] < 1e-6) | (par[k, :, 1] > 1 - 1e-6)
        if te.sum() != 2:
            continue
        side = int(np.nanmean(par[k, :, 1]) > 0.5)
        j = next(i for i in range(4) if te[i] and te[(i + 1) % 4])
        a, b, c, d = (int(el[k, (j + i) % 4]) for i in range(4))  # a, b on the edge; c next to b, d next to a
        rows.setdefault(frozenset((a, b)), {})[side] = ({b: c, a: d}, {b: par[k, (j + 1) % 4, 0], a: par[k, j, 0]})
    tables = json.loads(bytes(raw["tables_json"]).decode())
    layups = [list(map(list, l)) for l in tables["layups"]]
    glue = {"E": [4.56e9 * factor] * 3, "nu": [0.49] * 3, "G": [1.52e9 * factor] * 3, "rho": 1100.0}  # "adhesive" of the blade file, which no layer uses
    materials = {**tables["materials"], "te_glue": glue}
    new_el, new_par, new_id, ids, info, skipped = [], [], [], {}, [], 0
    for pair, sides in sorted(rows.items(), key=lambda r: min(r[0])):
        if len(sides) < 2:
            skipped += 1
            continue
        a, b = sorted(pair)
        (m0, eta), (m1, _) = sides[0], sides[1]
        if min(eta.values()) < eta_min:
            continue
        gap = [np.linalg.norm(x[m0[n]] - x[m1[n]]) for n in (a, b)]
        order = [float(np.dot(x[m0[n]] - x[m1[n]], np.asarray(raw["nodes"])[m0[n]] - np.asarray(raw["nodes"])[m1[n]])) for n in (a, b)]
        if min(gap) < min_gap or min(order) <= 0:
            skipped += 1
            continue
        width = float(np.mean([np.linalg.norm(x[m[n]] - x[n]) for m in (m0, m1) for n in (a, b)]))
        key = round(width, 3)
        if key not in ids:
            ids[key] = len(layups)
            layups.append([["te_glue", key, 0.0]])
        new_el.append([m0[a], m0[b], m1[b], m1[a]])
        new_par.append([[eta[a], np.nan], [eta[b], np.nan], [eta[b], np.nan], [eta[a], np.nan]])
        new_id.append(ids[key])
        info.append((float(np.mean(list(eta.values()))), width, float(np.mean(gap)), abs(x[a, 2] - x[b, 2])))
    n = len(new_el)
    out = dict(raw)
    out["elements"] = np.vstack([el, np.asarray(new_el, el.dtype)])
    out["params"] = np.concatenate([par, np.asarray(new_par, par.dtype)])
    out["layup_id"] = np.concatenate([raw["layup_id"], np.asarray(new_id)])
    out["surfaces"] = np.concatenate([np.asarray(raw["surfaces"], object), np.full(n, "te_bond", object)])
    for name in ("normals", "offsets", "areas"):
        v = np.asarray(raw[name])
        out[name] = np.concatenate([v, np.zeros((n, *v.shape[1:]))])
    out["tables_json"] = np.frombuffer(json.dumps({**tables, "layups": layups, "materials": materials}).encode(), dtype=np.uint8)
    q = np.asarray(info)
    table = [[float(v) for v in q[np.argmin(abs(q[:, 0] - e))]] for e in (0.25, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95)]
    return out, {"strips": n, "skipped": skipped, "adhesive_kg": float((q[:, 1] * q[:, 2] * q[:, 3]).sum() * 1100), "eta_width_gap_length": table, "material": glue}


def main(kind, n, mesh_only):
    import l7k_shell as S
    import twist_p1 as tp
    from l7l_rings import mesh_rings, skin_wall_edges
    from l7p_shell import open_te_raw
    from scipy.spatial import cKDTree

    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.elements import ElementFamily
    from aeroelast.solvers.bem.section_contour import ring_section_rotation, ring_tributary_lengths
    from tests.support import v2_blade as V

    mesh0, properties = V.build_v2_blade(0.25, skin_reference="mid", chord_divisions=n, **SIZING)
    print(V.mesh_identity(mesh0), flush=True)
    mesh, info = mesh0, {}
    if kind != "base":
        raw = V.load_raw(0.25, None, (0.0, 1.0), chord_divisions=n, **SIZING)
        changed, info = open_te_raw(raw) if kind == "open" else glue_raw(raw, FACTOR[kind])
        mesh, properties = V.mesh_from_raw(changed, "mid")
    print(kind, json.dumps(info), flush=True)
    if mesh_only:
        return
    X, X0 = np.asarray(mesh.coords_array, float), np.asarray(mesh0.coords_array, float)
    edges0 = skin_wall_edges(mesh0)
    rings0 = [r[np.isin(r, np.unique(edges0))] for r in mesh_rings(mesh0)]
    rings0 = [r for r in rings0 if len(r) >= 8]
    to = cKDTree(X).query(X0)
    assert kind == "open" or to[0].max() < 1e-9, to[0].max()
    span = np.array([0.0, 0.0, 1.0])
    model = {"elements": {"element_family": ElementFamily.SHELL, "span_direction": tuple(span), "properties": properties}}
    asm = MeshAssembler(mesh, model)
    kp = tp.read_keypoints((S.bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    tip = np.array([mesh.node_id_to_index[i] for i in mesh.get_node_set("TipNodes").node_ids])
    r0 = S.bp.ref_axis_mesh(kp, float(X[tip, 2].mean()))[0]
    force = np.zeros((len(X), 3))
    force[tip] = S.min_norm(X[tip] - r0, np.zeros(3), span)
    f = np.zeros(asm.dofs_count)
    for d in range(3):
        f[d::6] = force[:, d]
    K, _, _, free = S.stiffness_pieces(asm, mesh, S.bp.OMEGA, float(S.bp.tp.HUB_RADIUS))
    u = S.Static(asm, K, free).solve(f)
    U = np.column_stack([u[d::6] for d in range(3)])[to[1]]  # on the nodes of the unmodified mesh, so every state is read on the same rings
    twist = [float(ring_section_rotation(X0[r], U[r], span, weights=ring_tributary_lengths(r, edges0, X0))) for r in rings0]
    rec = {"state": kind, "chord_divisions": n, "nodes": len(X), "info": info, "z": [float(X0[r, 2].mean()) for r in rings0], "twist_per_Nm": twist, "tip_work": float(f @ u)}
    out = REPO / f"logs/te_states/shell/{kind}_n{n:g}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(rec) + "\n")
    print("torsion done, work", rec["tip_work"], flush=True)

    from run_s4_rotating_modal import assemble_rotating, classify_modes

    freqs, modes, free = assemble_rotating(MeshAssembler(mesh, model), mesh, 0.0, n_modes=10)
    rec.update(hz=[float(v) for v in freqs], label=[str(v) for v in classify_modes(mesh, modes, free)])
    out.write_text(json.dumps(rec) + "\n")
    print(rec["hz"], rec["label"], flush=True)


if __name__ == "__main__":
    main(sys.argv[1], float(sys.argv[2]), "--mesh-only" in sys.argv)
