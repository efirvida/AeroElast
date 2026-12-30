"""Read the section rotation of stored coupled runs with every ``bem.twist_estimator`` value, and measure ``box_cut`` against its criteria.

Criteria C1 - C8 and the reasons behind them: ``odd/tasks/box-twist-read.md``.  Nothing is solved and no coupled run is started: the
mean displacement field of a run (``logs/l5_twoway/t128/cut_<mesh>/long/means.npz``) is read again.

    python tools/boxread_eval.py run --mesh n20 --cache <dir>      # 10 - 20 min: mesh, participant, reads -> <dir>/reads_n20.json
    python tools/boxread_eval.py run --mesh n30 --cache <dir>
    python tools/boxread_eval.py report --cache <dir> --out logs/box_twist_read     # table.md, twist.png

``aeroelast`` must come from the tree under test; the path is printed.
"""

from __future__ import annotations

import argparse
import json
import os
import pickle
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
SCRATCH = Path(os.environ.get("SCRATCH", "/nonexistent"))
RUNS = {"n20": "l5_twoway/t126/cut_n20-11800099", "n30": "l5_twoway/t126/cut_n30-11800097"}
MEANS = "logs/l5_twoway/t128/cut_{}/long/means.npz"
BEAM = "logs/l5_twoway/t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat"
R_ROTOR = 120.97
ESTIMATORS = ("flat_cut", "ring", "box_skin", "box_cut")
PHI = 0.05  # rad, the panel rotation of C3
TIP_TWIST = np.radians(5.0)  # C4a


def build_mesh(name: str, cfg: dict, case: Path, cache: Path):
    """``(coupling mesh, full mesh, carbon)``; ``carbon`` = midpoints of the skin elements whose laminate holds a carbon layer (the spar caps)."""
    path = cache / f"mesh_{name}.pkl"
    if path.exists():
        return pickle.loads(path.read_bytes())
    import aeroelast.core.mesh.gmsh_blade as gb
    from aeroelast.cli.run_bem_fsi import _build_mesh

    seen = {}
    original = gb.mesh_from_arrays

    def spy(arrays, *args, **kwargs):
        seen.update(arrays)
        return original(arrays, *args, **kwargs)

    gb.mesh_from_arrays = spy
    try:
        mesh, full, _ = _build_mesh(cfg, case)
    finally:
        gb.mesh_from_arrays = original
    layups = json.loads(bytes(seen["tables_json"]).decode())["layups"]
    has_carbon = np.array([any("carbon" in layer[0].lower() for layer in layup) for layup in layups])
    pick = has_carbon[seen["layup_id"]] & (np.asarray([str(s) for s in seen["surfaces"]]) == "skin")
    coords = full.coords_array  # the arrays keep the node order of the full mesh
    if len(coords) != len(seen["nodes"]):
        raise RuntimeError("the full mesh does not have the nodes of the mesher arrays")
    carbon = np.array([coords[row[row >= 0]].mean(axis=0) for row in np.asarray(seen["elements"])[pick]])
    sys.setrecursionlimit(100000)
    path.write_bytes(pickle.dumps((mesh, full, carbon)))
    return mesh, full, carbon


def set_estimator(participant, name: str) -> None:
    participant._bem_cfg["twist_estimator"] = name
    participant._init_twist_estimator()


def torsion_beyond(height: float, coords, force, box) -> float:
    """Magnitude of the twist [deg] a beam gains from ``height`` to the tip under the stored nodal forces: the integral of T / GJ, GJ of the SONATA beam (a plausibility bound)."""
    lines = (REPO / BEAM).read_text().splitlines()
    eta, gj = [], []
    for i, line in enumerate(lines):
        words = line.split()
        if len(words) == 1 and len(lines[i + 1].split() if i + 1 < len(lines) else []) == 6:
            eta.append(float(words[0]))
            gj.append(float(lines[i + 6].split()[5]))
    x, y, z = coords @ box.chord, coords @ box.normal, coords @ box.span
    fx, fy = force @ box.chord, force @ box.normal
    heights = np.arange(height, 116.9, 0.1)
    torque = []
    for h in heights:
        outer, near = z > h, np.abs(z - h) < 0.3
        middle = 0.5 * (y[near].max() + y[near].min())
        torque.append(np.sum(x[outer] * fy[outer] - (y[outer] - middle) * fx[outer]))
    return float(np.degrees(np.abs(np.sum(np.array(torque) / np.interp(heights / 117.0, eta, gj)) * 0.1)))


def reads(participant, field: np.ndarray) -> np.ndarray:
    """Section rotation of every strip about the span [rad], mesh sense."""
    table = participant._section_kinematics_table(field)
    return np.array([participant._strip_rotation(field, k, table) for k in range(len(participant._strip_centres))])


def panel_leak(box, coords: np.ndarray, height: float, nodes: np.ndarray) -> np.ndarray:
    """Displacement of ``nodes`` when the trailing panel turns by ``PHI`` about the aft edge of the box window, surface by surface (C3)."""
    from scipy.spatial import cKDTree

    x, y, z = coords[nodes] @ box.chord, coords[nodes] @ box.normal, coords[nodes] @ box.span
    heights = height + np.linspace(-0.5, 0.5, 11)
    hinges = np.full((len(heights), 2, 2), np.nan)  # height x surface x (x, y)
    for i, h in enumerate(heights):
        contour = box.contour(h)
        if contour is None:
            continue
        for surface in (0, 1):
            on = contour.upper == bool(surface)
            j = np.argmin(contour.x[on])
            hinges[i, surface] = contour.x[on][j], contour.y[on][j]
    ok = np.isfinite(hinges).all(axis=(1, 2))
    _, _, cx, cy, _ = box._cut(height)
    upper = box._is_upper(cx, cy)[cKDTree(np.column_stack([cx.mean(axis=1), cy.mean(axis=1)])).query(np.column_stack([x, y]))[1]].astype(int)
    hinge = np.array([[np.interp(zi, heights[ok], hinges[ok, s, c]) for c in (0, 1)] for zi, s in zip(z, upper, strict=True)])
    dx, dy = x - hinge[:, 0], y - hinge[:, 1]
    aft = dx < 0.0
    return PHI * aft[:, None] * (dx[:, None] * box.normal - dy[:, None] * box.chord)


def run(name: str, cache: Path) -> None:
    import yaml
    from scipy.spatial import cKDTree

    import aeroelast
    from aeroelast.solvers.bem import fsi_participant as fp
    from aeroelast.solvers.bem.box_cut import BoxContour, BoxCut

    print("aeroelast", aeroelast.__file__, flush=True)
    case = SCRATCH / RUNS[name] / "case/fluid.yaml"
    cfg = yaml.safe_load(case.read_text())
    cfg["config_file"] = str(case.parent / cfg["config_file"])
    cfg["output"]["folder"] = str(cache / "unused")
    mesh, full, carbon = build_mesh(name, cfg, case, cache)
    participant = fp.build_from_config(mesh, cfg, viz_mesh=full)
    means = np.load(REPO / MEANS.format(name))
    distance, index = cKDTree(means["X"]).query(participant._ref_coords)
    if distance.max() > 1e-6 or len(np.unique(index)) != len(index):
        raise RuntimeError(f"the stored field is not on this mesh: largest node distance {distance.max():.2e} m")
    field = means["U"][index]
    coords, span, centres = participant._ref_coords, participant._span_dir, participant._strip_centres
    n = len(centres)
    fed = np.radians(means["strips"][:, list(means["strip_cols"]).index("twist[deg]")])
    out: dict = {"mesh": name, "run": RUNS[name], "aeroelast": aeroelast.__file__, "node_distance_m": float(distance.max()), "centre_m": centres.tolist(),
                 "ref_r_m": participant._ref_r.tolist(), "elastic_deg": {}, "fallback": {}}

    z = coords @ span
    chord = np.cross(participant._normal_dir, span)
    normal = np.cross(span, chord)
    axis = np.polynomial.Polynomial.fit(z, coords @ normal, 6)(z)  # a smooth prebent axis for C4a
    rigid = np.cross([0.011, -0.023, 0.017], coords - coords.mean(axis=0)) + [0.5, -0.1, 0.2]
    theta = lambda h: TIP_TWIST * (h / 117.0) ** 2  # noqa: E731
    smooth = theta(z)[:, None] * ((coords @ chord)[:, None] * normal - (coords @ normal - axis)[:, None] * chord)
    out["rigid_error_rad"], out["smooth_error_deg"] = {}, {}
    for estimator in ESTIMATORS:
        set_estimator(participant, estimator)
        _, twist = participant._compute_deformed_geometry(field)
        out["elastic_deg"][estimator] = np.degrees(twist - participant._ref_twist).tolist()
        np.save(cache / f"twist_{name}_{estimator}.npy", twist)
        out["fallback"][estimator] = [int(k) for k in participant.flat_cut_fallback_strips or participant.box_skin_fallback_strips or participant.box_cut_fallback_strips]
        out["rigid_error_rad"][estimator] = np.abs(reads(participant, rigid) - np.array([0.011, -0.023, 0.017]) @ span).tolist()
        out["smooth_error_deg"][estimator] = np.degrees(reads(participant, smooth) - theta(centres)).tolist()
        if estimator == "flat_cut":
            out["fed_minus_reread_deg"] = float(np.degrees(np.abs(twist - fed)).max())
            flat = list(participant._strip_cut_operators)

    corners = fp.skin_corner_rows(mesh)
    index_of = mesh.node_id_to_index
    cap_nodes = [index_of[i] for element in full.element_sets["TipCapEls"].elements for i in element.node_ids if i in index_of]
    tip_height = float(z[cap_nodes].min())
    box = BoxCut(coords, corners, fp.web_junction_edges(mesh, full), span, chord, tip_height)
    middle = np.array([coords[row[row >= 0]].mean(axis=0) for row in corners])
    on_cap = cKDTree(carbon).query(middle)[0] < 1e-6
    out["carbon_elements"], out["web_heights_m"] = int(on_cap.sum()), box.full_heights[[0, -1]].tolist()
    sign = participant._twist_mesh_to_bem
    rows = {k: [None] * n for k in ("window_m", "cap_share", "leak_pct", "leak_flat_pct", "box_slope_deg", "box_slide_deg", "skin_slope_deg", "skin_slide_deg",
                                    "cap_edges_deg", "planes_held_deg", "gain_ratio", "local_deg")}
    end = box.window(float(box.full_heights[-1]))
    everything = np.array([[-np.inf, np.inf]] * 2)
    value = lambda gains, nodes, u: sign * float(np.degrees(np.sum(gains * u[nodes])))  # noqa: E731
    for k, h in enumerate(centres):
        contour = box.contour(float(h))
        if contour is None:
            continue
        rows["window_m"][k] = box.window(float(h)).tolist()
        rows["cap_share"][k] = float(contour.weight[on_cap[contour.element]].sum() / contour.weight.sum())
        nodes, slope, slide = contour.affine_gains(box.chord, box.normal)
        rows["local_deg"][k] = value(0.5 * (slope + slide), nodes, field)  # the box window cut at the strip itself, also beyond box_end (the rejected read)
        rows["box_slope_deg"][k], rows["box_slide_deg"][k] = value(slope, nodes, field), value(slide, nodes, field)
        moved = np.zeros_like(coords)
        near = np.unique(np.concatenate([nodes, flat[k][0]]))
        moved[near] = panel_leak(box, coords, float(h), near)
        rows["leak_pct"][k] = 100.0 * float(np.sum(0.5 * (slope + slide) * moved[nodes])) / PHI
        rows["leak_flat_pct"][k] = 100.0 * float(np.sum(flat[k][1] * moved[flat[k][0]])) / PHI
        rows["gain_ratio"][k] = float(np.linalg.norm(0.5 * (slope + slide)) / np.linalg.norm(flat[k][1]))
        whole = box.contour(float(h), everything)
        nodes, slope, slide = whole.affine_gains(box.chord, box.normal)
        rows["skin_slope_deg"][k], rows["skin_slide_deg"][k] = value(slope, nodes, field), value(slide, nodes, field)
        cap = on_cap[whole.element]
        nodes, slope, slide = BoxContour(*(getattr(whole, f)[cap] for f in BoxContour.__dataclass_fields__)).affine_gains(box.chord, box.normal)
        rows["cap_edges_deg"][k] = value(0.5 * (slope + slide), nodes, field)
        if h > box.full_heights[-1]:
            nodes, slope, slide = box.contour(float(h), end).affine_gains(box.chord, box.normal)
            rows["planes_held_deg"][k] = value(0.5 * (slope + slide), nodes, field)
    out |= rows
    out["box_end_m"], out["tip_height_m"] = box.box_end, box.tip_height
    out["anchors"] = {}
    for label, h in (("box_end", box.box_end), ("tip", box.tip_height)):
        contour = box.contour(h)
        nodes, slope, slide = contour.affine_gains(box.chord, box.normal)
        moved = np.zeros_like(coords)
        moved[nodes] = panel_leak(box, coords, h, nodes)
        whole = box.contour(h, everything).affine_gains(box.chord, box.normal)
        out["anchors"][label] = {"slope_deg": value(slope, nodes, field), "slide_deg": value(slide, nodes, field), "box_deg": value(0.5 * (slope + slide), nodes, field),
                                 "skin_slope_deg": value(whole[1], whole[0], field), "skin_slide_deg": value(whole[2], whole[0], field),
                                 "leak_pct": 100.0 * float(np.sum(0.5 * (slope + slide) * moved[nodes])) / PHI, "cap_share": float(contour.weight[on_cap[contour.element]].sum() / contour.weight.sum())}
    out["box_end_sensitivity_deg"] = {f"{h:.1f}": value(box._read(h)[1], box._read(h)[0], field) for h in (109.0, 109.5, 110.0, 110.5, 111.0, 111.5)}
    out["beam_twist_beyond_box_end_deg"] = torsion_beyond(box.box_end, coords, means["F"][index], box)
    heights = np.arange(box.full_heights[-1] - 0.5, box.full_heights[-1] + 0.5, 0.01)
    out["sweep"] = {"height_m": heights.tolist(), "box_cut_deg": [value(op[1], op[0], field) for op in (box.operator(float(h)) for h in heights)]}
    fine = np.arange(105.0, 117.0, 0.05)
    ops = [(h, box.operator(float(h)), box._read(float(h))) for h in fine]
    out["fine"] = {"height_m": [float(h) for h, _, _ in ops], "box_cut_deg": [value(op[1], op[0], field) for _, op, _ in ops],
                   "local_deg": [value(op[1], op[0], field) for _, _, op in ops]}
    (cache / f"reads_{name}.json").write_text(json.dumps(out, indent=1) + "\n")
    print("done", name, flush=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("action", choices=("run", "report"))
    parser.add_argument("--mesh", choices=tuple(RUNS))
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.action == "run":
        run(args.mesh, args.cache)
    else:
        report(args.cache, args.out)


if __name__ == "__main__":
    main()
