"""Where does the peak of the oscillating twist near the tip come from (validation report, chapter 7)?

The two coupled runs (wind shear, uniform wind) store the nodal displacements and forces every 2 s.  This check takes the difference of the two runs, fits its part at
one cycle per turn, and applies that oscillating force to the structure of the run itself: stiffness, centrifugal stiffening and the inertia of the blade.  It does so
twice, with the blade as it is and with every ring of nodes kept from changing shape in its plane (five motions are left free: two displacements, the rotation, and the two terms
that let a ring that is not plane tilt).  The twist is read with ``flat_cut``, the reading of chapter 7.

If the peak disappears with the sections held in shape, it is a change of shape of the section and not a rotation of it.

The same is done for the mean of the run with uniform wind (force at 60 s and centrifugal load) and the two readings of chapter 6, ``box_cut`` and ``flat_cut``:
there the question is the twist of the opposite sign that the box shows near 0.2 R.

The run files store forces in the fixed frame and displacements in the rotating one; the forces are turned back here, and the mean force is compared with the known one.

Usage: tip_twist_shape_check.py <20|30>        writes logs/shell_shear_sign/tip_shape_n<N>.json
"""
import csv
import json
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "tools")]

import l5_oneway_bd_parity as bp  # noqa: E402
import l5tw_t5d_core as frame  # noqa: E402
import l5tw_t5d_cross as cross  # noqa: E402
import l5tw_t98_core as solve  # noqa: E402
import l5tw_t133_split as split  # noqa: E402
import meshio  # noqa: E402
import numpy as np  # noqa: E402
import scipy.sparse as sp  # noqa: E402
from l7l_rings import mesh_rings  # noqa: E402

from aeroelast.solvers.bem.box_cut import BoxCut  # noqa: E402
from aeroelast.solvers.bem.fsi_participant import skin_corner_rows, web_junction_edges  # noqa: E402
from aeroelast.solvers.bem.section_contour import flat_cut_rotation_operator  # noqa: E402

RUNS = {20: ("dyn_shear/n20-11802573", "l5_twoway/t126/cut_n20-11800099"), 30: ("dyn_shear/n30-11802574", "l5_twoway/t126/cut_n30-11800097")}
TIMES = np.arange(42, 61, 2)
RADIUS, HUB = 120.97, 3.97
PENALTY = 1e11


def turned_back(force, angle):
    """Forces of the fixed frame in the rotating one; the axis is y."""
    c, s = np.cos(angle), np.sin(angle)
    return force @ np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])


def add(matrix, rows, cols, vals):
    return (matrix + sp.coo_matrix((vals, (rows, cols)), shape=matrix.shape)).tocsr()


def held_in_shape(mesh, blade, turn=None):
    """Penalty (triplets) on every in-plane motion of a ring except the five that keep its shape; the plane is the one normal to the blade axis."""
    r_, c_, v_ = [], [], []
    turn = frame.cone_rotation(split.PRECONE) if turn is None else turn  # columns: blade axes in the frame of the mesh
    for ring in mesh_rings(mesh):
        if len(ring) < 6:
            continue
        p = blade[ring] - blade[ring].mean(0)
        o, z = np.ones(len(ring)), np.zeros(len(ring))
        free = [np.c_[o, z], np.c_[z, o], np.c_[-p[:, 1], p[:, 0]]]
        if np.ptp(p[:, 2]) > 1e-9:
            free += [np.c_[p[:, 2], z], np.c_[z, p[:, 2]]]
        q = np.linalg.qr(np.column_stack([m.ravel() for m in free]))[0]
        plane = np.kron(np.eye(len(ring)), turn[:, :2])  # mesh components from in-plane ones
        block = PENALTY * plane @ (np.eye(2 * len(ring)) - q @ q.T) @ plane.T
        dofs = (6 * ring[:, None] + np.arange(3)).ravel()
        r_.append(np.repeat(dofs, len(dofs)))
        c_.append(np.tile(dofs, len(dofs)))
        v_.append(block.ravel())
    return np.concatenate(r_), np.concatenate(c_), np.concatenate(v_)


def main(n):
    scratch = Path(os.environ["SCRATCH"])
    shear, uniform = (scratch / r for r in RUNS[n])
    mesh, asm, info = split.solid_system(shear, print)
    points = np.asarray(mesh.coords_array, float)
    blade = frame.to_blade_frame_points(points, split.PRECONE, (0, 0, -HUB))

    moves, forces = [], []
    for t in TIMES:
        a, b = (meshio.read(r / f"results/{t}/fields.vtu") for r in (shear, uniform))
        rest = a.points - a.point_data["U"]
        if t == TIMES[0]:
            order = split._match(rest, points)
        moves.append(a.point_data["U"] - b.point_data["U"])
        forces.append(turned_back(a.point_data["F_AERO"] - b.point_data["F_AERO"], info["omega"] * t))
    mean = turned_back(b.point_data["F_AERO"], info["omega"] * TIMES[-1]).sum(0)
    print("uniform wind, force turned back, kN:", (mean / 1e3).round(1), "expected about 97, 740, 89", flush=True)
    wave = np.linalg.pinv(np.c_[np.ones(len(TIMES)), np.cos(info["omega"] * TIMES), np.sin(info["omega"] * TIMES)])[1:]

    def first(values):
        out = np.zeros((2, len(points), 3))
        out[:, order] = np.tensordot(wave, np.array(values), 1)
        return out

    u_run, f_run = first(moves), first(forces)
    with open(REPO / "docs/validation-report/data/shear_twist.csv") as f:
        rows = [r for r in csv.DictReader(f) if r["source"] == f"N{n}"]
    radius = np.array([float(r["radius_m"]) for r in rows])
    report = np.array([np.hypot(float(r["re_deg"]), float(r["im_deg"])) for r in rows])
    span = frame.cone_rotation(split.PRECONE)[:, 2]
    low = float((points @ span).min())
    cuts = [flat_cut_rotation_operator(points, skin_corner_rows(mesh), span, low + r - HUB) for r in radius]

    turn = frame.cone_rotation(split.PRECONE)
    closed = {i for e in mesh.element_sets["TipCapEls"].elements for i in e.node_ids}
    cap = [mesh.node_id_to_index[i] for i in closed]
    box = BoxCut(points, skin_corner_rows(mesh), web_junction_edges(mesh, mesh), span, np.cross(turn[:, 1], span), float((points[cap] @ span).min()))
    boxes = [box.operator(low + r - HUB) for r in radius]

    def read(ops, u):
        return np.array([np.degrees((g[1] * u[g[0]]).sum()) if g else np.nan for g in ops])

    def amplitude(u):
        return np.hypot(*(read(cuts, part) for part in u))

    K, free, spin = cross.rotating_system(asm, mesh, bp)
    M = asm._rust.assemble_m()
    still = add(K, np.asarray(M[0]), np.asarray(M[1]), -info["omega"] ** 2 * np.asarray(M[2]))  # steady oscillation: M a = -omega^2 M u
    out = {"run, chapter 7": report, "run, stored field": amplitude(u_run)}
    u_mean, f_mean = np.zeros_like(points), np.zeros_like(points)
    u_mean[order] = b.point_data["U"]
    f_mean[order] = turned_back(b.point_data["F_AERO"], info["omega"] * TIMES[-1])
    mean = {"run, box": read(boxes, u_mean), "run, skin": read(cuts, u_mean)}
    for name, matrix in (("as built", K), ("held in shape", add(K, *held_in_shape(mesh, blade)))):
        solver = solve.FactoredSolver(asm, matrix, free)
        f = spin.copy()
        f.reshape(-1, 6)[:, :3] += f_mean
        u = solver.solve(f).reshape(-1, 6)[:, :3]
        mean |= {f"{name}, box": read(boxes, u), f"{name}, skin": read(cuts, u)}
        del solver
    print("mean load, twist in deg\nr/R   ", "  ".join(mean))
    for k, r in enumerate(radius):
        if k % 2 == 0:
            print(f"{r / RADIUS:.3f} ", "  ".join(f"{v[k]:+.3f}" for v in mean.values()), flush=True)
    for name, matrix in (("as built", still), ("held in shape", add(still, *held_in_shape(mesh, blade)))):
        solver = solve.FactoredSolver(asm, matrix, free)
        u = []
        for part in f_run:
            f = np.zeros(6 * len(points))
            f.reshape(-1, 6)[:, :3] = part
            u.append(solver.solve(f).reshape(-1, 6)[:, :3].copy())
        out[name] = amplitude(u)
        del solver
    print("r/R   ", "  ".join(out))
    for k, r in enumerate(radius):
        if r / RADIUS > 0.8 or k % 5 == 0:
            print(f"{r / RADIUS:.3f} ", "  ".join(f"{v[k]:.3f}" for v in out.values()))
    target = REPO / f"logs/shell_shear_sign/tip_shape_n{n}.json"
    tidy = lambda d: {k: [None if np.isnan(x) else float(x) for x in v] for k, v in d.items()}  # noqa: E731
    target.write_text(json.dumps({"radius_m": radius.tolist(), "oscillation": tidy(out), "mean": tidy(mean)}) + "\n")


if __name__ == "__main__":
    main(int(sys.argv[1]))
