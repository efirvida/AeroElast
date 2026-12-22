"""L5 two-way T105, M2: the canonical box as a 3D SOLID in CalculiX (the arbiter: it shares no element, no formulation and no section theory with the shell).

* ``lattice_mesh``: structured quadratic hexahedra (C3D20R) from tensor grid lines (x, y), graded rows (z) and a keep-mask of the (x, y) cells; midside nodes by the doubled lattice
  (node (i2, j2, k2) with at most one odd index per element node); positions ``(x s(z), y s(z), z)`` (homothetic taper) so every row is the root section scaled.
* ``build(level, tapered)``: the box of README section 1 (walls centred on the mid-line rectangle: x-lines ``x_L -+ t_L/2``, ``x_R -+ t_R/2``, y-lines ``-+a/2 -+ t_f/2``, the cells inside
  the inner rectangle removed), mesh level of addendum 1 section 2.
* ``write_inp``: clamped root (u_x = u_y = u_z = 0), tip nodes in ``*RIGID BODY`` (reference node R at ``ref_xyz``, rotation node ROT whose dofs 1 - 3 carry the moment about R), one
  ``*STEP`` per load case (force on R dofs 1 - 3, moment on ROT dofs 1 - 3), ``*NODE FILE, U``; ``run_ccx``; ``read_frd`` (every step's displacement block).
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t105_core as C  # noqa: E402

CCX = "/scratch/leahk/eduardo.donestevez/venv/bin/ccx"
# C3D20 node order (Abaqus / CalculiX): corners 1-8, midsides 9-12 (bottom 1-2, 2-3, 3-4, 4-1), 13-16 (top), 17-20 (vertical 1-5, 2-6, 3-7, 4-8); offsets in the doubled lattice
_OFFS = [(0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 2, 0), (0, 0, 2), (2, 0, 2), (2, 2, 2), (0, 2, 2),
         (1, 0, 0), (2, 1, 0), (1, 2, 0), (0, 1, 0), (1, 0, 2), (2, 1, 2), (1, 2, 2), (0, 1, 2),
         (0, 0, 1), (2, 0, 1), (2, 2, 1), (0, 2, 1)]


def _doubled(lines) -> np.ndarray:
    lines = np.asarray(lines, float)
    out = np.empty(2 * len(lines) - 1)
    out[0::2] = lines
    out[1::2] = 0.5 * (lines[1:] + lines[:-1])
    return out


def lattice_mesh(x_lines, y_lines, z_rows, keep, scale) -> dict:
    """Hexahedral C3D20 mesh of the tensor grid cells with ``keep[i, j]``; ``scale(z)`` multiplies x and y.  Returns nodes (N, 3), elems (M, 20) 0-based, ``ids`` (lattice -> node), root / tip node arrays."""
    X2, Y2, Z2 = _doubled(x_lines), _doubled(y_lines), _doubled(z_rows)
    nx, ny, nz = len(x_lines) - 1, len(y_lines) - 1, len(z_rows) - 1
    keep = np.asarray(keep, bool)
    ids = -np.ones((len(X2), len(Y2), len(Z2)), dtype=np.int64)
    elems = []
    for k in range(nz):
        for i in range(nx):
            for j in range(ny):
                if not keep[i, j]:
                    continue
                el = [(2 * i + o[0], 2 * j + o[1], 2 * k + o[2]) for o in _OFFS]
                elems.append(el)
    n_used = np.zeros(ids.shape, bool)
    for el in elems:
        for a in el:
            n_used[a] = True
    idx = np.argwhere(n_used)
    ids[tuple(idx.T)] = np.arange(len(idx))
    zz = Z2[idx[:, 2]]
    s = np.asarray(scale(zz), float)
    nodes = np.column_stack([X2[idx[:, 0]] * s, Y2[idx[:, 1]] * s, zz])
    E = np.array([[ids[a] for a in el] for el in elems], dtype=np.int64)
    return {"nodes": nodes, "elems": E, "ids": ids, "lattice_idx": idx, "root": np.flatnonzero(idx[:, 2] == 0), "tip": np.flatnonzero(idx[:, 2] == 2 * nz), "z_rows": np.asarray(z_rows, float)}


def box_grid(level: str):
    """x-lines, y-lines and the keep mask of the box at root scale (addendum 1 section 2)."""
    lv = C.LEVELS[level]
    n_le, n_te, n_fl = lv["solid"]
    h = lv["h_in"]
    xl, xr = -C.B_MID / 2, C.B_MID / 2
    x0, x1, x2, x3 = xl - C.T_LE / 2, xl + C.T_LE / 2, xr - C.T_TE / 2, xr + C.T_TE / 2
    n_xi = int(np.ceil((x2 - x1) / h - 1e-9))
    xs = np.concatenate([np.linspace(x0, x1, n_le + 1), np.linspace(x1, x2, n_xi + 1)[1:], np.linspace(x2, x3, n_te + 1)[1:]])
    y0, y1, y2, y3 = -C.A_MID / 2 - C.T_FL / 2, -C.A_MID / 2 + C.T_FL / 2, C.A_MID / 2 - C.T_FL / 2, C.A_MID / 2 + C.T_FL / 2
    n_yi = int(np.ceil((y2 - y1) / h - 1e-9))
    ys = np.concatenate([np.linspace(y0, y1, n_fl + 1), np.linspace(y1, y2, n_yi + 1)[1:], np.linspace(y2, y3, n_fl + 1)[1:]])
    keep = np.ones((len(xs) - 1, len(ys) - 1), bool)
    keep[n_le:n_le + n_xi, n_fl:n_fl + n_yi] = False
    return xs, ys, keep


def build(level: str, tapered: bool = True) -> dict:
    xs, ys, keep = box_grid(level)
    z = C.graded_rows(C.LEVELS[level]["n_z"], tapered)
    m = lattice_mesh(xs, ys, z, keep, lambda zz: C.scale(zz, tapered))
    m.update({"level": level, "tapered": tapered})
    return m


def write_inp(path, mesh: dict, cases: dict, ref_xyz, E: float = C.E, nu: float = C.NU) -> Path:
    """``cases``: ``{name: (force_xyz at R, moment_xyz about R)}`` -> one step each.  Returns the path."""
    path = Path(path)
    nodes, elems = mesh["nodes"], mesh["elems"]
    n = len(nodes)
    r_id, rot_id = n + 1, n + 2
    lines = ["*HEADING", "T105 canonical box", "*NODE, NSET=NALL"]
    lines += [f"{i + 1}, {p[0]:.12e}, {p[1]:.12e}, {p[2]:.12e}" for i, p in enumerate(nodes)]
    lines += [f"{r_id}, {ref_xyz[0]:.12e}, {ref_xyz[1]:.12e}, {ref_xyz[2]:.12e}", f"{rot_id}, {ref_xyz[0]:.12e}, {ref_xyz[1]:.12e}, {ref_xyz[2]:.12e}"]
    lines.append("*ELEMENT, TYPE=C3D20R, ELSET=EALL")
    for i, el in enumerate(elems):
        e = el + 1
        lines.append(f"{i + 1}, " + ", ".join(map(str, e[:15])))
        lines.append(", ".join(map(str, e[15:])))
    lines += ["*MATERIAL, NAME=MAT", "*ELASTIC", f"{E:.12e}, {nu}", "*SOLID SECTION, ELSET=EALL, MATERIAL=MAT"]

    def nset(name, arr):
        out = [f"*NSET, NSET={name}"]
        a = (np.asarray(arr) + 1).tolist()
        out += [", ".join(map(str, a[i:i + 12])) for i in range(0, len(a), 12)]
        return out

    lines += nset("ROOT", mesh["root"]) + nset("TIP", mesh["tip"])
    lines += ["*BOUNDARY", "ROOT, 1, 3", f"*RIGID BODY, NSET=TIP, REF NODE={r_id}, ROT NODE={rot_id}"]
    for F, M in cases.values():
        lines += ["*STEP", "*STATIC", "*CLOAD, OP=NEW"]
        for d in range(3):
            if F[d] != 0.0:
                lines.append(f"{r_id}, {d + 1}, {F[d]:.12e}")
            if M[d] != 0.0:
                lines.append(f"{rot_id}, {d + 1}, {M[d]:.12e}")
        lines += ["*NODE FILE", "U", "*END STEP"]
    path.write_text("\n".join(lines) + "\n")
    return path


def run_ccx(inp: Path, threads: int = 1) -> subprocess.CompletedProcess:
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), CCX_NPROC_EQUATION_SOLVER=str(threads), NUMBER_OF_CPUS=str(threads))
    r = subprocess.run([CCX, Path(inp).stem], cwd=Path(inp).parent, capture_output=True, text=True, env=env)
    if r.returncode != 0 or not Path(inp).with_suffix(".frd").exists():
        raise RuntimeError(f"ccx failed (rc {r.returncode}):\n{(r.stdout + r.stderr)[-2000:]}")
    return r


def read_frd(frd: Path, n_steps: int) -> list[np.ndarray]:
    """Displacement blocks of the FRD, one array ``(max_node_id + 1, 3)`` per step (fixed-width fields; ``tests/support/ccx_io.parse_frd_disp`` keeps only the last block)."""
    blocks, cur, active = [], None, False
    with open(frd, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(" -4") and "DISP" in line:
                cur, active = [], True
                continue
            if active:
                if line.startswith(" -1"):
                    cur.append((int(line[3:13]), float(line[13:25]), float(line[25:37]), float(line[37:49])))
                elif line.startswith(" -3"):
                    blocks.append(cur)
                    active = False
    out = []
    for b in blocks:
        a = np.array(b)
        U = np.zeros((int(a[:, 0].max()) + 1, 3))
        U[a[:, 0].astype(int)] = a[:, 1:]
        out.append(U)
    if len(out) != n_steps:
        raise RuntimeError(f"{len(out)} displacement blocks in {frd}, expected {n_steps}")
    return out
