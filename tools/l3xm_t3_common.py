"""Shared pieces of the L3 cross-model T3 runs (odd/tasks/l3-cross-model-multiblade.md, T3, S1 c): CalculiX vs the shell on the
SAME mesh (gmsh chord-scaled N20, AR 1, official windIO v2 IEA-15 yaml, skin on the mid-surface) and the SAME material.

Everything that both the shell side (``l3xm_t3_shell.py``) and the CalculiX side (``l3xm_t3_ccx.py``) must agree on lives here:
the mesh configuration, the S-2 load vectors (replicating ``tools/run_s2_static_cases.py::run_shell_case`` and the test
``tests/validation/blade/v2/test_v2_iea15mw_s2_static_prescribed.py::_run``), the tip readings of that test, the FRD block reader,
the deck writer around ``write_ccx_mesh`` and the mode classifier of ``tools/run_s4_rotating_modal.py``.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tools"))

N_CHORD = "20"
# The S-4 / S-2 tests call build_v2_blade(0.25, skin_reference="mid"); the chord-scaled N comes from this variable.
os.environ.setdefault("V2_BLADE_CHORD_DIVISIONS", N_CHORD)
if os.environ["V2_BLADE_CHORD_DIVISIONS"] != N_CHORD:
    raise SystemExit(f"T3 is defined on N{N_CHORD}; V2_BLADE_CHORD_DIVISIONS={os.environ['V2_BLADE_CHORD_DIVISIONS']!r}")

OUT_DIR = ROOT / "logs" / "l3xm" / "t3"
BIG_DIR = Path(os.environ.get("SCRATCH", "/tmp")) / "tmp" / "l3xm_t3"  # npz of fields/modes: outside the repo

RPM_RATED = 7.56
N_MODES = 12  # as the S-4 test (_measure_families, n_modes=12)

# S-2 constants of the test (tests/validation/blade/v2/test_v2_iea15mw_s2_static_prescribed.py)
GRAVITY = (0.0, -9.81, 0.0)
TIP_FORCE_N = 1.0e6
DISTRIB_Q_NM = 5.0e3
N_SLICES = 60
LOADS = {
    "LC1": {"name": "LC1_gravity", "type": "gravity", "comp": 1},
    "LC2": {"name": "LC2_tip_flap", "type": "tip", "value": (0.0, TIP_FORCE_N, 0.0), "comp": 1},
    "LC3": {"name": "LC3_tip_edge", "type": "tip", "value": (TIP_FORCE_N, 0.0, 0.0), "comp": 0},
    "LC4": {"name": "LC4_distributed", "type": "distributed", "value": (0.0, DISTRIB_Q_NM, 0.0), "comp": 1},
}
# OpenFAST v5.0.0 BeamDyn p60, linear static (test constants _BD_STATIC_UY / _BD_STATIC_LC3_UX): the dominant tip component [m]
BD_STATIC = {"LC1": -2.231483, "LC2": 82.273278, "LC3": 34.469441, "LC4": 9.062631}
# S-4 v2 test targets (OpenFAST v5.0.0 BeamDyn p20 MBC3 collective; 2E from the parked BD deck of the task statement)
BD_MODES = {"parked": {"1F": 0.507082680, "1E": 0.693376286, "2F": 1.480900161, "2E": 2.13656},
            "rated": {"1F": 0.532003414, "1E": 0.699413448, "2F": 1.508057474}}
FAMILIES = (("1F", "flap", 1), ("1E", "edge", 1), ("2F", "flap", 2), ("2E", "edge", 2))


def build_mesh():
    """(mesh, properties, identity line) exactly as the S-4 / S-2 tests build it (env N20 in force)."""
    from tests.support.v2_blade import build_v2_blade, mesh_identity

    mesh, props = build_v2_blade(0.25, skin_reference="mid")
    return mesh, props, mesh_identity(mesh)


def element_counts(mesh):
    n3 = sum(1 for e in mesh.elements if len(e.nodes) == 3)
    return {"quad_S8R": len(mesh.elements) - n3, "tri_S6": n3}


def tip_indices(mesh):
    idx = mesh.node_id_to_index
    return np.array(sorted(idx[nid] for nid in mesh.get_node_set("TipNodes").nodes), dtype=int)


def nodal_forces(mesh, lc):
    """(n, 3) nodal force array of load case ``lc`` (LC2-LC4); the same vector the shell test applies.

    LC2/LC3: 1 MN over the TipNodes ring with the ``arc`` weights (``ring_arc_weights``); LC4: 5 kN/m over 60 z-slices with the
    ``area`` (tributary-area) share, as ``run_shell_case`` does.  LC1 is a body force (no nodal vector)."""
    import run_s2_static_cases as s2c

    spec = LOADS[lc]
    coords = np.asarray(mesh.coords_array, float)
    f = np.zeros((len(coords), 3))
    if spec["type"] == "tip":
        tip = tip_indices(mesh)
        ring, w = s2c.ring_arc_weights(mesh, tip)
        f[ring] = np.outer(w / w.sum(), np.asarray(spec["value"], float))
    elif spec["type"] == "distributed":
        z = coords[:, 2]
        q = np.asarray(spec["value"], float)
        edges = np.linspace(z.min(), z.max(), N_SLICES + 1)
        area = s2c.nodal_areas(mesh)
        for a, b in zip(edges[:-1], edges[1:], strict=True):
            mask = (z >= a) & (z < b) if b < z.max() else (z >= a) & (z <= b)
            idxs = np.nonzero(mask)[0]
            if len(idxs) == 0:
                continue
            share = area[idxs] / area[idxs].sum()
            f[idxs] += np.outer(share, q * (b - a))
    else:
        raise ValueError(f"{lc} has no nodal force vector")
    return f


def tip_readings(mesh, u3):
    """The three tip readings of the S-2 test (``_tip_results``) for an (n, 3) displacement array.

    ``ring``: arc-weighted TipNodes ring mean (the asserted metric); ``node``: single argmax-z node; ``ring_plain``: unweighted mean."""
    import run_s2_static_cases as s2c

    coords = np.asarray(mesh.coords_array, float)
    tip = tip_indices(mesh)
    ring, w = s2c.ring_arc_weights(mesh, tip)
    return {"ring": ((w[:, None] * u3[ring]).sum(axis=0) / w.sum()).tolist(),
            "node": u3[int(np.argmax(coords[:, 2]))].tolist(),
            "ring_plain": u3[tip].mean(axis=0).tolist()}


# --------------------------------------------------------------------------------------------- CalculiX side
def parse_frd_disp_blocks(frd: Path, n_nodes: int):
    """All DISP blocks of an FRD file as a list of (n_nodes, 3) arrays (corner nodes 1..n_nodes; midside labels are ignored).

    Same fixed-width reading as ``tests.support.ccx_io.parse_frd_disp`` (node in columns 4-13, components in 12-wide fields), which
    only returns the LAST block; modes and multi-step runs need every block, in file order."""
    blocks, cur = [], None
    with open(frd, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(" -4") and "DISP" in line.upper():
                cur = np.full((n_nodes, 3), np.nan)
                blocks.append(cur)
                continue
            if cur is None:
                continue
            if line.startswith(" -3"):
                cur = None
                continue
            if line.startswith(" -1"):
                nid = int(line[3:13])
                if 1 <= nid <= n_nodes:
                    cur[nid - 1] = (float(line[13:25]), float(line[25:37]), float(line[37:49]))
    return blocks


def deck_prefix(mesh, props, deck: Path) -> str:
    """Model-data part of the deck written by ``write_ccx_mesh`` (quadratic S8R/S6 + ``*SHELL SECTION, COMPOSITE``, per-ply), cut
    before its own ``*BOUNDARY``/``*STEP`` so that this module's steps replace the writer's.  Node labels of the deck are the mesh
    node index + 1 (checked against ``mesh.coords_array`` by ``check_labels``)."""
    from aeroelast.core.mesh.io.writers import write_ccx_mesh

    write_ccx_mesh(mesh, str(deck), properties=props, boundary_nodeset="RootNodes", solver_type="Modal", num_modes=N_MODES,
                   quadratic=True, span_direction=(0.0, 0.0, 1.0))
    lines = deck.read_text().splitlines(keepends=True)
    cut = next(i for i, ln in enumerate(lines) if ln.startswith("*BOUNDARY"))
    while cut > 0 and lines[cut - 1].startswith("**"):
        cut -= 1
    return "".join(lines[:cut])


def check_labels(mesh, msh: Path) -> int:
    """Assert deck node ``i + 1`` is ``mesh.coords_array[i]`` (reads the first ``n`` node lines of the .msh); returns n checked."""
    coords = np.asarray(mesh.coords_array, float)
    n = 0
    with open(msh) as fh:
        for ln in fh:
            if ln.startswith("*NODE"):
                break
        for ln in fh:
            if ln.startswith("*"):
                break
            p = ln.split(",")
            i = int(p[0])
            if i > len(coords):
                break
            if np.abs(np.array([float(v) for v in p[1:4]]) - coords[i - 1]).max() > 2e-4:  # the deck prints 7 significant digits (z ~ 117 m: 1e-4)
                raise AssertionError(f"deck node {i} != mesh node {i - 1}")
            n += 1
    if n != len(coords):
        raise AssertionError(f"checked {n} of {len(coords)} nodes")
    return n


SETS = ("EALLOUTERSHELLELS", "EALLWEBELS")  # skin and web element sets: their union is every element


def dload_block(kind: str, *args: float, zero_gravity: bool = False) -> str:
    """``*DLOAD, OP=NEW`` over every element (skin + web sets)."""
    out = "*DLOAD, OP=NEW\n"
    for s in SETS:
        if kind == "GRAV":
            g = 0.0 if zero_gravity else 9.81
            out += f"{s}, GRAV, {g:.6f}, 0., -1., 0.\n"
        elif kind == "CENTRIF":
            out += f"{s}, CENTRIF, {args[0]:.12e}, 0., 0., 0., 0., 1., 0.\n"
    return out


def cload_block(f3: np.ndarray | None, dummy_label: int | None = None) -> str:
    """``*CLOAD, OP=NEW`` from an (n, 3) nodal force array (label = index + 1); ``None`` writes a zero load that only clears the previous step's."""
    out = "*CLOAD, OP=NEW\n"
    if f3 is None:
        return out + f"{dummy_label}, 2, 0.\n"
    for i in np.nonzero(np.any(f3 != 0.0, axis=1))[0]:
        for d in range(3):
            if f3[i, d] != 0.0:
                out += f"{i + 1}, {d + 1}, {f3[i, d]:.12e}\n"
    return out


# --------------------------------------------------------------------------------------------- mode classification
def classify_translations(xyz, trans):
    """(label, beam fraction) of one mode from its (n, 3) nodal translations with the classifier of ``classify_modes`` of
    ``tools/run_s4_rotating_modal.py`` (rigid-section beam projection per span bin; thresholds ``BEAM_FRACTION_MIN``,
    ``FAMILY_DOMINANCE``) -- the same rule the shell values were labelled with."""
    import run_s4_rotating_modal as s4

    frac, energy, _ = s4.beam_projection(xyz, trans)
    if frac < s4.BEAM_FRACTION_MIN:
        return "local", float(frac)
    amp = {fam: np.sqrt(e) for fam, e in energy.items()}
    best = max(amp, key=amp.get)
    others = [a for fam, a in amp.items() if fam != best]
    return (best if amp[best] >= s4.FAMILY_DOMINANCE * max(others) else "mixed"), float(frac)


def pick_families(freqs, labels):
    """{'1F': Hz, ...}: the n-th lowest mode carrying the label, as ``_family_frequency`` of the S-4 test (None if absent)."""
    out = {}
    for fam, direction, order in FAMILIES:
        c = sorted(float(f) for f, lab in zip(freqs, labels, strict=True) if lab == direction)
        out[fam] = c[order - 1] if len(c) >= order else None
    return out
