"""L5 two-way T33 (S5 S6 S15): where does the N20 - N30 mismatch of the section twist of the settled coned two-way runs come from -- the FIELD or the READ?

Diagnosis only, on the stored mean fields of two runs (no coupled run, no production change): N20 11780239 and N30 11781412 (kg_use_deformed_coords false, 1e-6, structural velocity on,
coned -6 / -4, 60 s; mean field = solid snapshots 54 / 56 / 58 / 60 s, ``logs/l5_twoway/t24/tight60_false_means.npz`` and ``logs/l5_twoway/t28/means.npz``).  The production read is the code of the
FROZEN T22 snapshot (``$SCRATCH/tmp/l5_t22/snap``, the one the runs used; ``aeroelast`` is imported from it and the import path is checked): ``BEMFSIParticipant._section_rotation`` /
``_section_kinematics_table`` / ``_ring_weights`` are called on a participant object re-indexed to the shell nodes of the run (``build``), so every ring estimator is the production code with one
named input changed (the weights, the node set, the bending table).  Estimators (``ESTIMATORS``): ``equal`` nodal weights, ``skin_arc`` (production), ``skin_arc_cw`` (production with a
wall-length-weighted centroid in the bending table), ``skin_web``, the rigid-slab 6-parameter fit with equal (``slab``, the T5f definition) and wall-length (``slab_wall``) node weights, and ``box``
(webs and the skin between the outer junctions).

Stages (repo root; ``<tag>`` is ``n20`` or ``n30``; every package command goes through ``scripts/aeroenv.sh``; ``-I`` is not used because the snapshot is put on ``PYTHONPATH``)::

    # 1. build (SLURM, sequana_cpu_dev, --ntasks=8 only, ~5 min N20 / ~8 min N30, < 19 min): the production participant of the run's own case -> ring / edge structure of the read
    sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t33_build_n20 --export=ALL,TAG=n20,RUN=$SCRATCH/l5_twoway/t24/n20_sv_tight60_kgu_false-11780239,\
MEANS=logs/l5_twoway/t24/tight60_false_means.npz logs/l5_twoway/t33/t33.sbatch
    sbatch --partition=sequana_cpu_dev --ntasks=8 --job-name=t33_build_n30 --export=ALL,TAG=n30,RUN=$SCRATCH/l5_twoway/t28/n30_sv_tight60_kgu_false-11781412,\
MEANS=logs/l5_twoway/t28/means.npz logs/l5_twoway/t33/t33.sbatch
    # 2. login node (numpy; ``bem`` runs the BEM, ~3 min); S=$SCRATCH/tmp/l5_t22/snap
    for st in profiles decomp field; do scripts/aeroenv.sh env PYTHONPATH=$S/src:$PWD python -u tools/l5tw_t33_twist_diag.py $st --out logs/l5_twoway/t33/$st.json; done
    scripts/aeroenv.sh env PYTHONPATH=$S/src:$PWD IEA15_DECK_DIR="$PWD/tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT" \
        python -u tools/l5tw_t33_twist_diag.py bem --out logs/l5_twoway/t33/bem.json
    scripts/aeroenv.sh python -u tools/l5tw_t33_twist_diag.py table --out logs/l5_twoway/t33/table.md

``profiles``  every estimator on the 53 production strip rings and on every physical ring, N20 - N30 per strip, per 5 m bin, at r/R 0.6 / 0.8 / 0.95; ring irregularity.
``decomp``    in-plane motion of every strip ring: rigid rotation, affine strain, non-affine residual by region, and the spread of the other weightings as a function of that residual.
``field``     the FIELD without an estimator: the same material lines (web-skin junctions, leading / trailing edge) on both meshes at the same heights, the two-point rotation of the
              segments between them, and the 0.5 m rigid-slab translations / rotations.
``bem``       the production BEM (``l5tw_t4_run.evaluate``, the settings of the run's own ``case/fluid.yaml``) on the frozen mean field with the twist of each estimator and mesh swapped in.

T35 (odd/tasks/l5-two-way.md, S16): every stage but ``build`` takes ``--pair A B`` (default ``n20 n30``, first minus second; the second is the reference of the S6 band) among the fields of ``FIELDS``: the
coupled runs ``n20`` / ``n30`` and the static proxies of ``tools/l5tw_t35_static_proxy.py`` (``n20o`` / ``n30o`` under the run's own stored loads, ``n20s`` / ``n30s`` / ``n40s`` under the common strip loads) and the
T36 variants of ``tools/l5tw_t36_te_mode.py`` (``<mesh>c`` ``<mesh>d`` ``<mesh>f`` ``<mesh>a`` ``<mesh>k``), T37 (``p q u v w`` with ``a`` / ``k``) and T39 (``g`` ``r``);
``table`` and ``bem`` read the jsons beside ``--out`` (``logs/l5_twoway/t35/read_pair.sh`` runs the five stages of one pair).  ``trend --tags A B C --dirs <pair directories>`` tabulates every quantity over three
fields (S6 band of the last two, monotone / oscillating).
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t5d_core as C  # noqa: E402
import l5tw_t5f_core as F  # noqa: E402

T33 = REPO / "logs/l5_twoway/t33"


T35 = REPO / "logs/l5_twoway/t35"


def structure_path(mesh: str) -> Path:
    """The ring / edge structure file of one mesh: ``build`` (T33) for N20 / N30, ``tools/l5tw_t35_static_proxy.py solve`` (T35) for N40."""
    return (T35 if mesh == "n40" else T33) / f"structure_{mesh}.npz"


def edges_inside(sub: np.ndarray, full: np.ndarray) -> bool:
    """Every edge of ``sub`` is an edge of ``full``, whatever the orientation of either list.

    T140 (2026-12-27): the flag ``production_skin_edges_inside_full_mesh`` used to compare SORTED ``sub`` rows with the UNSORTED rows of ``full`` (after the index map 74 % of them are not ascending), so
    it was written ``false`` where the answer is true: ``logs/l5_twoway/t33/structure_n20.json`` and ``logs/l5_twoway/t137/structure_t137.json`` carry that false value.  Nothing reads the flag.
    """
    key = {tuple(e) for e in np.sort(np.asarray(full).reshape(-1, 2), axis=1).tolist()}
    return bool(all(tuple(e) in key for e in np.sort(np.asarray(sub).reshape(-1, 2), axis=1).tolist()))


def cmd_build(a) -> int:
    """Build the production participant of the run's own case and save what the read needs (``build_structure``)."""
    import l5tw_t30_delta_split as T30

    return build_structure(T30.Setup(a.run, a.snap), a.means, a.out)


def build_structure(su, means: Path, out: Path) -> int:
    """Save what the read needs of the production participant of ``su`` (built here unless ``su.prod`` exists), in the shell-node indexing of ``means`` (``X`` of the run's ``fields.vtu``).

    Saved: the coupling-node and wall-edge index maps, the strip centre rings (the production read rings), the skin edges the production weights are made of, every corner
    edge of the full shell mesh and the ones of the web element sets, plus what the participant fed the BEM for the revolution-mean field (radius, twist, prebend).
    """
    import l5tw_t30_delta_split as T30
    from scipy.spatial import cKDTree

    prod = su.prod if su.prod is not None else su.participant()
    pb, r, tw, info, _ = T30.f1_field(su, means)
    X = np.load(means)["X"]
    tree = cKDTree(X)
    d_c, cidx = tree.query(np.asarray(prod._ref_coords))
    viz = prod._viz_mesh
    d_v, vidx = tree.query(np.asarray(viz.coords_array))
    if max(d_c.max(), d_v.max()) > 1e-6 or len(np.unique(vidx)) != len(vidx):
        raise RuntimeError(f"mesh maps are not one-to-one into the run mesh: coupling {d_c.max():.2e}, full mesh {d_v.max():.2e}")
    from aeroelast.solvers.bem.force_projection import mesh_corner_edges, physical_ring_labels

    web_elements = [e for name, m in viz.element_sets.items() if name.endswith("_SW") or name == "allWebEls" for e in m.elements]
    all_e = vidx[mesh_corner_edges(viz)]
    web_e = vidx[mesh_corner_edges(viz, web_elements)] if web_elements else np.zeros((0, 2), np.intp)
    skin_prod = cidx[prod._skin_edges]
    rings = [cidx[np.asarray(g, dtype=np.intp)] for g in prod._strip_ring_indices]
    labels = physical_ring_labels(prod._working_mesh, prod._mesh_span, prod._projector._ring_gap_tolerance)  # the projector's own call (force_projection.py:829)
    ring_label = np.full(len(X), -1, dtype=np.intp)
    ring_label[cidx] = labels
    if any(len(np.unique(labels[np.asarray(g, dtype=np.intp)])) != 1 for g in prod._strip_ring_indices):
        raise RuntimeError("a production strip ring is not one physical-ring label")
    ptr = np.concatenate([[0], np.cumsum([len(g) for g in rings])])
    out.parent.mkdir(parents=True, exist_ok=True)
    np.savez(out, coupling_idx=cidx, ring_label=ring_label, ring_ptr=ptr, ring_idx=np.concatenate(rings), skin_edges=skin_prod, all_edges=all_e, web_edges=web_e, span_dir=prod._span_dir,
             sense=prod._twist_mesh_to_bem, ref_r=prod._ref_r, ref_twist=prod._ref_twist, strip_centres=prod._strip_centres, strip_widths=prod._strip_widths,
             prod_r=r, prod_twist=tw, prod_prebend=pb)
    meta = {"aeroelast": su.aeroelast_file, "run": str(su.fluid_yaml.parent.parent), "coupling_nodes": int(len(cidx)), "shell_nodes": int(len(X)), "full_mesh_nodes": int(len(vidx)),
            "n_all_edges": int(len(all_e)), "n_web_edges": int(len(web_e)), "n_skin_edges_production": int(len(skin_prod)),
            "production_skin_edges_inside_full_mesh": edges_inside(skin_prod, all_e),
            "weights_mode": prod.section_weights_mode, "n_strips": len(rings), "ring_sizes": [len(g) for g in rings], "sense": float(prod._twist_mesh_to_bem),
            "element_sets": {k: len(v.elements) for k, v in viz.element_sets.items() if not k.startswith("SEC")},
            "section_sets": sum(k.startswith("SEC") for k in viz.element_sets), "n_physical_rings": int(labels.max()) + 1, "f1_info": info}
    out.with_suffix(".json").write_text(json.dumps(meta, indent=1) + "\n")
    print(json.dumps({k: meta[k] for k in meta if k not in ("ring_sizes", "f1_info", "element_sets")}, indent=1))
    print(json.dumps(info["mean_field_vs_mean_of_fed_values"]))
    return 0


# ---------------------------------------------------------------------------------------------------------------
# common: the two meshes, the production read on shell indices, section geometry
# ---------------------------------------------------------------------------------------------------------------
SCRATCH = Path(os.environ.get("SCRATCH", ""))
TAGS = ("n20", "n30")  # the pair every stage reads (``--pair``), first minus second; the second is the reference of the S6 band
RUNS = {"n20": SCRATCH / "l5_twoway/t24/n20_sv_tight60_kgu_false-11780239", "n30": SCRATCH / "l5_twoway/t28/n30_sv_tight60_kgu_false-11781412"}
# field tag -> (mesh whose ring structure it is read with, means file).  n20 / n30 = the coupled runs; the T35 static proxies (``tools/l5tw_t35_static_proxy.py``): ``<mesh>o`` = the production
# operator under the run's own stored nodal mean loads, ``<mesh>s`` = under the mean strip loads of the N30 run through the production projector of that mesh
FIELDS = {"n20": ("n20", REPO / "logs/l5_twoway/t24/tight60_false_means.npz"), "n30": ("n30", REPO / "logs/l5_twoway/t28/means.npz"),
          **{f"{m}{k}": (m, T35 / f"proxy_{m}{k}.npz") for m, k in (("n20", "o"), ("n30", "o"), ("n20", "s"), ("n30", "s"), ("n40", "s"))}}
# T36 (``tools/l5tw_t36_te_mode.py``) variants of the same operator: ``c`` strip loads redistributed over the cap nodes only, ``f`` centrifugal load alone, ``a`` aero load alone, ``k`` K only under the aero load
T36 = REPO / "logs/l5_twoway/t36"
FIELDS |= {f"{m}{k}": (m, T36 / f"var_{m}{k}.npz") for m in ("n20", "n30", "n40") for k in "cdfak"}
# T37 (``tools/l5tw_t37_load_intro.py``): ``p`` flat-plate pressure-difference law, ``q`` with the camber term that matches the polar cm, ``u`` production loads with the spanwise load linearly interpolated between strip
# centres, ``v`` the ``q`` law interpolated, ``w`` area-weighted (T36 ``d`` on every mesh); each with ``a`` (K_eff, aero load alone) and ``k`` (K only, aero load alone) appended
T37 = REPO / "logs/l5_twoway/t37"
FIELDS |= {f"{m}{v}{x}": (m, T37 / f"var_{m}{v}{x}.npz") for m in ("n20", "n30", "n40") for v in "pquvw" for x in ("", "a", "k")}
# T39 (``tools/l5tw_t39_prestress.py``): the aero load alone with K + K_G (``g``) and with K + K_SP (``r``); K only (``k``) and K + K_G + K_SP (``a``) are the T36 fields
T39 = REPO / "logs/l5_twoway/t39"
FIELDS |= {f"{m}{x}": (m, T39 / f"var_{m}{x}.npz") for m in ("n20", "n30", "n40") for x in "gr"}
COUPLED = {"n20": "n20", "n30": "n30", "n20o": "n20", "n30o": "n30"}  # the coupled run a field is closed against in the loads (same mesh, same loads)
DESC = {**{f"{m}{x}": f"{m.upper()}{x} (T39: aero load alone, {'K + K_G' if x == 'g' else 'K + K_SP'})" for m in ("n20", "n30", "n40") for x in "gr"},
        **{f"{m}{v}{x}": f"{m.upper()}{v}{x} (T37 variant {v}{', aero alone, K_eff' if x == 'a' else ', K only' if x == 'k' else ''})" for m in ("n20", "n30", "n40") for v in "pquvw" for x in ("", "a", "k")},
        **{f"{m}{k}": f"{m.upper()}{k} ({what})" for m in ("n20", "n30", "n40") for k, what in (("c", "cap-only load introduction"), ("d", "area-weighted load introduction"), ("f", "centrifugal alone"), ("a", "aero alone"), ("k", "K only, aero"))},
        "n20": "N20 11780239", "n30": "N30 11781412", "n20o": "N20o (static proxy, N20 own loads)", "n30o": "N30o (static proxy, N30 own loads)", "n20s": "N20s (static proxy, common strip loads)",
        "n30s": "N30s (static proxy, common strip loads)", "n40s": "N40s (static proxy, common strip loads)"}
TABLE_T28 = REPO / "logs/l5_twoway/t28/table.json"
DEFAULT_SNAP = SCRATCH / "tmp/l5_t22/snap"
PRECONE = -4.0
R_ROTOR, R_HUB = 120.97, 3.97  # l5tw_t5_core.R_ROTOR / R_HUB (checked at import by ``use_snapshot``)
STATIONS = (0.6, 0.8, 0.95)
ESTIMATORS = ("equal", "skin_arc", "skin_arc_cw", "skin_web", "slab", "slab_wall", "box")
SLAB_LIKE = ("slab", "slab_wall")
LABEL = {"equal": "equal nodal weights", "skin_arc": "skin wall-length weights (PRODUCTION)",
         "skin_arc_cw": "production weights, bending / tangent table from wall-length-weighted ring centroids instead of unweighted node means", "skin_web": "skin + web wall-length weights", "slab": "rigid-slab 6-parameter (0.5 m), equal nodal weights", "slab_wall": "rigid-slab 6-parameter, in-layer wall-length node weights",
         "box": "structural box (webs + caps between the outer junctions)"}
Z_MIN = 56.5  # r/R = 0.5 on the blade axis: 0.5 * 120.97 - 3.97 = 56.515
BAND_PCT, BAND_PP = 1.0, 0.2  # S6: quantity vs N30 [%], flexible-minus-rigid deltas [pp]
CORE_MAX_RR = 0.96  # the tip strips beyond are ring-defective on both meshes (tip rings, cap): reported apart
WINDOW_BORROW_M = 1.0  # a ring without the 4 junctions of two webs borrows the web chord window of a regular ring at most this far in z


def use_snapshot(snap: Path) -> None:
    """Put the frozen snapshot ``src`` first on ``sys.path`` and refuse to go on when ``aeroelast`` still comes from elsewhere (same guard as ``l5tw_t30_delta_split.Setup``)."""
    import l5tw_t30_delta_split as T30

    T30.put_snapshot_first(snap)
    import aeroelast

    if not str(Path(aeroelast.__file__).resolve()).startswith(str(Path(snap).resolve())):
        raise RuntimeError(f"aeroelast imported from {aeroelast.__file__}, not from the snapshot {snap}")
    import l5tw_t5_core as C5

    if (C5.R_ROTOR, C5.R_HUB) != (R_ROTOR, R_HUB):
        raise RuntimeError("R_ROTOR / R_HUB of l5tw_t5_core changed")


def tlabel(tag: str) -> str:
    """Display name of a field tag: ``n20`` -> ``N20``, ``n30o`` -> ``N30o``."""
    return tag[0].upper() + tag[1:]


def load_structure(tag: str) -> dict:
    """Ring / edge structure of the mesh of field ``tag`` plus what the field itself feeds the BEM (``prod_*``: the ones of the structure file for a coupled run, the proxy's own for a proxy)."""
    mesh, means = FIELDS[tag]
    st = dict(np.load(structure_path(mesh)))
    fed = np.load(means)
    st.update({k: fed[k] for k in ("prod_r", "prod_twist", "prod_prebend") if k in fed.files})
    return st


def beamdyn_kp() -> np.ndarray:
    """BeamDyn key points ``(x, y, z)`` of the OpenFAST SONATA blade: the mesh-independent reference axis of the slab reads (``l5tw_t5d_defs.ref_axis_mesh_xy``)."""
    import l5tw_t4_run as T4
    import l5tw_t5d_defs as D

    return T4.kp_rows(D.BD_MAIN.read_text())[0]


def weighted_rigid_rotation(X, U, r0, w) -> np.ndarray:
    """Rotation ``w`` [rad, 3] of the rigid motion ``u = t + w x (x - r0)`` fitted to a slab with node weights ``w``: ``C.rigid_slab_fit`` (same design) with row weights ``sqrt(w)``."""
    d = np.asarray(X, float) - np.asarray(r0, float)
    n = len(d)
    A = np.zeros((3 * n, 6))
    for k in range(3):
        A[k::3, k] = 1.0
    A[0::3, 4], A[0::3, 5] = d[:, 2], -d[:, 1]
    A[1::3, 5], A[1::3, 3] = d[:, 0], -d[:, 2]
    A[2::3, 3], A[2::3, 4] = d[:, 1], -d[:, 0]
    sw = np.repeat(np.sqrt(np.asarray(w, float)), 3)
    return np.linalg.lstsq(A * sw[:, None], np.asarray(U, float).reshape(-1) * sw, rcond=None)[0][3:]


def in_ring_edges(ring: np.ndarray, edges: np.ndarray) -> np.ndarray:
    """``(E', 2)`` edges with both ends in ``ring``, as positions in ``ring`` (the lookup ``section_contour.ring_tributary_lengths`` uses)."""
    ring = np.asarray(ring, dtype=np.intp)
    order = np.argsort(ring, kind="stable")
    pos = np.searchsorted(ring[order], edges).clip(max=ring.size - 1)
    inside = (ring[order][pos] == edges).all(axis=1)
    return order[pos[inside]]


class Mesh:
    """One run's mean field (revolution mean of the last whole revolution, snapshots 54 / 56 / 58 / 60 s) and the read structure of its mesh, in the run's coned frame and the straight blade frame."""

    def __init__(self, tag: str):
        self.tag = tag
        mz = np.load(FIELDS[tag][1])
        st = load_structure(tag)
        self.st = st
        self.X, self.U = mz["X"], mz["U"]
        self.Xb, self.Ub = F.blade_frame_fields(self.X, self.U, PRECONE)
        self.sup = np.linalg.norm(self.U, axis=1) > 0.0  # the clamped root nodes carry no displacement and are out of every read (l5tw_t5d_defs.build)
        self.coupling = np.zeros(len(self.X), bool)
        self.coupling[st["coupling_idx"]] = True
        ptr, idx = st["ring_ptr"], st["ring_idx"]
        self.strip_rings = [idx[ptr[k] : ptr[k + 1]] for k in range(len(ptr) - 1)]
        self.span, self.sense = st["span_dir"], float(st["sense"])
        self.ref_r, self.ref_twist = st["ref_r"], st["ref_twist"]
        self.groups = self._rings(st["ring_label"])
        self._web_rows(st["web_edges"])
        self.strip_cols = list(mz["strip_cols"])
        self.strips = mz["strips"]

    def csv_twist_deg(self) -> np.ndarray:
        """Production section rotation [deg, mesh sense] from the per-window csv mean of the run (``(twist_def - twist_ref) / sense``): the independent record of what was fed."""
        tw = self.strips[:, self.strip_cols.index("twist[deg]")]
        return (tw - np.degrees(self.ref_twist)) / self.sense

    def _rings(self, label: np.ndarray) -> list[tuple[float, np.ndarray]]:
        """``[(mean blade z, skin nodes)]`` of the projector's physical rings (``physical_ring_labels``, element layers of the skin) with at least 3 nodes, from z = 36.5 m, ascending."""
        idx = np.flatnonzero(label >= 0)
        srt = idx[np.argsort(label[idx], kind="stable")]
        parts = np.split(srt, np.flatnonzero(np.diff(label[srt])) + 1)
        rings = [(float(self.Xb[g, 2].mean()), np.sort(g)) for g in parts if len(g) >= 3]
        return sorted((r for r in rings if r[0] >= Z_MIN - 20.0), key=lambda r: r[0])

    def _web_rows(self, web_edges: np.ndarray) -> None:
        """The rows of the web meshes: connected components of the web element edges inside a layer (``|d z| / length < RING_EDGE_SLOPE``, the projector's own in-ring rule); a row runs
        from one junction (a skin node) to the other, its interior nodes belong to no skin ring.  Also the in-layer wall-length node weights ``wall_w`` (same rule, all walls)."""
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components

        from aeroelast.solvers.bem.force_projection import RING_EDGE_SLOPE

        a, b = web_edges[:, 0], web_edges[:, 1]
        flat = np.abs(self.Xb[a, 2] - self.Xb[b, 2]) < RING_EDGE_SLOPE * np.linalg.norm(self.Xb[a] - self.Xb[b], axis=1)
        h = web_edges[flat]
        n = len(self.X)
        _, self.row = connected_components(coo_matrix((np.ones(len(h)), (h[:, 0], h[:, 1])), shape=(n, n)), directed=False)
        self.in_row = np.zeros(n, bool)
        self.in_row[h.ravel()] = True
        self.touches_web = np.bincount(web_edges.ravel(), minlength=n) > 0
        e = self.st["all_edges"]
        length = np.linalg.norm(self.X[e[:, 0]] - self.X[e[:, 1]], axis=1)
        inside = np.abs(self.Xb[e[:, 0], 2] - self.Xb[e[:, 1], 2]) < RING_EDGE_SLOPE * length
        half = 0.5 * length * inside
        self.wall_w = np.bincount(e[:, 0], half, minlength=n) + np.bincount(e[:, 1], half, minlength=n)  # in-layer tributary wall length of every node (skin and web)

    def window(self, z: float, g: dict) -> tuple | None:
        """Junction window (chord fractions of the webs) of a ring: its own when it has the 4 junctions of two webs, otherwise the one of the nearest such ring in z within ``WINDOW_BORROW_M``
        (the web chord positions vary slowly along the span; a ring where a seam steps has 3 or 5 junction nodes and no window of its own); ``None`` beyond (the tip rings)."""
        own = junction_window(g)
        if own is not None:
            return own
        if not hasattr(self, "_regular"):
            reg = [(zz, junction_window(ring_geometry(self, self.full_ring(skin)))) for zz, skin in self.groups]
            self._regular = [(zz, w) for zz, w in reg if w is not None]
        near = min(self._regular, key=lambda r: abs(r[0] - z), default=None)
        return near[1] if near is not None and abs(near[0] - z) <= WINDOW_BORROW_M else None

    def full_ring(self, skin: np.ndarray) -> np.ndarray:
        """The skin ring plus the interior nodes of the web rows that end on its junctions (skin nodes touched by a web element): the section a skin + web read sees."""
        junctions = skin[self.touches_web[skin] & self.in_row[skin]]
        rows = np.isin(self.row, self.row[junctions]) & self.in_row & ~self.coupling
        return np.union1d(skin, np.flatnonzero(rows))


def _reader(m: Mesh, skin_edges):
    """The production participant object (``BEMFSIParticipant`` of the snapshot, no ``__init__``) re-indexed to the shell nodes of the run, with ``skin_edges`` as the weight edges
    (``None``: equal nodal weights, the named fallback of ``_ring_weights``)."""
    from aeroelast.solvers.bem.fsi_participant import BEMFSIParticipant

    p = object.__new__(BEMFSIParticipant)
    p._ref_coords, p._span_dir, p._strip_ring_indices = m.X, m.span, m.strip_rings
    p._skin_edges, p._ring_weight_cache = skin_edges, {}
    return p


class Readers:
    """The three weight sets of the production section rotation on one mesh and the bending / tangent table of its strip rings: the production one (unweighted ring-mean centroids, shared
    by every variant) and ``table_cw`` (the same function of the strip rings' wall-length-weighted centroids)."""

    def __init__(self, m: Mesh):
        from aeroelast.solvers.bem.section_contour import ring_tributary_lengths, span_section_kinematics

        self.m = m
        self.equal = _reader(m, None)
        self.skin = _reader(m, m.st["skin_edges"])
        self.full = _reader(m, m.st["all_edges"])
        self.table = self.skin._section_kinematics_table(m.U)
        rings = [r for r in m.strip_rings if len(r) >= 3]
        w = [ring_tributary_lengths(r, m.st["skin_edges"], m.X) for r in rings]
        cen = np.array([(wi @ m.X[r]) / wi.sum() for r, wi in zip(rings, w, strict=True)])
        dis = np.array([(wi @ m.U[r]) / wi.sum() for r, wi in zip(rings, w, strict=True)])
        theta, tangent = span_section_kinematics(cen, dis, m.span)
        order = np.argsort(cen @ m.span, kind="stable")
        self.table_cw = ((cen @ m.span)[order], theta[order], tangent[order])

    def deg(self, p, ring, table=None) -> float:
        w = p._section_rotation(self.m.U, np.asarray(ring), self.table if table is None else table)
        return float("nan") if w is None else float(np.degrees(w))


def ring_geometry(m: Mesh, ring: np.ndarray) -> dict:
    """Chord frame and wall topology of one full ring in the blade frame: centroid, chord axis ``e1`` (principal axis, leading edge toward +x as the deck), normal ``e2``, in-ring
    degree of every node (a web-skin junction has 3), chord coordinate ``c``, its fraction ``f`` of the ring's chord extent (0 trailing edge, 1 leading edge) and normal coordinate ``n``."""
    P = m.Xb[ring, :2]
    c0 = P.mean(axis=0)
    e1 = np.linalg.eigh(np.cov((P - c0).T))[1][:, -1]
    e1 = e1 if e1[0] >= 0.0 else -e1
    e2 = np.array([-e1[1], e1[0]])
    loc = in_ring_edges(ring, m.st["all_edges"])
    deg = np.bincount(loc.ravel(), minlength=len(ring))
    c = (P - c0) @ e1
    web = np.asarray(m.touches_web, bool)[ring]  # T140: which nodes of the ring are touched by a web element (``junction_window`` needs it)
    return {"c0": c0, "e1": e1, "e2": e2, "deg": deg, "web": web, "c": c, "f": (c - c.min()) / (c.max() - c.min()), "n": (P - c0) @ e2}


def junction_window(g: dict) -> tuple[float, float, float, float] | None:
    """``(f_web_a, f_web_b, f_max, f_min)``: chord fraction of the leading and of the trailing web (mean of its two junctions) and the extremes of the four junctions; ``None`` unless the ring has
    exactly the 4 junctions of two webs (a seam where the ring steps leaves 3 or 5).

    T140 (2026-12-27): the four nodes must also be touched by a web element (``g["web"]``).  The count alone accepted the web-less ring at z 114.22 m (outboard of the web ends, z 112.22 m; four
    nodes of in-ring degree 3, no web) and ``Mesh.window`` lent its fractions to strips 48 / 49: the stored ``skin_noTE_*`` / ``full_noTE_arc`` / ``skin_between_arc`` / ``book`` entries of those strips
    are not cut at a web junction.  The count rule itself is unchanged, so the fix can only remove a window, never create one."""
    j = g["deg"] >= 3
    if j.sum() != 4 or not np.asarray(g["web"], bool)[j].all():
        return None
    fj = np.sort(g["f"][j])[::-1]
    return float(fj[:2].mean()), float(fj[2:].mean()), float(fj[0]), float(fj[3])


def box_nodes(ring: np.ndarray, g: dict, win: tuple | None) -> np.ndarray | None:
    """Nodes of the structural box of a ring: the nodes (webs included) between the outer junctions, ``win`` = :meth:`Mesh.window`; ``None`` without a window."""
    if win is None:
        return None
    return ring[(g["f"] >= win[3] - 1e-9) & (g["f"] <= win[2] + 1e-9)]


def slab_profile(m: Mesh, kp: np.ndarray) -> dict:
    """Rigid-slab (0.5 m, 6 parameters about the reference-axis point) profile in the blade frame: ``z``, rotation ``w`` [deg, columns x y z, mesh sense] and the axis translation in the
    BeamDyn frame (flap, edge, axial).  The z rotation is the production definition of ``l5tw_t5d_defs.ours_profiles`` (checked against it)."""
    import l5tw_t5d_defs as D

    Xs, Us, ws = m.Xb[m.sup], m.Ub[m.sup], m.wall_w[m.sup]
    z, w, t, wall, same = [], [], [], [], []
    for zr, idx in C.slab_groups(Xs[:, 2], 0.5, 24):
        r0 = np.array([*D.ref_axis_mesh_xy(kp, zr)[0], zr])
        tt, ww = C.rigid_slab_fit(Xs[idx], Us[idx], r0)
        bd = C.mesh_to_bd(tt[None, :])[0]
        z.append(zr), w.append(np.degrees(ww)), t.append([bd[0], bd[1], tt[2]])
        wall.append(np.degrees(weighted_rigid_rotation(Xs[idx], Us[idx], r0, ws[idx])))
        same.append(np.abs(weighted_rigid_rotation(Xs[idx], Us[idx], r0, np.ones(len(idx))) - ww).max())
    out = {"z": np.array(z), "w": np.array(w), "t": np.array(t), "w_wall": np.array(wall)}
    ref = D.ours_profiles(Xs, Us, kp)
    if np.abs(ref["rot_deg"] - out["w"][:, 2]).max() > 1e-12 or np.abs(ref["flap"] - out["t"][:, 0]).max() > 1e-12 or max(same) > 1e-12:
        raise RuntimeError("slab profile differs from l5tw_t5d_defs.ours_profiles")
    return out


def interp_nan(z, zp, vp) -> np.ndarray:
    """``vp(zp)`` at ``z``, NaN outside ``zp`` and wherever a neighbour sample is NaN."""
    z = np.atleast_1d(np.asarray(z, float))
    vp = np.asarray(vp, float)
    ok = np.isfinite(vp)
    out = np.interp(z, zp[ok], vp[ok], left=np.nan, right=np.nan)
    nxt = np.clip(np.searchsorted(zp, z), 1, len(zp) - 1)
    return np.where(ok[nxt] & ok[nxt - 1], out, np.nan)


# ---------------------------------------------------------------------------------------------------------------
# profiles: Q2
# ---------------------------------------------------------------------------------------------------------------
def ring_reads(rd: Readers, ring_skin: np.ndarray, ring_full: np.ndarray, z: float) -> dict:
    """The ring estimators ``equal`` / ``skin_arc`` / ``skin_arc_cw`` / ``skin_web`` / ``box`` [deg] of one section at height ``z`` (``slab`` is a profile, not a ring read)."""
    g = ring_geometry(rd.m, ring_full)
    box = box_nodes(ring_full, g, rd.m.window(z, g))
    return {"equal": rd.deg(rd.equal, ring_skin), "skin_arc": rd.deg(rd.skin, ring_skin), "skin_arc_cw": rd.deg(rd.skin, ring_skin, rd.table_cw), "skin_web": rd.deg(rd.full, ring_full),
            "box": float("nan") if box is None else rd.deg(rd.full, box)}


def mesh_profiles(m: Mesh, kp: np.ndarray) -> dict:
    """Every estimator on the 53 production strip rings and on every planar ring of the blade (z >= 36.5 m), plus the ring topology."""
    rd = Readers(m)
    slab = slab_profile(m, kp)
    csv = m.csv_twist_deg()
    prod_deg = np.degrees((m.st["prod_twist"] - m.ref_twist) / m.sense)
    strips = {e: [] for e in ESTIMATORS}
    z_strip, n_skin, n_full, same_ring = [], [], [], []
    label = m.st["ring_label"]
    for ring in m.strip_rings:
        z = float(m.Xb[ring, 2].mean())
        full = m.full_ring(ring)
        z_strip.append(z), n_skin.append(len(ring)), n_full.append(len(full))
        same_ring.append(bool(len(ring) == int((label == label[ring[0]]).sum())))
        for e, v in ring_reads(rd, ring, full, z).items():
            strips[e].append(v)
    z_strip = np.array(z_strip)
    strips["slab"] = interp_nan(z_strip, slab["z"], slab["w"][:, 2]).tolist()
    strips["slab_wall"] = interp_nan(z_strip, slab["z"], slab["w_wall"][:, 2]).tolist()
    rings = {e: [] for e in ESTIMATORS}
    rz, rn_skin, rn_junc, rn_web = [], [], [], []
    for z, skin in m.groups:
        full = m.full_ring(skin)
        rz.append(z), rn_skin.append(len(skin)), rn_junc.append(int((ring_geometry(m, full)["deg"] >= 3).sum())), rn_web.append(len(full) - len(skin))
        for e, v in ring_reads(rd, skin, full, z).items():
            rings[e].append(v)
    rz = np.array(rz)
    rings["slab"] = interp_nan(rz, slab["z"], slab["w"][:, 2]).tolist()
    rings["slab_wall"] = interp_nan(rz, slab["z"], slab["w_wall"][:, 2]).tolist()
    return {"strips": {"z": z_strip.tolist(), "ref_r": m.ref_r.tolist(), "n_skin": n_skin, "n_full": n_full, "ring_is_whole_physical_ring": same_ring, "deg": strips,
                       "production_csv_mean_deg": csv.tolist(), "production_participant_mean_field_deg": prod_deg.tolist(),
                       "closure_reread_vs_participant_deg": float(np.nanmax(np.abs(np.array(strips["skin_arc"]) - prod_deg))),
                       "closure_participant_vs_csv_deg": float(np.abs(prod_deg - csv).max())},
            "rings": {"z": rz.tolist(), "n_skin": rn_skin, "n_junctions": rn_junc, "n_web_only": rn_web, "deg": rings},
            "slab": {"z": slab["z"].tolist(), "w_deg": slab["w"].tolist(), "w_wall_deg": slab["w_wall"].tolist(), "t_m": slab["t"].tolist()}}


def ring_features(rings: dict, half_width: float = 1.5) -> dict:
    """Where the ring structure is irregular: per 5 m bin the number of rings, of changes of the skin node count between neighbouring rings and of rings without exactly the 4 junctions of
    two webs; and, around every station r/R 0.6 / 0.8 / 0.95 (blade z = r/R R - hub), the rings within ``half_width`` m with their node counts, junction counts and every ring estimator."""
    z, ns, nj = np.array(rings["z"]), np.array(rings["n_skin"]), np.array(rings["n_junctions"])
    change = np.concatenate([[False], np.diff(ns) != 0])
    edges = np.arange(35.0, 120.0, 5.0)
    bins = [{"z_from": float(lo), "n_rings": int(((z >= lo) & (z < lo + 5)).sum()), "n_skin_count_changes": int((change & (z >= lo) & (z < lo + 5)).sum()),
             "n_rings_not_4_junctions": int(((nj != 4) & (z >= lo) & (z < lo + 5)).sum())} for lo in edges]
    near = {}
    for x in STATIONS:
        zc = x * R_ROTOR - R_HUB
        sel = np.abs(z - zc) <= half_width
        near[str(x)] = {"z_station": zc, "z": z[sel].tolist(), "n_skin": ns[sel].tolist(), "n_junctions": nj[sel].tolist(), "deg": {e: np.array(rings["deg"][e])[sel].tolist() for e in ESTIMATORS}}
    return {"bins": bins, "neighbourhood": near}


def profile_at(p: dict, est: str, z) -> np.ndarray:
    """An estimator's profile of one mesh read at the heights ``z`` (linear between rings, or between the 0.5 m slabs for ``slab``; NaN beyond or next to a missing read)."""
    if est in SLAB_LIKE:
        return interp_nan(z, np.array(p["slab"]["z"]), np.array(p["slab"]["w_deg" if est == "slab" else "w_wall_deg"])[:, 2])
    return interp_nan(z, np.array(p["rings"]["z"]), p["rings"]["deg"][est])


def profile_compare(prof: dict) -> dict:
    """First minus second field of ``TAGS`` per estimator, two ways (the S6 count is per strip against 1 % of |second|, which blows up near a zero crossing, so the strips outside 1 % of the profile PEAK |second| are listed too): ``own_ring`` = the production strip rings (each mesh its own ring, what a run feeds the BEM; the slab read is the 0.5 m slab profile at the station,
    the T5f report definition) and ``same_z`` = the all-ring profile of each mesh read at the same height ``ref_r - hub``.  Stations r/R 0.6 / 0.8 / 0.95; the S6 count is over the strips
    from r/R 0.5 where both reads exist; ``max`` is the largest absolute difference there."""
    ta, tb = TAGS
    pa, pb = prof[ta], prof[tb]
    ref_r = np.array(pa["strips"]["ref_r"])
    zs = ref_r - R_HUB
    zst = {str(x): x * R_ROTOR - R_HUB for x in STATIONS}
    out = {}
    for e in ESTIMATORS:
        reads = {"own_ring": [np.array(p["strips"]["deg"][e]) for p in (pa, pb)], "same_z": [profile_at(p, e, zs) for p in (pa, pb)]}
        st_own = [{s: float(profile_at(p, e, zst[s])[0]) if e in SLAB_LIKE else float(np.interp(float(s) * R_ROTOR, ref_r, np.array(p["strips"]["deg"][e]))) for s in zst} for p in (pa, pb)]
        st_same = [{s: float(profile_at(p, e, zst[s])[0]) for s in zst} for p in (pa, pb)]
        rec = {}
        for name, (x, y), (sx, sy) in (("own_ring", reads["own_ring"], st_own), ("same_z", reads["same_z"], st_same)):
            d = x - y
            ok = (ref_r >= 0.5 * R_ROTOR) & np.isfinite(d)
            rel = 100.0 * d / np.abs(y)
            core = ok & (ref_r <= CORE_MAX_RR * R_ROTOR)
            peak = float(np.nanmax(np.abs(y[ref_r >= 0.5 * R_ROTOR])))
            k = int(np.flatnonzero(ok)[np.argmax(np.abs(d[ok]))]) if ok.any() else -1
            rec[name] = {ta: x.tolist(), tb: y.tolist(), "diff_deg": d.tolist(), "diff_pct_of_abs_ref": rel.tolist(), "n_strips_ge_0.5R": int(ok.sum()),
                         "n_outside_1pct": int((np.abs(rel[ok]) > BAND_PCT).sum()), "rms_deg": float(np.sqrt(np.mean(d[ok] ** 2))) if ok.any() else float("nan"),
                         "max_abs_deg": float(np.abs(d[k])) if k >= 0 else float("nan"), "max_at_r_over_R": float(ref_r[k] / R_ROTOR) if k >= 0 else float("nan"),
                         "peak_abs_ref_deg": peak, "core_median_abs_deg": float(np.median(np.abs(d[core]))),
                         "outside_1pct_of_peak_r_over_R": [round(float(v), 3) for v in ref_r[ok & (np.abs(d) > 0.01 * peak)] / R_ROTOR],
                         "stations": {s: {ta: sx[s], tb: sy[s], "diff_deg": sx[s] - sy[s], "diff_pct_of_abs_ref": 100.0 * (sx[s] - sy[s]) / abs(sy[s])} for s in zst}}
        out[e] = rec
    out["ring_z_offset_m"] = {f"{ta}_minus_station": (np.array(pa["strips"]["z"]) - zs).tolist(), f"{tb}_minus_station": (np.array(pb["strips"]["z"]) - zs).tolist()}
    return out


def diff_bins(prof: dict, width: float = 5.0) -> dict:
    """First minus second field of ``TAGS``, every all-ring profile per ``width`` m bin of z, the second interpolated to the ring heights of the first: ``n`` rings, mean / min / max difference [deg] and the mean |N30| [deg].  A spanwise bias shows
    as a mean that stays away from zero over neighbouring bins, a point artefact as a min / max far from a small mean."""
    pa, pb = (prof[t] for t in TAGS)
    out = {}
    for e in ESTIMATORS:
        z20, z30 = np.array(pa["rings"]["z"]), np.array(pb["rings"]["z"])
        a, b = np.array(pa["rings"]["deg"][e], float), np.array(pb["rings"]["deg"][e], float)
        d = a - interp_nan(z20, z30, b)
        rows = []
        for lo in np.arange(55.0, 120.0, width):
            ok = (z20 >= lo) & (z20 < lo + width) & np.isfinite(d)
            if ok.any():
                rows.append({"z_from": float(lo), "n": int(ok.sum()), "mean": float(d[ok].mean()), "min": float(d[ok].min()), "max": float(d[ok].max()),
                             "mean_abs_ref": float(np.abs(interp_nan(z20[ok], z30, b)).mean())})
        out[e] = rows
    return out


def roughness(z, v, z0: float = Z_MIN) -> float:
    """rms of the second difference of a ring profile for z >= ``z0`` [deg]: the step / noise level of the profile (not a convergence measure)."""
    z, v = np.asarray(z, float), np.asarray(v, float)
    s = (z >= z0) & np.isfinite(v)
    d2 = v[s][2:] - 2.0 * v[s][1:-1] + v[s][:-2]
    return float(np.sqrt(np.mean(d2**2)))


def cmd_profiles(a) -> int:
    use_snapshot(a.snap)
    kp = beamdyn_kp()
    prof = {t: mesh_profiles(Mesh(t), kp) for t in TAGS}
    doc = {"aeroelast": sys.modules["aeroelast"].__file__, "frame": "mesh sense, deg, rotation about +span; strips = production centre rings; rings = every planar ring",
           "meshes": prof, "features": {t: ring_features(prof[t]["rings"]) for t in TAGS}, "compare": profile_compare(prof), "diff_bins": diff_bins(prof),
           "roughness_deg": {t: {e: roughness(prof[t]["rings"]["z"], prof[t]["rings"]["deg"][e]) for e in ESTIMATORS} for t in TAGS}}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    for t in TAGS:
        s = prof[t]["strips"]
        print(t, "closure reread/participant", s["closure_reread_vs_participant_deg"], "participant/csv", s["closure_participant_vs_csv_deg"], "strip ring == whole physical ring", sum(s["ring_is_whole_physical_ring"]), "/", len(s["z"]))
    for e in ESTIMATORS:
        c = doc["compare"][e]
        print(e, {k: {s: round(v["stations"][s]["diff_deg"], 4) for s in v["stations"]} for k, v in c.items()})
    return 0


# ---------------------------------------------------------------------------------------------------------------
# decomp: Q3
# ---------------------------------------------------------------------------------------------------------------
def wfit(P, D, w):
    """Weighted least squares ``D ~ t + A (P - c)`` over the nodes with ``w > 0`` (``c`` = weighted centroid): ``(coef (3, 2), c)``, rows ``dx, dy, 1``, columns the two displacement components."""
    keep = w > 0.0
    c = (w[keep] @ P[keep]) / w[keep].sum()
    sw = np.sqrt(w[keep])[:, None]
    coef = np.linalg.lstsq(np.column_stack([P - c, np.ones(len(P))])[keep] * sw, D[keep] * sw, rcond=None)[0]
    return coef, c


def affine_rotation(coef) -> float:
    """``(a21 - a12) / 2`` of an affine fit: the section rotation about +z, the production definition (``ring_section_rotation``)."""
    return 0.5 * float(coef[0, 1] - coef[1, 0])


def affine_predict(coef, c, P) -> np.ndarray:
    return np.column_stack([P - c, np.ones(len(P))]) @ coef


def region_labels(m: Mesh, ring_full: np.ndarray, g: dict, win: tuple | None) -> np.ndarray:
    """Region of every node of a full ring: ``web`` (not a skin node), and for the skin ``le`` (ahead of the leading web), ``cap`` (between the outer junctions), ``te`` (the trailing-edge
    panel behind the trailing web); ``skin`` for the whole skin when there is no window."""
    lab = np.where(m.coupling[ring_full], "skin", "web").astype(object)
    if win is not None:
        sk = lab == "skin"
        lab[sk & (g["f"] > win[2] + 1e-9)] = "le"
        lab[sk & (g["f"] < win[3] - 1e-9)] = "te"
        lab[sk & (lab == "skin")] = "cap"
    return lab


REGIONS = ("le", "cap", "te", "web", "skin")


def effective_field(m: Mesh, rd: Readers, skin: np.ndarray, pts: np.ndarray, disp: np.ndarray, w: np.ndarray) -> np.ndarray:
    """The displacement the production fit actually fits: ``d`` minus the rigid bending field ``(b_perp + tau t_perp) x rel`` of ``BEMFSIParticipant._section_rotation`` (``tau`` from the
    production result ``omega = b.span + tau t.span``, which is the exact solution of its self-consistent closure), ``rel`` = position from the weighted centroid."""
    b, t = rd.skin._ring_bending_rotation(skin, rd.table)
    span = m.span
    omega = np.radians(rd.deg(rd.skin, skin))
    tau = (omega - b @ span) / (t @ span)
    theta = (b - (b @ span) * span) + tau * (t - (t @ span) * span)
    return disp - np.cross(theta, pts - (w @ pts) / w.sum())


def decompose_ring(m: Mesh, rd: Readers, skin: np.ndarray, z: float) -> dict:
    """One ring's in-plane motion split into the rigid rotation and the distortion (section plane ``u, v`` of the production fit, skin wall-length weights as the reference fit).

    The field is the production-effective one (:func:`effective_field`: bending / tangent removal as production), so its affine rotation IS the production value.  Affine part: rotation
    ``omega`` and three strain terms (dilation = breathing, two shears = ovalisation; 1e-3 = mm per m).  Non-affine residual ``r`` of that fit over the whole ring (skin and web nodes):
    rms [mm] by region (leading-edge nose, cap, trailing-edge panel, web).  Every other estimator Y fits the same field ``d = affine + r``; a weighted least squares reproduces the affine part
    exactly, so Y reads ``omega + omega_Y(r)`` and ``spread_Y = omega_Y(r)`` EXACTLY; it is split by the region ``r`` lives in.  ``code`` is the spread of the production code variants
    (each with its own bending closure) for comparison."""
    from aeroelast.solvers.bem.section_contour import ring_tributary_lengths, section_plane_axes

    full = m.full_ring(skin)
    g = ring_geometry(m, full)
    win = m.window(z, g)
    lab = region_labels(m, full, g, win)
    is_skin = m.coupling[full]
    sk = full[is_skin]
    w_skin = np.zeros(len(full))
    w_skin[is_skin] = ring_tributary_lengths(sk, m.st["skin_edges"], m.X)
    w_all = ring_tributary_lengths(full, m.st["all_edges"], m.X)
    w_eq = is_skin.astype(float)
    u_ax, v_ax = section_plane_axes(m.span)
    pts = m.X[full]
    d_eff = effective_field(m, rd, sk, pts, m.U[full], w_skin)
    P = np.column_stack([pts @ u_ax, pts @ v_ax])
    D = np.column_stack([d_eff @ u_ax, d_eff @ v_ax])
    coef, c = wfit(P, D, w_skin)
    r = D - affine_predict(coef, c, P)
    w0 = affine_rotation(coef)
    raw = affine_rotation(wfit(P, np.column_stack([m.U[full] @ u_ax, m.U[full] @ v_ax]), w_skin)[0])
    prod = rd.deg(rd.skin, sk)
    out = {"z": z, "window_own": bool(junction_window(g) is not None), "n_skin": int(is_skin.sum()), "n_web_nodes": int((~is_skin).sum()), "omega_deg": float(np.degrees(w0)),
           "closure_vs_production_deg": float(np.degrees(w0) - prod), "bending_term_deg": float(prod - np.degrees(raw)),
           "dilation_1e3": 500.0 * float(coef[0, 0] + coef[1, 1]), "shear1_1e3": 500.0 * float(coef[0, 0] - coef[1, 1]), "shear2_1e3": 500.0 * float(coef[1, 0] + coef[0, 1]),
           "regions": {}, "spread_deg": {}}
    for reg in REGIONS:
        sel = lab == reg
        if sel.any():
            wt = w_skin[sel] if reg != "web" else np.ones(int(sel.sum()))
            out["regions"][reg] = {"n": int(sel.sum()), "rms_mm": 1e3 * float(np.sqrt((wt @ (r[sel] ** 2).sum(axis=1)) / wt.sum())), "max_mm": 1e3 * float(np.linalg.norm(r[sel], axis=1).max())}
    code = {"equal": rd.deg(rd.equal, sk) - prod, "skin_web": rd.deg(rd.full, full) - prod}
    for name, w in (("equal", w_eq), ("skin_web", w_all)):
        nodes = w > 0
        by_reg = {}
        for reg in REGIONS:
            sel = (lab == reg) & nodes
            if sel.any():
                by_reg[reg] = float(np.degrees(affine_rotation(wfit(P[nodes], np.where(sel[:, None], r, 0.0)[nodes], w[nodes])[0])))
        total = float(np.degrees(affine_rotation(wfit(P[nodes], r[nodes], w[nodes])[0])))
        out["spread_deg"][name] = {"total": total, "by_region": by_reg, "code": float(code[name])}
    return out


def cmd_decomp(a) -> int:
    use_snapshot(a.snap)
    doc = {"aeroelast": sys.modules["aeroelast"].__file__, "meshes": {}}
    for t in TAGS:
        m = Mesh(t)
        rd = Readers(m)
        rows = [decompose_ring(m, rd, ring, float(m.Xb[ring, 2].mean())) for ring in m.strip_rings]
        doc["meshes"][t] = {"ref_r": m.ref_r.tolist(), "strips": rows}
        print(t, "affine rotation of the effective field vs production (max deg)", max(abs(r_["closure_vs_production_deg"]) for r_ in rows),
              "| region split sums to the spread (max deg)", max(abs(sum(v["by_region"].values()) - v["total"]) for r_ in rows for v in r_["spread_deg"].values()))
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    return 0


# ---------------------------------------------------------------------------------------------------------------
# field: Q1
# ---------------------------------------------------------------------------------------------------------------
POINTS = ("le", "te", "a-", "a+", "b-", "b+")
PAIRS = {"web_a": ("a-", "a+"), "web_b": ("b-", "b+"), "cap_plus": ("a+", "b+"), "cap_minus": ("a-", "b-"), "chord": ("le", "te")}


def target_nodes(m: Mesh, ring: np.ndarray) -> dict | None:
    """Material-point nodes of one full ring: the leading / trailing edge (extremes of the chord coordinate) and the four web-skin junctions (``a`` = leading web, ``b`` = trailing web,
    ``-`` / ``+`` the side of the chord line); ``None`` unless the ring has two webs."""
    g = ring_geometry(m, ring)
    if junction_window(g) is None:
        return None
    j = np.flatnonzero(g["deg"] >= 3)
    j = j[np.argsort(-g["c"][j])]
    out = {"le": ring[int(np.argmax(g["c"]))], "te": ring[int(np.argmin(g["c"]))]}
    for name, pair in (("a", j[:2]), ("b", j[2:])):
        lo, hi = sorted(pair, key=lambda q: g["n"][q])
        out[f"{name}-"], out[f"{name}+"] = ring[lo], ring[hi]
    return out


def pair_rotation_deg(Xp, Up, Xq, Uq) -> float:
    """In-plane rotation about +z of the segment ``p -> q`` [deg]: ``(d x delta)_z / |d|^2`` with ``d`` the reference and ``delta`` the displacement difference (small rotation, mesh sense)."""
    d, dl = (Xq - Xp)[:2], (Uq - Up)[:2]
    return float(np.degrees((d[0] * dl[1] - d[1] * dl[0]) / (d @ d)))


def slab_compare(ma: Mesh, mb: Mesh, kp: np.ndarray) -> dict:
    """Slab translations and rotations of both fields on the common grid ``z = 0.25 + 0.5 j`` from r/R 0.5 to the last 0.5 m slab (linear in z from each field's own slab centres)."""
    ta, tb = ma.tag, mb.tag
    s20, s30 = slab_profile(ma, kp), slab_profile(mb, kp)
    zg = np.arange(Z_MIN + 0.25, min(s20["z"].max(), s30["z"].max()), 0.5)
    q = {}
    for name, key, col in (("flap_m", "t", 0), ("edge_m", "t", 1), ("axial_m", "t", 2), ("wx_deg", "w", 0), ("wy_deg", "w", 1), ("wz_deg", "w", 2)):
        a = np.interp(zg, s20["z"], s20[key][:, col])
        b = np.interp(zg, s30["z"], s30[key][:, col])
        st = {str(x): {ta: float(np.interp(x * R_ROTOR - R_HUB, zg, a)), tb: float(np.interp(x * R_ROTOR - R_HUB, zg, b))} for x in STATIONS}
        for v in st.values():
            v["diff"] = v[ta] - v[tb]
        q[name] = {"z": zg.tolist(), ta: a.tolist(), tb: b.tolist(), "max_abs_diff": float(np.abs(a - b).max()), "rms_diff": float(np.sqrt(np.mean((a - b) ** 2))),
                   "at_max_z": float(zg[np.argmax(np.abs(a - b))]), "stations": st}
    return q


def seam_lines(m: Mesh) -> dict:
    """The six mesh seams that run along the span on every ring with two webs (leading edge, trailing edge, the four web-skin junctions): ``{point: (z, X, U)}``, each ordered by the local blade z
    of its nodes (the rings are topological layers, not planes: their z varies by ~0.1 m along the ring)."""
    acc = {k: [] for k in POINTS}
    for _, skin in m.groups:
        full = m.full_ring(skin)
        nodes = target_nodes(m, full)
        if nodes is None:
            continue
        for k, nd in nodes.items():
            acc[k].append(np.concatenate([[m.Xb[nd, 2]], m.Xb[nd], m.Ub[nd]]))
    out = {}
    for k, rows in acc.items():
        a = np.array(sorted(rows, key=lambda r: r[0]))
        out[k] = (a[:, 0], a[:, 1:4], a[:, 4:7])
    return out


def on_seam(line, z: np.ndarray):
    """``(X, U)`` of a seam at the heights ``z`` (linear in z between its nodes)."""
    zl, X, U = line
    return np.column_stack([np.interp(z, zl, X[:, i]) for i in range(3)]), np.column_stack([np.interp(z, zl, U[:, i]) for i in range(3)])


def material_points(ma: Mesh, mb: Mesh) -> dict:
    """The same material lines of both fields, at the same heights: the displacement of the six seams (web-skin junctions, leading / trailing edge) and the in-plane rotation of the segments
    between them (the two webs, the two caps, the chord), from the first field's ring heights between r/R 0.5 and the end of the overlap.  No estimator: two points, their reference positions and their
    displacements.  ``dX`` is the distance of the same seam between the meshes (the identity check of the material point)."""
    ta, tb = ma.tag, mb.tag
    l20, l30 = seam_lines(ma), seam_lines(mb)
    hi = min(min(v[0].max() for v in l20.values()), min(v[0].max() for v in l30.values()))
    lo = max(Z_MIN, max(v[0].min() for v in l20.values()), max(v[0].min() for v in l30.values()))
    zg = np.array([z for z, _ in ma.groups if lo <= z <= hi])
    p20 = {k: on_seam(l20[k], zg) for k in POINTS}
    p30 = {k: on_seam(l30[k], zg) for k in POINTS}
    rot = lambda p, a, b: [pair_rotation_deg(p[a][0][i], p[a][1][i], p[b][0][i], p[b][1][i]) for i in range(len(zg))]  # noqa: E731
    return {"z": zg.tolist(), "dX_m": {k: np.linalg.norm(p20[k][0] - p30[k][0], axis=1).tolist() for k in POINTS},
            "dU_bd_m": {k: C.mesh_to_bd(p20[k][1] - p30[k][1]).T.tolist() for k in POINTS},
            "U_bd_m": {ta: {k: C.mesh_to_bd(p20[k][1]).T.tolist() for k in POINTS}, tb: {k: C.mesh_to_bd(p30[k][1]).T.tolist() for k in POINTS}},
            "rot_deg": {ta: {p: rot(p20, a, b) for p, (a, b) in PAIRS.items()}, tb: {p: rot(p30, a, b) for p, (a, b) in PAIRS.items()}}}


def cmd_field(a) -> int:
    use_snapshot(a.snap)
    kp = beamdyn_kp()
    ma, mb = (Mesh(t) for t in TAGS)
    doc = {"aeroelast": sys.modules["aeroelast"].__file__, "slab": slab_compare(ma, mb, kp), "material_points": material_points(ma, mb)}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    mp = doc["material_points"]
    print(f"slab max |{tlabel(TAGS[0])} - {tlabel(TAGS[1])}|:", {k: round(v["max_abs_diff"], 5) for k, v in doc["slab"].items()})
    print("material points:", len(mp["z"]), "rings, max seam distance between the meshes m", max(max(v) for v in mp["dX_m"].values()))
    return 0


# ---------------------------------------------------------------------------------------------------------------
# bem: Q4
# ---------------------------------------------------------------------------------------------------------------
QTY = ("thrust", "torque", "power")
SWAP_REGIONS = {"r/R 0-0.25": (0.0, 0.25), "r/R 0.25-0.5": (0.25, 0.5), "r/R 0.5-0.75": (0.5, 0.75), "r/R 0.75-0.9": (0.75, 0.9), "r/R 0.9-1": (0.9, 1.0), "r/R 0.75-0.85 (the 0.8 R band)": (0.75, 0.85)}


def twist_input(prof: dict, st: dict, tag: str, est: str) -> tuple[np.ndarray, int]:
    """BEM twist [rad] of one mesh for one estimator: ``twist_ref + sense * omega`` on the 53 strips (the participant's own, ``_compute_deformed_geometry``).  Strips where the estimator
    has no value (slab beyond the last 0.5 m slab, box without two webs) keep the PRODUCTION value of that mesh; their number is returned."""
    s = st[tag]
    prod = s["prod_twist"]
    if est == "production":
        return prod.copy(), 0
    w = np.array(prof["meshes"][tag]["strips"]["deg"][est])
    bad = ~np.isfinite(w)
    tw = s["ref_twist"] + float(s["sense"]) * np.radians(np.where(bad, 0.0, w))
    return np.where(bad, prod, tw), int(bad.sum())


def cmd_bem(a) -> int:
    use_snapshot(a.snap)
    import l5tw_t30_delta_split as T30

    ta, tb = TAGS
    prof = json.loads((a.profiles or a.out.parent / "profiles.json").read_text())
    st = {t: load_structure(t) for t in TAGS}
    coupled = {t: {q: next(r for r in json.loads(TABLE_T28.read_text()) if r["q"].startswith(f"{q} "))[COUPLED[t]] * 1e6 for q in QTY} for t in TAGS if t in COUPLED}
    su = T30.Setup(RUNS["n20"], a.snap)  # the BEM block of the run's fluid.yaml is the same for every mesh (the case differs in chord_divisions only)
    rigid = su.rigid()
    ref_r = st[ta]["ref_r"]
    pct = lambda e: {q: 100.0 * (e[q] / rigid[q] - 1.0) for q in QTY}  # noqa: E731
    cache: dict[str, dict] = {}

    def run(label: str, field: str, tw: np.ndarray) -> dict:
        e = su.evaluate(st[field]["prod_prebend"], st[field]["prod_r"], tw)
        cache[label] = {"field": field, "abs": e, "delta_pct": pct(e)}
        print(label, {q: round(v, 4) for q, v in cache[label]["delta_pct"].items()}, flush=True)
        return cache[label]

    filled = {}
    for t in TAGS:
        for est in ("production", *[e for e in ESTIMATORS if e != "skin_arc"]):
            tw, filled[f"{t}/{est}"] = twist_input(prof, st, t, est)
            run(f"{t} field, {t} {est} twist", t, tw)
        run(f"{t} field, reference twist (scale 0)", t, st[t]["ref_twist"])
    other = {ta: tb, tb: ta}
    for t in TAGS:
        for est in ("production", *[e for e in ESTIMATORS if e != "skin_arc"]):
            run(f"{t} field, {other[t]} {est} twist", t, twist_input(prof, st, other[t], est)[0])
    base, swap = twist_input(prof, st, ta, "production")[0], twist_input(prof, st, tb, "production")[0]
    for name, (lo, hi) in SWAP_REGIONS.items():
        sel = (ref_r >= lo * R_ROTOR) & (ref_r < hi * R_ROTOR)
        run(f"{ta} field, {tb} production twist on {name} only", ta, np.where(sel, swap, base))
    doc = {"aeroelast": sys.modules["aeroelast"].__file__, "bem_settings": {"fluid_yaml": str(su.fluid_yaml), "kw": su.kw, "v_inf": su.v, "rpm": su.rpm, "pitch": su.pitch, "n_az": 36},
           "rigid": rigid, "pair": list(TAGS), "coupled_means_t28": coupled, "closure_pp_of_rigid": {t: {q: 100.0 * (cache[f"{t} field, {t} production twist"]["abs"][q] - coupled[t][q]) / rigid[q] for q in QTY} for t in coupled},
           "strips_filled_with_production": filled, "variants": cache,
           "swap_strips": {n: [int(i) for i in np.flatnonzero((ref_r >= lo * R_ROTOR) & (ref_r < hi * R_ROTOR))] for n, (lo, hi) in SWAP_REGIONS.items()}}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print("closure vs the coupled means (pp of rigid):", json.dumps(doc["closure_pp_of_rigid"]))
    return 0


# ---------------------------------------------------------------------------------------------------------------
# table
# ---------------------------------------------------------------------------------------------------------------
def md(rows: list[list], head: list[str]) -> list[str]:
    return ["| " + " | ".join(head) + " |", "|" + "---|" * len(head), *["| " + " | ".join(str(c) for c in r) + " |" for r in rows], ""]


def g(x, nd: int = 4) -> str:
    return "nan" if x is None or not np.isfinite(x) else f"{x:+.{nd}f}"


def nearest(z, zq: float) -> int:
    return int(np.argmin(np.abs(np.asarray(z, float) - zq)))


def table_field(f: dict) -> list[str]:
    mp, sl = f["material_points"], f["slab"]
    z = np.array(mp["z"])
    ta, tb = TAGS
    A, B = tlabel(ta), tlabel(tb)
    out = ["## 1. FIELD or READ: the same material lines on both meshes, no estimator",
           (f"Seams on the {len(z)} {A} rings with two webs from z {z.min():.1f} to {z.max():.1f} m (r/R 0.5 to the last overlap); {B} read at the same heights. Distance between the same seam on the two meshes: "
            f"max {max(max(v) for v in mp['dX_m'].values()) * 1e3:.2f} mm. Blade frame, BeamDyn components (flap +downwind, edge, axial), {A} - {B} [m]."), ""]
    rows = []
    for k in POINTS:
        dU, U = np.array(mp["dU_bd_m"][k]), np.array(mp["U_bd_m"][ta][k])
        cells = []
        for x in STATIONS:
            i = nearest(z, x * R_ROTOR - R_HUB)
            cells.append(f"{dU[0][i]:+.4f} ({100 * dU[0][i] / U[0][i]:+.2f} %)")
        rows.append([k, *cells, f"{np.abs(dU[0]).max():.4f}", f"{np.abs(dU[1]).max():.4f}", f"{np.abs(dU[2]).max():.4f}"])
    out += md(rows, ["seam", f"dflap 0.6 R (% of {A})", "0.8 R", "0.95 R", "max |dflap|", "max |dedge|", "max |daxial|"])
    out += [f"Rigid-slab fit (0.5 m slabs, 6 parameters about the reference axis), common grid z = 0.25 + 0.5 j, {A} - {B}:", ""]
    rows = [[k, *[f"{v['stations'][str(x)][ta]:+.4f} / {v['stations'][str(x)][tb]:+.4f} / {v['stations'][str(x)]['diff']:+.4f}" for x in STATIONS], f"{v['max_abs_diff']:.4f} @ z {v['at_max_z']:.2f}", f"{v['rms_diff']:.4f}"]
            for k, v in sl.items()]
    out += md(rows, ["slab quantity (m or deg)", f"0.6 R {A} / {B} / diff", "0.8 R", "0.95 R", "max |diff|", "rms diff"])
    out += [f"Two-point in-plane rotation of the segments between seams [deg, mesh sense] at the seam heights nearest the stations ({A} / {B} / {A} - {B}); `max` over the whole overlap:", ""]
    rows = []
    for k in PAIRS:
        a, b = np.array(mp["rot_deg"][ta][k]), np.array(mp["rot_deg"][tb][k])
        cells = [f"{a[i]:+.4f} / {b[i]:+.4f} / {a[i] - b[i]:+.4f}" for i in (nearest(z, x * R_ROTOR - R_HUB) for x in STATIONS)]
        rows.append([k, *cells, f"{np.abs(a - b).max():.4f} @ z {z[np.argmax(np.abs(a - b))]:.1f}"])
    return [*out, *md(rows, ["segment", "0.6 R", "0.8 R", "0.95 R", "max |diff|"])]


def table_profiles(d: dict) -> list[str]:
    ta, tb = TAGS
    A, B = tlabel(ta), tlabel(tb)
    c, out = d["compare"], [f"## 2. Spanwise profile of the section rotation, every strip ({DESC[ta]} vs {DESC[tb]})", ""]
    out += [("Stations (mesh sense, deg). `own ring` = the production strip ring of each mesh (slab: the 0.5 m slab profile at the station, the T5f report definition); `same z` = each mesh's all-ring profile read at the "
             f"same height. Difference = {A} - {B}; % of |{B}|; S6 band 1 %."), ""]
    rows = []
    for e in ESTIMATORS:
        for name in ("own_ring", "same_z"):
            r = c[e][name]
            cells = [f"{r['stations'][s][ta]:+.4f} / {r['stations'][s][tb]:+.4f} / {r['stations'][s]['diff_deg']:+.4f} ({r['stations'][s]['diff_pct_of_abs_ref']:+.2f} %"
                     f"{' OUT' if abs(r['stations'][s]['diff_pct_of_abs_ref']) > BAND_PCT else ''})" for s in map(str, STATIONS)]
            rows.append([f"{e}{' (PRODUCTION)' if e == 'skin_arc' else ''}", name.replace("_", " "), *cells, f"{r['n_outside_1pct']} / {r['n_strips_ge_0.5R']}", f"{r['rms_deg']:.4f}",
                         f"{r['max_abs_deg']:.4f} @ {r['max_at_r_over_R']:.3f}", f"{r['core_median_abs_deg']:.4f}", f"{len(r['outside_1pct_of_peak_r_over_R'])} (limit {0.01 * r['peak_abs_ref_deg']:.3f} deg): "
                         + " ".join(f"{v:.2f}" for v in r["outside_1pct_of_peak_r_over_R"])])
    out += md(rows, ["estimator", "read", f"0.6 R {A} / {B} / diff", "0.8 R", "0.95 R", f"strips > 1 % of |{B}| (r/R >= 0.5)", "rms diff", "max |diff| @ r/R", "median |diff| r/R 0.5-0.96", f"strips > 1 % of the peak |{B}|: r/R"])
    out += [f"Every strip from r/R 0.5, own ring, difference {A} - {B} in deg (production also {A}, {B} values; ring z offset to the station [m] {A} / {B}):", ""]
    ref_r = np.array(d["meshes"][ta]["strips"]["ref_r"])
    off = c["ring_z_offset_m"]
    rows = []
    for k in np.flatnonzero(ref_r >= 0.5 * R_ROTOR):
        pr = c["skin_arc"]["own_ring"]
        rows.append([f"{ref_r[k] / R_ROTOR:.3f}", f"{pr[ta][k]:+.3f}", f"{pr[tb][k]:+.3f}", f"{pr['diff_deg'][k]:+.4f}", f"{pr['diff_pct_of_abs_ref'][k]:+.2f} %",
                     *[g(c[e]["own_ring"]["diff_deg"][k], 4) for e in ESTIMATORS if e != "skin_arc"], f"{off[f'{ta}_minus_station'][k]:+.2f} / {off[f'{tb}_minus_station'][k]:+.2f}"])
    out += md(rows, ["r/R", f"prod {A}", f"prod {B}", "prod diff", "prod diff %", *[f"{e} diff" for e in ESTIMATORS if e != "skin_arc"], "ring dz"])
    out += [f"{A} - {B} per 5 m bin of z over every {A} ring ({B} interpolated): mean / min / max [deg] and mean |{B}|; ring irregularity of the bin (rings, skin-count changes, rings without exactly 4 junctions) {A} | {B}:", ""]
    rows = []
    for b in d["diff_bins"]["skin_arc"]:
        lo = b["z_from"]
        ft = {t: next(x for x in d["features"][t]["bins"] if x["z_from"] == lo) for t in TAGS}
        cells = []
        for e in ESTIMATORS:
            bb = next((x for x in d["diff_bins"][e] if x["z_from"] == lo), None)
            cells.append("-" if bb is None else f"{bb['mean']:+.3f} [{bb['min']:+.3f}, {bb['max']:+.3f}]")
        rows.append([f"{lo:.0f}-{lo + 5:.0f}", f"{b['mean_abs_ref']:.2f}", *cells, " | ".join(f"{ft[t]['n_rings']}, {ft[t]['n_skin_count_changes']}, {ft[t]['n_rings_not_4_junctions']}" for t in TAGS)])
    out += md(rows, ["z bin [m]", f"mean |prod {B}|", *ESTIMATORS, f"rings, changes, not-4 ({A} | {B})"])
    out += [f"Profile roughness (rms second difference over rings, z >= {Z_MIN} m, deg): " + "; ".join(f"{t} " + ", ".join(f"{e} {d['roughness_deg'][t][e]:.3f}" for e in ESTIMATORS) for t in TAGS), ""]
    out += ["Rings around the 0.8 R station (z 92.81 m), production read, ring node count and junction count, both meshes:", ""]
    rows = []
    for t in TAGS:
        nb = d["features"][t]["neighbourhood"]["0.8"]
        rows.append([t, " ".join(f"{z:.2f}" for z in nb["z"]), " ".join(str(v) for v in nb["n_skin"]), " ".join(str(v) for v in nb["n_junctions"]), " ".join(f"{v:+.3f}" for v in nb["deg"]["skin_arc"])])
    return [*out, *md(rows, ["mesh", "ring z [m]", "skin nodes", "junction nodes", "production deg"])]


def table_decomp(dc: dict) -> list[str]:
    out = ["## 3. Rigid rotation vs distortion of the production strip rings", "",
           ("Production-effective field (bending / tangent removed as production does), skin wall-length weights. Affine strain terms in 1e-3 (mm per m); residual rms [mm] of the non-affine part by region "
            "(le = nose ahead of the leading web, cap = between the webs, te = trailing-edge panel, web; `skin` = whole skin when no web window); spread of the other weightings = rotation read from the residual "
            "(exact identity), by region [deg]; `code` = production code with that weighting."), ""]
    rows = []
    for x in STATIONS:
        for t in TAGS:
            m = dc["meshes"][t]
            k = nearest(m["ref_r"], x * R_ROTOR)
            r = m["strips"][k]
            reg = " ".join(f"{q} {r['regions'][q]['rms_mm']:.1f}" for q in REGIONS if q in r["regions"])
            sp = lambda n: f"{r['spread_deg'][n]['total']:+.4f} (" + " ".join(f"{q} {v:+.3f}" for q, v in r["spread_deg"][n]["by_region"].items()) + f"; code {r['spread_deg'][n]['code']:+.4f})"  # noqa: E731
            rows.append([f"{m['ref_r'][k] / R_ROTOR:.3f}", t, f"{r['z']:.2f}", f"{r['n_skin']}+{r['n_web_nodes']}", "own" if r["window_own"] else "borrowed", f"{r['omega_deg']:+.4f}", f"{r['bending_term_deg']:+.4f}",
                         f"{r['dilation_1e3']:+.2f} / {r['shear1_1e3']:+.2f} / {r['shear2_1e3']:+.2f}", reg, sp("equal"), sp("skin_web")])
    out += md(rows, ["r/R", "mesh", "ring z", "nodes skin+web", "web window", "omega (production)", "bending term", "dilation / shear1 / shear2", "residual rms by region [mm]", "equal - production", "skin+web - production"])
    out += [("Production strip read = affine rotation of the raw field + the bending / tangent term (the removal of the rigid bending field, from the 5-strip centroid line of unweighted ring-mean displacements); "
             f"strips from r/R 0.7, deg, {tlabel(TAGS[0])} / {tlabel(TAGS[1])} / {tlabel(TAGS[0])} - {tlabel(TAGS[1])}:"), ""]
    rows = []
    a, b = dc["meshes"][TAGS[0]], dc["meshes"][TAGS[1]]
    for k in np.flatnonzero(np.array(a["ref_r"]) >= 0.7 * R_ROTOR):
        ra, rb = a["strips"][k], b["strips"][k]
        raw = (ra["omega_deg"] - ra["bending_term_deg"], rb["omega_deg"] - rb["bending_term_deg"])
        rows.append([f"{a['ref_r'][k] / R_ROTOR:.3f}", f"{ra['omega_deg']:+.3f} / {rb['omega_deg']:+.3f} / {ra['omega_deg'] - rb['omega_deg']:+.3f}", f"{raw[0]:+.3f} / {raw[1]:+.3f} / {raw[0] - raw[1]:+.3f}",
                     f"{ra['bending_term_deg']:+.3f} / {rb['bending_term_deg']:+.3f} / {ra['bending_term_deg'] - rb['bending_term_deg']:+.3f}"])
    out += md(rows, ["r/R", "production", "raw affine (no bending removal)", "bending term"])
    out += ["Over the strips from r/R 0.5: median / max of the residual rms [mm] and max |spread| [deg]:", ""]
    rows = []
    for t in TAGS:
        st = [r for r, rr in zip(dc["meshes"][t]["strips"], dc["meshes"][t]["ref_r"], strict=True) if rr >= 0.5 * R_ROTOR]
        rows.append([t, *[f"{np.median([r['regions'][q]['rms_mm'] for r in st if q in r['regions']]):.1f} / {max(r['regions'][q]['rms_mm'] for r in st if q in r['regions']):.1f}" for q in ("le", "cap", "te", "web")],
                     f"{max(abs(r['spread_deg']['equal']['total']) for r in st):.3f}", f"{max(abs(r['spread_deg']['skin_web']['total']) for r in st):.3f}"])
    return [*out, *md(rows, ["mesh", "le median / max", "cap", "te", "web", "max |equal - production|", "max |skin+web - production|"])]


def table_bem(b: dict) -> list[str]:
    closure = "; ".join(f"{t} thrust {v['thrust']:+.4f}, torque {v['torque']:+.4f}, power {v['power']:+.4f}" for t, v in b["closure_pp_of_rigid"].items())
    filled = ", ".join(f"{k} {v}" for k, v in b["strips_filled_with_production"].items() if v)
    out = ["## 4. What the BEM feels (static BEM on the frozen mean deformed field, 36 azimuths, the run's own BEM settings)", "",
           f"Closure (BEM on the mean field with the participant's own twist vs the coupled run means, pp of rigid): {closure}",
           (f"Rigid twin on this path: thrust {b['rigid']['thrust'] * 1e-6:.4f} MN, torque {b['rigid']['torque'] * 1e-6:.4f} MN m, power {b['rigid']['power'] * 1e-6:.4f} MW. "
            f"Strips without a value of the estimator keep the production value of the same mesh: {filled}"), "",
           f"Flexible-minus-rigid (% of rigid) and the change against the reference line ({TAGS[0]} field, {TAGS[0]} production twist), pp of rigid:", ""]
    ref = b["variants"][f"{TAGS[0]} field, {TAGS[0]} production twist"]["delta_pct"]
    rows = []
    for lab, v in b["variants"].items():
        dp = v["delta_pct"]
        change = (dp["thrust"] - ref["thrust"], dp["power"] - ref["power"])
        rows.append([lab, f"{dp['thrust']:+.3f}", f"{dp['power']:+.3f}", f"{v['abs']['thrust'] * 1e-6:.4f} / {v['abs']['power'] * 1e-6:.4f}", f"{change[0]:+.3f}", f"{change[1]:+.3f}",
                     "outside" if max(abs(c) for c in change) > BAND_PP else "inside"])
    out += md(rows, ["variant", "thrust delta %", "power = torque delta %", "thrust MN / power MW", "thrust vs reference pp", "power vs reference pp", "0.2 pp band"])
    ta, tb = TAGS
    A, B = tlabel(ta), tlabel(tb)
    out += [f"Mesh band of every estimator in the loads: the same frozen field with the estimator's twist of {A} minus of {B} (pp of rigid; S6 0.2 pp):", ""]
    rows = []
    for e in ("production", *[e for e in ESTIMATORS if e != "skin_arc"]):
        cells = []
        for t in TAGS:
            o = tb if t == ta else ta
            a1, a2 = b["variants"][f"{t} field, {t} {e} twist"]["delta_pct"], b["variants"][f"{t} field, {o} {e} twist"]["delta_pct"]
            sign = 1.0 if t == ta else -1.0
            cells.append(f"{sign * (a1['thrust'] - a2['thrust']):+.3f} / {sign * (a1['power'] - a2['power']):+.3f}")
        both = [abs(float(c.split(" / ")[i])) for c in cells for i in (0, 1)]
        rows.append([e, *cells, "outside" if max(both) > BAND_PP else "inside"])
    return [*out, *md(rows, ["estimator", f"{A} field: thrust / power (twist {A} - {B})", f"{B} field: thrust / power (twist {A} - {B})", "0.2 pp band"])]


def cmd_table(a) -> int:
    d = {k: json.loads((a.out.parent / f"{k}.json").read_text()) for k in ("profiles", "field", "decomp", "bem")}
    meta = {t: json.loads(structure_path(FIELDS[t][0]).with_suffix(".json").read_text()) for t in TAGS}
    st = {t: d["profiles"]["meshes"][t]["strips"] for t in TAGS}
    closures = "; ".join(f"{t} re-indexed production read vs the participant's own mean-field twist {st[t]['closure_reread_vs_participant_deg']:.1e} deg, participant vs per-window csv mean "
                         f"{st[t]['closure_participant_vs_csv_deg']:.4f} deg, strip ring = whole physical ring {sum(st[t]['ring_is_whole_physical_ring'])} / 53" for t in TAGS)
    fields = "; ".join(f"{DESC[t]}: merged gmsh {meta[t]['coupling_nodes']} coupling / {meta[t]['shell_nodes']} shell nodes, {meta[t]['n_physical_rings']} physical rings, `section_weights_mode` {meta[t]['weights_mode']}"
                       for t in TAGS)
    head = [f"# L5 twist read: {tlabel(TAGS[0])} - {tlabel(TAGS[1])} (tools/l5tw_t33_twist_diag.py; odd/tasks/l5-two-way.md T33 / T35; S5 S6 S15 S16)", "",
            (f"Fields: {fields}. Coupled runs: kg_use_deformed_coords false, 1e-6, structural velocity on, coned -6 / -4, 60 s, mean field = snapshots 54 / 56 / 58 / 60 s; static proxies: "
             "logs/l5_twoway/t35/README.md. Read code: the frozen T22 snapshot (`aeroelast` imported from it, checked). Mesh sense, deg, rotation about +span; production weights = `skin_arc`."), "",
            f"Closures: {closures}", "", "Estimators: " + "; ".join(f"`{e}` = {LABEL[e]}" for e in ESTIMATORS) + ".", ""]
    text = [*head, *table_field(d["field"]), *table_profiles(d["profiles"]), *table_decomp(d["decomp"]), *table_bem(d["bem"])]
    a.out.write_text("\n".join(text) + "\n")
    print(f"written {a.out} ({len(text)} lines)")
    return 0


# ---------------------------------------------------------------------------------------------------------------
# trend: T35, one quantity over three fields
# ---------------------------------------------------------------------------------------------------------------
TREND_Z = tuple(range(86, 101))  # m, the grid of the web / chord-line rotation along the onset of the trailing-edge mode
TIP_RR = (0.98, 0.985, 0.99, 0.995)
RR_RANGE_TE = (0.70, 0.86)  # strips whose trailing-edge panel residual is listed


def trend_class(v) -> str:
    """Three values in field order: ``monotone, contracting`` / ``monotone, growing`` (successive differences of one sign, the second smaller / not smaller), ``oscillating`` (opposite signs), ``flat``."""
    d1, d2 = v[1] - v[0], v[2] - v[1]
    if not (np.isfinite(d1) and np.isfinite(d2)):
        return "-"
    if d1 == 0.0 or d2 == 0.0:
        return "flat"
    if d1 * d2 < 0.0:
        return "oscillating"
    return "monotone, contracting" if abs(d2) < abs(d1) else "monotone, growing"


def trend_row(name: str, v, nd: int = 4) -> list:
    """``name``, the three values, the two successive differences, the last difference as % of |last| and of |middle| (S6 band 1 %: the pair of the last two fields), the band verdict, the trend."""
    d12 = v[2] - v[1]
    pl, pm = (100.0 * d12 / abs(v[2]) if v[2] else float("nan")), (100.0 * d12 / abs(v[1]) if v[1] else float("nan"))
    inside = [abs(x) <= BAND_PCT for x in (pl, pm) if np.isfinite(x)]
    verdict = "-" if not inside else "inside" if all(inside) else "OUTSIDE" if not any(inside) else "straddles"
    return [name, *[g(x, nd) for x in v], g(v[1] - v[0], nd), g(d12, nd), g(pl, 2), g(pm, 2), verdict, trend_class(v)]


TREND_HEAD = ["quantity", "{0}", "{1}", "{2}", "{1} - {0}", "{2} - {1}", "% of |{2}|", "% of |{1}|", "S6 band 1 %", "trend"]


def same(x, y) -> bool:
    """Two json values equal, numbers to a relative 1e-9 (the BEM evaluation of one field read by two pairs)."""
    if isinstance(x, dict) and isinstance(y, dict):
        return x.keys() == y.keys() and all(same(x[k], y[k]) for k in x)
    if isinstance(x, list) and isinstance(y, list):
        return len(x) == len(y) and all(same(p, q) for p, q in zip(x, y, strict=True))
    if isinstance(x, float) and isinstance(y, float):
        return bool(np.isclose(x, y, rtol=1e-9, atol=0.0, equal_nan=True))
    return x == y


def merged(dirs: list[Path], name: str, key: str) -> dict:
    """The ``key`` dict of the ``name`` json of several pair directories merged (a field read by two pairs must agree: it is the same field)."""
    out: dict = {}
    for d in dirs:
        for k, v in json.loads((d / f"{name}.json").read_text())[key].items():
            if k in out and not same(out[k], v):
                raise RuntimeError(f"{name}.json: {key}.{k} differs between the pair directories")
            out[k] = v
    return out


def cmd_trend(a) -> int:
    use_snapshot(a.snap)
    tags = list(a.tags)
    head = [h.format(*[tlabel(t) for t in tags]) for h in TREND_HEAD]
    prof, dec = merged(a.dirs, "profiles", "meshes"), merged(a.dirs, "decomp", "meshes")
    feats = merged(a.dirs, "profiles", "features")
    ms = {t: Mesh(t) for t in tags}
    lines = {t: seam_lines(ms[t]) for t in tags}
    ref_r = np.array(prof[tags[0]]["strips"]["ref_r"])
    out, doc = [f"# L5 T35: one quantity over {', '.join(tlabel(t) for t in tags)} (tools/l5tw_t33_twist_diag.py trend; S6 band 1 % on the last two fields)", ""], {"tags": tags}

    def section(title: str, rows: list[list], note: str = "") -> None:
        out.extend([f"## {title}", "", *([note, ""] if note else []), *md(rows, head)])
        doc[title] = rows

    def at_strip(vals, x: float) -> float:
        k = int(np.argmin(np.abs(ref_r / R_ROTOR - x)))
        return float(vals[k]) if abs(ref_r[k] / R_ROTOR - x) < 5e-4 else float("nan")

    for est in ("skin_arc", "skin_web", "box"):
        rows = [trend_row(f"{est} {x} R", [float(np.interp(x * R_ROTOR, ref_r, np.array(prof[t]["strips"]["deg"][est], float))) for t in tags]) for x in STATIONS]
        rows += [trend_row(f"{est} {x} R (tip strip)", [at_strip(prof[t]["strips"]["deg"][est], x) for t in tags]) for x in TIP_RR]
        section(f"Section rotation, {est}, own ring, deg (mesh sense)", [r for r in rows if r[1] != "nan"])
    k0, k1 = np.searchsorted(ref_r / R_ROTOR, RR_RANGE_TE[0]), np.searchsorted(ref_r / R_ROTOR, RR_RANGE_TE[1])
    te = [trend_row(f"strip r/R {ref_r[k] / R_ROTOR:.3f}", [float(dec[t]["strips"][k]["regions"].get("te", {"rms_mm": float("nan")})["rms_mm"]) for t in tags], 1) for k in range(k0, k1)]
    section("Trailing-edge panel residual rms of the strip ring, mm (non-affine part of the in-plane motion)", te)
    zs = {x: x * R_ROTOR - R_HUB for x in STATIONS}
    flap = []
    for k in POINTS:
        for x, z in zs.items():
            flap.append(trend_row(f"flap {k} {x} R", [float(C.mesh_to_bd(on_seam(lines[t][k], np.array([z]))[1])[0, 0]) for t in tags]))
    section("Flap of the six seams at the station height, m (no estimator)", flap)

    def rot(t, pair, z):
        (Xp, Up), (Xq, Uq) = (on_seam(lines[t][q], np.array([z])) for q in PAIRS[pair])
        return pair_rotation_deg(Xp[0], Up[0], Xq[0], Uq[0])

    seg = [trend_row(f"{pair} {x} R", [rot(t, pair, z) for t in tags]) for pair in PAIRS for x, z in zs.items()]
    section("In-plane rotation of the segments between seams at the station height, deg (mesh sense; no estimator)", seg)
    along = [trend_row(f"{pair} z {z} m", [rot(t, pair, float(z)) for t in tags]) for pair in ("web_a", "web_b", "chord") for z in TREND_Z]
    section("Web and chord-line rotation along z 86-100 m, deg (the onset of the trailing-edge mode)", along)
    irr = []
    for t in tags:
        r = prof[t]["rings"]
        z, ns, nj = np.array(r["z"]), np.array(r["n_skin"]), np.array(r["n_junctions"])
        bad = (nj != 4) | np.concatenate([[False], np.diff(ns) != 0])
        sel = bad & (z >= 80.0) & (z <= 100.0)
        near = bad & (z >= 88.0) & (z <= 98.0)
        irr.append([tlabel(t), int(sel.sum()), int(near.sum()), " ".join(f"{v:.1f}" for v in z[near])])
    out += ["## Ring irregularity (rings without exactly 4 web junctions or with a skin node count different from the previous ring)", "",
            *md(irr, ["field", "rings, z 80-100 m", "rings, z 88-98 m", "z of the irregular rings, 88-98 m"])]
    doc["irregular_rings"] = irr
    bins = [[f"{b['z_from']:.0f}-{b['z_from'] + 5:.0f}", *[f"{next(x for x in feats[t]['bins'] if x['z_from'] == b['z_from'])['n_skin_count_changes']} / "
                                                          f"{next(x for x in feats[t]['bins'] if x['z_from'] == b['z_from'])['n_rings_not_4_junctions']}" for t in tags]] for b in feats[tags[0]]["bins"] if 55 <= b["z_from"] < 120]
    out += ["Per 5 m bin of z: skin node count changes / rings without 4 junctions:", "", *md(bins, ["z bin [m]", *[tlabel(t) for t in tags]])]
    doc["ring_bins"] = bins
    var = merged(a.dirs, "bem", "variants")
    bem = [[f"{f} field, {tw} twist", f"{var[f'{f} field, {tw} production twist']['delta_pct']['thrust']:+.3f}", f"{var[f'{f} field, {tw} production twist']['delta_pct']['power']:+.3f}"]
           for f in tags for tw in tags if f"{f} field, {tw} production twist" in var]
    out += ["## Static BEM, flexible-minus-rigid (% of rigid): the production twist of each field swapped into each field", "", *md(bem, ["variant", "thrust delta %", "power = torque delta %"])]
    doc["bem"] = bem
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text("\n".join(out) + "\n")
    a.out.with_suffix(".json").write_text(json.dumps(doc, indent=1) + "\n")
    print(f"written {a.out} ({len(out)} lines)")
    return 0


def main(argv=None) -> int:
    global TAGS
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build", help="SLURM stage: the production participant of one run -> structure_<tag>.npz")
    b.add_argument("--run", type=Path, required=True)
    b.add_argument("--means", type=Path, required=True)
    b.set_defaults(fn=cmd_build)
    for name, fn, extra in (("profiles", cmd_profiles, False), ("field", cmd_field, False), ("decomp", cmd_decomp, False), ("bem", cmd_bem, True), ("table", cmd_table, False)):
        q = sub.add_parser(name)
        q.set_defaults(fn=fn)
        q.add_argument("--pair", nargs=2, choices=sorted(FIELDS), default=list(TAGS), help="the two fields read, first minus second (the second is the reference of the S6 band)")
        if extra:
            q.add_argument("--profiles", type=Path, default=None, help="profiles.json of the same pair (default: beside --out)")
    t = sub.add_parser("trend", help="T35: one table of every quantity over three fields, from the pair directories")
    t.set_defaults(fn=cmd_trend)
    t.add_argument("--tags", nargs=3, choices=sorted(FIELDS), required=True)
    t.add_argument("--dirs", nargs="+", type=Path, required=True, help="pair directories (profiles / decomp / bem json) that together contain the three fields")
    for q in sub.choices.values():
        q.add_argument("--snap", type=Path, default=DEFAULT_SNAP)
        q.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    if a.cmd not in ("build", "trend"):
        TAGS = tuple(a.pair)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
