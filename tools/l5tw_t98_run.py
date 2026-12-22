"""L5 two-way T98: the N20 coned linear shell of run 11790528's configuration, solved free (A) and with every station ring rigid in its plane (B).

    scripts/aeroenv.sh env PYTHONPATH=$PWD IEA15_DECK_DIR=<deck> V2_BLADE_MESHER=gmsh V2_BLADE_CHORD_DIVISIONS=20 python -u tools/l5tw_t98_run.py shell --config A|B_all|B_1m|B_4m --out <json>
    scripts/aeroenv.sh python tools/l5tw_t98_run.py make-blade --sonata <0R table> --out <table with K16 = K26 = 0>

Pre-set: ``logs/l5_twoway/t98/README.md`` (the hash is checked, exit 3 on a mismatch).  The T14 tool is IMPORTED, never edited: ``build_shell`` (the mesh and the assembler), ``TIP_LOADS``, ``FRACS``,
``CONE``, ``HUB``; the wrench groups, the minimum-norm nodal realisation and the reads are ``l5tw_t14_core`` / ``l5_oneway_bd_parity`` / ``l5tw_t5d_*`` functions.  What is NOT importable
(the T14 ``main`` is one function) is the glue between them, re-sequenced here in ``state_loads`` and ``Context.read``; the control C-A1 compares it with the stored T14 values.

One invocation = one configuration, one factorisation, every right-hand side (base, the t64 production total, the T5f states torque / bend / shear / intro, the web-realised shear V1, the five
T14 tip loads).  Reads per solve: ``slab`` (rigid 0.5 m slab), ``ring`` (production), ``box`` (production ``box_skin``), tip flap / edge, work, the in-plane distortion of the strip rings.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
os.environ.setdefault("V2_BLADE_CHORD_DIVISIONS", "20")

import numpy as np  # noqa: E402

TOOLS = Path(__file__).resolve().parent
REPO = TOOLS.parent
sys.path.insert(0, str(REPO))  # tests.support.v2_blade (build_shell)
sys.path.insert(0, str(TOOLS))
import l5tw_t14_core as K14  # noqa: E402
import l5tw_t14_run as R14  # noqa: E402
import l5tw_t98_core as C98  # noqa: E402

PRESETS = ((REPO / "logs/l5_twoway/t98/README.md", REPO / "logs/l5_twoway/t98/preset_sha256.txt"), (REPO / "logs/l5_twoway/t98/README_addendum1.md", REPO / "logs/l5_twoway/t98/addendum1_sha256.txt"),
           (REPO / "logs/l5_twoway/t98/README_addendum2.md", REPO / "logs/l5_twoway/t98/addendum2_sha256.txt"))
SCRATCH = Path(os.environ.get("SCRATCH", ""))
T5F_MEANS = SCRATCH / "l5_twoway/t5f/n20_means.npz"
T64_MEANS = REPO / "logs/l5_twoway/t64/long/means.npz"
R_ROTOR = K14.R_ROTOR
# name -> (minimum ring gap [m] or None = no constraint, mesh): ``t14`` = ``l5tw_t14_run.build_shell`` as the T14 job built it; ``run`` = the same with the node coordinates of the run's own stored mesh
CONFIGS = {"A_t14": (None, "t14"), "A": (None, "run"), "B_all": (0.0, "run"), "B_1m": (1.0, "run"), "B_4m": (4.0, "run")}
WEB_MIN_NODES = 8


def check_preset() -> str:
    """The pre-set and its addendum must match their hashes (exit 3 otherwise); returns the README hash."""
    got = ""
    for doc, hfile in PRESETS:
        want = hfile.read_text().split()[0]
        got = hashlib.sha256(doc.read_bytes()).hexdigest()
        if want != got:
            print(f"{doc.name} of T98 does not match its hash: refusing to run", file=sys.stderr)
            raise SystemExit(3)
    return hashlib.sha256(PRESETS[0][0].read_bytes()).hexdigest()


def build_shell_run(cone: float, chord_divisions: float, run_X: np.ndarray):
    """``(mesh, asm, n_moved)``: ``l5tw_t14_run.build_shell`` with the node coordinates of the run's own mesh (stored ``X`` of run 11790528, same node order).

    The production mesh (``_build_mesh``) and the test-support mesh the T14 tool uses agree on every skin node (1e-14 m) and differ on the web-interior nodes by up to 0.070 m
    (README addendum 1); the stored coupled field lives on the production one.  The assembler is built AFTER the coordinates are set, so element geometry follows them.
    """
    import copy

    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.core.mesh.cone import cone_directions, cone_mesh
    from aeroelast.elements import ElementFamily
    from tests.support.v2_blade import build_v2_blade

    mesh, props = build_v2_blade(0.25, skin_reference="mid", mesher="gmsh", es_range=(0.05, 0.25), chord_divisions=float(chord_divisions))
    span = (0.0, 0.0, 1.0)
    mesh = copy.deepcopy(mesh)
    cone_mesh(mesh, cone, (0.0, 0.0, -R14.HUB))
    span = tuple(float(v) for v in cone_directions(cone, span)[0])
    X0 = np.asarray(mesh.coords_array, float)
    if run_X.shape != X0.shape or np.abs(run_X - X0).max() > 0.1:
        raise RuntimeError("the run's stored mesh is not the coned shell mesh in the same node order")
    moved = np.linalg.norm(run_X - X0, axis=1) > 1e-9
    mesh.coords_array = np.array(run_X, float)
    model = {"elements": {"element_family": ElementFamily.SHELL, "span_direction": span, "properties": props}}
    return mesh, MeshAssembler(mesh, model), moved


def deg_or_nan(v) -> float:
    return float("nan") if v is None else float(np.degrees(v))


# ---------------------------------------------------------------------------------------------------------------
# the T14 states on the shell (glue of l5tw_t14_run.main, re-sequenced; every function it calls is imported)
# ---------------------------------------------------------------------------------------------------------------
def state_loads(bp, Xb, f_blade, kp_bd, support, coupling) -> tuple[dict, dict]:
    """``(loads, meta)``: nodal forces (blade frame) of the T14 states ``torque``, ``bend``, ``shear``, ``intro`` and of V1 ``shear_web`` (the shear wrench realised through the web nodes of each strip)."""
    rows, F_all, M_all, z_all = bp.bin_rows(Xb, f_blade, kp_bd)

    def ref_axis(z):
        return bp.ref_axis_mesh(kp_bd, z)

    r_all, r_root = ref_axis(z_all), ref_axis(0.0)[0]
    z_mid = 0.5 * (np.concatenate([[0.0], z_all[:-1]]) + z_all)
    groups = K14.wrench_groups(r_all, F_all, M_all, K14.axis_tangent(ref_axis, z_mid), r_root)
    k_strip = np.floor(Xb[:, 2] / bp.STRIP_M).astype(int)
    loaded = np.zeros(len(Xb), bool)
    loaded[support] = True
    bins = [b for b in np.unique(k_strip) if np.any(f_blade[k_strip == b])]
    if len(bins) != len(z_all):
        raise RuntimeError(f"{len(bins)} loaded bins against {len(z_all)} strips")
    f_group = {g: np.zeros_like(f_blade) for g in K14.GROUPS}
    f_web = np.zeros_like(f_blade)
    web_fallback = []
    for i, b in enumerate(bins):
        m = np.flatnonzero((k_strip == b) & loaded)
        r0 = ref_axis(z_all[i])[0]
        for g in K14.GROUPS:
            f_group[g][m] += K14.distribute_wrench(Xb[m], r0, groups[g][i, :3], groups[g][i, 3:])
        mw = np.flatnonzero((k_strip == b) & ~coupling)
        realised = None
        if len(mw) >= WEB_MIN_NODES:
            try:
                realised = (mw, K14.distribute_wrench(Xb[mw], r0, groups["shear"][i, :3], groups["shear"][i, 3:]))
            except ValueError:
                realised = None
        if realised is None:
            web_fallback.append(int(i))
            f_web[m] += K14.distribute_wrench(Xb[m], r0, groups["shear"][i, :3], groups["shear"][i, 3:])
        else:
            f_web[realised[0]] += realised[1]
    # V1 keeps the torque and bend states of the skin realisation; only the shear wrench moves to the webs
    loads = {"torque": f_group["torque"], "bend": f_group["bend"], "shear": f_group["shear"], "intro": f_blade - sum(f_group.values()), "shear_web": f_web}
    meta = {"n_strips": int(len(z_all)), "z_strips": z_all.tolist(), "sum_groups_max_abs_err": float(np.abs(sum(groups.values()) - np.hstack([F_all, M_all])).max()),
            "intro_force_norm_rel": float(np.linalg.norm(loads["intro"]) / np.linalg.norm(f_blade)), "web_realisation_fallback_strips": web_fallback,
            "n_web_realised": int(len(z_all) - len(web_fallback)),
            "shear_web_resultant_err_N": float(np.abs(f_web.sum(0) - f_group["shear"].sum(0)).max())}
    return loads, meta


class Context:
    """Everything one invocation needs: shell, system, participant (box read), reads."""

    def __init__(self, mesh_kind: str, run_means: Path, cone: float = R14.CONE, chord_divisions: float = 20.0):
        import l5_oneway_bd_parity as bp
        import l5tw_t5d_cross as X5
        import l5tw_t5d_defs as D
        import l7a_common as c
        import twist_p1 as tp
        from aeroelast.cli.run_bem_fsi import _build_mesh
        from aeroelast.core.mesh.cone import cone_directions

        import l5tw_t5d_core as C

        self.bp, self.X5, self.D, self.C, self.cone = bp, X5, D, C, cone
        self.t0 = time.time()
        self.mesh_kind = mesh_kind
        if mesh_kind == "t14":
            self.mesh, self.asm = R14.build_shell(cone, chord_divisions)
            self.moved_nodes = None
        else:
            self.mesh, self.asm, self.moved_nodes = build_shell_run(cone, chord_divisions, np.asarray(np.load(run_means)["X"], float))
        self.Xc = np.asarray(self.mesh.coords_array, float)
        self.n_dof, self.dpn = self.asm.dofs_count, self.asm.dofs_per_node
        self.Xb = C.to_blade_frame_points(self.Xc, cone, (0.0, 0.0, -R14.HUB))
        self.R_cone = C.cone_rotation(cone)
        self.span = np.asarray(cone_directions(cone, (0.0, 0.0, 1.0))[0], float)
        self.kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
        cfg = bp.production_cfg()
        cfg["bem"]["cone_structure"] = True
        cfg["bem"]["deformed_twist"] = True  # box_skin needs it (the participant raises otherwise); the shell reads below never feed a BEM
        cfg["bem"]["twist_estimator"] = "box_skin"
        cfg["mesh"]["generator"]["params"]["chord_divisions"] = int(chord_divisions)
        cmesh, viz, _ep = _build_mesh(cfg, bp.FLUID_YAML)
        self.prod = c.make_participant(cfg, cmesh, viz, None)
        self.idx = c.coupling_index(self.prod, self.mesh)
        self.sup = np.zeros(len(self.Xc), bool)
        self.sup[self.idx] = True
        import l5tw_t33_twist_diag as T33

        self.T33 = T33
        self.st = dict(np.load(T33.structure_path("n20")))
        self.ref_r = np.asarray(self.st["ref_r"], float)
        self.zr_ring = np.array([float(self.prod._ref_coords[np.asarray(rg), 2].mean()) for rg in self.prod._strip_ring_indices])
        self.box_fallback = list(self.prod.box_skin_fallback_strips)
        self.fracs = R14.FRACS
        self.k_near = {str(x): int(np.argmin(np.abs(self.ref_r - x * R_ROTOR))) for x in self.fracs}

    def stamp(self, msg):
        print(f"[{time.time() - self.t0:6.0f}s] {msg}", flush=True)

    # ---- the structure the stations come from (stored production ring labels) ---------------------------------------
    def gate_g0(self, run_means: Path, t5f_means: Path) -> dict:
        """G0: this shell's node coordinates against the stored means of run 11790528 and of the T5f run (same node order; the run's own mesh and the T14 mesh differ on web nodes)."""
        m = self.T33.Mesh("n20")
        out: dict = {"mesh": self.mesh_kind}
        for tag, path in (("run", run_means), ("t5f", t5f_means)):
            X = np.load(path)["X"]
            d = np.linalg.norm(X - self.Xc, axis=1)
            out[f"max_dist_{tag}_m"] = float(d.max())
            out[f"n_nodes_differing_{tag}"] = int((d > 1e-9).sum())
            out[f"differing_nodes_all_non_coupling_{tag}"] = bool(not np.any(d[self.sup] > 1e-9))
        out["max_dist_structure_mesh_m"] = float(np.abs(m.X - self.Xc).max())
        out["coupling_idx_equal"] = bool(np.array_equal(np.flatnonzero(m.coupling), np.sort(self.idx)))
        if self.moved_nodes is not None:
            out["n_nodes_moved_to_run_coordinates"] = int(self.moved_nodes.sum())
            out["moved_nodes_all_non_coupling"] = bool(not np.any(self.moved_nodes & self.sup))
        return out

    def stations(self, min_gap: float, free_mask: np.ndarray) -> tuple[list[np.ndarray], dict]:
        """Station node groups of the pick ``min_gap`` (0 = every physical ring): skin ring + web rows, claimed once, root / clamped rings dropped."""
        import l5tw_t83_section_read as T83

        m = self.T33.Mesh("n20")
        rings = T83.physical_rings(m.st["ring_label"])
        full = [m.full_ring(r) for r in rings]
        zmean = np.array([self.Xb[r, 2].mean() for r in rings])
        sel = C98.pick_rings(zmean, min_gap)
        node_free = free_mask.reshape(-1, self.dpn).all(axis=1)
        kept = [i for i in sel if node_free[full[i]].all()]
        groups, conflicts = C98.claim_nodes([full[i] for i in kept])
        groups = [g for g in groups if len(g) >= 3]
        return groups, {"n_rings_total": len(rings), "n_picked": int(len(sel)), "n_dropped_clamped": int(len(sel) - len(kept)), "n_stations": len(groups), "n_claim_conflicts": int(conflicts),
                        "z_first_last": [float(zmean[kept[0]]), float(zmean[kept[-1]])], "n_nodes_slaved": int(sum(len(g) for g in groups))}

    # ---- loads -----------------------------------------------------------------------------------------------------
    def dof(self, f3_rotor: np.ndarray) -> np.ndarray:
        f = np.zeros(self.n_dof)
        for d in range(3):
            f[d::self.dpn] = f3_rotor[:, d]
        return f

    def means_field(self, path: Path) -> np.ndarray:
        """The stored nodal force field on this mesh: the loaded nodes (skin) are matched by coordinates (1e-6 m, one to one); web nodes carry no load and are not matched."""
        from scipy.spatial import cKDTree

        mz = np.load(path)
        F = np.asarray(mz["F"], float)
        sel = np.flatnonzero(np.linalg.norm(F, axis=1) > 0.0)
        dist, j = cKDTree(self.Xc).query(np.asarray(mz["X"], float)[sel])
        if dist.max() > 1e-6 or len(np.unique(j)) != len(sel):
            raise RuntimeError(f"{path}: the loaded nodes are not nodes of the coned shell mesh: max distance {dist.max():.2e}")
        f = np.zeros((len(self.Xc), 3))
        f[j] = F[sel]
        return f

    # ---- reads -----------------------------------------------------------------------------------------------------
    def read(self, Ur: np.ndarray, f_full: np.ndarray | None = None, u_full: np.ndarray | None = None, profile: bool = False) -> dict:
        C, D, prod = self.C, self.D, self.prod
        Ub = Ur @ self.R_cone
        pr = D.ours_profiles(self.Xb[self.sup], Ub[self.sup], self.kp_bd)
        rec: dict = {"slab": K14.at_fracs(pr["z"], pr["rot_deg"], self.fracs), "tip_flap": float(C.extrapolate_to(pr["z"], pr["flap"], 117.0)),
                     "tip_edge": float(C.extrapolate_to(pr["z"], pr["edge"], 117.0)), "slab_z": np.round(pr["z"], 4).tolist(), "slab_deg": pr["rot_deg"].tolist()}
        if profile:
            rec["slab_flap"], rec["slab_edge"] = pr["flap"].tolist(), pr["edge"].tolist()
        Uc = Ur[self.idx]
        ring_deg = np.array([deg_or_nan(prod._section_rotation(Uc, np.asarray(r))) for r in prod._strip_ring_indices])
        box_deg = np.array([deg_or_nan(prod._strip_rotation(Uc, k)) for k in range(len(prod._strip_ring_indices))])
        ok = ~np.isnan(ring_deg)
        rec["ring_t14"] = K14.at_fracs(self.zr_ring[ok], ring_deg[ok], self.fracs)  # the T14 convention (ring z in the coned frame, at_fracs)
        rec["ring_strip_deg"], rec["box_strip_deg"] = ring_deg.tolist(), box_deg.tolist()
        from l5tw_t53_core import station_value

        rec["ring"] = {str(x): station_value(self.ref_r, ring_deg, x * R_ROTOR)[0] for x in self.fracs}  # the T83 / T93 convention
        rec["box"] = {str(x): station_value(self.ref_r, box_deg, x * R_ROTOR)[0] for x in self.fracs}
        rec["distortion"] = {}
        for x, k in self.k_near.items():
            nodes = self.idx[np.asarray(prod._strip_ring_indices[k])]
            rec["distortion"][x] = {"strip": k, **C98.ring_distortion_deg(self.Xc[nodes], Ur[nodes], self.span)}
        if f_full is not None and u_full is not None:
            rec["work_J"] = float(0.5 * f_full @ u_full)
        return rec


# ---------------------------------------------------------------------------------------------------------------
def cmd_shell(a) -> int:
    from run_s5_oneway import solve_static

    preset = check_preset()
    min_gap, mesh_kind = CONFIGS[a.config]
    cx = Context(mesh_kind, a.t64)
    stamp = cx.stamp
    doc: dict = {"config": {"name": a.config, "mesh": mesh_kind, "min_gap_m": min_gap, "preset_sha256": preset, "smoke": bool(a.smoke), "node_count": int(len(cx.Xc)), "n_dof": cx.n_dof,
                            "cone_deg": R14.CONE, "chord_divisions": 20.0, "env": {k: v for k, v in sorted(os.environ.items()) if k.startswith(("V2_BLADE", "IEA15", "OMP_", "SLURM_JOB"))},
                            "t5f_means": str(a.t5f), "t64_means": str(a.t64), "span_dir": cx.span.tolist(), "box_fallback_strips": cx.box_fallback,
                            "aeroelast": sys.modules["aeroelast"].__file__}, "cases": {}, "timing": {}, "gates": {}}

    def save(tag):
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(doc) + "\n")
        stamp(f"saved after {tag}")

    doc["gates"]["G0"] = cx.gate_g0(a.t64, a.t5f)
    stamp(f"G0 {doc['gates']['G0']}")
    K, free, f_cf = cx.X5.rotating_system(cx.asm, cx.mesh, cx.bp)
    free_mask = np.zeros(cx.n_dof, bool)
    free_mask[free] = True
    stamp(f"K_eff assembled, {len(free)} free dofs")
    if min_gap is None:
        T = None
        solver = C98.FactoredSolver(cx.asm, K, free)
        doc["station_info"] = None
        groups = []
    else:
        groups, sinfo = cx.stations(min_gap, free_mask)
        T, active, tinfo = C98.build_transform(cx.Xc, groups, cx.span, cx.n_dof, cx.dpn)
        KB, _f0, free_B = C98.reduce_system(K, np.zeros(cx.n_dof), T, active, free_mask)
        solver = C98.FactoredSolver(cx.asm, KB, free_B)
        doc["station_info"] = {**sinfo, **tinfo, "n_free_unknowns": int(len(free_B))}
        stamp(f"stations {doc['station_info']}")
    doc["timing"]["factored_s"] = time.time() - cx.t0
    stamp("factorised")

    def solve(f_full: np.ndarray) -> np.ndarray:
        if T is None:
            return solver.solve(f_full)
        return T @ solver.solve(T.T @ f_full)

    def run_case(name, f3_rotor, extra=None, profile=False):
        f = cx.dof(f3_rotor) + (extra if extra is not None else 0.0)
        u = solve(f)
        Ur = np.column_stack([u[d::cx.dpn] for d in range(3)])
        rec = cx.read(Ur, f, u, profile=profile)
        if groups:  # C-B: the stations are rigid in their plane
            dd = [C98.ring_distortion_deg(cx.Xc[g], Ur[g], cx.span)["deg"] for g in groups]
            rec["station_distortion_deg_max"] = float(np.max(dd))
        doc["cases"][name] = rec
        return rec

    zero3 = np.zeros((len(cx.Xc), 3))
    base = run_case("base", zero3, f_cf, profile=True)
    stamp(f"base slab 0.6R {base['slab']['0.6']:+.4f}")
    f64 = cx.means_field(a.t64)
    r64 = run_case("t64_total", f64, f_cf, profile=True)
    stamp(f"t64 total slab 0.6R {r64['slab']['0.6']:+.4f} box {r64['box']['0.6']:+.4f} tip flap {r64['tip_flap']:+.4f}")
    if a.config in ("A", "A_t14"):
        mz = np.load(a.t64)
        doc["cases"]["stored_U_t64"] = cx.read(np.asarray(mz["U"], float), profile=True)
        stamp("stored U of run 11790528 read")
    save("t64")
    if not a.smoke:
        f5 = cx.means_field(a.t5f)
        f_blade = cx.C.to_blade_frame_vectors(f5, R14.CONE)
        support = np.flatnonzero(np.linalg.norm(f5, axis=1) > 0.0)
        coupling = np.zeros(len(cx.Xc), bool)
        coupling[cx.idx] = True
        loads, meta = state_loads(cx.bp, cx.Xb, f_blade, cx.kp_bd, support, coupling)
        doc["states_meta"] = meta
        stamp(f"state loads: {meta['n_web_realised']} of {meta['n_strips']} strips realised through web nodes")
        for name, fb in loads.items():
            run_case(f"t5f_{name}", fb @ cx.R_cone.T)
            stamp(f"t5f {name}: slab 0.6R {doc['cases'][f't5f_{name}']['slab']['0.6']:+.4f}")
        save("t5f states")
        loaded = np.zeros(len(cx.Xc), bool)
        loaded[support] = True
        tipn = np.flatnonzero(loaded & (np.abs(cx.Xb[:, 2] - R14.TIP_Z) <= 0.5))
        r0t = cx.bp.ref_axis_mesh(cx.kp_bd, float(cx.Xb[tipn, 2].mean()))[0]
        doc["tip_nodes"] = int(len(tipn))
        for name, (Fv, Mv) in R14.TIP_LOADS.items():
            f3 = np.zeros_like(f_blade)
            f3[tipn] = K14.distribute_wrench(cx.Xb[tipn], r0t, Fv, Mv)
            run_case(f"tip_{name}", f3 @ cx.R_cone.T)
        save("tip loads")
        if a.g1 and a.config == "A_t14" and time.time() - cx.t0 < a.g1_deadline_s:
            f = cx.dof(zero3) + f_cf
            ref = solve_static(cx.asm, K, free, f)
            got = solve(f)
            doc["gates"]["G1_rel"] = float(np.linalg.norm(got - ref) / np.linalg.norm(ref))
            stamp(f"G1 {doc['gates']['G1_rel']:.2e}")
        elif a.g1 and a.config == "A_t14":
            doc["gates"]["G1_rel"] = "skipped (time)"
    doc["timing"]["elapsed_s"] = time.time() - cx.t0
    save("all")
    return 0


def cmd_make_blade(a) -> int:
    """The 0R (or any) BeamDyn table with the shear-twist couplings K16 = K26 = 0 (``l5tw_t14_core.zero_shear_twist``), for the unchanged T14 BeamDyn stage."""
    text = a.sonata.read_text()
    out = K14.modify_blade(text, K14.zero_shear_twist)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(out)
    _, eta, K, _M = K14.parse_blade(out)
    print(f"wrote {a.out} sha256 {hashlib.sha256(out.encode()).hexdigest()}; max |K16|, |K26| = {np.abs(K[:, 0, 5]).max():.1e}, {np.abs(K[:, 1, 5]).max():.1e}; K11 untouched")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("shell")
    s.add_argument("--config", choices=sorted(CONFIGS), required=True)
    s.add_argument("--out", type=Path, required=True)
    s.add_argument("--t5f", type=Path, default=T5F_MEANS)
    s.add_argument("--t64", type=Path, default=T64_MEANS)
    s.add_argument("--smoke", action="store_true", help="base + t64 total (+ stored U in A) only: timing and gates, no states, no tip loads")
    s.add_argument("--g1", action="store_true", help="G1: FactoredSolver against run_s5_oneway.solve_static on the base load (A_t14 only; one more factorisation)")
    s.add_argument("--g1-deadline-s", dest="g1_deadline_s", type=float, default=780.0)
    s.set_defaults(fn=cmd_shell)
    b = sub.add_parser("make-blade")
    b.add_argument("--sonata", type=Path, required=True)
    b.add_argument("--out", type=Path, required=True)
    b.set_defaults(fn=cmd_make_blade)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
