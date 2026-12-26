"""L5 T133 (odd/tasks/l5-two-way.md T133, L303; pre-set ``logs/l5_twoway/t133/README.md``): the linear twist difference shell against BeamDyn linear, split by LOAD COMPONENT.

Existing tools are imported and none is edited.  Components (README section 3): F, E, M = in-section parts of the projector's ``Np`` / ``Tp`` / ``Mp`` fields, A = the span parts, R = the hand-off remainder,
C = centrifugal (shell ``f_cf``; BeamDyn's rotating base).

    shell  --tag n20|n30   (job)    participant (flat_cut, box_skin), split of the mean nodal load, loads.npz; solid mesh of the run's case, K_eff, one factorisation, one solve per component, reads
    bd     --tag n20|n30   (job)    BeamDyn standalone linear (0R blade) per component, total, and four unit-torque bands
    table                  (login)  gates, per-component table, shares, required shift, 6x6 shear centre -> result.json, tables.md

Every number: corrected mesher f7f18809, runs cut_n20-11800099 / cut_n30-11800097, mean field of T128, twist read ``box_skin`` (``flat_cut`` beside), mesh sense, deg.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))

SCRATCH = Path(os.environ.get("SCRATCH", ""))
L5 = REPO / "logs/l5_twoway"
OUT = L5 / "t133"
RUNDIR = SCRATCH / "l5_twoway/t133"
TAGS = ("n20", "n30")
RUN = {
    "n20": SCRATCH / "l5_twoway/t126/cut_n20-11800099",
    "n30": SCRATCH / "l5_twoway/t126/cut_n30-11800097",
}
MEANS = {t: L5 / f"t128/cut_{t}/long/means.npz" for t in TAGS}
T130 = {t: L5 / f"t130/{t}" for t in TAGS}
BLADE_0R = L5 / "t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat"
R_ROTOR, HUB, PRECONE = 120.97, 3.97, -4.0
AERO = ("F", "E", "M", "A", "R")
COMPONENTS = AERO + ("C",)
STATIONS = (0.6, 0.8, 0.95)
BAND_EDGES = (0.0, 0.5, 0.7, 0.9, 1.0)  # r/R; B1 and B2 are the reported bands
TORQUE_AMPLITUDE = 30.0  # N m / m, the size of the 1 % aerodynamic moment
LIN_SCALE = 0.01
N_AZ = 24


# ---- pure functions (tools/tests/test_l5tw_t133_split.py) ---------------------------------------------------------------
def split_components(g_n, g_t, g_m, total, to_blade, from_blade) -> dict:
    """README 3.3: F / E / M = in-section (blade x, y) parts of the ``Np`` / ``Tp`` / ``Mp`` projections, R = in-section part of the remainder ``total - (g_n + g_t + g_m)``,
    A = the blade-frame span (z) parts of all four.  Fields are (n, 3) in the rotor frame; ``to_blade`` / ``from_blade`` rotate vectors.  The five sum to ``total``."""
    g_n, g_t, g_m, total = (np.asarray(v, float) for v in (g_n, g_t, g_m, total))
    parts = {"F": g_n, "E": g_t, "M": g_m, "R": total - (g_n + g_t + g_m)}
    out, span = {}, np.zeros_like(total)
    for k, v in parts.items():
        b = np.array(to_blade(v), float)
        s = np.zeros_like(b)
        s[:, 2] = b[:, 2]
        b[:, 2] = 0.0
        out[k] = np.asarray(from_blade(b), float)
        span += np.asarray(from_blade(s), float)
    out["A"] = span
    return out


def sum_residual(comp: dict, total) -> float:
    """G-L: max abs of (sum of the components - total) over the largest abs of ``total``."""
    total = np.asarray(total, float)
    return float(
        np.abs(sum(np.asarray(v, float) for v in comp.values()) - total).max() / np.abs(total).max()
    )


def shares(d: dict) -> dict:
    """``d_c / sum_c d_c``; a zero sum has no shares."""
    s = float(sum(d.values()))
    if abs(s) < 1e-12:
        raise ValueError("the differences sum to zero: no share is defined")
    return {k: float(v) / s for k, v in d.items()}


def band_of(rr: float) -> int:
    """Index of the band of ``BAND_EDGES`` holding ``r/R`` (the last band is closed at 1)."""
    if not (BAND_EDGES[0] <= rr <= BAND_EDGES[-1]):
        raise ValueError(f"r/R {rr} outside the blade")
    return int(min(np.searchsorted(BAND_EDGES, rr, side="right") - 1, len(BAND_EDGES) - 2))


def unit_torque_rows(rows, z_rows, band: int, amplitude: float, slab: float) -> np.ndarray:
    """BeamDyn rows ``(eta, Fx, Fy, Fz, Mx, My, Mz)`` with ONLY ``Mz = amplitude * slab`` on the slabs whose ``(z + HUB) / R`` lies in ``band`` (a uniform torque of ``amplitude`` N m per m of z)."""
    rows = np.array(rows, float)
    rr = (np.asarray(z_rows, float) + HUB) / R_ROTOR
    inside = np.array([band_of(min(max(x, 0.0), 1.0)) == band for x in rr])
    out = np.zeros_like(rows)
    out[:, 0] = rows[:, 0]
    out[inside, 6] = amplitude * slab
    return out


def required_torque(G, d) -> tuple[np.ndarray, np.ndarray]:
    """README 6: the band torques ``t`` [N m / m] with ``G t = d`` in the least-squares sense (``G`` [deg per N m / m], columns = bands, rows = points) and the fit residual ``G t - d``."""
    G, d = np.asarray(G, float), np.asarray(d, float)
    t = np.linalg.lstsq(G, d, rcond=None)[0]
    return t, G @ t - d


def shift_from_torque(t, p, kind: str) -> dict:
    """Shift = required torque per unit span / force per unit span.  ``flap``: force ``Fx_bd``, ``Mz = -dy_bd Fx`` so ``dy_bd = -t / p`` and ``dx_mesh = -dy_bd``; ``edge``: force ``Fy_bd``, ``Mz = +dx_bd Fy``."""
    t, p = np.asarray(t, float), np.asarray(p, float)
    if kind == "flap":
        dy = -t / p
        return {"dy_bd_m": dy, "dx_mesh_m": -dy}
    if kind == "edge":
        dx = t / p
        return {"dx_bd_m": dx, "dy_mesh_m": dx}
    raise ValueError(f"no line of action for a component of kind {kind!r}")


def shear_centre(K) -> dict:
    """Shear centre and tension centre of a 6x6 (order Fx Fy Fz Mx My Mz) FROM ITS REFERENCE POINT: with ``S = K^-1``, ``x_sc = -S[5,1] / S[5,5]``, ``y_sc = S[5,0] / S[5,5]``
    (a transverse force through that point gives no twist rate); tension centre ``x_tc = -S[4,2] / S[4,4]``-type terms from the 3x3 axial-bending block of ``K``."""
    K = np.asarray(K, float)
    S = np.linalg.inv(K)
    return {
        "x_sc": float(-S[5, 1] / S[5, 5]),
        "y_sc": float(S[5, 0] / S[5, 5]),
        "x_tc": float(-K[2, 4] / K[2, 2]),
        "y_tc": float(K[2, 3] / K[2, 2]),
        "GJ_eff": float(1.0 / S[5, 5]),
    }


def parse_bd_blade(path) -> tuple[np.ndarray, np.ndarray]:
    """``(eta (n,), K (n, 6, 6))`` of a BeamDyn blade file: after the DISTRIBUTED PROPERTIES line, per station one line with eta, six lines of stiffness, six of mass."""
    lines = Path(path).read_text().splitlines()
    i = next(k for k, s in enumerate(lines) if "DISTRIBUTED PROPERTIES" in s) + 1
    nums = [[float(x) for x in s.split()] for s in lines[i:] if s.strip()]
    eta, K = [], []
    for j in range(0, len(nums) - 12, 13):
        eta.append(nums[j][0])
        K.append(np.array(nums[j + 1 : j + 7], float))
    return np.array(eta), np.array(K)


def at_station(r, profile, rr: float, R: float = R_ROTOR) -> float:
    """The W row read of T130 (``station_read``): linear interpolation of a strip profile at ``r = rr R``."""
    return float(np.interp(rr * R, np.asarray(r, float), np.asarray(profile, float)))


def shell_on_bd_points(r, profile, z_bd, hub: float = HUB) -> np.ndarray:
    """A strip profile interpolated to BeamDyn's points ``z`` (``r = z + hub``); outside the strips the end value (shown in the tables as such)."""
    return np.interp(
        np.asarray(z_bd, float) + hub, np.asarray(r, float), np.asarray(profile, float)
    )


# ---- addendum 1: pure functions -----------------------------------------------------------------------------------------
VARIANTS = {
    "V0": (),
    "V1": ((5, 3), (5, 4)),
    "V2": ((5, 0), (5, 1)),
    "V3": ((5, 3), (5, 4), (5, 0), (5, 1)),
    "V4": ((5, 3), (5, 4), (5, 0), (5, 1), (5, 2)),
}  # compliance entries set to zero (and their transposes): V1 bend-twist, V2 shear-torsion (shear centre on the reference axis), V4 + extension-twist
FINE_EDGES = tuple(round(0.1 * i, 1) for i in range(11))
FIT_RANGE = (0.15, 0.92)  # r/R where the shell's box_skin profile is a read (addendum A1)


def decouple(K, variant: str) -> np.ndarray:
    """Addendum A2: the 6x6 whose COMPLIANCE has the entries of ``VARIANTS[variant]`` (and transposes) zeroed; the direct flexibilities are untouched.  ``V0`` returns ``K`` itself."""
    if variant not in VARIANTS:
        raise ValueError(f"unknown variant {variant!r}")
    K = np.asarray(K, float)
    if not VARIANTS[variant]:
        return K
    S = np.linalg.inv(K)
    for i, j in VARIANTS[variant]:
        S[i, j] = S[j, i] = 0.0
    return np.linalg.inv(S)


def modify_blade(text: str, fn) -> str:
    """A BeamDyn blade file with the six stiffness lines of every station replaced by ``fn(K)`` (17 significant digits, the file's own tab layout); every other line is the source's."""
    lines = text.splitlines()
    i = next(k for k, s in enumerate(lines) if "DISTRIBUTED PROPERTIES" in s) + 1
    while i < len(lines):
        if not lines[i].strip():
            i += 1
            continue
        if len(lines[i].split()) != 1:
            raise ValueError(f"line {i + 1}: expected a station's eta")
        K = np.array([[float(x) for x in lines[i + 1 + r].split()] for r in range(6)], float)
        new = np.asarray(fn(K), float)
        for r in range(6):
            lines[i + 1 + r] = "\t " + " \t ".join(f"{v:.16e}" for v in new[r])
        i += 7
        while i < len(lines) and not lines[i].strip():
            i += 1
        i += 6  # the mass matrix, untouched
    return "\n".join(lines) + "\n"


def band_shift(t, length, force, edges, lo: float, hi: float, kind: str) -> dict:
    """Addendum A1: the shift of the band ``[lo, hi)`` from sub-band torques ``t`` [N m / m], sub-band lengths [m] and sub-band force sums [N]: (sum t L) / (sum F), i.e. torque per unit span over
    force per unit span of the band.  ``lo`` and ``hi`` must be sub-band edges."""
    edges = np.asarray(edges, float)
    if not (np.any(np.isclose(edges, lo)) and np.any(np.isclose(edges, hi))):
        raise ValueError("the band ends are not sub-band edges")
    sel = (edges[:-1] > lo - 1e-9) & (edges[1:] < hi + 1e-9)
    t, length, force = (np.asarray(v, float) for v in (t, length, force))
    span = float(length[sel].sum())
    tq, p = float((t[sel] * length[sel]).sum() / span), float(force[sel].sum() / span)
    return {"torque_N_m_per_m": tq, "force_N_per_m": p, "length_m": span} | {
        k: float(v) for k, v in shift_from_torque(tq, p, kind).items()
    }


# ---- helpers of the job steps -------------------------------------------------------------------------------------------
def _p(tag: str) -> dict:
    o = OUT / tag
    return {
        "out": o,
        "loads": RUNDIR / tag / "loads.npz",
        "shell": o / "shell.json",
        "fields": RUNDIR / tag / "u_fields.npz",
        "solve": o / "solve.json",
        "bd": o / "bd.json",
        "work": RUNDIR / tag / "bd",
    }


def _j(p) -> dict:
    return json.loads(Path(p).read_text())


def _w(p: Path, doc) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(doc, indent=1, default=float) + "\n")


def _stamper():
    t0 = time.time()
    return lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)


def _match(a, b, tol: float = 1e-6) -> np.ndarray:
    """Index in ``b`` of every point of ``a`` (one to one within ``tol``)."""
    from scipy.spatial import cKDTree

    d, j = cKDTree(np.asarray(b, float)).query(np.asarray(a, float))
    if float(d.max()) > tol or len(np.unique(j)) != len(j):
        raise SystemExit(
            f"node match failed: max distance {float(d.max()):.3e} m, {len(j) - len(np.unique(j))} duplicates"
        )
    return j


def backward_error(K, free, u, f) -> float:
    """Rigal-Gaches normwise backward error on the free dofs, infinity norms (as ``l5tw_t112.backward_error``)."""
    import scipy.sparse as sp

    kff = sp.csr_matrix(K)[free][:, free]
    uf, ff = np.asarray(u, float)[free], np.asarray(f, float)[free]
    return float(
        np.linalg.norm(kff @ uf - ff, np.inf)
        / (abs(kff).sum(axis=1).max() * np.linalg.norm(uf, np.inf) + np.linalg.norm(ff, np.inf))
    )


def projected_components(part, up0, stamp) -> tuple[dict, dict]:
    """README 3.1: azimuth means of the projector's output for the whole BEM result and for ``Np`` / ``Tp`` / ``Mp`` alone, with the SAME call arguments as the production call; G-P per azimuth."""
    import dataclasses

    project0 = part._projector.project
    acc = dict.fromkeys(("full", "N", "T", "M"), 0.0)
    worst, kw_seen, strips, last_full = 0.0, None, [], [None]

    def spy(bem_result, *args, **kwargs):
        nonlocal worst, kw_seen
        zero = lambda v: np.zeros_like(np.asarray(v, float))  # noqa: E731
        full = np.asarray(project0(bem_result, *args, **kwargs), float)
        only = {
            "N": dataclasses.replace(bem_result, Tp=zero(bem_result.Tp), Mp=zero(bem_result.Mp)),
            "T": dataclasses.replace(bem_result, Np=zero(bem_result.Np), Mp=zero(bem_result.Mp)),
            "M": dataclasses.replace(bem_result, Np=zero(bem_result.Np), Tp=zero(bem_result.Tp)),
        }
        parts = {k: np.asarray(project0(v, *args, **kwargs), float) for k, v in only.items()}
        worst = max(
            worst,
            float(
                np.linalg.norm(parts["N"] + parts["T"] + parts["M"] - full) / np.linalg.norm(full)
            ),
        )
        for k, v in {"full": full, **parts}.items():
            acc[k] = acc[k] + v / N_AZ
        kw_seen = {
            "n_args": len(args),
            "kwargs": {
                k: (None if v is None else (np.asarray(v).shape if hasattr(v, "__len__") else v))
                for k, v in kwargs.items()
            },
        }
        strips.append([np.asarray(getattr(bem_result, c), float) for c in ("Np", "Tp", "Mp")])
        last_full[0] = full
        return full

    part._projector.project = spy
    try:
        for az in np.arange(0.0, 360.0, 360.0 / N_AZ):
            part._partner_theta = np.radians(az)
            f, _res = part._compute_forces(up0)
            last = np.asarray(f, float)
    finally:
        part._projector.project = project0
    if len(strips) != N_AZ:
        raise SystemExit(f"the projector was called {len(strips)} times for {N_AZ} azimuths")
    stamp(
        f"replay of the mean field at {N_AZ} azimuths; G-P worst relative residual {worst:.3e}; projector call {kw_seen}"
    )
    info = {
        "G_P_worst_rel": worst,
        "call": str(kw_seen),
        "strip_means": np.mean(np.array(strips), axis=0).tolist(),
        "returned_equals_projection": bool(np.array_equal(last, last_full[0])),
    }
    return acc, info


def solid_system(run: Path, stamp):
    """README 2: the mesh, the assembler and the properties of the SOLID side of the run's own case (``case/solid.yaml``), built by the runner's own methods in a scratch copy of the case; no solver, no preCICE participant."""
    import shutil
    import tempfile

    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.solvers.fsi.runner import FSIRunner

    work = Path(tempfile.mkdtemp(prefix="t133_case_"))
    for f in ("solid.yaml", "precice-config.xml"):
        shutil.copy(run / "case" / f, work / f)
    cwd = os.getcwd()
    os.chdir(work)
    try:
        r = FSIRunner(work / "solid.yaml", working_dir=work)
        params = dict(r.config.mesh.generator.params)
        mesh = r._setup_mesh()
        r.mesh = mesh
        r._material = r._create_material()
        model = r._build_model_config()
    finally:
        os.chdir(cwd)
    if "properties" not in model["elements"]:
        raise SystemExit(
            "the runner did not produce composite section properties: not the production structure"
        )
    stamp(
        f"solid mesh of the case: {mesh.node_count} nodes; generator params {params}; renumber {r.config.mesh.renumber}; span_direction {model['elements'].get('span_direction')}"
    )
    rotor = r.config.solver.rotor
    return (
        mesh,
        MeshAssembler(mesh, model),
        {
            "params": {k: (v if not isinstance(v, Path) else str(v)) for k, v in params.items()},
            "renumber": r.config.mesh.renumber,
            "omega": float(rotor.omega),
            "rotation_axis": list(rotor.rotation_axis),
            "rotation_center": list(rotor.rotation_center),
            "span_direction": list(model["elements"].get("span_direction", [])),
        },
    )


def solve_fields(tag: str, stamp) -> tuple[np.ndarray, dict, dict]:
    """README 2: ``K_eff u = f_c`` for every component of ``loads.npz`` and the total on the solid mesh of the run's own case: ``(solid node coordinates, {component: (n, dofs per node) displacement}, report)``."""
    import l5_oneway_bd_parity as bp
    import l5tw_t5d_cross as X5
    import l5tw_t98_core as C98

    lz = {
        k: np.asarray(v) for k, v in np.load(_p(tag)["loads"]).items() if k != "strip_cols"
    }  # read whole, now
    mesh, asm, sinfo = solid_system(RUN[tag], stamp)
    xs = np.asarray(mesh.coords_array, float)
    if (
        abs(sinfo["omega"] - X5.OMEGA) > 1e-12
        or not np.allclose(sinfo["rotation_axis"], bp.AXIS)
        or not np.allclose(sinfo["rotation_center"], [0.0, 0.0, -X5.HUB])
    ):
        raise SystemExit(f"the rotor of the case {sinfo} is not the one of rotating_system")
    js = _match(lz["X"], xs)  # coupling node -> solid node
    dpn, n_dof = asm.dofs_per_node, asm.dofs_count
    K, free, f_cf = X5.rotating_system(asm, mesh, bp)
    stamp(
        f"K_eff assembled: {n_dof} dofs, {len(free)} free; centrifugal resultant [N] {f_cf.reshape(-1, dpn)[:, :3].sum(0).round(1).tolist()}"
    )

    def dof(f3p) -> np.ndarray:
        f = np.zeros(n_dof)
        for d in range(3):
            f[js * dpn + d] = np.asarray(f3p, float)[:, d]
        return f

    rhs = {k: dof(lz[k]) for k in AERO}
    rhs["C"] = f_cf
    rhs["total"] = dof(lz["total"]) + f_cf
    solver = C98.FactoredSolver(asm, K, free)
    stamp("factorised")
    fields, rep = {}, {}
    for k, f in rhs.items():
        u = solver.solve(f)
        fields[k] = u.reshape(-1, dpn).copy()
        rep[k] = {
            "backward_error": backward_error(K, free, u, f),
            "work_J": float(0.5 * f @ u),
            "max_abs_u_m": float(np.abs(fields[k][:, :3]).max()),
        }
        stamp(
            f"solved {k}: backward error {rep[k]['backward_error']:.2e}, max abs u {rep[k]['max_abs_u_m']:.4f} m"
        )
    solid = sinfo | {
        "n_nodes": int(len(xs)),
        "n_dof": int(n_dof),
        "n_free": int(len(free)),
        "operator": "K + K_G + K_SP (l5tw_t5d_cross.rotating_system)",
    }
    return xs, fields, {"solid": solid, "solves": rep}


def cmd_solve(a) -> int:
    import l5tw_t68_span as SP

    for m in ("aeroelast", "_aeroelast"):
        SP.import_proof(m, a.snap_src)
    p = _p(a.tag)
    xs, fields, sdoc = solve_fields(a.tag, _stamper())
    np.savez_compressed(p["fields"], X=xs, **fields)
    _w(p["solve"], sdoc)
    return 0


# ---- step shell (job) ---------------------------------------------------------------------------------------------------
def cmd_shell(a) -> int:  # noqa: PLR0915
    import l5tw_t68_span as SP

    proof = {
        m: SP.import_proof(m, a.snap_src)
        for m in ("aeroelast", "_aeroelast", "aeroelast.solvers.bem.force_projection")
    }  # FIRST: the tools below edit sys.path
    import copy

    import yaml
    from aeroelast.cli import run_bem_fsi as cli
    from aeroelast.solvers.bem.fsi_participant import build_from_config

    import l5tw_t5d_core as C5D
    import l5tw_t80_reverse_swap as K80

    stamp, p, run = _stamper(), _p(a.tag), RUN[a.tag]
    proc = None
    if (
        a.reuse_loads and not a.loads_only and not a.reuse_fields
    ):  # the structural solve runs beside the participant builds
        import subprocess

        proc = subprocess.Popen(
            [
                sys.executable,
                "-u",
                str(Path(__file__).resolve()),
                "solve",
                "--tag",
                a.tag,
                "--snap-src",
                a.snap_src,
            ]
        )
    print(
        "env overrides that reach the mesher:",
        {k: v for k, v in os.environ.items() if k.startswith(("V2_BLADE", "GMSH", "MESH"))},
        flush=True,
    )
    cfg_path = run / "case" / "fluid.yaml"
    cfg = yaml.safe_load(cfg_path.read_text())
    if cfg["bem"].get("twist_estimator") != "flat_cut":
        raise SystemExit(f"the case of {run} does not read flat_cut")
    cmesh, viz, ep = cli._build_mesh(cfg, cfg_path)
    stamp(
        f"coupling mesh built: {len(cmesh.nodes)} nodes; params {cfg['mesh']['generator']['params']}"
    )
    parts = {}
    for est in ("flat_cut", "box_skin"):
        c = copy.deepcopy(cfg)
        c["bem"]["twist_estimator"] = est
        parts[est] = build_from_config(
            cmesh, c, viz_mesh=viz, element_properties=cli._effective_element_properties(c, ep)
        )
    part = parts["flat_cut"]
    xp, sense, ref_r = (
        np.asarray(part._ref_coords, float),
        float(part._twist_mesh_to_bem),
        np.asarray(part._ref_r, float),
    )
    mz = np.load(MEANS[a.tag])
    ip = _match(xp, mz["X"])
    up0, f_mean = np.asarray(mz["U"], float)[ip], np.asarray(mz["F"], float)[ip]
    off = np.ones(len(mz["X"]), bool)
    off[ip] = False
    if np.abs(mz["F"][off]).max(initial=0.0) > 0.0:
        raise SystemExit("the stored mean load is not confined to the coupling nodes")

    def read(
        up,
    ) -> dict:  # mesh sense, deg, per strip; flap / edge / axial channels of the flat_cut participant beside
        fed = {e: K80.fed_channels(parts[e], up) for e in parts}
        return {
            "box_skin": (np.asarray(fed["box_skin"]["tw_ad"], float) / sense).tolist(),
            "flat_cut": (np.asarray(fed["flat_cut"]["tw_ad"], float) / sense).tolist(),
            "flap": np.asarray(fed["flat_cut"]["flap"], float).tolist(),
            "edge": np.asarray(fed["flat_cut"]["edge"], float).tolist(),
        }

    stored = _j(T130[a.tag] / "field.json")["profiles_mesh_sense_deg"]
    mean_read = read(up0)
    ctl = {
        e: float(np.abs(np.asarray(mean_read[e]) - np.asarray(stored[e])).max())
        for e in ("box_skin", "flat_cut")
    }
    stamp(f"control: my read of the stored mean U against t130 field.json, max abs deg {ctl}")
    if a.reuse_loads:  # the split of an earlier pass of this tool on the same mean field (loads.npz); the replay is not repeated
        lz = np.load(p["loads"])
        jl = _match(
            xp, lz["X"]
        )  # two builds of the same mesh need not agree to the last bit: matched within 1e-6 m, one to one
        worst = float(np.abs(lz["total"][jl] - f_mean).max() / np.abs(f_mean).max())
        stamp(
            f"reuse of loads.npz: identity order {bool(np.array_equal(jl, np.arange(len(jl))))}, max coordinate difference {float(np.abs(lz['X'][jl] - xp).max()):.3e} m, total against the mean field {worst:.3e}"
        )
        if worst > 1e-12:
            raise SystemExit("loads.npz is not the split of this participant's mean field")
        comp, pinfo, extra = (
            {k: np.asarray(lz[k], float)[jl] for k in AERO},
            _j(p["shell"])["projector"],
            {},
        )
    else:
        acc, pinfo = projected_components(part, up0, stamp)
    to_b = lambda v: C5D.to_blade_frame_vectors(v, PRECONE)  # noqa: E731
    from_b = lambda v: np.asarray(v, float) @ C5D.cone_rotation(PRECONE).T  # noqa: E731
    if not a.reuse_loads:
        comp, extra = (
            split_components(acc["N"], acc["T"], acc["M"], f_mean, to_b, from_b),
            {"replay": acc["full"]},
        )
    g_l = sum_residual(comp, f_mean)
    res = {
        k: {
            "force_rotor_N": v.sum(0).tolist(),
            "force_blade_N": to_b(v).sum(0).tolist(),
            "abs_sum_N": float(np.abs(v).sum()),
        }
        for k, v in {**comp, "total": f_mean, **extra}.items()
    }
    stamp(
        f"split: G-L {g_l:.3e}; blade-frame resultants [N] { {k: [round(x, 1) for x in v['force_blade_N']] for k, v in res.items()} }"
    )
    rings = [np.asarray(r) for r in part._strip_ring_indices]
    xb = C5D.to_blade_frame_points(xp, PRECONE, (0.0, 0.0, -HUB))
    geo = {
        "x_min": [float(xb[r, 0].min()) for r in rings],
        "x_max": [float(xb[r, 0].max()) for r in rings],
        "z_mean": [float(xb[r, 2].mean()) for r in rings],
    }
    p["loads"].parent.mkdir(parents=True, exist_ok=True)
    if not a.reuse_loads:  # in a reuse pass the solve process is reading this file
        np.savez_compressed(
            p["loads"],
            X=xp,
            total=f_mean,
            **comp,
            ref_r=ref_r,
            strips=mz["strips"],
            strip_cols=mz["strip_cols"],
        )
    doc = {
        "config": {
            "run": str(run),
            "means": str(MEANS[a.tag]),
            "src": proof,
            "sense_mesh_to_bem": sense,
            "n_coupling_nodes": int(len(xp)),
            "job": os.environ.get("SLURM_JOB_ID"),
        },
        "ref_r": ref_r.tolist(),
        "strip_geometry_blade_frame": geo,
        "control_read_vs_t130": ctl,
        "projector": pinfo,
        "G_L": g_l,
        "resultants": res,
        "mean_field_read": mean_read,
    }
    _w(p["shell"], doc)
    stamp(f"wrote {p['loads']} and {p['shell']} (loads only)")
    if a.loads_only:
        return 0

    if (
        proc is not None or a.reuse_fields
    ):  # the solve ran beside the participant builds (README 8: one job per mesh inside 19 min)
        if proc is not None and proc.wait() != 0:
            raise SystemExit("the solve process failed")
        fz = np.load(p["fields"])
        xs, fields, sdoc = fz["X"], {k: fz[k] for k in (*COMPONENTS, "total")}, _j(p["solve"])
    else:
        xs, fields, sdoc = solve_fields(a.tag, stamp)
        np.savez_compressed(p["fields"], X=xs, **fields)
    js = _match(xp, xs)  # coupling node -> solid node
    out = {}
    for k in (*COMPONENTS, "total"):
        out[k] = {"read": read(np.asarray(fields[k], float)[js, :3]), **sdoc["solves"][k]}
        stamp(
            f"read {k}: box_skin at 0.6 / 0.8 / 0.95 R {[round(at_station(ref_r, out[k]['read']['box_skin'], x), 4) for x in STATIONS]}"
        )
    us = np.asarray(mz["U"], float)[_match(xs, mz["X"])]
    d_u = np.asarray(fields["total"], float)[:, :3] - us
    doc["solid"], doc["solves"] = sdoc["solid"], out
    doc["static_minus_coupled_mean_displacement"] = {
        "max_abs_m": float(np.abs(d_u).max()),
        "max_abs_coupled_m": float(np.abs(us).max()),
        "rms_m": float(np.sqrt((d_u**2).mean())),
    }
    _w(p["shell"], doc)
    stamp(
        f"wrote {p['shell']}; static - coupled mean displacement {doc['static_minus_coupled_mean_displacement']}"
    )
    return 0


# ---- step bd (job) ------------------------------------------------------------------------------------------------------
def cmd_bd(a) -> int:
    if (
        os.environ.get("T133_BD_MODE") == "addendum"
    ):  # addendum 1: the finer torque bands and the decoupled 6x6 variants
        return cmd_bd2(a)
    import l5tw_t5d_core as C5D
    import l5tw_t53_bd as B

    stamp, p = _stamper(), _p(a.tag)
    B.SONATA = BLADE_0R.resolve()
    if (B.PRECONE, B.HUB, B.R_ROTOR, B.LIN_SCALE) != (PRECONE, HUB, R_ROTOR, LIN_SCALE):
        raise SystemExit("constants of l5tw_t53_bd changed")
    h = B.harness()
    slab = float(h["bp"].STRIP_M)
    lz = np.load(p["loads"])
    mz = np.load(
        MEANS[a.tag]
    )  # the slabs are those of T130: every node of the stored mesh enters the slab's mean z, loaded or not
    ip = _match(lz["X"], mz["X"])
    xb = C5D.to_blade_frame_points(mz["X"], PRECONE, (0.0, 0.0, -HUB))
    rows, z_rows = {}, {}
    for k in (*AERO, "total"):
        full = np.zeros_like(np.asarray(mz["F"], float))
        full[ip] = lz[k]
        rows[k], _f, _m, z_rows[k] = h["bp"].bin_rows(
            xb, C5D.to_blade_frame_vectors(full, PRECONE), h["kp_bd"]
        )
    key = lambda z: np.round(np.asarray(z) / slab).astype(int)  # noqa: E731
    acc = {int(q): np.zeros(6) for q in key(z_rows["total"])}
    for k in AERO:
        for q, r in zip(key(z_rows[k]), rows[k], strict=True):
            acc[int(q)] += r[1:7]
    summed = np.array([acc[int(q)] for q in key(z_rows["total"])])
    g_l2 = float(np.abs(summed - rows["total"][:, 1:7]).max() / np.abs(rows["total"][:, 1:7]).max())
    stamp(
        f"rows: {len(rows['total'])} slabs of {slab} m; G-L2 {g_l2:.3e}; force columns of M max abs {np.abs(rows['M'][:, 1:4]).max():.3e} N against {np.abs(rows['total'][:, 1:4]).max():.3e}"
    )
    p["work"].mkdir(parents=True, exist_ok=True)
    base_run = B.bd_run_full(h, p["work"], "up4_noload", None)
    base, z = B.angles(base_run), base_run["z"]
    doc = {
        "config": {
            "blade": str(B.SONATA),
            "blade_sha256": hashlib.sha256(B.SONATA.read_bytes()).hexdigest(),
            "deck_dir": str(h["bp"].DECK_DIR),
            "up_deg": B.UP,
            "omega_rad_s": B.OMEGA,
            "lin_scale": LIN_SCALE,
            "slab_m": slab,
            "loads": str(p["loads"]),
            "torque_amplitude": TORQUE_AMPLITUDE,
            "band_edges": list(BAND_EDGES),
            "job": os.environ.get("SLURM_JOB_ID"),
        },
        "z": z.tolist(),
        "G_L2": g_l2,
        "M_force_columns_max_abs_N": float(np.abs(rows["M"][:, 1:4]).max()),
        "base": {q: np.asarray(v).tolist() for q, v in base.items()},
        "rows": {k: rows[k].tolist() for k in rows},
        "z_rows": {k: np.asarray(z_rows[k]).tolist() for k in z_rows},
        "kp_bd": np.asarray(h["kp_bd"]).tolist(),
        "increments": {},
    }

    def run(label: str, r, scale: float, divide: float = 1.0) -> None:
        got = B.bd_run_full(h, p["work"], f"up4_{label}", B.scaled(r, scale))
        if not np.array_equal(got["z"], z):
            raise SystemExit("quadrature points differ between runs")
        tot = B.total(base, B.angles(got), scale)
        doc["increments"][label] = {
            q: ((np.asarray(tot[q]) - np.asarray(base[q])) / divide).tolist()
            for q in ("rdzr", "flap", "edge")
        }
        _w(p["bd"], doc)
        stamp(
            f"{label}: rdzr increment at 0.6 / 0.8 / 0.95 R {[round(float(np.interp(x * R_ROTOR - HUB, z, doc['increments'][label]['rdzr'])), 5) for x in STATIONS]}"
        )

    for k in ("total", *AERO):
        run(k, rows[k], LIN_SCALE)
    for b in range(len(BAND_EDGES) - 1):
        run(
            f"torque_B{b}",
            unit_torque_rows(rows["total"], z_rows["total"], b, TORQUE_AMPLITUDE, slab),
            1.0,
            divide=TORQUE_AMPLITUDE,
        )
    stored = _j(T130[a.tag] / "bd_R.json")
    mine = np.asarray(base["rdzr"]) + np.asarray(doc["increments"]["total"]["rdzr"])
    doc["G_B1_max_abs_deg"] = float(
        np.abs(mine - np.asarray(stored["cases"]["t64_all_lin"]["profile"]["rdzr"])).max()
    )
    doc["G_B1_base_max_abs_deg"] = float(
        np.abs(np.asarray(base["rdzr"]) - np.asarray(stored["base_profile"]["rdzr"])).max()
    )
    doc["G_B2_max_abs_deg"] = float(
        np.abs(
            sum(np.asarray(doc["increments"][k]["rdzr"]) for k in AERO)
            - np.asarray(doc["increments"]["total"]["rdzr"])
        ).max()
    )
    _w(p["bd"], doc)
    stamp(
        f"G-B1 {doc['G_B1_max_abs_deg']:.3e} (base {doc['G_B1_base_max_abs_deg']:.3e}) G-B2 {doc['G_B2_max_abs_deg']:.3e} deg; wrote {p['bd']}"
    )
    return 0


# ---- addendum 1, step bd with T133_BD_MODE=addendum (job) ---------------------------------------------------------------
def torque_rows_between(
    rows, z_rows, lo: float, hi: float, amplitude: float, slab: float
) -> np.ndarray:
    """As :func:`unit_torque_rows` for the slabs with ``lo <= (z + HUB) / R < hi`` (``hi`` = 1 closes the band)."""
    rows = np.array(rows, float)
    rr = (np.asarray(z_rows, float) + HUB) / R_ROTOR
    inside = (rr >= lo) & ((rr < hi) | (hi >= 1.0))
    out = np.zeros_like(rows)
    out[:, 0] = rows[:, 0]
    out[inside, 6] = amplitude * slab
    return out


def cmd_bd2(a) -> int:
    import l5tw_t53_bd as B

    stamp, p = _stamper(), _p(a.tag)
    first = _j(p["bd"])
    rows = {k: np.asarray(first["rows"][k], float) for k in ("F", "E", "M", "total")}
    z_tot, slab = np.asarray(first["z_rows"]["total"], float), float(first["config"]["slab_m"])
    work = p["work"].parent / "bd2"
    work.mkdir(parents=True, exist_ok=True)
    src = BLADE_0R.read_text()
    k0 = parse_bd_blade(BLADE_0R)[1]
    doc = {
        "config": {
            "job": os.environ.get("SLURM_JOB_ID"),
            "blade": str(BLADE_0R),
            "fine_edges": list(FINE_EDGES),
            "torque_amplitude": TORQUE_AMPLITUDE,
            "variants": {k: list(v) for k, v in VARIANTS.items()},
        },
        "z": first["z"],
        "fine": {},
        "variants": {},
    }

    def linear(h, base, label: str, r, scale: float, divide: float = 1.0) -> list:
        got = B.bd_run_full(h, work, f"up4_{label}", B.scaled(r, scale))
        if not np.array_equal(got["z"], np.asarray(first["z"], float)):
            raise SystemExit("quadrature points differ between runs")
        tot = B.total(base, B.angles(got), scale)
        return ((np.asarray(tot["rdzr"]) - np.asarray(base["rdzr"])) / divide).tolist()

    B.SONATA = BLADE_0R.resolve()
    h = B.harness()
    base = B.angles(B.bd_run_full(h, work, "up4_noload", None))
    for i in range(len(FINE_EDGES) - 1):
        doc["fine"][f"b{i}"] = linear(
            h,
            base,
            f"fine_b{i}",
            torque_rows_between(
                rows["total"], z_tot, FINE_EDGES[i], FINE_EDGES[i + 1], TORQUE_AMPLITUDE, slab
            ),
            1.0,
            TORQUE_AMPLITUDE,
        )
    stamp("ten unit-torque bands done")
    for var in VARIANTS:
        blade = work / f"blade_{var}.dat"
        blade.write_text(modify_blade(src, lambda k, var=var: decouple(k, var)))
        _eta, k1 = parse_bd_blade(blade)
        B.SONATA = blade.resolve()
        hv = B.harness()
        bv = B.angles(B.bd_run_full(hv, work, f"up4_{var}_noload", None))
        rec = {
            "blade_sha256": hashlib.sha256(blade.read_bytes()).hexdigest(),
            "base": np.asarray(bv["rdzr"]).tolist(),
            "max_change_of_K_over_max_K": float(np.abs(k1 - k0).max() / np.abs(k0).max()),
            "shear_centre_band_mean_y": float(np.mean([shear_centre(k)["y_sc"] for k in k1])),
            "increments": {},
        }
        for k, r in rows.items():
            rec["increments"][k] = linear(hv, bv, f"{var}_{k}", r, LIN_SCALE)
        doc["variants"][var] = rec
        _w(p["out"] / "bd2.json", doc)
        zz = np.asarray(first["z"], float)
        stamp(
            f"{var}: base and F / M / E / total at 0.8 R {[round(float(np.interp(0.8 * R_ROTOR - HUB, zz, v)), 4) for v in (rec['base'], *(rec['increments'][q] for q in ('F', 'M', 'E', 'total')))]}"
        )
    v0 = doc["variants"]["V0"]
    doc["control_V0_max_abs_deg"] = {
        k: float(
            np.abs(
                np.asarray(v0["increments"][k]) - np.asarray(first["increments"][k]["rdzr"])
            ).max()
        )
        for k in rows
    } | {"base": float(np.abs(np.asarray(v0["base"]) - np.asarray(first["base"]["rdzr"])).max())}
    _w(p["out"] / "bd2.json", doc)
    stamp(f"control V0 {doc['control_V0_max_abs_deg']}; wrote {p['out'] / 'bd2.json'}")
    return 0


# ---- step table (login) -------------------------------------------------------------------------------------------------
KIND = {
    "F": ("flap", 1),
    "E": ("edge", 2),
}  # the components with a line of action: (kind, force column of the BeamDyn rows)


def rows_sum_residual(rows: dict, z_rows: dict, slab: float) -> float:
    """G-L2: the BeamDyn rows of the aerodynamic components summed slab by slab (slab index = floor(z / slab)) against the rows of the total, max abs over the largest abs of the total.
    (The job's own print keyed the slabs by round(z / slab), which merges neighbours when the slab's mean z sits at its centre; the rows stored in bd.json are re-keyed here.)"""
    key = lambda z: np.floor(np.asarray(z, float) / slab).astype(int)  # noqa: E731
    tot = np.asarray(rows["total"], float)
    index = {int(q): i for i, q in enumerate(key(z_rows["total"]))}
    if len(index) != len(tot):
        raise ValueError("two slabs of the total share an index")
    acc = np.zeros((len(tot), 6))
    for k in AERO:
        for q, r in zip(key(z_rows[k]), np.asarray(rows[k], float), strict=True):
            acc[index[int(q)]] += r[1:7]
    return float(np.abs(acc - tot[:, 1:7]).max() / np.abs(tot[:, 1:7]).max())


def band_mask(z_rows, b: int) -> np.ndarray:
    rr = (np.asarray(z_rows, float) + HUB) / R_ROTOR
    return np.array([band_of(min(max(x, 0.0), 1.0)) == b for x in rr])


def build_tag(tag: str) -> dict:  # noqa: PLR0915
    """Gates, per-component twists and differences, shares and the required shift of one mesh from that mesh's own products."""
    p = _p(tag)
    sh, bd = _j(p["shell"]), _j(p["bd"])
    t130 = {"field": _j(T130[tag] / "field.json"), "bd": _j(T130[tag] / "bd_R.json")}
    r, z = np.asarray(sh["ref_r"], float), np.asarray(bd["z"], float)
    nb = len(BAND_EDGES) - 1
    out: dict = {
        "tag": tag,
        "jobs": {"shell": sh["config"]["job"], "bd": bd["config"]["job"]},
        "solid": sh["solid"],
        "z_bd": z.tolist(),
        "ref_r": r.tolist(),
    }
    shell = {
        e: {k: np.asarray(sh["solves"][k]["read"][e], float) for k in (*COMPONENTS, "total")}
        for e in ("box_skin", "flat_cut")
    }
    mean = {e: np.asarray(sh["mean_field_read"][e], float) for e in ("box_skin", "flat_cut")}
    base = np.asarray(bd["base"]["rdzr"], float)
    beam = {k: np.asarray(bd["increments"][k]["rdzr"], float) for k in AERO} | {
        "C": base,
        "total": base + np.asarray(bd["increments"]["total"]["rdzr"], float),
    }
    st = lambda prof: {str(x): at_station(r, prof, x) for x in STATIONS}  # noqa: E731
    sb = lambda prof: {str(x): float(np.interp(x * R_ROTOR - HUB, z, prof)) for x in STATIONS}  # noqa: E731
    # gates
    s1 = {
        e: float(np.abs(shell[e]["total"] - sum(shell[e][k] for k in COMPONENTS)).max())
        for e in shell
    }
    s2 = {
        e: {
            "stations": {x: v - st(mean[e])[x] for x, v in st(shell[e]["total"]).items()},
            "max_abs_strips": float(np.nanmax(np.abs(shell[e]["total"] - mean[e]))),
        }
        for e in shell
    }
    stored_term = {
        str(x): at_station(r, t130["field"]["profiles_mesh_sense_deg"]["box_skin"], x)
        - t130["bd"]["cases"]["t64_all_lin"]["stations"][str(x)]["rdzr"]
        for x in STATIONS
    }
    my_term = {x: st(mean["box_skin"])[x] - sb(beam["total"])[x] for x in stored_term}
    out["gates"] = {
        "G-P": sh["projector"]["G_P_worst_rel"],
        "G-L": sh["G_L"],
        "G-L2": rows_sum_residual(bd["rows"], bd["z_rows"], bd["config"]["slab_m"]),
        "G-L2_as_printed_by_the_job_with_the_keying_error": bd["G_L2"],
        "M_force_columns_max_abs_N": bd["M_force_columns_max_abs_N"],
        "G-A3": t130["bd"]["gate_A3_load_identity"]["t64"],
        "G-S0_backward_error": {k: sh["solves"][k]["backward_error"] for k in sh["solves"]},
        "G-S1_max_abs_deg": s1,
        "G-S2": s2,
        "control_read_vs_t130_deg": sh["control_read_vs_t130"],
        "G-B1_max_abs_deg": bd["G_B1_max_abs_deg"],
        "G-B1_base_max_abs_deg": bd["G_B1_base_max_abs_deg"],
        "G-B2_max_abs_deg": bd["G_B2_max_abs_deg"],
        "G-T": {
            "stored_T130_term": stored_term,
            "this_tool": my_term,
            "abs_diff": {x: abs(my_term[x] - stored_term[x]) for x in stored_term},
        },
        "static_minus_coupled_mean_displacement": sh["static_minus_coupled_mean_displacement"],
    }
    out["resultants"] = sh["resultants"]
    # per component: stations and profile on BeamDyn's points
    comp, prof = {}, {}
    for k in (*COMPONENTS, "total"):
        on_bd = {e: shell_on_bd_points(r, shell[e][k], z) for e in shell}
        prof[k] = {
            "shell_box": on_bd["box_skin"].tolist(),
            "shell_cut": on_bd["flat_cut"].tolist(),
            "beamdyn": beam[k].tolist(),
            "d_box": (on_bd["box_skin"] - beam[k]).tolist(),
        }
        comp[k] = {
            "shell_box": st(shell["box_skin"][k]),
            "shell_cut": st(shell["flat_cut"][k]),
            "beamdyn": sb(beam[k]),
        }
        comp[k]["d_box"] = {
            x: comp[k]["shell_box"][x] - comp[k]["beamdyn"][x] for x in comp[k]["beamdyn"]
        }
        comp[k]["d_cut"] = {
            x: comp[k]["shell_cut"][x] - comp[k]["beamdyn"][x] for x in comp[k]["beamdyn"]
        }
    out["components"], out["profiles"] = comp, prof
    out["shares_of_sum"] = {
        x: shares({k: comp[k]["d_box"][x] for k in COMPONENTS}) for x in stored_term
    }
    out["shares_of_T130_term"] = {
        x: {k: comp[k]["d_box"][x] / stored_term[x] for k in COMPONENTS}
        | {
            "static - coupled mean (G-S2, enters with the opposite sign)": -s2["box_skin"][
                "stations"
            ][x]
            / stored_term[x]
        }
        for x in stored_term
    }
    out["carrier"] = {
        x: max(COMPONENTS, key=lambda k, x=x: abs(comp[k]["d_box"][x])) for x in stored_term
    }
    # step 4: required band torque and shift, for every component with a line of action
    G = np.column_stack(
        [np.asarray(bd["increments"][f"torque_B{b}"]["rdzr"], float) for b in range(nb)]
    )
    strips, cols = (
        np.load(p["loads"])["strips"],
        [str(c) for c in np.load(p["loads"])["strip_cols"]],
    )
    r_strip, chord = strips[:, cols.index("r[m]")], strips[:, cols.index("chord[m]")]
    chord_b = [
        float(chord[[band_of(min(max(x / R_ROTOR, 0.0), 1.0)) == b for x in r_strip]].mean())
        for b in range(nb)
    ]
    kp = np.asarray(bd["kp_bd"], float)
    geo = sh["strip_geometry_blade_frame"]
    x_axis = np.interp(
        np.asarray(geo["z_mean"], float), kp[:, 2], -kp[:, 1]
    )  # mesh x of the reference axis (x_mesh = -y_bd)
    te_sign = float(
        np.sign(
            np.median(
                np.where(
                    np.asarray(geo["x_max"]) - x_axis > x_axis - np.asarray(geo["x_min"]), 1.0, -1.0
                )
            )
        )
    )
    out["trailing_edge_is_toward_mesh_x"] = te_sign
    out["shift"] = {}
    for k, (kind, col) in KIND.items():
        rows, zr = np.asarray(bd["rows"][k], float), np.asarray(bd["z_rows"][k], float)
        t, resid = required_torque(G, np.asarray(prof[k]["d_box"], float))
        masks = [band_mask(zr, b) for b in range(nb)]
        length = [float(m.sum() * bd["config"]["slab_m"]) for m in masks]
        p_b = np.array([rows[m, col].sum() / L for m, L in zip(masks, length, strict=True)])
        mz_b = np.array([rows[m, 6].sum() / L for m, L in zip(masks, length, strict=True)])
        s = shift_from_torque(t, p_b, kind)
        main = "dx_mesh_m" if kind == "flap" else "dy_mesh_m"
        applied = shift_from_torque(
            mz_b, p_b, kind
        )  # where the rows put the line of action, from BeamDyn's reference axis
        out["shift"][k] = {
            "kind": kind,
            "torque_N_m_per_m": t.tolist(),
            "force_N_per_m": p_b.tolist(),
            "applied_Mz_N_m_per_m": mz_b.tolist(),
            "shift_m": {q: v.tolist() for q, v in s.items()},
            "shift_pct_chord": (100.0 * s[main] / np.array(chord_b)).tolist(),
            "chord_m": chord_b,
            "band_length_m": length,
            "line_of_action_from_reference_axis_m": {q: v.tolist() for q, v in applied.items()},
            "fit_residual_deg": {
                str(x): float(np.interp(x * R_ROTOR - HUB, z, resid)) for x in STATIONS
            },
            "fit_residual_max_abs_deg": float(np.abs(resid).max()),
            "toward": [
                ("TE" if v * te_sign > 0 else "LE") if kind == "flap" else "flapwise"
                for v in s[main]
            ],
        }
    return out


def sonata_axes() -> dict:
    """README 6 (i) - (iii): shear centre and tension centre inside the 0R 6x6 per band (from the 6x6's reference point, section frame of the blade file), the deck's key points and initial twist, the yaml reference axis."""
    import yaml

    import twist_p1 as tp

    deck = (
        Path(
            os.environ.get(
                "IEA15_DECK_DIR",
                REPO
                / "tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT",
            )
        )
        / "IEA-15-240-RWT_BeamDyn.dat"
    )
    kp = tp.read_keypoints(deck.read_text())
    eta, K = parse_bd_blade(BLADE_0R)
    sc = [shear_centre(k) for k in K]
    rr = (eta * kp[-1, 2] + HUB) / R_ROTOR
    ya = yaml.safe_load(
        (REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml").read_text()
    )["components"]["blade"]
    ax = ya["reference_axis"]
    zy = np.asarray(ax["z"]["values"], float)
    xy = np.interp(
        kp[:, 2],
        zy,
        np.interp(
            np.asarray(ax["z"]["grid"], float),
            np.asarray(ax["x"]["grid"], float),
            np.asarray(ax["x"]["values"], float),
        ),
    )
    bands = {}
    for b in range(len(BAND_EDGES) - 1):
        m = np.array([band_of(min(max(x, 0.0), 1.0)) == b for x in rr])
        bands[f"B{b}"] = {
            q: float(np.mean([s[q] for s, ok in zip(sc, m, strict=True) if ok]))
            for q in ("x_sc", "y_sc", "x_tc", "y_tc")
        } | {
            "n_stations": int(m.sum()),
            "initial_twist_deg_range": [
                float(np.interp(BAND_EDGES[b] * R_ROTOR - HUB, kp[:, 2], kp[:, 3])),
                float(np.interp(BAND_EDGES[b + 1] * R_ROTOR - HUB, kp[:, 2], kp[:, 3])),
            ],
        }
    return {
        "blade": str(BLADE_0R),
        "stations": {
            "r_over_R": rr.tolist(),
            "x_sc": [s["x_sc"] for s in sc],
            "y_sc": [s["y_sc"] for s in sc],
            "y_tc": [s["y_tc"] for s in sc],
            "GJ_eff": [s["GJ_eff"] for s in sc],
        },
        "bands": bands,
        "key_points_vs_yaml_axis": {
            "max_abs_kp_yr_m": float(np.abs(kp[:, 1]).max()),
            "max_abs_yaml_y_m": float(np.abs(np.asarray(ax["y"]["values"], float)).max()),
            "max_abs_kp_xr_minus_yaml_x_m": float(np.abs(kp[:, 0] - xy).max()),
            "max_abs_kp_xr_plus_yaml_x_m": float(np.abs(kp[:, 0] + xy).max()),
        },
    }


def _f(v: float, n: int = 4) -> str:
    return f"{v:+.{n}f}"


def render(doc: dict) -> str:
    tags = [t for t in TAGS if t in doc["tags"]]
    pair = lambda fn, n=4: " / ".join(_f(fn(doc["tags"][t]), n) for t in tags)  # noqa: E731
    L = [
        "# L5 T133 tables: the linear twist difference by load component (deg, mesh sense; "
        + " / ".join(t.upper() for t in tags)
        + ")\n",
        "Shell = linear static `K_eff u = f_c` on the solid mesh of the run's own case, read `box_skin` (`flat_cut` beside); BeamDyn = linear standalone, 0R blade, `RDzr`; d = shell - BeamDyn.\n",
        "## 1. Gates\n",
        "| gate | " + " | ".join(t.upper() for t in tags) + " |",
        "|---|" + "---|" * len(tags),
    ]
    g = lambda t: doc["tags"][t]["gates"]  # noqa: E731
    rows = [
        ("G-P projector linearity (relative)", lambda t: f"{g(t)['G-P']:.2e}"),
        ("G-L nodal split sums to the total (relative)", lambda t: f"{g(t)['G-L']:.2e}"),
        (
            "G-L2 rows of the components sum to the total rows (relative)",
            lambda t: f"{g(t)['G-L2']:.2e}",
        ),
        (
            "force columns of the M rows, max abs N",
            lambda t: f"{g(t)['M_force_columns_max_abs_N']:.2e}",
        ),
        (
            "G-A3 load identity of T130's rows (force, moment, pass)",
            lambda t: (
                f"{g(t)['G-A3']['force_rel']:.1e}, {g(t)['G-A3']['moment_rel']:.1e}, {g(t)['G-A3']['pass']}"
            ),
        ),
        (
            "G-S0 worst backward error of the shell solves",
            lambda t: f"{max(g(t)['G-S0_backward_error'].values()):.1e}",
        ),
        (
            "G-S1 shell superposition, max abs deg (box_skin; flat_cut)",
            lambda t: (
                f"{g(t)['G-S1_max_abs_deg']['box_skin']:.1e}; {g(t)['G-S1_max_abs_deg']['flat_cut']:.1e}"
            ),
        ),
        (
            "control: my read of the stored mean U against T130's (box_skin; flat_cut), deg",
            lambda t: (
                f"{g(t)['control_read_vs_t130_deg']['box_skin']:.1e}; {g(t)['control_read_vs_t130_deg']['flat_cut']:.1e}"
            ),
        ),
        (
            "G-S2 static total - coupled mean, box_skin, 0.6 / 0.8 / 0.95 R; max over strips",
            lambda t: (
                ", ".join(_f(v) for v in g(t)["G-S2"]["box_skin"]["stations"].values())
                + f"; {g(t)['G-S2']['box_skin']['max_abs_strips']:.4f}"
            ),
        ),
        (
            "G-S2 the same, flat_cut",
            lambda t: (
                ", ".join(_f(v) for v in g(t)["G-S2"]["flat_cut"]["stations"].values())
                + f"; {g(t)['G-S2']['flat_cut']['max_abs_strips']:.4f}"
            ),
        ),
        (
            "static - coupled mean displacement: max abs m (of max abs m)",
            lambda t: (
                f"{g(t)['static_minus_coupled_mean_displacement']['max_abs_m']:.4f} ({g(t)['static_minus_coupled_mean_displacement']['max_abs_coupled_m']:.3f})"
            ),
        ),
        (
            "G-B1 BeamDyn total against the stored `t64_all_lin` (base), max abs deg",
            lambda t: f"{g(t)['G-B1_max_abs_deg']:.1e} ({g(t)['G-B1_base_max_abs_deg']:.1e})",
        ),
        ("G-B2 BeamDyn superposition, max abs deg", lambda t: f"{g(t)['G-B2_max_abs_deg']:.1e}"),
        (
            "G-T T130's term reproduced, abs diff at 0.6 / 0.8 / 0.95 R",
            lambda t: ", ".join(f"{v:.1e}" for v in g(t)["G-T"]["abs_diff"].values()),
        ),
    ]
    L += ["| " + name + " | " + " | ".join(fn(t) for t in tags) + " |" for name, fn in rows]
    for x in (str(s) for s in STATIONS):
        L += [
            f"\n## 2. r/R {x}: twist per component (shell `box_skin`, shell `flat_cut`, BeamDyn linear, d = box - BeamDyn, share)\n",
            "| component | shell box_skin | shell flat_cut | BeamDyn | d (box) | share of the sum | share of T130's term | d (flat_cut) |",
            "|---|---|---|---|---|---|---|---|",
        ]
        for k in (*COMPONENTS, "total"):
            c = lambda t, q, k=k, x=x: doc["tags"][t]["components"][k][q][x]  # noqa: E731
            sh1 = pair(lambda d, k=k, x=x: d["shares_of_sum"][x][k], 3) if k != "total" else "1"
            sh2 = (
                pair(lambda d, k=k, x=x: d["shares_of_T130_term"][x][k], 3)
                if k != "total"
                else pair(lambda d, x=x: sum(d["shares_of_T130_term"][x][q] for q in COMPONENTS), 3)
            )
            L.append(
                f"| {k} | "
                + " | ".join(
                    " / ".join(_f(c(t, q)) for t in tags)
                    for q in ("shell_box", "shell_cut", "beamdyn", "d_box")
                )
                + f" | {sh1} | {sh2} | "
                + " / ".join(_f(c(t, "d_cut")) for t in tags)
                + " |"
            )
        L.append(
            "| static - coupled mean (G-S2) | "
            + pair(lambda d, x=x: d["gates"]["G-S2"]["box_skin"]["stations"][x])
            + " | | | | | "
            + pair(
                lambda d, x=x: (
                    -d["gates"]["G-S2"]["box_skin"]["stations"][x]
                    / d["gates"]["G-T"]["stored_T130_term"][x]
                ),
                3,
            )
            + " | |"
        )
        L.append(
            "| T130's term (stored mean field - BDlin) | | | | "
            + pair(lambda d, x=x: d["gates"]["G-T"]["stored_T130_term"][x])
            + " | | 1 | |"
        )
    L += [
        "\n## 3. Spanwise profile of d = shell box_skin - BeamDyn per component (deg), on r/R\n",
        "| r/R | " + " | ".join(COMPONENTS) + " | sum | total solve |",
        "|---|" + "---|" * (len(COMPONENTS) + 2),
    ]
    for rr in (0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95):
        cell = lambda k, rr=rr: " / ".join(
            _f(
                float(
                    np.interp(
                        rr * R_ROTOR - HUB,
                        doc["tags"][t]["z_bd"],
                        doc["tags"][t]["profiles"][k]["d_box"],
                    )
                ),
                3,
            )
            for t in tags
        )  # noqa: E731
        tot = " / ".join(
            _f(
                sum(
                    float(
                        np.interp(
                            rr * R_ROTOR - HUB,
                            doc["tags"][t]["z_bd"],
                            doc["tags"][t]["profiles"][k]["d_box"],
                        )
                    )
                    for k in COMPONENTS
                ),
                3,
            )
            for t in tags
        )
        L.append(
            f"| {rr} | " + " | ".join(cell(k) for k in COMPONENTS) + f" | {tot} | {cell('total')} |"
        )
    L += [
        "\n## 4. Required shift of the line of action (BeamDyn's own unit-torque response; bands B0 root - 0.5, B1 0.5 - 0.7, B2 0.7 - 0.9, B3 0.9 - 1 R)\n",
        "| component | band | force N/m | required torque N m/m | shift m (mesh x for F: + = toward mesh +x; flapwise for E) | toward | % chord | line of action as applied, from the reference axis, m | fit residual max deg |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for k in KIND:
        for b in range(len(BAND_EDGES) - 1):
            s = lambda t, k=k: doc["tags"][t]["shift"][k]  # noqa: E731
            main = "dx_mesh_m" if KIND[k][0] == "flap" else "dy_mesh_m"
            L.append(
                f"| {k} | B{b} | "
                + " / ".join(f"{s(t)['force_N_per_m'][b]:.1f}" for t in tags)
                + " | "
                + " / ".join(f"{s(t)['torque_N_m_per_m'][b]:+.1f}" for t in tags)
                + " | "
                + " / ".join(_f(s(t)["shift_m"][main][b]) for t in tags)
                + " | "
                + " / ".join(s(t)["toward"][b] for t in tags)
                + " | "
                + " / ".join(_f(s(t)["shift_pct_chord"][b], 2) for t in tags)
                + " | "
                + " / ".join(
                    _f(s(t)["line_of_action_from_reference_axis_m"][main][b]) for t in tags
                )
                + " | "
                + " / ".join(f"{s(t)['fit_residual_max_abs_deg']:.4f}" for t in tags)
                + " |"
            )
    a = doc["sonata"]
    L += [
        f"\nTrailing edge: toward mesh x {' / '.join(_f(doc['tags'][t]['trailing_edge_is_toward_mesh_x'], 0) for t in tags)} (x_mesh = -y_bd).\n",
        "## 5. Inside the 0R 6x6 (from its reference point = BeamDyn's reference axis; section frame of the blade file)\n",
        "| band | x_sc m | y_sc m | x_tc m | y_tc m | stations | initial twist at the band ends, deg |",
        "|---|---|---|---|---|---|---|",
    ]
    L += [
        f"| {b} | {_f(v['x_sc'])} | {_f(v['y_sc'])} | {_f(v['x_tc'])} | {_f(v['y_tc'])} | {v['n_stations']} | {v['initial_twist_deg_range'][0]:+.2f} .. {v['initial_twist_deg_range'][1]:+.2f} |"
        for b, v in a["bands"].items()
    ]
    L.append(f"\nKey points against the yaml reference axis: {a['key_points_vs_yaml_axis']}\n")
    return "\n".join(L) + "\n"


# ---- addendum 1: analysis -----------------------------------------------------------------------------------------------
def addendum_tag(tag: str, res: dict) -> dict | None:
    """Addendum A1 (ten-band fit on the fitted range) and A2 (decoupled 6x6 variants) of one mesh; ``None`` when ``bd2.json`` is not there."""
    p = _p(tag)
    if not (p["out"] / "bd2.json").exists():
        return None
    b2, bd = _j(p["out"] / "bd2.json"), _j(p["bd"])
    z = np.asarray(b2["z"], float)
    rr = (z + HUB) / R_ROTOR
    fit = (rr >= FIT_RANGE[0]) & (rr <= FIT_RANGE[1])
    G = np.column_stack(
        [np.asarray(b2["fine"][f"b{i}"], float) for i in range(len(FINE_EDGES) - 1)]
    )
    strips, cols = (
        np.load(p["loads"])["strips"],
        [str(c) for c in np.load(p["loads"])["strip_cols"]],
    )
    r_strip, chord = strips[:, cols.index("r[m]")] / R_ROTOR, strips[:, cols.index("chord[m]")]
    out: dict = {
        "job": b2["config"]["job"],
        "control_V0_max_abs_deg": b2["control_V0_max_abs_deg"],
        "fit_range": list(FIT_RANGE),
        "n_fit_points": int(fit.sum()),
        "fine": {},
        "variants": {},
    }
    for k, (kind, col) in KIND.items():
        d = np.asarray(res["profiles"][k]["d_box"], float)
        t = np.linalg.lstsq(G[fit], d[fit], rcond=None)[0]
        resid = G @ t - d
        rows, zr = (
            np.asarray(bd["rows"][k], float),
            (np.asarray(bd["z_rows"][k], float) + HUB) / R_ROTOR,
        )
        masks = [
            (zr >= FINE_EDGES[i]) & ((zr < FINE_EDGES[i + 1]) | (FINE_EDGES[i + 1] >= 1.0))
            for i in range(len(t))
        ]
        length = np.array([m.sum() * bd["config"]["slab_m"] for m in masks])
        force = np.array([rows[m, col].sum() for m in masks])
        moment = np.array([rows[m, 6].sum() for m in masks])
        main = "dx_mesh_m" if kind == "flap" else "dy_mesh_m"
        bands = {}
        for name, lo, hi in (("0.2-0.5", 0.2, 0.5), ("0.5-0.7", 0.5, 0.7), ("0.7-0.9", 0.7, 0.9)):
            s = band_shift(t, length, force, FINE_EDGES, lo, hi, kind)
            c = float(chord[(r_strip >= lo) & (r_strip < hi)].mean())
            applied = band_shift(
                moment / np.where(length > 0, length, 1.0), length, force, FINE_EDGES, lo, hi, kind
            )
            bands[name] = s | {
                "shift_m": s[main],
                "chord_m": c,
                "pct_chord": 100.0 * s[main] / c,
                "toward": ("TE" if s[main] * res["trailing_edge_is_toward_mesh_x"] > 0 else "LE")
                if kind == "flap"
                else "flapwise",
                "line_of_action_from_reference_axis_m": applied[main],
            }
        worst = float(np.abs(resid[fit]).max())
        out["fine"][k] = {
            "torque_N_m_per_m": t.tolist(),
            "bands": bands,
            "fit_residual_deg": {
                str(x): float(np.interp(x * R_ROTOR - HUB, z, resid)) for x in (0.6, 0.8)
            },
            "fit_residual_max_abs_deg": worst,
            "determined": bool(worst <= 0.03),
        }
    # addendum 2, A1b: the four-band fit of the pre-set on the fitted range only
    G4 = np.column_stack(
        [
            np.asarray(bd["increments"][f"torque_B{b}"]["rdzr"], float)
            for b in range(len(BAND_EDGES) - 1)
        ]
    )
    out["four_band_on_fit_range"] = {}
    for k, (kind, _col) in KIND.items():
        d = np.asarray(res["profiles"][k]["d_box"], float)
        t4 = np.linalg.lstsq(G4[fit], d[fit], rcond=None)[0]
        r4 = G4 @ t4 - d
        s4 = shift_from_torque(t4, np.asarray(res["shift"][k]["force_N_per_m"], float), kind)[
            "dx_mesh_m" if kind == "flap" else "dy_mesh_m"
        ]
        worst = float(np.abs(r4[fit]).max())
        out["four_band_on_fit_range"][k] = {
            "torque_N_m_per_m": t4.tolist(),
            "shift_m": s4.tolist(),
            "pct_chord": (100.0 * s4 / np.asarray(res["shift"][k]["chord_m"], float)).tolist(),
            "fit_residual_max_abs_deg": worst,
            "fit_residual_deg": {
                str(x): float(np.interp(x * R_ROTOR - HUB, z, r4)) for x in (0.6, 0.8)
            },
            "determined": bool(worst <= 0.03),
            "condition_number": float(np.linalg.cond(G4[fit])),
        }
    out["ten_band_condition_number"] = float(np.linalg.cond(G[fit]))
    at = lambda prof: {
        str(x): float(np.interp(x * R_ROTOR - HUB, z, np.asarray(prof, float))) for x in STATIONS
    }  # noqa: E731
    for var, rec in b2["variants"].items():
        v = {
            "blade_sha256": rec["blade_sha256"],
            "beamdyn": {k: at(rec["increments"][k]) for k in ("F", "E", "M")}
            | {
                "C": at(rec["base"]),
                "total": at(np.asarray(rec["base"]) + np.asarray(rec["increments"]["total"])),
            },
        }
        v["d_box"] = {
            k: {
                x: res["components"][k]["shell_box"][x] - v["beamdyn"][k][x]
                for x in v["beamdyn"][k]
            }
            for k in v["beamdyn"]
        }
        d0 = res["components"]["F"]["d_box"]
        v["reproduces_d_F_on_this_mesh"] = bool(
            all(abs(v["d_box"]["F"][x]) <= 0.2 * abs(d0[x]) for x in ("0.6", "0.8"))
        )
        v["remaining_fraction_of_d_F"] = {x: v["d_box"]["F"][x] / d0[x] for x in d0}
        if var == "V2":  # addendum 2, A2b
            v0 = b2["variants"]["V0"]
            moved = {
                "F": at(np.asarray(rec["increments"]["F"]) - np.asarray(v0["increments"]["F"])),
                "C": at(np.asarray(rec["base"]) - np.asarray(v0["base"])),
            }
            out["fraction_of_V2_response"] = {
                k: {x: res["components"][k]["d_box"][x] / moved[k][x] for x in moved[k]}
                for k in moved
            } | {"V2_minus_V0": moved}
        out["variants"][var] = v
    return out


def render_addendum(doc: dict) -> str:
    tags = [t for t in TAGS if doc["tags"].get(t, {}).get("addendum")]
    if not tags:
        return ""
    A = lambda t: doc["tags"][t]["addendum"]  # noqa: E731
    L = [
        (
            "\n## 6. ADDENDUM 1 (post hoc), A1: required shift from ten 0.1 R torque bands fitted on r/R "
            f"{FIT_RANGE[0]} - {FIT_RANGE[1]} ({' / '.join(t.upper() for t in tags)})\n"
        ),
        "| component | band r/R | force N/m | required torque N m/m | shift m | toward | % chord | line of action as applied, from the reference axis, m | fit residual at 0.6 / 0.8 R; max, deg | determined (<= 0.03 deg) |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for k in KIND:
        for name in ("0.2-0.5", "0.5-0.7", "0.7-0.9"):
            b = lambda t, k=k, name=name: A(t)["fine"][k]["bands"][name]  # noqa: E731
            f = lambda t, k=k: A(t)["fine"][k]  # noqa: E731
            L.append(
                f"| {k} | {name} | "
                + " / ".join(f"{b(t)['force_N_per_m']:.1f}" for t in tags)
                + " | "
                + " / ".join(f"{b(t)['torque_N_m_per_m']:+.1f}" for t in tags)
                + " | "
                + " / ".join(_f(b(t)["shift_m"]) for t in tags)
                + " | "
                + " / ".join(b(t)["toward"] for t in tags)
                + " | "
                + " / ".join(_f(b(t)["pct_chord"], 2) for t in tags)
                + " | "
                + " / ".join(_f(b(t)["line_of_action_from_reference_axis_m"]) for t in tags)
                + " | "
                + " / ".join(
                    f"{f(t)['fit_residual_deg']['0.6']:+.4f}, {f(t)['fit_residual_deg']['0.8']:+.4f}; {f(t)['fit_residual_max_abs_deg']:.4f}"
                    for t in tags
                )
                + " | "
                + " / ".join(str(f(t)["determined"]) for t in tags)
                + " |"
            )
    L += [
        "\n### A1b (addendum 2, post hoc): the four-band fit of the pre-set on the same fitted range\n",
        "| component | band | shift m | % chord | required torque N m/m | residual at 0.6 / 0.8 R; max, deg | determined | condition number (4-band; 10-band) |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for k in KIND:
        for b in range(len(BAND_EDGES) - 1):
            q = lambda t, k=k: A(t)["four_band_on_fit_range"][k]  # noqa: E731
            L.append(
                f"| {k} | B{b} | "
                + " / ".join(_f(q(t)["shift_m"][b]) for t in tags)
                + " | "
                + " / ".join(_f(q(t)["pct_chord"][b], 2) for t in tags)
                + " | "
                + " / ".join(f"{q(t)['torque_N_m_per_m'][b]:+.1f}" for t in tags)
                + " | "
                + " / ".join(
                    f"{q(t)['fit_residual_deg']['0.6']:+.4f}, {q(t)['fit_residual_deg']['0.8']:+.4f}; {q(t)['fit_residual_max_abs_deg']:.4f}"
                    for t in tags
                )
                + " | "
                + " / ".join(str(q(t)["determined"]) for t in tags)
                + " | "
                + " / ".join(
                    f"{q(t)['condition_number']:.1e}; {A(t)['ten_band_condition_number']:.1e}"
                    for t in tags
                )
                + " |"
            )
    L += [
        "\n### A2b (addendum 2, post hoc): d / (BeamDyn(V2) - BeamDyn(V0)), the fraction of BeamDyn's response to moving its shear centre onto the reference axis\n",
        "| component | r/R | BeamDyn(V2) - BeamDyn(V0), deg | d = shell - BeamDyn(V0), deg | fraction |",
        "|---|---|---|---|---|",
    ]
    for k in ("F", "C"):
        for x in ("0.6", "0.8", "0.95"):
            L.append(
                f"| {k} | {x} | "
                + " / ".join(_f(A(t)["fraction_of_V2_response"]["V2_minus_V0"][k][x]) for t in tags)
                + " | "
                + " / ".join(_f(doc["tags"][t]["components"][k]["d_box"][x]) for t in tags)
                + " | "
                + " / ".join(_f(A(t)["fraction_of_V2_response"][k][x], 3) for t in tags)
                + " |"
            )
    L += [
        "\n## 7. ADDENDUM 1 (post hoc), A2: BeamDyn linear with the compliance of the 0R 6x6 decoupled (V1 no bend-twist, V2 shear centre on the reference axis, V3 both, V4 + no extension-twist)\n",
        "Control V0 (file rewritten unchanged), max abs deg against the first job: "
        + " / ".join(f"{max(A(t)['control_V0_max_abs_deg'].values()):.1e}" for t in tags)
        + "\n",
        "| variant | r/R | BeamDyn F | BeamDyn M | BeamDyn E | BeamDyn C (base) | BeamDyn total | d_F = shell - BeamDyn | d_F left / d_F of V0 | d_M | d total | reproduces d_F (both stations) |",
        "|---|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for var in VARIANTS:
        for x in ("0.6", "0.8", "0.95"):
            v = lambda t, var=var: A(t)["variants"][var]  # noqa: E731
            cell = lambda fn: " / ".join(_f(fn(v(t))) for t in tags)  # noqa: E731
            L.append(
                f"| {var} | {x} | "
                + " | ".join(
                    cell(lambda d, k=k, x=x: d["beamdyn"][k][x])
                    for k in ("F", "M", "E", "C", "total")
                )
                + " | "
                + cell(lambda d, x=x: d["d_box"]["F"][x])
                + " | "
                + " / ".join(_f(v(t)["remaining_fraction_of_d_F"][x], 3) for t in tags)
                + " | "
                + cell(lambda d, x=x: d["d_box"]["M"][x])
                + " | "
                + cell(lambda d, x=x: d["d_box"]["total"][x])
                + " | "
                + (
                    " / ".join(str(v(t)["reproduces_d_F_on_this_mesh"]) for t in tags)
                    if x == "0.6"
                    else ""
                )
                + " |"
            )
    return "\n".join(L) + "\n"


def cmd_table(a) -> int:
    doc = {
        "tags": {
            t: build_tag(t)
            for t in TAGS
            if _p(t)["shell"].exists() and _p(t)["bd"].exists() and "solves" in _j(_p(t)["shell"])
        },
        "sonata": sonata_axes(),
        "preset": (OUT / "preset_sha256.txt").read_text().split(),
        "tool_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    if not doc["tags"]:
        raise SystemExit("no mesh has both shell.json (with solves) and bd.json")
    for t, res in doc["tags"].items():
        res["addendum"] = addendum_tag(t, res)
    _w(OUT / "result.json", doc)
    text = render(doc) + render_addendum(doc)
    (OUT / "tables.md").write_text(text)
    print(text)
    return 0


# ---- addendum 3: both reads with equal weight, spanwise, offset against growth ------------------------------------------
def offset_or_growth(d_inboard: float, d_station: float, small: float = 0.02) -> dict:
    """Addendum 3: ``offset = d(0.2 R)``, ``growth = d(x) - d(0.2 R)``; label ``small`` below ``small`` deg, ``inboard offset`` if |offset| > |growth|, else ``distributed``."""
    growth = d_station - d_inboard
    label = (
        "small"
        if abs(d_station) < small
        else ("inboard offset" if abs(d_inboard) > abs(growth) else "distributed")
    )
    return {"offset": float(d_inboard), "growth": float(growth), "label": label}


def cmd_both(a) -> int:
    doc = _j(OUT / "result.json")
    tags = [t for t in TAGS if t in doc["tags"]]
    grid = (0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95)
    at = lambda t, k, q, x: float(
        np.interp(x * R_ROTOR - HUB, doc["tags"][t]["z_bd"], doc["tags"][t]["profiles"][k][q])
    )  # noqa: E731
    d = lambda t, k, read, x: at(t, k, read, x) - at(t, k, "beamdyn", x)  # noqa: E731
    two = lambda fn, n=3: " / ".join(_f(fn(t), n) for t in tags)  # noqa: E731
    L = [
        "# L5 T133 addendum 3: every component with BOTH reads (deg, mesh sense; "
        + " / ".join(t.upper() for t in tags)
        + "); d = shell - BeamDyn linear\n"
    ]
    out: dict = {"grid": list(grid), "profiles": {}, "class": {}}
    for k in (*COMPONENTS, "total"):
        L += [
            f"\n## {k}\n",
            "| r/R | shell box_skin | shell flat_cut | BeamDyn | d box_skin | d flat_cut | box - cut |",
            "|---|---|---|---|---|---|---|",
        ]
        out["profiles"][k] = {
            t: {q: [at(t, k, q, x) for x in grid] for q in ("shell_box", "shell_cut", "beamdyn")}
            for t in tags
        }
        for x in grid:
            L.append(
                f"| {x} | "
                + " | ".join(
                    two(lambda t, q=q, x=x, k=k: at(t, k, q, x))
                    for q in ("shell_box", "shell_cut", "beamdyn")
                )
                + " | "
                + two(lambda t, x=x, k=k: d(t, k, "shell_box", x))
                + " | "
                + two(lambda t, x=x, k=k: d(t, k, "shell_cut", x))
                + " | "
                + two(lambda t, x=x, k=k: at(t, k, "shell_box", x) - at(t, k, "shell_cut", x))
                + " |"
            )
    L += [
        "\n## Offset at 0.2 R against growth to the station\n",
        "| component | read | station | d | offset d(0.2 R) | growth | label | share of the sum | share of the sum, offset removed |",
        "|---|---|---|---|---|---|---|---|---|",
    ]
    for k in (*COMPONENTS, "total"):
        for read, q in (("box_skin", "shell_box"), ("flat_cut", "shell_cut")):
            for x in (0.6, 0.8):
                c = {t: offset_or_growth(d(t, k, q, 0.2), d(t, k, q, x)) for t in tags}
                tot = {t: sum(d(t, j, q, x) for j in COMPONENTS) for t in tags}
                totg = {t: sum(d(t, j, q, x) - d(t, j, q, 0.2) for j in COMPONENTS) for t in tags}
                out["class"][f"{k}|{read}|{x}"] = c
                sh = (
                    (
                        two(lambda t: d(t, k, q, x) / tot[t], 2),
                        two(lambda t: c[t]["growth"] / totg[t], 2),
                    )
                    if k != "total"
                    else ("", "")
                )
                L.append(
                    f"| {k} | {read} | {x} | "
                    + two(lambda t: d(t, k, q, x))
                    + " | "
                    + two(lambda t: c[t]["offset"])
                    + " | "
                    + two(lambda t: c[t]["growth"])
                    + " | "
                    + " / ".join(c[t]["label"] for t in tags)
                    + f" | {sh[0]} | {sh[1]} |"
                )
    _w(OUT / "both_reads.json", out)
    (OUT / "tables_both_reads.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("shell")
    s.add_argument("--tag", required=True, choices=TAGS)
    s.add_argument("--snap-src", required=True)
    s.add_argument("--loads-only", action="store_true")
    s.add_argument("--reuse-loads", action="store_true")
    s.add_argument(
        "--reuse-fields",
        action="store_true",
        help="u_fields.npz and solve.json of an earlier solve pass are read; nothing is solved",
    )
    s.set_defaults(fn=cmd_shell)
    s = sub.add_parser("solve")
    s.add_argument("--tag", required=True, choices=TAGS)
    s.add_argument("--snap-src", required=True)
    s.set_defaults(fn=cmd_solve)
    s = sub.add_parser("bd")
    s.add_argument("--tag", required=True, choices=TAGS)
    s.set_defaults(fn=cmd_bd)
    s = sub.add_parser("both")
    s.set_defaults(fn=cmd_both)
    s = sub.add_parser("table")
    s.set_defaults(fn=cmd_table)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
