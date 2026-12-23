"""L5 two-way T112 (odd/tasks/l5-two-way.md S5 S6 S12; pre-set ``logs/l5_twoway/t112/README.md``, sha256 in ``preset_sha256.txt``, amendments in its section 7): C1-R, the NET taper-type coupling A_K(r) of the
production free shell blade, N20 and N30, K only, box_skin read, the shell's own prism c_sc / h_sc / GJ.

    A_K(r) = [theta_box(z_r) - theta_box(z(eta 0.25))] - (180 / pi) integral_{z(0.25)}^{z_r} T_ext(z) / GJ_prism(z) dz           [deg; + = less nose-down, the sign of S]

``T_ext(z)`` = the torque about +z of the outboard (blade-frame z_i > z) load about the shear-centre line of the prisms (README section 5).  Pure parts first (tested in ``tools/tests/test_l5tw_t112.py``):
radii and stations, the size band and the W-row class functions (one class per value), the c_sc gate, the torque, the integral, the net coupling, the gates G-sc / G-mesh / G-T / G-box (replay).  Drivers::

    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t112.py prism-one --eta 0.5 --n 20 --out <json>       # one free prism (T100's arrays + sweep, called, not copied)
    scripts/aeroenv.sh env PYTHONPATH=$PWD python -u tools/l5tw_t112.py shell --n 20|30 --op K|Keff --out <json>      # the shell blade under the production field (T98 ``Context``)
    scripts/aeroenv.sh python tools/l5tw_t112.py gbox --out <json>                                                    # G-box replay on the stored T105 box
    scripts/aeroenv.sh python tools/l5tw_t112.py read --out logs/l5_twoway/t112                                      # gates, A_K, bands, tables

Existing tools are imported, never edited.  Every driver checks the README hash (exit 3 on a mismatch).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
import time
from dataclasses import dataclass
from pathlib import Path
from types import SimpleNamespace
from typing import Callable

import numpy as np

TOOLS = Path(__file__).resolve().parent
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
T112 = REPO / "logs/l5_twoway/t112"
SRC_YAML = REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"
BLADE_0R = REPO / "logs/l5_twoway/t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat"
MEANS = {20: REPO / "logs/l5_twoway/t64/long/means.npz", 30: REPO / "logs/l5_twoway/t69/long/means.npz"}
BOX_C = REPO / "logs/l5_twoway/t105/shell_C_taper.json"
T105_REPORT = REPO / "logs/l5_twoway/t105/report.json"
T98_SHELL_A = REPO / "logs/l5_twoway/t98/shell_A.json"

HUB, R_ROTOR, L_BLADE, CONE = 3.97, 120.97, 117.0, -4.0
RADII = (0.6, 0.8, 0.95)
ETA0 = 0.25
ETAS = [0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.76, 0.80, 0.90, 0.95]  # README line 2 with 0.75 -> 0.76 (addendum 2, A18)
PRISM_NS = (14, 20, 30)
# README section 1 lines 5 - 8 (single-valued; edges from stored numbers)
REPLICATION = (0.165, 0.305)
BAND_HIGH = 0.39
RANGE_CHECK = (0.0, 0.65)
MESH_TOL = 0.05
W_ROWS = {"W1": {"T": 0.2864, "U": 0.3314}, "W2": {"T": 0.3674, "U": 0.6250}, "W3": {"T": 0.3734, "U": 0.7762}}
FRAGILE_W3 = 0.287  # L230 (a): the lower end of the fragile attribution of W3 (its upper end is T of the row)
DIST = {0.6: -0.0904, 0.8: -0.2615, 0.95: -0.4487}  # [R101:13-15], box(free) - box(rigid)
L0_RANGE_06 = (0.004, 0.030)  # [R102], measured at 0.5 - 0.6 R only
G_K = {0.6: 0.2346, 0.8: 0.2743, 0.95: 0.1908}  # [R101:21], the stored K-only gap
S_SLAB, S_BOX = 0.3175, 0.2671


# ---------------------------------------------------------------------------------------------------------------- radii and stations
def z_of_frac(frac: float) -> float:
    """Blade-axis height [m] of the reading radius ``frac`` r/R (``x R - hub``, T100 / T101)."""
    return frac * R_ROTOR - HUB


def z_of_eta(eta: float) -> float:
    return eta * L_BLADE


def eta_of_frac(frac: float) -> float:
    return z_of_frac(frac) / L_BLADE


def stations_for(eta_r: float) -> list[float]:
    """The prism stations an integral up to ``eta_r`` uses: from eta 0.25 up to the first station at or beyond ``eta_r`` (A10)."""
    out = []
    for e in ETAS:
        out.append(e)
        if e >= eta_r - 1e-12:
            break
    return out


# ---------------------------------------------------------------------------------------------------------------- bands and classes (README section 1 lines 5, 7, 8)
def size_band(a: float) -> str:
    """BELOW A < 0.165; LOW 0.165 <= A <= 0.305; BETWEEN 0.305 < A < 0.39; HIGH A >= 0.39."""
    if a < REPLICATION[0]:
        return "BELOW"
    if a <= REPLICATION[1]:
        return "LOW"
    return "BETWEEN" if a < BAND_HIGH else "HIGH"


def replication(a: float) -> str:
    """P-2 (a fit, A2): A_K(0.6 R) in [0.165, 0.305]."""
    return "REPLICATED" if REPLICATION[0] <= a <= REPLICATION[1] else "NOT REPLICATED"


def in_range_check(a: float) -> bool:
    return RANGE_CHECK[0] <= a <= RANGE_CHECK[1]


def closure_ratio(a: float, g_k: float) -> float:
    return a / g_k


def wrow_class(row: str, a_p: float) -> dict:
    """CONTRADICTED A_P < 0.5 T; PARTLY 0.5 T <= A_P < T; EXPLAINED T <= A_P <= U; OVERSHOOT A_P > U (T = P_rest - eps, U = P_rest + eps); ``fragile`` for W3 with 0.287 <= A_P < T (L230 (a))."""
    t, u = W_ROWS[row]["T"], W_ROWS[row]["U"]
    cls = "CONTRADICTED" if a_p < 0.5 * t else "PARTLY" if a_p < t else "EXPLAINED" if a_p <= u else "OVERSHOOT"
    return {"class": cls, "fragile": bool(row == "W3" and FRAGILE_W3 <= a_p < t)}


# ---------------------------------------------------------------------------------------------------------------- the c_sc gate (README section 1 line 4)
def csc_tolerance(eta: float) -> float:
    """0.003 m at eta <= 0.65, 0.002 m at eta >= 0.70."""
    return 0.003 if eta <= 0.65 + 1e-9 else 0.002


def csc_gate(deltas: dict) -> dict:
    """``deltas``: eta -> c_sc(N20 prism) - c_sc(N14 prism) [m].  Passes iff there is evidence and every ``|delta|`` is within the tolerance of its station (a NaN fails)."""
    per = {e: {"delta": d, "tol": csc_tolerance(e), "ok": bool(np.isfinite(d) and abs(d) <= csc_tolerance(e) + 1e-12)} for e, d in sorted(deltas.items())}
    failed = [e for e, v in per.items() if not v["ok"]]
    return {"pass": bool(per) and not failed, "failed": failed, "per_station": per}


def integrate_twist_deg(z, t, gj, z0: float, z1: float) -> float:
    """``deg(integral_{z0}^{z1} t / gj dz)``, trapezoid on the grid ``z`` with the end points interpolated."""
    if z1 <= z0:
        return 0.0
    z = np.asarray(z, float)
    f = np.asarray(t, float) / np.asarray(gj, float)
    zz = np.concatenate([[z0], z[(z > z0) & (z < z1)], [z1]])
    return float(np.degrees(np.trapezoid(np.interp(zz, z, f), zz)))


def csc_twist_error_deg(z, v, gj, delta: float, z0: float, z1: float) -> float:
    """The twist error [deg] of a constant c_sc offset ``delta``: ``deg(integral |V| delta / GJ dz)`` (STUDY 9.2 C-3)."""
    return integrate_twist_deg(z, np.abs(np.asarray(v, float)) * abs(delta), gj, z0, z1)


def csc_profile_error_deg(z, v, gj, deltas: dict, z0: float, z1: float) -> float:
    """INFORMATION, not the gate: the twist error [deg] of the measured c_sc differences ``deltas`` (eta -> N20 - N14), ``|delta|`` linear in eta between stations: ``deg(integral |V| |delta(z)| / GJ dz)``."""
    etas = sorted(deltas)
    z = np.asarray(z, float)
    d = np.interp(z / L_BLADE, etas, [abs(deltas[e]) for e in etas])
    return integrate_twist_deg(z, np.abs(np.asarray(v, float)) * d, gj, z0, z1)


def _stored_loads_blade(n: int = 20):
    import l5tw_t5d_core as C5

    mz = np.load(MEANS[n])
    return C5.to_blade_frame_points(mz["X"], CONE, (0.0, 0.0, -HUB)), C5.to_blade_frame_vectors(mz["F"], CONE)


def csc_error_on_stored_loads(delta: float, fracs=RADII, n: int = 20) -> dict:
    """``{frac: error [deg]}`` of a constant offset ``delta`` on the stored production loads of mesh ``n`` with GJ = K66 of the 0R table (the arithmetic of STUDY 9.2 C-3)."""
    import l5tw_t102_arith as A102

    Xb, Fb = _stored_loads_blade(n)
    tb = A102.table_0r(BLADE_0R)
    order = np.argsort(Xb[:, 2])
    zs, fy = Xb[order, 2], Fb[order, 1]
    z = np.arange(z_of_eta(ETA0), z_of_frac(max(fracs)) + 0.05, 0.1)
    suffix = np.concatenate([np.cumsum(fy[::-1])[::-1], [0.0]])
    v = suffix[np.searchsorted(zs, z, side="right")]
    gj = np.interp(z, tb["z"], tb["gj"])
    return {f: csc_twist_error_deg(z, v, gj, delta, z_of_eta(ETA0), z_of_frac(f)) for f in fracs}


# ---------------------------------------------------------------------------------------------------------------- frames and the torque
@dataclass
class Axis:
    """The reference axis and the structural twist of the blade as functions of eta: ``ref_xy(eta)`` (mesher frame) and ``twist_deg(eta)``."""

    ref_xy: Callable[[float], np.ndarray]
    twist_deg: Callable[[float], float]


def yaml_axis(path: Path = SRC_YAML) -> Axis:
    """PCHIP of the yaml reference axis and twist, the kinds ``l5tw_t100_core.constant_section_source`` evaluates; ``reference_xy`` maps windIO (x, y) to the mesher's (-y, x)."""
    import yaml
    from scipy.interpolate import PchipInterpolator

    blade = yaml.load(Path(path).read_bytes(), Loader=yaml.Loader)["components"]["blade"]
    ax, tw = blade["reference_axis"], blade["outer_shape"]["twist"]
    px, py = PchipInterpolator(ax["x"]["grid"], ax["x"]["values"]), PchipInterpolator(ax["y"]["grid"], ax["y"]["values"])
    pt = PchipInterpolator(tw["grid"], tw["values"])
    return Axis(lambda eta: np.array([-float(py(eta)), float(px(eta))]), lambda eta: float(pt(eta)))


def sc_point(ref_xy, twist_deg: float, c_sc: float, h_sc: float) -> np.ndarray:
    """The shear-centre point in the mesher's plane: ``ref + c_sc c_hat + h_sc h_hat`` with the axes of ``l5tw_t100_core.axes_from_twist``."""
    import l5tw_t100_core as C100

    c_hat, h_hat = C100.axes_from_twist(twist_deg)
    return np.asarray(ref_xy, float) + c_sc * c_hat[:2] + h_sc * h_hat[:2]


def ext_torque(X, F, z_cuts, sc_xy) -> np.ndarray:
    """``T_ext`` at every cut: ``sum_{z_i > cut} [(x_i - x_sc) F_y,i - (y_i - y_sc) F_x,i]`` (torque about +z of the outboard load about the point ``sc_xy[k]`` of cut ``k``); strict ``z_i > cut``."""
    X, F = np.asarray(X, float), np.asarray(F, float)
    cuts, sc = np.asarray(z_cuts, float), np.asarray(sc_xy, float)
    o = np.argsort(X[:, 2])
    z = X[o, 2]
    fx, fy = F[o, 0], F[o, 1]
    m = X[o, 0] * fy - X[o, 1] * fx

    def suffix(a):
        return np.concatenate([np.cumsum(a[::-1])[::-1], [0.0]])

    k = np.searchsorted(z, cuts, side="right")
    return suffix(m)[k] - sc[:, 0] * suffix(fy)[k] + sc[:, 1] * suffix(fx)[k]


def net_coupling_deg(theta0: float, theta1: float, z, t, gj, z0: float, z1: float) -> float:
    """``(theta1 - theta0) - deg(integral t / gj dz)`` [deg]: the measured increment minus the prismatic one (the thetas in deg)."""
    return float((theta1 - theta0) - integrate_twist_deg(z, t, gj, z0, z1))


def theta_at_z(ref_r, deg, z: float) -> float:
    """``box_strip_deg`` between the production strips at the height ``z`` (strip radius - hub; T98's ``station_value``)."""
    from l5tw_t53_core import station_value

    return station_value(ref_r, deg, z + HUB)[0]


def a_k_at_radius(frac: float, ref_r, theta_deg, X, F, prisms: dict, axis: Axis, dz: float = 0.1) -> dict:
    """A_K at the radius ``frac`` r/R (README section 5).  ``prisms``: eta -> ``{c_sc, h_sc, GJ}``; ``X``, ``F`` the blade-frame loaded nodes; ``theta_deg`` the ``box_strip_deg`` at ``ref_r``."""
    etas = stations_for(eta_of_frac(frac))
    z0, zr = z_of_eta(ETA0), z_of_frac(frac)
    z = np.unique(np.append(np.arange(z0, zr, dz), zr))
    eta_z = z / L_BLADE
    interp = lambda key: np.interp(eta_z, etas, [prisms[e][key] for e in etas])  # noqa: E731
    c, h = interp("c_sc"), interp("h_sc")
    gj = np.exp(np.interp(eta_z, etas, [math.log(prisms[e]["GJ"]) for e in etas]))
    th0, thr = theta_at_z(ref_r, theta_deg, z0), theta_at_z(ref_r, theta_deg, zr)
    out: dict = {"frac": frac, "stations": etas, "theta_0": th0, "theta_r": thr}
    for tag, hs in (("", h), ("_h_sc_zero", np.zeros_like(h))):
        sc = np.array([sc_point(axis.ref_xy(e), axis.twist_deg(e), ci, hi) for e, ci, hi in zip(eta_z, c, hs, strict=True)])
        t = ext_torque(X, F, z, sc)
        out[f"A_K{tag}"] = net_coupling_deg(th0, thr, z, t, gj, z0, zr)
        if tag == "":
            out["integral_deg"] = integrate_twist_deg(z, t, gj, z0, zr)
            out["T_ext_z0_Nm"], out["T_ext_zr_Nm"] = float(t[0]), float(t[-1])
    return out


# ---------------------------------------------------------------------------------------------------------------- the gates on data
def mesh_gate(a20: float, a30: float, tol: float = MESH_TOL) -> dict:
    d = abs(a20 - a30)
    return {"dA": d, "tol": tol, "pass": bool(np.isfinite(d) and d <= tol + 1e-12)}


def sign_gate(t_mine, rates, gj: float) -> dict:
    """A5 (G-T): the least-squares slope of the measured rate on ``T_mine`` is positive; ``ratio`` = slope x GJ (reported, not gated)."""
    slope = float(np.polyfit(np.asarray(t_mine, float), np.asarray(rates, float), 1)[0])
    return {"pass": bool(slope > 0.0), "slope": slope, "ratio": slope * gj}


def prism_sign_gate(doc: dict, force: float = 1.0e3) -> dict:
    """G-T on one prism sweep file (T100 ``sweep`` json): the tip force of the c sweep (along h_hat at ref + p c_hat) and of the h sweep (along c_hat at ref + p h_hat), their torque about the prism's own
    (c_sc, h_sc) by ``ext_torque``, against the measured mid-window rates (primary read ``all``)."""
    cfg, res = doc["config"], doc["result"]
    c_hat, h_hat, ref = np.array(cfg["c_hat"])[:2], np.array(cfg["h_hat"])[:2], np.array(cfg["ref_xy"])
    sc = (ref + res["c_sc"] * c_hat + res["h_sc"] * h_hat)[None, :]
    out = {}
    for tag, pos, dirv, axis_v in (("c", res["positions_c"], h_hat, c_hat), ("h", res["positions_h"], c_hat, h_hat)):
        rates = doc["result"]["reads"]["all"][f"rates_{tag}"]
        t = [float(ext_torque(np.array([[*(ref + p * axis_v), 1.0]]), np.array([[*(force * dirv), 0.0]]), np.array([0.0]), sc)[0]) for p in pos]
        out[tag] = sign_gate(t, rates, res["GJ_torque"])
    return {"pass": bool(out["c"]["pass"] and out["h"]["pass"]), "ratio": out["c"]["ratio"], "ratio_h": out["h"]["ratio"], "c": out["c"], "h": out["h"]}


def g_box_replay(box_path: Path = BOX_C, report_path: Path = T105_REPORT) -> dict:
    """A1 (G-box): the estimator ``net_coupling_deg`` with ``T_ext = 0`` on the stored M1 level-C moment case, over T105's M4 prediction, reproduces the stored ``dphiM_over_m4[M1_C]`` to 1e-6 relative."""
    import l5tw_t105_core as C

    d = json.loads(Path(box_path).read_text())
    rep = json.loads(Path(report_path).read_text())
    z, w, m = np.asarray(d["z"], float), np.asarray(d["w"]["M"], float), float(d["moment"])
    sec = C.section_theory()
    pred = C.window_predictions(sec["c_sc0"], sec["GJ0"])
    ratio = []
    for k in "abc":
        lo, hi = C.WINDOWS[k][0] * C.LENGTH, C.WINDOWS[k][1] * C.LENGTH
        th0, th1 = np.degrees(np.interp([lo, hi], z, w))
        a = net_coupling_deg(th0, th1, z, np.zeros_like(z), np.ones_like(z), lo, hi)
        ratio.append(a / math.degrees(pred[k]["dphiM_m4"] * m))
    ref = rep["dphiM_over_m4"]["M1_C"]
    return {"ratio": ratio, "stored_ratio": ref, "pass": bool(np.allclose(ratio, ref, rtol=1e-6, atol=0.0)), "position_fraction_stored": rep["fraction_of_m4_shift"]["M1_C"],
            "pre_set_band": [0.80, 0.98], "windows": "a b c"}


# ---------------------------------------------------------------------------------------------------------------- drivers
def check_preset() -> str:
    """The README and every ``README_addendum*`` must match their hashes (exit 3 otherwise); returns the README hash."""
    pairs = [(T112 / "README.md", T112 / "preset_sha256.txt")]
    pairs += [(p, T112 / f"addendum{p.stem.split('addendum')[-1]}_sha256.txt") for p in sorted(T112.glob("README_addendum*.md"))]
    for doc, h in pairs:
        if hashlib.sha256(doc.read_bytes()).hexdigest() != h.read_text().split()[0]:
            print(f"{doc.name} of T112 does not match its hash: refusing to run", file=sys.stderr)
            raise SystemExit(3)
    return hashlib.sha256(pairs[0][0].read_bytes()).hexdigest()


def sha256_of(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def cmd_prism_one(a) -> int:
    """One free prism: T100's ``arrays`` then ``sweep`` (``--inset P --variant free``), with its station tables extended and its work directory redirected in this process."""
    from scipy.interpolate import PchipInterpolator

    sys.path.insert(0, str(REPO))
    preset = check_preset()
    import l5tw_t100_prism as P
    import yaml

    chord = yaml.load(SRC_YAML.read_bytes(), Loader=yaml.Loader)["components"]["blade"]["outer_shape"]["chord"]
    length = round(10.0 * float(PchipInterpolator(chord["grid"], chord["values"])(a.eta)), 1)  # 10 chords of the section, as T100
    work = Path(os.environ["SCRATCH"]) / "l5_twoway/t112" / f"prism_n{a.n}_e{int(round(a.eta * 100)):03d}"
    work.mkdir(parents=True, exist_ok=True)
    P.ETA_LENGTH[a.eta] = length
    P.SOLID[a.eta] = {"c_sc": float("nan"), "h_sc": float("nan"), "GJ": float("nan")}
    P.WORK = work
    arrays = work / "arrays.npz"
    t0 = time.time()
    P.cmd_arrays(SimpleNamespace(eta=a.eta, n=a.n, source_variant=None, out=arrays))
    P.cmd_sweep(SimpleNamespace(arrays=arrays, eta=a.eta, inset="P", variant="free", source_variant=None, lever=False, out=a.out))
    doc = json.loads(a.out.read_text())
    doc["t112"] = {"eta": a.eta, "n": a.n, "length_m": length, "preset_sha256": preset, "elapsed_s": time.time() - t0, "T112_tool_sha256": sha256_of(Path(__file__)),
                   "describe": json.loads(arrays.with_suffix(".json").read_text()).get("describe"), "G_T": prism_sign_gate(doc), "env": {k: v for k, v in sorted(os.environ.items()) if k.startswith(("V2_BLADE", "OMP_", "SLURM_JOB_ID"))}}
    a.out.write_text(json.dumps(doc) + "\n")
    print(f"prism N{a.n} eta {a.eta}: c_sc {doc['result']['c_sc']:+.5f} h_sc {doc['result']['h_sc']:+.5f} GJ {doc['result']['GJ_torque']:.5e} G-T {doc['t112']['G_T']['pass']} ({time.time() - t0:.0f} s)", flush=True)
    return 0


def free_dofs_clamped_root(asm, mesh) -> np.ndarray:
    """The clamped-root free DOFs, as ``l5_oneway_bd_parity.rotating_keff`` builds them."""
    root = {mesh.node_id_to_index[n] for n in mesh.get_node_set("RootNodes").node_ids}
    dpn = asm.dofs_per_node
    return np.array(sorted(set(range(asm.dofs_count)) - {i * dpn + d for i in root for d in range(dpn)}), dtype=np.int64)


def cmd_shell(a) -> int:
    """The N``n`` shell under the stored production field of its own run: K only (aero load alone) or K_eff + centrifugal (the control), box_skin read through the T98 ``Context``."""
    preset = check_preset()
    os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
    os.environ["V2_BLADE_CHORD_DIVISIONS"] = str(a.n)
    sys.path.insert(0, str(REPO))
    if a.kind == "run" and a.n != 20:
        raise SystemExit("kind run needs the stored field in the shell's node order: N20 only (README addendum 2)")
    import l5tw_t33_twist_diag as T33
    import l5tw_t36_te_mode as T36M
    import l5tw_t98_core as C98
    import l5tw_t98_run as R98

    t0 = time.time()
    stamp = lambda m: print(f"[{time.time() - t0:6.0f}s] {m}", flush=True)  # noqa: E731
    structure_path = T33.structure_path
    T33.structure_path = lambda _m: structure_path(f"n{a.n}")  # the T98 Context hard-codes the n20 structure
    try:
        cx = R98.Context(a.kind, MEANS[a.n], chord_divisions=float(a.n))
    finally:
        T33.structure_path = structure_path
    ref_r_part = np.asarray(cx.prod._ref_r, float)
    stamp(f"N{a.n}: {len(cx.Xc)} nodes, {cx.n_dof} dofs, {len(cx.prod._strip_ring_indices)} strips; structure ref_r == participant ref_r: {bool(np.allclose(cx.ref_r, ref_r_part, atol=1e-9))}")
    f64 = cx.means_field(MEANS[a.n])
    if a.op == "Keff":
        K, free, f_cf = cx.X5.rotating_system(cx.asm, cx.mesh, cx.bp)
        f = cx.dof(f64) + f_cf
    else:
        K, free = T36M.stiffness_only(cx.asm), free_dofs_clamped_root(cx.asm, cx.mesh)
        f = cx.dof(f64)
    stamp(f"operator {a.op} assembled, {len(free)} free dofs")
    if a.smoke:  # no factorisation: exercises the build, the load match, the operator, the read and the writer
        solver = SimpleNamespace(solve=lambda rhs: np.zeros_like(rhs))
    else:
        solver = C98.FactoredSolver(cx.asm, K, free)
    t_fact = time.time() - t0
    stamp("factorised" if not a.smoke else "smoke: factorisation skipped")
    u = solver.solve(f)
    Ur = np.column_stack([u[d::cx.dpn] for d in range(3)])
    rec = cx.read(Ur, f, u, profile=True)
    doc = {"config": {"n": a.n, "op": a.op, "means": str(MEANS[a.n]), "means_sha256": sha256_of(MEANS[a.n]), "preset_sha256": preset, "node_count": int(len(cx.Xc)), "n_dof": int(cx.n_dof), "n_free": int(len(free)), "cone_deg": CONE,
                      "env": {k: v for k, v in sorted(os.environ.items()) if k.startswith(("V2_BLADE", "IEA15", "OMP_", "SLURM_JOB_ID"))}, "aeroelast": sys.modules["aeroelast"].__file__,
                      "box_fallback_strips": list(cx.box_fallback), "mesh_kind": a.kind, "n_nodes_moved_to_run_coordinates": None if cx.moved_nodes is None else int(cx.moved_nodes.sum()), "structure_ref_r_equals_participant": bool(np.allclose(cx.ref_r, ref_r_part, atol=1e-9)),
                      "T112_tool_sha256": sha256_of(Path(__file__)), "smoke": bool(a.smoke)},
           "ref_r": cx.ref_r.tolist(), "box_strip_deg": rec["box_strip_deg"], "ring_strip_deg": rec["ring_strip_deg"], "box": rec["box"], "slab": rec["slab"], "work_J": rec["work_J"],
           "load_resultant_rotor_frame_N": f64.sum(axis=0).tolist(), "timing": {"factored_s": t_fact, "elapsed_s": time.time() - t0}}
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc) + "\n")
    stamp(f"saved {a.out}; box 0.6R {rec['box']['0.6']:+.5f} deg, slab 0.6R {rec['slab']['0.6']:+.5f} deg")
    return 0


def cmd_gbox(a) -> int:
    doc = g_box_replay()
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({k: doc[k] for k in ("ratio", "stored_ratio", "pass", "position_fraction_stored")}))
    return 0 if doc["pass"] else 1


def load_prisms(directory: Path, n: int) -> dict:
    """eta -> prism summary of the N``n`` sweeps in ``directory`` (``N<n>_e<NNN>.json``); a missing or unreadable file is simply absent."""
    out = {}
    for e in ETAS:
        p = directory / f"N{n}_e{int(round(e * 100)):03d}.json"
        if p.exists():
            d = json.loads(p.read_text())
            r = d["result"]
            out[e] = {"c_sc": r["c_sc"], "h_sc": r["h_sc"], "GJ": r["GJ_torque"], "c_sc_box": r["reads"]["box"]["c_sc"], "h_sc_box": r["reads"]["box"]["h_sc"], "GJ_box": r["reads"]["box"]["GJ_torque"],
                  "G_T": prism_sign_gate(d), "gates": d["gates"], "doc": p.name}
    return out


VARIANTS = {"N20_run": (20, "run"), "N20_t14": (20, "t14"), "N30_t14": (30, "t14")}  # (mesh N, T98 mesh kind); the G-mesh pair is N20_t14 / N30_t14 (README addendum 2)
FILES = {("K", "run", 20): "shell_N20_K.json", ("K", "t14", 20): "shell_N20_K_t14.json", ("K", "t14", 30): "shell_N30_K_t14.json", ("Keff", "run", 20): "shell_N20_Keff.json"}


def table_prisms() -> dict:
    """INFORMATION: the 0R BeamDyn table (c_sc, h_sc, K66) at the prism stations in the same dictionary form; the table's h axis is the opposite of the mesher's (T100 ``H_SIGN``), so h_sc is negated."""
    import l5tw_t102_arith as A102

    tb = A102.table_0r(BLADE_0R)
    return {e: {"c_sc": float(np.interp(e, tb["eta"], tb["c_sc"])), "h_sc": -float(np.interp(e, tb["eta"], tb["h_sc"])), "GJ": float(np.interp(e, tb["eta"], tb["gj"]))} for e in ETAS}


def cmd_read(a) -> int:  # noqa: PLR0915
    """Gates, A_K, bands and the tables (RESULT.md quotes them): every gate evaluated and reported, a failed one withholds the number it affects."""
    preset = check_preset()
    axis = yaml_axis()
    pr = {n: load_prisms(a.out / "prism", n) for n in PRISM_NS}
    shell = {k: json.loads((a.out / f).read_text()) for k, f in FILES.items() if (a.out / f).exists()}
    res: dict = {"preset_sha256": preset, "tool_sha256": sha256_of(Path(__file__)), "gates": {}, "A_K": {}, "context": {"S_slab": S_SLAB, "S_box": S_BOX, "G_K": G_K, "dist": DIST}}
    # G-sc (N20 - N14), the N30 - N20 difference as information
    d2014 = {e: pr[20][e]["c_sc"] - pr[14][e]["c_sc"] for e in ETAS if e in pr[20] and e in pr[14]}
    res["gates"]["G-sc"] = {"all": csc_gate(d2014), "N30_minus_N20_info": {e: pr[30][e]["c_sc"] - pr[20][e]["c_sc"] for e in ETAS if e in pr[30] and e in pr[20]},
                            "per_radius": {str(f): csc_gate({e: d2014.get(e, float("nan")) for e in stations_for(eta_of_frac(f))}) for f in RADII}}
    Xb20, Fb20 = _stored_loads_blade(20)  # information: the measured c_sc differences as a twist error on the stored N20 loads and the N20 prism GJ
    o = np.argsort(Xb20[:, 2])
    zz = np.arange(z_of_eta(ETA0), z_of_frac(max(RADII)) + 0.05, 0.1)
    vv = np.concatenate([np.cumsum(Fb20[o, 1][::-1])[::-1], [0.0]])[np.searchsorted(Xb20[o, 2], zz, side="right")]
    if pr[20]:
        gj_z = np.exp(np.interp(zz / L_BLADE, sorted(pr[20]), [math.log(pr[20][e]["GJ"]) for e in sorted(pr[20])]))
        for f in RADII:
            st = [e for e in stations_for(eta_of_frac(f)) if e in d2014]
            res["gates"]["G-sc"]["per_radius"][str(f)]["info_integral_twist_error_deg"] = csc_profile_error_deg(zz, vv, gj_z, {e: d2014[e] for e in st}, z_of_eta(ETA0), z_of_frac(f)) if len(st) > 1 else None
    d3020 = {e: pr[30][e]["c_sc"] - pr[20][e]["c_sc"] for e in ETAS if e in pr[30] and e in pr[20]}
    for f in RADII:
        st = [e for e in stations_for(eta_of_frac(f)) if e in d3020]
        res["gates"]["G-sc"]["per_radius"][str(f)]["info_N30_minus_N20_integral_twist_error_deg"] = csc_profile_error_deg(zz, vv, gj_z, {e: d3020[e] for e in st}, z_of_eta(ETA0), z_of_frac(f)) if (pr[20] and len(st) > 1) else None
    existing = [v["G_T"]["pass"] for n in PRISM_NS for v in pr[n].values()]
    res["gates"]["G-T"] = {"pass": bool(existing) and all(existing),  # A15: fails on a prism that exists and has a non-positive slope; a missing prism is withheld per radius
                           "missing": {f"N{n}": [e for e in ETAS if e not in pr[n]] for n in PRISM_NS}, "ratios": {f"N{n}": {str(e): round(v["G_T"]["ratio"], 4) for e, v in pr[n].items()} for n in PRISM_NS}}
    res["gates"]["G-box"] = g_box_replay()
    # G-ctl: N20 K_eff + centrifugal against the stored T98 shell_A.json t64_total
    if ("Keff", "run", 20) in shell and T98_SHELL_A.exists():
        new = np.array(shell[("Keff", "run", 20)]["box_strip_deg"], float)
        old = np.array(json.loads(T98_SHELL_A.read_text())["cases"]["t64_total"]["box_strip_deg"], float)
        same_nan = bool(np.array_equal(np.isnan(new), np.isnan(old)))
        d = float(np.nanmax(np.abs(new - old))) if same_nan else float("nan")
        res["gates"]["G-ctl"] = {"max_abs_diff_deg": d, "n_strips": int(len(old)), "nan_pattern_equal": same_nan, "pass": bool(same_nan and d <= 1e-9)}
    else:
        res["gates"]["G-ctl"] = {"pass": False, "reason": "N20 K_eff control not run or stored T98 file missing"}
    global_ok = all(res["gates"][g]["pass"] for g in ("G-T", "G-box", "G-ctl"))
    loads = {}
    for n in (20, 30):
        Xb, Fb = _stored_loads_blade(n)
        z0 = z_of_frac(0.6)
        m = Xb[:, 2] > z0
        loads[n] = (Xb, Fb)
        res["context"][f"N{n}_load"] = {"sum_F_blade_N": Fb.sum(axis=0).tolist(), "M_h_0.6R_MNm": float(abs(np.sum(Fb[m, 1] * (Xb[m, 2] - z0))) / 1e6)}
    # INFORMATION: the root region eta < 0.25, which A_K does not cover (README line 3): the shell's box twist at eta 0.25 (clamped root: theta = 0 at z = 0) against the 0R-table beam prediction over the same region
    zroot = np.arange(0.0, z_of_eta(ETA0) + 1e-9, 0.1)
    import l5tw_t102_arith as A102

    tb = A102.table_0r(BLADE_0R)
    for name, (n, kind) in VARIANTS.items():
        if ("K", kind, n) in shell:
            sc_root = np.array([sc_point(axis.ref_xy(e), axis.twist_deg(e), float(np.interp(e, tb["eta"], tb["c_sc"])), -float(np.interp(e, tb["eta"], tb["h_sc"]))) for e in zroot / L_BLADE])
            t_root = ext_torque(loads[n][0], loads[n][1], zroot, sc_root)
            pred = integrate_twist_deg(zroot, t_root, np.interp(zroot / L_BLADE, tb["eta"], tb["gj"]), 0.0, z_of_eta(ETA0))
            th0 = theta_at_z(shell[("K", kind, n)]["ref_r"], shell[("K", kind, n)]["box_strip_deg"], z_of_eta(ETA0))
            res["context"][f"root_region_info_{name}"] = {"theta_box_eta0.25_deg": th0, "table_beam_prediction_0_to_eta0.25_deg": pred, "shell_minus_table_deg": th0 - pred}
    for name, (n, kind) in VARIANTS.items():
        if ("K", kind, n) not in shell or not pr[n]:
            res["A_K"][name] = {"reason": f"shell K ({kind}) or prisms N{n} missing"}
            continue
        sh = shell[("K", kind, n)]
        out = {}
        for f in RADII:
            prisms_ok = all(e in pr[n] for e in stations_for(eta_of_frac(f)))
            r = a_k_at_radius(f, sh["ref_r"], sh["box_strip_deg"], loads[n][0], loads[n][1], pr[n], axis) if prisms_ok else {"A_K": float("nan")}
            if prisms_ok:  # INFORMATION (sensitivities, not results): the prism read over the box nodes instead of all nodes; and the 0R table in place of the shell's prisms (the comparator the stored K-only gap G_K is made against)
                pb = {e: {"c_sc": pr[n][e]["c_sc_box"], "h_sc": pr[n][e]["h_sc_box"], "GJ": pr[n][e]["GJ_box"]} for e in pr[n]}
                r["info_A_K_box_mask_prism"] = a_k_at_radius(f, sh["ref_r"], sh["box_strip_deg"], loads[n][0], loads[n][1], pb, axis)["A_K"]
            r["info_A_K_table_0R"] = a_k_at_radius(f, sh["ref_r"], sh["box_strip_deg"], loads[n][0], loads[n][1], table_prisms(), axis)["A_K"]
            r["G-sc"] = res["gates"]["G-sc"]["per_radius"][str(f)]["pass"]
            r["decided_on_gates"] = bool(global_ok and r["G-sc"] and prisms_ok and np.isfinite(r["A_K"]))
            out[str(f)] = r
        res["A_K"][name] = out
    for f in RADII:  # G-mesh: the same builder at both meshes (addendum 2)
        k = str(f)
        pair = [res["A_K"].get(v, {}).get(k) for v in ("N20_t14", "N30_t14")]
        if all(isinstance(x, dict) and "A_K" in x for x in pair):
            gm = mesh_gate(pair[0]["A_K"], pair[1]["A_K"])
            res["gates"].setdefault("G-mesh", {})[k] = gm
            for name in VARIANTS:
                r = res["A_K"].get(name, {}).get(k)
                if isinstance(r, dict) and "A_K" in r:
                    r["G-mesh"] = gm["pass"]
                    r["reported_as_result"] = bool(r["decided_on_gates"] and gm["pass"])
    rows = {"0.6": "W1", "0.8": "W2", "0.95": "W3"}
    for name in VARIANTS:
        for f in RADII:
            r = res["A_K"].get(name, {}).get(str(f))
            if not isinstance(r, dict) or "A_K" not in r or not np.isfinite(r["A_K"]):
                continue
            r["closure_ratio_vs_G_K"] = closure_ratio(r["A_K"], G_K[f])
            r["range_check_0_0.65"] = in_range_check(r["A_K"])
            if f == 0.6:
                r["size_band"], r["P-2"] = size_band(r["A_K"]), replication(r["A_K"])
            ap = r["A_K"] + abs(DIST[f])
            lo, hi = L0_RANGE_06 if f == 0.6 else (0.0, 0.0)
            row = rows[str(f)]
            r["W_row_edges"] = {row: {"A_P_L0_low": ap + lo, "A_P_L0_high": ap + hi, "class_low": wrow_class(row, ap + lo), "class_high": wrow_class(row, ap + hi)}}
    (a.out / "result.json").write_text(json.dumps(res, indent=1, default=float) + "\n")
    short = {n: {k: (round(v["A_K"], 4), v.get("reported_as_result")) for k, v in d.items() if isinstance(v, dict) and "A_K" in v} for n, d in res["A_K"].items()}
    print(json.dumps({"gates": {g: (v.get("pass") if isinstance(v, dict) else v) for g, v in res["gates"].items() if g != "G-mesh"}, "G-mesh": {k: v["pass"] for k, v in res["gates"].get("G-mesh", {}).items()}, "A_K": short}, default=str))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("prism-one")
    s.add_argument("--eta", type=float, required=True)
    s.add_argument("--n", type=int, required=True)
    s.add_argument("--out", type=Path, required=True)
    s.set_defaults(fn=cmd_prism_one)
    s = sub.add_parser("shell")
    s.add_argument("--n", type=int, choices=(20, 30), required=True)
    s.add_argument("--op", choices=("K", "Keff"), required=True)
    s.add_argument("--kind", choices=("run", "t14"), default="run", help="T98 mesh kind: run = test-support mesh with the run's stored coordinates (N20 only: the stored N30 field is in another node order), t14 = the test-support builder's own coordinates")
    s.add_argument("--out", type=Path, required=True)
    s.add_argument("--smoke", action="store_true", help="skip the factorisation (zero displacement): build / load match / operator / read / writer only")
    s.set_defaults(fn=cmd_shell)
    s = sub.add_parser("gbox")
    s.add_argument("--out", type=Path, required=True)
    s.set_defaults(fn=cmd_gbox)
    s = sub.add_parser("read")
    s.add_argument("--out", type=Path, default=T112)
    s.set_defaults(fn=cmd_read)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    sys.exit(main())
