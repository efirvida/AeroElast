"""L5 T82 (README logs/l5_twoway/t82/README.md): the discretisation sensitivity of the reference q0 itself.

BeamDyn standalone under the stored loads (field t64 = the mean nodal loads of run 11790528), the T68 chain of ``tools/l5tw_t68_bd.py`` / ``tools/l5tw_t53_bd.py`` (SONATA blade, 7.56 rpm, root coned up 4 deg, QuasiStaticInit row),
with ``order_elem`` / ``refine`` / element-count variants of the discretisation q0 used (order 10, trapezoidal rule, refine 2, one element); plus the DT -> 0 order check on the stored OpenFAST runs behind q0.

    # BeamDyn: V0 first (gate G-D1, G-D2), then the other variants; a job (scripts/slurm/l5_t82_bd.sbatch), outside the repository for the cases
    scripts/aeroenv.sh python -u tools/l5tw_t82_disc.py run --work $SCRATCH/l5_twoway/t82/bd --out logs/l5_twoway/t82/bd_variants.json [--variants V0 O6 ...]
    # the one table and the DT check (login node, stored data only)
    scripts/aeroenv.sh python tools/l5tw_t82_disc.py table --bd logs/l5_twoway/t82/bd_variants.json --out logs/l5_twoway/t82
    scripts/aeroenv.sh python tools/l5tw_t82_disc.py dt --out logs/l5_twoway/t82

Everything below the CLI is imported from the T53 / T68 / T44 tools (``l5tw_t53_bd`` constants and load rows, ``l5tw_t68_bd`` gate limits and ``station_gate``, ``l7c_cone_beamdyn`` snapping and root orientation,
``twist_p1`` deck and driver writers, ``l5tw_t44_steady_twin.richardson``); the single thing this module adds is the discretisation edit of the primary file and the reading of nodes that the 51-point chain does not have.
Measurement only; nothing under ``src/`` is touched.
"""

from __future__ import annotations

import argparse
import contextlib
import json
import os
import re
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
os.environ.setdefault("IEA15_DECK_DIR", str(REPO / "tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"))  # read by l5_oneway_bd_parity at import
import l5tw_t68_bd as T68  # noqa: E402

GATE_D2_REL = T68.GATE_A2_REL  # README 4 "to its recorded tolerance": the G-A2 limit of T68 (relative 1e-6)
GATE_D2_Z_ABS = 1e-9  # m: node heights of V0 against the stored ``z``
GATE_D3_FORCE_REL, GATE_D3_MOMENT_REL = T68.GATE_A3_FORCE_REL, T68.GATE_A3_MOMENT_REL
F1E1_LINE_PCT, W3_LINE_DEG, W3_LIMITED_DEG = 0.5, 0.05, 0.15  # README 3 (H.2 test 4 of the study)
EDGE_TOL = 1e-9  # a value exactly on a line counts as on the line, not past it (float representation only)
STATIONS = (0.6, 0.8, 0.95)
STATION_KEYS = tuple(str(x) for x in STATIONS)
GATE_KEYS = ("rdzr", "flap", "edge", "axial")
FIELD = "t64"
LIN_SCALE = 0.01
Q0_DECK = Path(os.environ.get("SCRATCH", "/scratch/leahk/eduardo.donestevez")) / "l5_twoway/t44/ref_dt00125/flex/BeamDyn.dat"
Q0_BLADE_DIR = Path(os.environ.get("SCRATCH", "/scratch/leahk/eduardo.donestevez")) / "l5_twoway/t44"
BD_T64 = REPO / "logs/l5_twoway/t68/bd_t64.json"
DT_REFS = REPO / "logs/l5_twoway/t44/dt_refs5.json"
DT_ROWS = {"F1": "tip_flap_m/flex", "E1": "tip_edge_m/flex", "W1": "twist_0.6/flex", "W2": "twist_0.8/flex", "W3": "twist_0.95/flex"}
REFINEMENTS = ("O12", "O14", "R4", "R8", "O14R4")  # README 3.1: finer than q0; the others are coarser or change the rule
CONTROLS = ("V0dt", "G1dt01")  # README addendum 1: instrument controls, not read against the pre-set


# ------------------------------------------------------------------------------------------------------------
# the variants and the primary-file edit
# ------------------------------------------------------------------------------------------------------------
@dataclass(frozen=True)
class Variant:
    id: str
    quadrature: str  # "trapezoidal" (BeamDyn quadrature 2) | "gauss" (1)
    order: int
    refine: int | None  # trapezoidal rule only
    elements: int
    dt: float = 0.01  # driver time step of the one dynamic step that follows the QuasiStaticInit row (the state read); README addendum 1

    def __post_init__(self):
        if self.quadrature not in ("trapezoidal", "gauss"):
            raise ValueError(f"unknown quadrature {self.quadrature!r}")
        if self.quadrature == "trapezoidal" and self.elements != 1:
            raise ValueError("Trapzoidal quadrature only allows one member (element)")  # BeamDyn_IO.f90:1546


VARIANTS = (
    Variant("V0", "trapezoidal", 10, 2, 1),
    Variant("O6", "trapezoidal", 6, 2, 1),
    Variant("O8", "trapezoidal", 8, 2, 1),
    Variant("O12", "trapezoidal", 12, 2, 1),
    Variant("O14", "trapezoidal", 14, 2, 1),
    Variant("R1", "trapezoidal", 10, 1, 1),
    Variant("R4", "trapezoidal", 10, 4, 1),
    Variant("R8", "trapezoidal", 10, 8, 1),
    Variant("O14R4", "trapezoidal", 14, 4, 1),
    Variant("G1", "gauss", 10, None, 1, 0.001),
    Variant("G2", "gauss", 10, None, 2, 0.001),
    Variant("G3", "gauss", 10, None, 3, 0.001),
    Variant("G4", "gauss", 10, None, 4, 0.001),
    Variant("V0dt", "trapezoidal", 10, 2, 1, 0.001),  # control: V0 at the Gauss family's driver dt (the read is the QuasiStaticInit row, dt-independent: this measures it)
    Variant("G1dt01", "gauss", 10, None, 1, 0.01),  # control: G1 at the chain's dt
)


def kp_member_counts(n_members: int, n_kp: int = 50):
    """Key points per member and the boundary key-point indices: the members share their boundary key point, so ``sum(counts) = n_kp + n_members - 1`` (``BeamDyn_IO.f90:1570``)."""
    bounds = [round(i * (n_kp - 1) / n_members) for i in range(n_members + 1)]
    return [b - a + 1 for a, b in zip(bounds[:-1], bounds[1:], strict=True)], bounds


def _first_int(text: str, name: str) -> int:
    m = re.search(rf"^\s*(\d+)\s+{name}\b", text, flags=re.M)
    if not m:
        raise ValueError(f"{name} line not found in the BeamDyn primary file")
    return int(m.group(1))


def discretisation_of(text: str) -> dict:
    """The discretisation lines of a BeamDyn primary file (q0's ``BeamDyn.dat`` or the chain's ``bd_primary.dat``): element order, quadrature, refine, members, key points; rhoinf and QuasiStaticInit beside."""
    lines = text.splitlines()
    j = next(i for i, ln in enumerate(lines) if re.match(r"^\s*\d+\s+member_total\b", ln))
    member_total, kp_total = int(lines[j].split()[0]), int(lines[j + 1].split()[0])
    kp_member = [int(lines[j + 2 + k].split()[1]) for k in range(member_total)]
    h = next(i for i, ln in enumerate(lines) if "kp_xr" in ln) + 2
    return {
        "order_elem": _first_int(text, "order_elem"), "quadrature": _first_int(text, "quadrature"), "refine": _first_int(text, "refine"),
        "member_total": member_total, "kp_total": kp_total, "kp_member": kp_member,
        "keypoints": [tuple(float(v) for v in lines[i].split()[:4]) for i in range(h, h + kp_total)],
        "rhoinf": float(re.search(r"^\s*([\d.eE+-]+)\s+rhoinf\b", text, flags=re.M).group(1)),
        "quasi_static_init": re.search(r"^\s*(\w+)\s+QuasiStaticInit\b", text, flags=re.M).group(1),
    }


def _set_int(text: str, name: str, value: int) -> str:
    out, n = re.subn(rf"^(\s*)\d+(\s+{name}\b)", lambda m: f"{m.group(1)}{value}{m.group(2)}", text, count=1, flags=re.M)
    if n != 1:
        raise ValueError(f"{name} line not found in the BeamDyn primary file")
    return out


def apply_discretisation(text: str, v: Variant) -> str:
    """The primary file of ``v``: only the integer of ``order_elem`` / ``quadrature`` / ``refine`` is replaced (a value that is already right leaves the text byte-identical); for several members the geometry block header
    (``member_total``, ``kp_total``, one ``i  count`` line per member, in BeamDyn's own layout ``BeamDyn_IO.f90:862-892``) is rewritten, the 50 key-point rows are kept."""
    out = _set_int(text, "order_elem", v.order)
    out = _set_int(out, "quadrature", 2 if v.quadrature == "trapezoidal" else 1)
    if v.refine is not None:
        out = _set_int(out, "refine", v.refine)
    if v.elements == 1:
        return out
    lines = out.splitlines()
    j = next(i for i, ln in enumerate(lines) if re.match(r"^\s*\d+\s+member_total\b", ln))
    h = next(i for i, ln in enumerate(lines) if "kp_xr" in ln)
    n_kp = int(lines[j + 1].split()[0])
    counts, _b = kp_member_counts(v.elements, n_kp)
    head = [f"{v.elements}   member_total    - Total number of members (-)", f"{n_kp}   kp_total        - Total number of key points (-) [must be at least 3]"]
    head += [f"{i + 1} {c}   - Member number; Number of key points in this member" for i, c in enumerate(counts)]
    return "\n".join(lines[:j] + head + lines[h:]) + ("\n" if out.endswith("\n") else "")


# ------------------------------------------------------------------------------------------------------------
# output nodes, load nodes, station reading
# ------------------------------------------------------------------------------------------------------------
def expected_node_count(v: Variant, n_stations: int) -> int:
    """Nodes the driver writes: the quadrature points of the trapezoidal rule ((stations - 1) refine + 1); for the Gauss rule the GLL nodes of the finite-element mesh, ``order + 1`` per element (``BldMotionNodeLoc``,
    ``BeamDyn.f90:937-946``; the driver's output keeps the collocated end node of every element but the last twice, observed on a zero-load G2 case: 22 columns against ``Number_of_nodes`` 21)."""
    if v.quadrature == "trapezoidal":
        return (n_stations - 1) * v.refine + 1
    return (v.order + 1) * v.elements


def trap_eta(stations, refine: int) -> np.ndarray:
    """Quadrature points of the trapezoidal rule in eta: every blade-station interval divided into ``refine`` equal parts (``BD_TrapezoidalPointWeight``)."""
    st = np.asarray(stations, float)
    parts = [st[i] + (st[i + 1] - st[i]) * np.arange(refine) / refine for i in range(len(st) - 1)]
    return np.append(np.concatenate(parts), st[-1])


def _gll_xi(order: int) -> np.ndarray:
    import l7c_cone_beamdyn as L7C

    return 2.0 * np.asarray(L7C.gll_eta(order), float) - 1.0


def output_node_z(v: Variant, kp, stations) -> np.ndarray:
    """Heights of the output nodes. Trapezoidal: the chain's own convention (``twist_p1.Deck.qp``: eta on the key-point polyline by arc fraction, the stored ``z`` of ``bd_t64.json``). Gauss: the GLL nodes of each element on the
    key-point z of its boundaries (z is the polynomial-fit parameter of ``InitializeNodalLocations``, so the map is exact); the collocated end nodes of consecutive elements both appear, as in the driver's output."""
    kp = np.asarray(kp, float)
    if v.quadrature == "trapezoidal":
        arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))])
        return np.interp(trap_eta(stations, v.refine), arc / arc[-1], kp[:, 2])
    _c, b = kp_member_counts(v.elements, len(kp))
    xi = _gll_xi(v.order)
    zs = []
    for e in range(v.elements):
        z0, z1 = kp[b[e], 2], kp[b[e + 1], 2]
        zs.append(z0 + (xi + 1.0) / 2.0 * (z1 - z0))
    return np.concatenate(zs)


def load_node_eta(v: Variant, kp) -> np.ndarray:
    """Positions (eta, arc fraction of the key-point polyline, the parametrisation of the load rows) of the nodes the loads are moved onto: ``l7c_cone_beamdyn.gll_eta`` for one element; for several, the GLL nodes of each
    element between the arc fractions of its boundary key points (BeamDyn's ``member_eta`` is the same fraction computed from the fitted curve: the difference is NOT shown, README 2.4 / RESULT)."""
    import l7c_cone_beamdyn as L7C

    kp = np.asarray(kp, float)
    if v.elements == 1:
        return np.asarray(L7C.gll_eta(v.order), float)
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))]) / np.sum(np.linalg.norm(np.diff(kp, axis=0), axis=1))
    _c, b = kp_member_counts(v.elements, len(kp))
    eta = np.asarray(L7C.gll_eta(v.order), float)
    out = []
    for e in range(v.elements):
        left, right = arc[b[e]], arc[b[e + 1]]
        node = left + eta * (right - left)
        out.append(node if e == 0 else node[1:])
    return np.concatenate(out)


@contextlib.contextmanager
def snapping_onto(nodes):
    """Make the chain's own ``l7c_cone_beamdyn.snap_rows_to_nodes`` (moment-conserving) use ``nodes`` instead of the GLL nodes of one element; restored on exit."""
    import l7c_cone_beamdyn as L7C

    original, nodes = L7C.gll_eta, np.asarray(nodes, float)
    L7C.gll_eta = lambda order: nodes
    try:
        yield
    finally:
        L7C.gll_eta = original


def rows_resultant(rows, kp) -> dict:
    """Force and moment about the root key point of a set of point-load rows ``[eta, F, M]`` (blade frame), the lever from the cubic spline of the key points over the arc fraction (the curve ``snap_rows_to_nodes`` uses)."""
    from scipy.interpolate import CubicSpline

    kp = np.asarray(kp, float)
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))])
    curve = CubicSpline(arc / arc[-1], kp)
    rows = np.asarray(rows, float).reshape(-1, 7)
    lever = curve(rows[:, 0]) - curve(0.0)
    return {"force": rows[:, 1:4].sum(0), "moment": (rows[:, 4:7] + np.cross(lever, rows[:, 1:4])).sum(0)}


def load_identity_vs(ref: dict, other: dict) -> dict:
    """G-D3: ``other`` carries the force of ``ref`` (relative 1e-9) and its root moment (relative 5e-3), the G-A3 limits of T68."""
    f = float(np.linalg.norm(other["force"] - ref["force"]) / np.linalg.norm(ref["force"]))
    m = float(np.linalg.norm(other["moment"] - ref["moment"]) / np.linalg.norm(ref["moment"]))
    return {"force_rel": f, "moment_rel": m, "limits": [GATE_D3_FORCE_REL, GATE_D3_MOMENT_REL], "pass": bool(f <= GATE_D3_FORCE_REL and m <= GATE_D3_MOMENT_REL)}


def station_values(v: Variant, z, prof: dict, kp) -> dict:
    """Station values (r/R 0.6 / 0.8 / 0.95, ``z = x R - hub``) of every quantity of ``prof``: linear interpolation of the nodal profile (trapezoidal quadrature points, as T53) or the element polynomial through
    its GLL nodes (Gauss: the nodes are 5-20 m apart, the field itself is the polynomial)."""
    import l5tw_t53_bd as B

    z = np.asarray(z, float)
    zq = {str(x): x * B.R_ROTOR - B.HUB for x in STATIONS}
    if v.quadrature == "trapezoidal":
        return B.stations(z, {k: np.asarray(a, float) for k, a in prof.items()})
    from scipy.interpolate import BarycentricInterpolator

    xi = _gll_xi(v.order)
    out: dict = {}
    for name, zz in zq.items():
        m = v.order + 1
        e = next((e for e in range(v.elements) if z[e * m] - 1e-9 <= zz <= z[(e + 1) * m - 1] + 1e-9), None)
        if e is None:
            raise ValueError(f"station z {zz:.3f} outside the profile")
        z0, z1 = z[e * m], z[(e + 1) * m - 1]
        x = 2.0 * (zz - z0) / (z1 - z0) - 1.0
        out[name] = {k: float(BarycentricInterpolator(xi, np.asarray(a, float)[e * m:(e + 1) * m])(x)) for k, a in prof.items()}
    return out


# ------------------------------------------------------------------------------------------------------------
# the pre-set reading (README 3.1) and the gate against T68's stored V0
# ------------------------------------------------------------------------------------------------------------
def preset_reading(base: dict, var: dict) -> dict:
    """README 3.1: F1 / E1 change in % of the baseline against 0.5 %; W3 change in deg against 0.05 (within) and 0.15 (> 0.15: the reference is discretisation-limited); W1 / W2 changes reported without a line."""
    out = {}
    for k in ("F1", "E1"):
        d = 100.0 * (var[k] - base[k]) / abs(base[k])
        out[f"d{k}_pct"] = d
        out[k] = "within" if abs(d) <= F1E1_LINE_PCT + EDGE_TOL else "outside"
    for k in ("W1", "W2", "W3"):
        out[f"d{k}_deg"] = var[k] - base[k]
    a = abs(out["dW3_deg"])
    out["W3"] = "within" if a <= W3_LINE_DEG + EDGE_TOL else ("discretisation-limited" if a > W3_LIMITED_DEG + EDGE_TOL else "outside the 0.05 deg line, not discretisation-limited")
    return out


def reference_sentence(rows: dict, refinements=REFINEMENTS) -> dict:
    """The pre-set sentence "W3 > 0.15 deg: the 0.95 R reference is discretisation-limited" over the whole variant list as written, and which variants carry it (V0 is the reference of the change)."""
    by = [k for k, r in rows.items() if k != "V0" and r["W3"] == "discretisation-limited"]
    return {"limited": bool(by), "limited_by": by, "limited_by_refinements": [k for k in by if k in refinements]}


def baseline_gate(profile_new: dict, profile_stored: dict, z_new, z_stored) -> dict:
    """G-D2 on a whole profile: for rdzr / flap / edge / axial, ``max |new - stored| / max |stored|`` against T68's G-A2 limit, and the node heights to 1e-9 m."""
    worst = 0.0
    for k in GATE_KEYS:
        a, b = np.asarray(profile_new[k], float), np.asarray(profile_stored[k], float)
        if a.shape != b.shape:
            return {"max_rel": float("inf"), "limit": GATE_D2_REL, "z_max_abs": float("inf"), "pass": False, "reason": f"{k}: {a.shape} nodes against {b.shape}"}
        worst = max(worst, float(np.max(np.abs(a - b)) / max(float(np.max(np.abs(b))), 1e-300)))
    za, zb = np.asarray(z_new, float), np.asarray(z_stored, float)
    zd = float(np.max(np.abs(za - zb))) if za.shape == zb.shape else float("inf")
    return {"max_rel": worst, "limit": GATE_D2_REL, "z_max_abs": zd, "pass": bool(worst <= GATE_D2_REL and zd <= GATE_D2_Z_ABS)}


def dt_check(doc: dict) -> dict:
    """README 3.2 on the stored OpenFAST runs: per quantity the four values (DT 0.01 .. 0.00125), the observed order of the two triples, q0 recomputed with ``l5tw_t44_steady_twin.richardson`` (it must reproduce the stored
    ``richardson.q0_last``), q0 of the previous triple, the first-order value, the remaining shift, and the spread of the three extrapolations read against the 0.5 % / 0.05 deg lines."""
    import l5tw_t44_steady_twin as T44

    rows = {}
    for name, key in DT_ROWS.items():
        e = doc["table"][key]
        vals = [float(x) for x in e["values"]]
        rp = T44.richardson_pairs(vals)
        stored = e.get("richardson", {}).get("q0_last")
        spread = max(abs(rp["q0_last"] - rp["q0_prev"]), abs(rp["q0_last"] - rp["first_order"]))
        pct = 100.0 * spread / abs(rp["q0_last"])
        within = (pct <= F1E1_LINE_PCT + EDGE_TOL) if name in ("F1", "E1") else (spread <= W3_LINE_DEG + EDGE_TOL)
        rows[name] = {"row": key, "values": vals, "dts": list(doc["dts"]), "order_prev": rp["order_prev"], "order_last": rp["order_last"], "q0_last": rp["q0_last"], "q0_prev": rp["q0_prev"],
                      "first_order": rp["first_order"], "remaining_shift": rp["q0_last"] - vals[-1], "spread": spread, "spread_pct": pct, "stored_q0_last": stored,
                      "reproduces_stored": None if stored is None else bool(abs(stored - rp["q0_last"]) <= 1e-9),
                      "line": "within" if within else "outside", "line_kind": "0.5 % of the value" if name in ("F1", "E1") else "0.05 deg (read as for W3; W1 / W2 have no pre-set line)"}
    return {"rows": rows}


# ------------------------------------------------------------------------------------------------------------
# running BeamDyn (a job)
# ------------------------------------------------------------------------------------------------------------
def _summary_of(case: Path) -> dict:
    out = {}
    for ln in (case / "bd_driver.BD.sum.yaml").read_text().splitlines():
        m = re.match(r"^(Number_of_elements|Number_of_nodes|FE_mesh_refinement_factor|Quadrature_method):\s+(\S+)", ln)
        if m:
            out[m.group(1)] = int(m.group(2)) if m.group(2).isdigit() else m.group(2)
        m = re.match(r"^Init_QP_E1: # (\d+) x 6", ln)
        if m:
            out["n_qp_per_element"] = int(m.group(1))
    return out


def run_state(v: Variant, work: Path, rows, name: str | None = None) -> dict:
    """One BeamDyn run of the T68 chain (``l5tw_t53_bd.bd_run_full``: SONATA blade spliced into the converted deck, root coned up, 7.56 rpm, first row = QuasiStaticInit) with the primary file of ``v``; ``rows`` None = no load.
    ``bd_run_full`` itself reads ``len(deck.eta)`` = 51 nodes (one element, refine 2), so the node count, the heights and the summary are taken from the run here; for ``V0`` the result is the same state (gate G-D2)."""
    import diagnose_radii_beamdyn as dmr
    import l5_oneway_bd_parity as bp
    import l5tw_t2_run as T2
    import l5tw_t53_bd as B
    import l7c_cone_beamdyn as L7C
    import twist_p1 as tp

    work = Path(work)
    name = name or f"{v.id}_{'load' if rows is not None else 'base'}"

    class _VariantDeck(T2._SonataDeck):
        def write_deck(self, deck, work_):
            kp = super().write_deck(deck, work_)
            f = Path(work_) / "bd_primary.dat"
            f.write_text(apply_discretisation(f.read_text(), v))
            return kp

    L7C.CFG["up"] = B.UP
    old = tp.write_driver
    tp.write_driver = L7C._coned_write_driver
    try:
        tp.HUB_RADIUS = B.HUB
        ctx = {"work": work, "deck_dir": bp.DECK_DIR, "beamdyn": bp.BEAMDYN, "dmr": _VariantDeck(dmr, B.SONATA.read_text()), "hashes": {}}
        case = work / name
        kp_deck = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
        ctx_nodes = snapping_onto(load_node_eta(v, kp_deck)) if v.quadrature == "gauss" else contextlib.nullcontext()
        with ctx_nodes:
            _deck, names, data = tp.run_case(ctx, name, dynamic=True, omega=B.OMEGA, rows=rows, dt=v.dt)
    finally:
        tp.write_driver = old
    n = sum(1 for h in names if re.fullmatch(r"N\d+_TDxr", h))
    td, rd = tp.node_fields(names, tp.pick_row(data, True), n)
    kp = tp.read_keypoints((case / "bd_primary.dat").read_text())[:, :3]
    st, _K, _M = tp.parse_blade(case / "IEA-15-240-RWT_BeamDyn_blade.dat")
    z = output_node_z(v, kp, st)
    return {"n_nodes": n, "z": z, "td": td, "rd": rd, "summary": _summary_of(case), "case": str(case), "n_stations": len(st), "kp": kp, "table_rows": _driver_rows(case)}


def _driver_rows(case: Path) -> np.ndarray:
    import l7c_cone_beamdyn as L7C

    lines = (case / "bd_driver.inp").read_text().splitlines()
    _n, a, b = L7C._driver_table(lines)
    return np.array([[float(x) for x in ln.split()] for ln in lines[a:b]]).reshape(-1, 7)


def variant_record(v: Variant, work: Path, rows) -> dict:
    """Base state, nonlinear (s = 1) and linear (s = 0.01) totals ``base + (loaded - base)/s`` of one variant, the station values, the tip values and the instrument checks (G-D3)."""
    import l5tw_t53_bd as B
    import l5tw_t53_core as C

    def prof(run):
        return {"flap": run["td"][:, 0], "edge": run["td"][:, 1], "rdzr": C.rdzr_deg(run["rd"]), "axial": run["td"][:, 2]}

    base = run_state(v, work, None)
    states = {"nl": (1.0, run_state(v, work, rows, f"{v.id}_nl")), "lin": (LIN_SCALE, run_state(v, work, B.scaled(rows, LIN_SCALE), f"{v.id}_lin"))}
    rec = {"variant": v.id, "quadrature": v.quadrature, "order": v.order, "refine": v.refine, "elements": v.elements, "n_nodes": base["n_nodes"], "summary": base["summary"],
           "expected_nodes": expected_node_count(v, base["n_stations"]), "z": base["z"].tolist(), "states": {}}
    base_p = prof(base)
    for kind, (s, run) in states.items():
        if run["n_nodes"] != base["n_nodes"] or not np.array_equal(run["z"], base["z"]):
            raise RuntimeError(f"{v.id}: node set differs between the base and the {kind} run")
        tot = B.total(base_p, prof(run), s)
        stn = station_values(v, base["z"], tot, base["kp"])
        rec["states"][kind] = {"profile": {k: np.asarray(a).tolist() for k, a in tot.items()}, "stations": stn, "F1": float(tot["flap"][-1]), "E1": float(tot["edge"][-1]),
                               "W1": stn["0.6"]["rdzr"], "W2": stn["0.8"]["rdzr"], "W3": stn["0.95"]["rdzr"]}
    # G-D3 on the nonlinear case: the rows the driver was handed against the unsnapped stored loads
    ref = rows_resultant(rows, base["kp"])
    unique_ok = v.quadrature == "trapezoidal" or base["summary"].get("Number_of_nodes") == v.order * v.elements + 1
    rec["gate_D3"] = {"node_count_ok": bool(rec["n_nodes"] == rec["expected_nodes"] and base["summary"].get("Number_of_elements") == v.elements and unique_ok),
                      "load_identity": load_identity_vs(ref, rows_resultant(states["nl"][1]["table_rows"], base["kp"])), "rows_handed": int(len(states["nl"][1]["table_rows"]))}
    rec["gate_D3"]["pass"] = bool(rec["gate_D3"]["node_count_ok"] and rec["gate_D3"]["load_identity"]["pass"])
    if v.quadrature == "trapezoidal":  # the node-height convention floor (README 2.5): the source's z = L eta against the chain's arc-fraction heights
        z_exact = float(base["kp"][-1, 2]) * trap_eta(_stations_of(states["nl"][1]["case"]), v.refine)
        rec["z_exact"] = z_exact.tolist()
        rec["z_convention_max_m"] = float(np.max(np.abs(z_exact - base["z"])))
        tot = B.total(base_p, prof(states["nl"][1]), 1.0)
        rec["convention_floor_nl"] = _exact_height_reads(z_exact, tot)
    return rec


def _stations_of(case: str) -> np.ndarray:
    import twist_p1 as tp

    return tp.parse_blade(Path(case) / "IEA-15-240-RWT_BeamDyn_blade.dat")[0]


def _exact_height_reads(z_exact, prof: dict) -> dict:
    """W1-W3 of the nonlinear profile read at the source's node heights (z = L eta) instead of the chain's: the size of the convention (README 2.5)."""
    import l5tw_t53_bd as B

    st = B.stations(np.asarray(z_exact, float), {k: np.asarray(a, float) for k, a in prof.items()})
    return {"W1": st["0.6"]["rdzr"], "W2": st["0.8"]["rdzr"], "W3": st["0.95"]["rdzr"]}


def g_d1(chain_primary: str, q0_primary: str) -> dict:
    """G-D1: the discretisation lines and the key points of the chain's V0 primary file equal q0's ``BeamDyn.dat``."""
    a, b = discretisation_of(chain_primary), discretisation_of(q0_primary)
    keys = ("order_elem", "quadrature", "refine", "member_total", "kp_total", "kp_member", "keypoints", "rhoinf", "quasi_static_init")
    diff = {k: [a[k], b[k]] for k in keys if a[k] != b[k] and k != "keypoints"}
    if a["keypoints"] != b["keypoints"]:
        diff["keypoints"] = "differ"
    return {"pass": not diff, "differences": diff, "order_elem": a["order_elem"], "quadrature": a["quadrature"], "refine": a["refine"], "member_total": a["member_total"], "kp_total": a["kp_total"]}


def cmd_run(a) -> int:
    import l5tw_t53_bd as B

    B.MEANS[FIELD] = T68.FIELD_T64
    h = B.harness()
    rows = B.load_rows(h, FIELD)
    a.work.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    doc: dict = {"config": {"field": str(T68.FIELD_T64), "deck_dir": str(h["bp"].DECK_DIR), "beamdyn": h["bp"].BEAMDYN, "sonata": str(B.SONATA), "up_deg": B.UP, "omega_rad_s": B.OMEGA, "lin_scale": LIN_SCALE,
                           "n_rows": int(len(rows)), "q0_deck": str(Q0_DECK), "variants": [v.id for v in VARIANTS if not a.variants or v.id in a.variants]}, "variants": {}, "gates": {}}

    def save():
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(doc, indent=1, default=float) + "\n")

    stored = json.load(open(BD_T64))
    todo = [v for v in VARIANTS if not a.variants or v.id in a.variants]
    for v in todo:
        try:
            rec = variant_record(v, a.work, rows)
        except Exception as e:  # a failed variant is reported as failed and not retried (README 3.1)
            doc["variants"][v.id] = {"variant": v.id, "failed": f"{type(e).__name__}: {e}"}
            print(f"[{time.time() - t0:6.0f}s] {v.id}: FAILED {type(e).__name__}: {str(e)[:300]}", flush=True)
            save()
            continue
        doc["variants"][v.id] = rec
        print(f"[{time.time() - t0:6.0f}s] {v.id}: F1 {rec['states']['nl']['F1']:+.5f} E1 {rec['states']['nl']['E1']:+.5f} W3 {rec['states']['nl']['W3']:+.5f} nodes {rec['n_nodes']} G-D3 {rec['gate_D3']['pass']}", flush=True)
        if v.id == "V0":
            gd1 = g_d1((a.work / "V0_nl" / "bd_primary.dat").read_text(), Q0_DECK.read_text())
            gd2 = {}
            for kind in ("nl", "lin"):
                s = stored["cases"][f"{FIELD}_all_{kind}"]
                st = rec["states"][kind]
                gd2[kind] = {"profile": baseline_gate(st["profile"], s["profile"], rec["z"], stored["z"]),
                             "stations": T68.station_gate({k: {q: st["stations"][k][q] for q in GATE_KEYS} for k in STATION_KEYS}, s["stations"], GATE_KEYS, GATE_D2_REL)}
            gd2["pass"] = bool(all(gd2[k]["profile"]["pass"] and gd2[k]["stations"]["pass"] for k in ("nl", "lin")))
            doc["gates"] = {"G-D1": gd1, "G-D2": gd2}
            print("G-D1", gd1["pass"], "G-D2", gd2["pass"], {k: (gd2[k]["profile"]["max_rel"], gd2[k]["stations"]["max_rel"]) for k in ("nl", "lin")}, flush=True)
            save()
            if not (gd1["pass"] and gd2["pass"]):
                print("gate failed: the other variants are NOT run (README 4)", flush=True)
                return 3
        save()
    doc["elapsed_s"] = time.time() - t0
    save()
    return 0


# ------------------------------------------------------------------------------------------------------------
# the one table and the DT check (login node, stored data)
# ------------------------------------------------------------------------------------------------------------
def build_table(doc: dict) -> dict:
    ok = {k: v for k, v in doc["variants"].items() if "failed" not in v}
    gate_ok = bool(doc.get("gates", {}).get("G-D1", {}).get("pass") and doc.get("gates", {}).get("G-D2", {}).get("pass"))
    rows, lin = {}, {}
    base = {q: ok["V0"]["states"]["nl"][q] for q in ("F1", "E1", "W1", "W2", "W3")}
    base_lin = {q: ok["V0"]["states"]["lin"][q] for q in ("F1", "E1", "W1", "W2", "W3")}
    for k, v in ok.items():
        row = {"variant": k, "quadrature": v["quadrature"], "order": v["order"], "refine": v["refine"], "elements": v["elements"], "n_nodes": v["n_nodes"], "gate_D3": v["gate_D3"]["pass"],
               "val": {q: v["states"]["nl"][q] for q in ("F1", "E1", "W1", "W2", "W3")}}
        if v["gate_D3"]["pass"]:
            row.update(preset_reading(base, {q: v["states"]["nl"][q] for q in ("F1", "E1", "W1", "W2", "W3")}))
            lin[k] = preset_reading(base_lin, {q: v["states"]["lin"][q] for q in ("F1", "E1", "W1", "W2", "W3")})
            row["lin_dF1_pct"], row["lin_dE1_pct"], row["lin_dW3_deg"] = lin[k]["dF1_pct"], lin[k]["dE1_pct"], lin[k]["dW3_deg"]
        rows[k] = row
    read = {k: r for k, r in rows.items() if r["gate_D3"]}
    out = {"gate_baseline": gate_ok, "rows": rows, "failed": {k: v["failed"] for k, v in doc["variants"].items() if "failed" in v}, "sentence": reference_sentence(read) if gate_ok else None}
    if "V0" in ok and "convention_floor_nl" in ok["V0"]:
        out["convention_floor_V0"] = {"z_max_m": ok["V0"]["z_convention_max_m"], "W_exact_height": ok["V0"]["convention_floor_nl"], "W_chain": {q: base[q] for q in ("W1", "W2", "W3")}}
    return out


def render_table(t: dict) -> str:
    L = ["# L5 T82: one table, BeamDyn nonlinear (s = 1) under the stored loads (field t64, run 11790528, N20); change = variant - V0 (q0's discretisation)\n",
         f"Baseline gates G-D1 / G-D2: {'PASS' if t['gate_baseline'] else 'FAIL (nothing below is read)'}.\n",
         "| id | rule | order | refine | el | nodes | F1 [m] | dF1 [%] | E1 [m] | dE1 [%] | W1 [deg] | dW1 | W2 [deg] | dW2 | W3 [deg] | dW3 | F1 line | E1 line | W3 reading | lin dF1 [%] | lin dE1 [%] | lin dW3 |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for k, r in t["rows"].items():
        head = f"| {k} | {r['quadrature']} | {r['order']} | {r['refine'] if r['refine'] is not None else '-'} | {r['elements']} | {r['n_nodes']} |"
        if "dF1_pct" not in r:
            L.append(f"{head} not read: G-D3 failed |" + " |" * 16)
            continue
        v = r["val"]
        L.append(f"{head} {v['F1']:+.5f} | {r['dF1_pct']:+.3f} | {v['E1']:+.5f} | {r['dE1_pct']:+.3f} | {v['W1']:+.5f} | {r['dW1_deg']:+.4f} | {v['W2']:+.5f} | {r['dW2_deg']:+.4f} | {v['W3']:+.5f} | {r['dW3_deg']:+.4f} | "
                 f"{r['F1']} | {r['E1']} | {r['W3']} | {r['lin_dF1_pct']:+.3f} | {r['lin_dE1_pct']:+.3f} | {r['lin_dW3_deg']:+.4f} |")
    for k, msg in t["failed"].items():
        L.append(f"\nFAILED variant {k}: {msg}")
    if t.get("sentence"):
        s = t["sentence"]
        L += ["", f"Pre-set sentence (W3 > 0.15 deg => the 0.95 R reference is discretisation-limited), whole list: **{'TRUE' if s['limited'] else 'FALSE'}**; carried by {s['limited_by'] or 'no variant'}; of which refinements of q0: {s['limited_by_refinements'] or 'none'}."]
    if t.get("convention_floor_V0"):
        c = t["convention_floor_V0"]
        L += ["", f"Node-height convention floor (V0): the chain's arc-fraction heights differ from the source's z = L eta by at most {c['z_max_m']:.4f} m; W1 / W2 / W3 read at the source's heights: "
              + ", ".join(f"{q} {c['W_exact_height'][q]:+.5f} (chain {c['W_chain'][q]:+.5f})" for q in ("W1", "W2", "W3")) + "."]
    return "\n".join(L) + "\n"


def render_dt(t: dict) -> str:
    L = ["# L5 T82: the DT -> 0 order check on the stored OpenFAST runs behind q0 (SONATA BeamDyn, flexible; DT 0.01 / 0.005 / 0.0025 / 0.00125; `dt_refs5.json`)\n",
         "| row | v(0.01) | v(0.005) | v(0.0025) | v(0.00125) | order prev | order last | q0 recomputed | q0 stored | reproduces | q0 prev | first order | q0 - v(0.00125) | spread | spread [%] | line |", "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for k, r in t["rows"].items():
        v = r["values"]
        L.append(f"| {k} ({r['row']}) | {v[0]:+.6f} | {v[1]:+.6f} | {v[2]:+.6f} | {v[3]:+.6f} | {r['order_prev']:.3f} | {r['order_last']:.3f} | {r['q0_last']:+.6f} | {r['stored_q0_last']:+.6f} | {r['reproduces_stored']} | {r['q0_prev']:+.6f} | "
                 f"{r['first_order']:+.6f} | {r['remaining_shift']:+.6f} | {r['spread']:.6f} | {r['spread_pct']:.4f} | {r['line']} ({r['line_kind']}) |")
    return "\n".join(L) + "\n"


def cmd_table(a) -> int:
    doc = json.load(open(a.bd))
    t = build_table(doc)
    (a.out / "table.json").write_text(json.dumps(t, indent=1, default=float) + "\n")
    (a.out / "table.md").write_text(render_table(t))
    print(render_table(t))
    return 0


def cmd_dt(a) -> int:
    t = dt_check(json.load(open(DT_REFS)))
    (a.out / "dt_check.json").write_text(json.dumps(t, indent=1, default=float) + "\n")
    (a.out / "dt_check.md").write_text(render_dt(t))
    print(render_dt(t))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="BeamDyn variants under the t64 loads (a job)")
    r.add_argument("--work", type=Path, required=True)
    r.add_argument("--out", type=Path, required=True)
    r.add_argument("--variants", nargs="*", choices=[v.id for v in VARIANTS])
    t = sub.add_parser("table", help="the one table from bd_variants.json (login node)")
    t.add_argument("--bd", type=Path, required=True)
    t.add_argument("--out", type=Path, required=True)
    d = sub.add_parser("dt", help="the DT -> 0 order check from dt_refs5.json (login node)")
    d.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    return {"run": cmd_run, "table": cmd_table, "dt": cmd_dt}[a.cmd](a)


if __name__ == "__main__":
    raise SystemExit(main())
