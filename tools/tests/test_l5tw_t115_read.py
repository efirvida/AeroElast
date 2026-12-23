"""L5 two-way T115: the gates of ``tools/l5tw_t115_read.py`` (pre-set ``logs/l5_twoway/t115/README.md``, sha256 in ``preset_sha256.txt``).

Synthetic data whose outcome is known: the A_K error implied by the finer-level prism edge (G-sc-A: the replacement effects of the finer prism's c_sc, h_sc and GJ station by station, against 0.012 deg), the
normwise backward error gate (G-store-BE), the conservation of a mapped load (G-conserve) and the path rule of the status labels.
"""

from __future__ import annotations

import hashlib
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t112 as T112  # noqa: E402
import l5tw_t115_read as R  # noqa: E402

ST = [0.25, 0.40, 0.60]  # a station list of the synthetic case: the 0.6 R integral (eta 0.5864) ends inside [0.40, 0.60]


def straight_case(c=-0.1, h=0.0, gj=1.0e8):
    """A straight untwisted blade, a constant prism, a distributed load (F_x 30 N, F_y 100 N per node) 0.3 m toward the TE of the axis and a shell twist equal to the prismatic one (A_K ~ 0)."""
    z = np.linspace(0.5, 116.5, 233)
    X = np.column_stack([np.full_like(z, -0.3), np.zeros_like(z), z])
    F = np.column_stack([np.full_like(z, 30.0), np.full_like(z, 100.0), np.zeros_like(z)])
    axis = T112.Axis(ref_xy=lambda eta: np.zeros(2), twist_deg=lambda eta: 0.0, slope_xy=lambda eta: np.zeros(2))
    ref_r = np.linspace(T112.HUB, 120.97, 53)
    theta = np.zeros_like(ref_r)
    prisms = {e: {"c_sc": c, "h_sc": h, "GJ": gj, "rings": 200} for e in ST}
    return X, F, axis, ref_r, theta, prisms


def with_station(prisms, eta, **kw):
    out = {e: dict(v) for e, v in prisms.items()}
    out[eta].update(kw)
    return out


# ---------------------------------------------------------------------------------------------------------------- G-sc-A: the A_K error implied by the finer-level edge
def test_the_error_of_an_unchanged_prism_set_is_zero():
    X, F, axis, ref_r, theta, p = straight_case()
    out = R.a_k_error_from_finer_prisms(0.6, ref_r, theta, X, F, p, {e: dict(v) for e, v in p.items()}, axis, ST)
    assert out["total_deg"] == 0.0 and out["delta_A_deg"] == 0.0 and out["pass"]


def test_a_c_sc_edge_at_one_station_gives_the_sensitivity_times_the_edge():
    """A_K is linear in c_sc: |dA/dc_k| of the station with the hat weight w_k is deg(|F_y| / GJ integral w_k dz) per metre (``T_ext`` of a distributed F_y: the arm is x - x_sc, x_sc = -c for the mesher's axes), here
    evaluated independently by quadrature over the integral's own grid; the edge 0.5 mm at eta 0.40."""
    X, F, axis, ref_r, theta, p = straight_case()
    eps = 5.0e-4
    fine = with_station(p, 0.40, c_sc=p[0.40]["c_sc"] + eps)
    out = R.a_k_error_from_finer_prisms(0.6, ref_r, theta, X, F, p, fine, axis, ST)
    z = np.unique(np.append(np.arange(T112.z_of_eta(0.25), T112.z_of_frac(0.6), 0.1), T112.z_of_frac(0.6)))
    w = np.interp(z / T112.L_BLADE, ST, [0.0, 1.0, 0.0])
    zs = np.linspace(0.5, 116.5, 233)
    vy = np.array([np.sum(F[zs > zc, 1]) for zc in z])  # the outboard shear force at each cut
    expect = np.degrees(np.trapezoid(vy * w / 1.0e8, z)) * eps
    assert out["total_deg"] == pytest.approx(abs(expect), rel=2e-3)
    assert out["per_station"]["0.4"]["c_sc"] == pytest.approx(abs(expect), rel=2e-3) and out["per_station"]["0.4"]["h_sc"] == 0.0 and out["per_station"]["0.4"]["GJ"] == 0.0
    assert out["delta_A_deg"] == pytest.approx(-expect if abs(out["delta_A_deg"] + expect) < abs(out["delta_A_deg"] - expect) else expect, rel=2e-3)


def test_the_bound_adds_the_absolute_values_of_the_station_terms_and_the_signed_change_can_be_smaller():
    """Two stations with opposite c_sc edges: the signed change A(fine) - A(coarse) can cancel, the gate quantity (the sum of the absolute station terms) does not."""
    X, F, axis, ref_r, theta, p = straight_case()
    fine = with_station(with_station(p, 0.25, c_sc=p[0.25]["c_sc"] + 1.0e-3), 0.40, c_sc=p[0.40]["c_sc"] - 1.0e-3)
    out = R.a_k_error_from_finer_prisms(0.6, ref_r, theta, X, F, p, fine, axis, ST)
    a, b = out["per_station"]["0.25"]["c_sc"], out["per_station"]["0.4"]["c_sc"]
    assert out["total_deg"] == pytest.approx(a + b, rel=1e-12) and a > 0.0 and b > 0.0
    assert abs(out["delta_A_deg"]) < 0.5 * out["total_deg"]


def test_h_sc_and_gj_edges_enter_the_bound():
    """h_sc enters through F_x (T_z = (x - x_sc) F_y - (y - y_sc) F_x, y_sc = h): |dA/dh_k| = deg(|F_x outboard| / GJ integral w_k dz), by quadrature; GJ through 1 / GJ of the prismatic integral."""
    X, F, axis, ref_r, theta, p = straight_case(h=0.02)
    eps = 1.0e-3
    out_h = R.a_k_error_from_finer_prisms(0.6, ref_r, theta, X, F, p, with_station(p, 0.40, h_sc=0.02 + eps), axis, ST)
    z = np.unique(np.append(np.arange(T112.z_of_eta(0.25), T112.z_of_frac(0.6), 0.1), T112.z_of_frac(0.6)))
    w = np.interp(z / T112.L_BLADE, ST, [0.0, 1.0, 0.0])
    zs = np.linspace(0.5, 116.5, 233)
    vx = np.array([np.sum(F[zs > zc, 0]) for zc in z])
    assert out_h["per_station"]["0.4"]["h_sc"] == pytest.approx(np.degrees(np.trapezoid(vx * w / 1.0e8, z)) * eps, rel=2e-3)
    assert out_h["per_station"]["0.4"]["c_sc"] == 0.0 and out_h["total_deg"] == pytest.approx(out_h["per_station"]["0.4"]["h_sc"], rel=1e-12)
    out_g = R.a_k_error_from_finer_prisms(0.6, ref_r, theta, X, F, p, with_station(p, 0.40, GJ=1.0e8 * 1.01), axis, ST)
    sc = np.tile([0.1, 0.02], (len(z), 1))  # the constant prism: x_sc = -c, y_sc = h
    t_ext = T112.ext_torque(X, F, z, sc, slope_xy=np.zeros((len(z), 2)))
    gj_new = np.exp(np.interp(z / T112.L_BLADE, ST, np.log([1.0e8, 1.01e8, 1.0e8])))
    expect = abs(T112.integrate_twist_deg(z, t_ext, gj_new, z[0], z[-1]) - T112.integrate_twist_deg(z, t_ext, np.full_like(z, 1.0e8), z[0], z[-1]))
    assert out_g["per_station"]["0.4"]["GJ"] == pytest.approx(expect, rel=1e-6) and expect > 0.0
    assert out_g["total_deg"] == pytest.approx(out_g["per_station"]["0.4"]["GJ"], rel=1e-12)


def test_the_gate_is_inclusive_at_the_tolerance_and_fails_just_above_and_the_tolerance_is_0p012():
    assert R.GSC_A_TOL == 0.012
    X, F, axis, ref_r, theta, p = straight_case()
    unit = R.a_k_error_from_finer_prisms(0.6, ref_r, theta, X, F, p, with_station(p, 0.40, c_sc=p[0.40]["c_sc"] + 1.0e-3), axis, ST)["total_deg"]
    e_ok, e_bad = 1.0e-3 * 0.012 / unit, 1.0e-3 * 0.0121 / unit
    assert R.a_k_error_from_finer_prisms(0.6, ref_r, theta, X, F, p, with_station(p, 0.40, c_sc=p[0.40]["c_sc"] + e_ok), axis, ST)["pass"]
    assert not R.a_k_error_from_finer_prisms(0.6, ref_r, theta, X, F, p, with_station(p, 0.40, c_sc=p[0.40]["c_sc"] + e_bad), axis, ST)["pass"]


def test_a_missing_finer_prism_or_unequal_spacing_or_nan_fails_instead_of_passing():
    X, F, axis, ref_r, theta, p = straight_case()
    fine = {e: dict(v) for e, v in p.items()}
    del fine[0.40]
    out = R.a_k_error_from_finer_prisms(0.6, ref_r, theta, X, F, p, fine, axis, ST)
    assert not out["pass"] and out["not_evaluable"] == [0.40]
    unequal = with_station(p, 0.60, rings=300)  # 200 against 300 rings: not an equal-spacing pair (5 % rule)
    out = R.a_k_error_from_finer_prisms(0.6, ref_r, theta, X, F, p, unequal, axis, ST)
    assert not out["pass"] and 0.60 in out["not_evaluable"]
    out = R.a_k_error_from_finer_prisms(0.6, ref_r, theta, X, F, p, with_station(p, 0.25, c_sc=float("nan")), axis, ST)
    assert not out["pass"]


def test_only_the_stations_of_the_radius_integral_enter():
    X, F, axis, ref_r, theta, p = straight_case()
    pp = {e: dict(v) for e, v in p.items()}
    pp[0.80] = dict(p[0.60])
    far = {e: dict(v) for e, v in pp.items()}
    far[0.80]["c_sc"] += 0.1  # beyond 0.6 R (the last station of its list is 0.60)
    out = R.a_k_error_from_finer_prisms(0.6, ref_r, theta, X, F, pp, far, axis, [*ST, 0.80])
    assert out["total_deg"] == 0.0 and out["pass"] and out["stations"] == pytest.approx(ST)


def test_edges_pair_each_production_prism_with_its_finer_level():
    p = {0.25: {"F20": {"c_sc": -0.1, "rings": 229}, "F30w": {"c_sc": -0.104, "rings": 229}, "F30": {"c_sc": -0.2, "rings": 308}, "F40x": {"c_sc": -0.201, "rings": 308}},
         0.38: {"F20": {"c_sc": -0.1, "rings": 265}, "F30w": {"c_sc": -0.2, "rings": 200}, "F30m": {"c_sc": -0.101, "rings": 265}, "F30": {"c_sc": -0.2, "rings": 294}, "F40x": {"c_sc": -0.2, "rings": 294}}}
    c20, f20 = R.finer_level_pair(20, p)
    assert c20[0.25]["c_sc"] == -0.1 and f20[0.25]["c_sc"] == -0.104  # N20: the c / 20 prism of N30 (F30w) is the finer level
    assert f20[0.38]["c_sc"] == -0.101  # at 0.38 the partner of F20 is F30m
    c30, f30 = R.finer_level_pair(30, p)
    assert c30[0.25]["c_sc"] == -0.2 and f30[0.25]["c_sc"] == -0.201  # N30: the N40 prism at the spanwise size c / 30 (F40x)
    assert f30[0.38]["rings"] == 294


# ---------------------------------------------------------------------------------------------------------------- G-store-BE and the integrity of the stored field
def stored_pair(eta=1.0e-15, work=None):
    u = np.zeros((4, 6))
    u[:, 0] = [0.0, 0.1, 0.2, 0.3]
    F = np.zeros((4, 3))
    F[:, 0] = [0.0, 10.0, 20.0, 30.0]
    w = 0.5 * float(np.sum(F * u[:, :3])) if work is None else work
    js = {"config": {"backward_error": {"norm": "inf", "k_norm": 1.0e9, "eta": eta}, "fields_sha256": None}, "work_J": w}
    return js, {"u": u, "F": F}


def test_store_be_gate_is_inclusive_at_1e_minus_12_and_fails_above_or_without_the_measure(tmp_path):
    f = tmp_path / "f.npz"
    f.write_bytes(b"field")
    sha = hashlib.sha256(b"field").hexdigest()
    js, ar = stored_pair(eta=1.0e-12)
    js["config"]["fields_sha256"] = sha
    assert R.store_be_gate(js, ar, f)["pass"]
    js["config"]["backward_error"]["eta"] = 1.0001e-12
    assert not R.store_be_gate(js, ar, f)["pass"]
    js["config"]["backward_error"] = None  # T113's rerun-less json: no ||K|| was measured
    g = R.store_be_gate(js, ar, f)
    assert not g["pass"] and g["eta"] is None


def test_store_be_gate_keeps_the_integrity_checks_work_and_sha256(tmp_path):
    f = tmp_path / "f.npz"
    f.write_bytes(b"field")
    js, ar = stored_pair()
    js["config"]["fields_sha256"] = hashlib.sha256(b"field").hexdigest()
    assert R.store_be_gate(js, ar, f)["pass"]
    js2, ar2 = stored_pair(work=1.001 * 0.5 * float(np.sum(ar["F"] * ar["u"][:, :3])))
    js2["config"]["fields_sha256"] = hashlib.sha256(b"field").hexdigest()
    assert not R.store_be_gate(js2, ar2, f)["pass"]  # the json's work is not the arrays'
    js["config"]["fields_sha256"] = "0" * 64
    assert not R.store_be_gate(js, ar, f)["pass"]  # the stored field is not the file the json hashed


# ---------------------------------------------------------------------------------------------------------------- G-conserve: the mapped load keeps the resultants
def test_conservation_compares_the_force_and_the_moment_resultants_about_the_hub():
    rng = np.random.default_rng(1)
    Xa = rng.uniform(-1, 1, size=(50, 3)) + np.array([0.0, 0.0, 60.0])
    Fa = rng.normal(size=(50, 3)) * 10.0
    assert R.conservation(Xa, Fa, Xa, Fa)["pass"]
    c = R.conservation(Xa, Fa, Xa, Fa * (1.0 + 1.0e-6))
    assert not c["pass"] and c["force_rel"] == pytest.approx(1.0e-6, rel=1e-3)
    Fb = Fa.copy()
    Fb[0] += np.array([0.0, 1.0e-3, 0.0])
    Fb[1] -= np.array([0.0, 1.0e-3, 0.0])  # the force resultant is kept; the moment about the hub moves by 1e-3 N x |dz between the nodes|
    c = R.conservation(Xa, Fa, Xa, Fb)
    assert c["force_rel"] < 1e-12 and c["moment_rel"] > 0.0
    Fc = Fa.copy()
    Fc[0] += np.array([0.0, 50.0, 0.0])
    Fc[1] -= np.array([0.0, 50.0, 0.0])
    assert not R.conservation(Xa, Fa, Xa, Fc)["pass"]  # 50 N over a metre of lever against about 10 N m x 50 nodes of moment: far beyond 1e-4


def test_conservation_thresholds_are_the_preset_ones():
    assert R.CONSERVE_FORCE == 1.0e-9 and R.CONSERVE_MOMENT == 1.0e-4


# ---------------------------------------------------------------------------------------------------------------- the path rule
def test_status_is_withheld_with_the_first_failed_gate_of_the_path():
    assert R.status_label({"G-ctl": True, "G-sc-A": True, "G-mesh": True}) == "RESULT"
    assert R.status_label({"G-ctl": True, "G-sc-A": False, "G-mesh": False}) == "WITHHELD (G-sc-A)"


def test_the_fine_pair_gate_is_the_mesh_gate_of_the_preset_for_the_n30_number_at_0p95_r_only():
    """0.95 R: the N30 number is judged on the finer pair (N30s / N40s under the common load), the N20 number on N20 / N30 as in T113; 0.5 / 0.6 / 0.8 R: N20 / N30 for both."""
    assert R.mesh_pair_for("N30_t14", 0.95) == ("N30s", "N40s")
    assert R.mesh_pair_for("N20_t14", 0.95) == ("N20_t14", "N30_t14") and R.mesh_pair_for("N20_run", 0.95) == ("N20_t14", "N30_t14")
    for f in (0.5, 0.6, 0.8):
        assert R.mesh_pair_for("N30_t14", f) == ("N20_t14", "N30_t14") == R.mesh_pair_for("N20_t14", f)


# ---------------------------------------------------------------------------------------------------------------- ``cmd_read`` end to end on the stored T113 products (about 90 s)
import json  # noqa: E402
import os  # noqa: E402
from types import SimpleNamespace  # noqa: E402

T113_DIR = REPO / "logs/l5_twoway/t113"
DECK_DIR = REPO / "tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
needs_t113 = pytest.mark.skipif(not all(p.exists() for p in (T113_DIR / "fields", T113_DIR / "result.json", T113_DIR / "prism", DECK_DIR, REPO / "logs/l5_twoway/t115/README.md")), reason="stored T113 products (fields/ is untracked) or the T115 pre-set are not present")


@pytest.fixture(scope="module")
def dry_read(tmp_path_factory):
    """``cmd_read`` on T113's stored shell runs under T115's names (no backward error was measured there, no N40 prism exists in the scratch prism directory): the plumbing of the A_K rows, the committed-form
    read-axis term, G-sc-A on the N20 prisms and the status labels, against T113's committed ``result.json``."""
    out = tmp_path_factory.mktemp("t115_dry")
    (out / "fields").mkdir()
    for n, kind in ((20, "run"), (20, "t14"), (30, "t14")):
        for op in ("K", "Keff"):
            (out / f"shell_N{n}_{kind}_{op}.json").symlink_to(T113_DIR / f"shell_N{n}_{op}_{kind}.json")
            (out / "fields" / f"N{n}_{kind}_{op}.npz").symlink_to(T113_DIR / f"fields/N{n}_{op}_{kind}.npz")
    (out / "mesh").symlink_to(REPO / "logs/l5_twoway/t115/mesh")
    mp = pytest.MonkeyPatch()
    mp.setattr(R, "T115", out)  # the unit's own prism directory: empty here
    os.environ.setdefault("IEA15_DECK_DIR", str(DECK_DIR))
    try:
        assert R.cmd_read(SimpleNamespace(out=out, result="result.json")) == 0
    finally:
        mp.undo()
    return json.loads((out / "result.json").read_text()), json.loads((T113_DIR / "result.json").read_text())


@needs_t113
def test_read_a_k_and_the_committed_form_of_a_k_tau_are_t113s_on_the_same_fields(dry_read):
    new, old = dry_read
    for v in ("N20_run", "N20_t14", "N30_t14"):
        for op in ("K", "Keff"):
            for r in ("0.5", "0.6", "0.8", "0.95"):
                a, b = new["A"][f"{v}_{op}"][r], old["A"][f"{v}_{op}"][r]
                assert a["A_K"] == pytest.approx(b["A_K"], abs=1e-9), (v, op, r)
                assert a["A_K_tau_committed_form"] == pytest.approx(b["A_K_tau"], abs=1e-9), (v, op, r)
                assert a["read_axis_term_committed_form_deg"] == pytest.approx(b["read_axis_term_deg"], abs=1e-9)
                assert a["A_K_tau"] - a["A_K_tau_committed_form"] == pytest.approx(a["read_axis_term_deg"] - a["read_axis_term_committed_form_deg"], abs=1e-12)
                assert abs(a["A_K_tau"] - a["A_K_tau_committed_form"]) < 1e-3 and a["A_K_tau"] != a["A_K_tau_committed_form"]  # the 1 / N is a small, real change


@needs_t113
def test_read_g_sc_a_of_the_n20_mesh_is_evaluated_on_the_stored_n20_prisms_and_n30_needs_the_n40_prisms(dry_read):
    new, _ = dry_read
    for r in ("0.5", "0.6", "0.8", "0.95"):
        g = new["A"]["N20_t14_K"][r]["G-sc-A"]
        assert g["not_evaluable"] == [] and g["total_deg"] > 0.0 and g["tol"] == 0.012
        assert g["pass"] == (g["total_deg"] <= 0.012 + 1e-12)
        h = new["A"]["N30_t14_K"][r]["G-sc-A"]
        assert not h["pass"] and h["total_deg"] is None and 0.3 in h["not_evaluable"]  # no F40x prism but the one at 0.25 (T113's) exists in this directory
    tot = [new["A"]["N20_t14_K"][r]["G-sc-A"]["total_deg"] for r in ("0.5", "0.6", "0.8", "0.95")]
    assert tot == sorted(tot)  # the integral only grows with the radius: its station terms are non-negative sums over a growing station list


@needs_t113
def test_read_statuses_follow_the_path_rule_and_the_fine_pair_members_are_information(dry_read):
    new, _ = dry_read
    for v in ("N20_run", "N20_t14", "N30_t14"):
        for op in ("K", "Keff"):
            for r in ("0.5", "0.6", "0.8", "0.95"):
                row = new["A"][f"{v}_{op}"][r]
                assert row["status"].startswith("WITHHELD") and "G-cfg" in row["failed_gates"] and "G-store-BE" in row["failed_gates"]  # no F40x prisms and no measured backward error in the T113 products
                assert row["status"] == "WITHHELD (G-cfg)"  # the first failed gate of the path order
                assert ("G-mesh-fine" in row["gates"]) == (v == "N30_t14" and r == "0.95")
                assert ("G-proof" in row["gates"]) == (r == "0.95")
    assert new["gates"]["G-store-BE"]["N20_t14_K"]["pass"] is False and new["gates"]["G-store-BE"]["N20_t14_K"]["eta"] is None
    assert not new["gates"]["G-conserve"]["pass"]  # no pair runs here


@needs_t113
def test_tables_render_every_gate_and_every_row_of_a_result(dry_read, tmp_path):
    new, _ = dry_read
    txt = R.render_tables(new)
    for needle in ("### G-store-BE", "### G-sc-A: the A_K error", "G-mesh-fine K", "G-conserve", "| N20_t14_K | 0.95 |", "WITHHELD (G-cfg)", "NOT EVALUABLE at"):
        assert needle in txt, needle
    (tmp_path / "result.json").write_text(json.dumps(new, default=float))
    assert R.cmd_tables(SimpleNamespace(out=tmp_path, result="result.json")) == 0 and (tmp_path / "tables.md").read_text() == txt
