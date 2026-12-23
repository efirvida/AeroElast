"""L5 two-way T113: the gates and the status rules of ``tools/l5tw_t113_read.py`` (pre-set ``logs/l5_twoway/t113/README.md`` section 4; sha256 in ``preset_sha256.txt``).

Synthetic prisms only: every test fixes the pre-set's rule on data whose outcome is known (inclusive tolerance, the realized-edge rule, the N40 check, the equal-spacing rule, the proof, the status label).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t113_read as R  # noqa: E402


def prisms(c20=-0.10, c20f=-0.10, c30w=-0.10, c30=-0.10, r20=200, r20f=300, r30w=200, r30=300, c30m=None, r30m=None):
    p = {"F20": {"c_sc": c20, "rings": r20}, "F20f": {"c_sc": c20f, "rings": r20f}, "F30w": {"c_sc": c30w, "rings": r30w}, "F30": {"c_sc": c30, "rings": r30}}
    if c30m is not None:
        p["F30m"] = {"c_sc": c30m, "rings": r30m}
    return p


# ---------------------------------------------------------------------------------------------------------------- the edges and G-sc per mesh
def test_edges_are_the_differences_of_the_preset_and_flag_equal_spacing_and_realization():
    e = R.station_edges(prisms(c20=-0.100, c20f=-0.101, c30w=-0.1004, c30=-0.1012), 0.5)
    assert e["E1"]["delta"] == pytest.approx(-0.0004)  # c(F30w) - c(F20)
    assert e["E2"]["delta"] == pytest.approx(-0.0002)  # c(F30) - c(F20f)
    assert e["E3"]["delta"] == pytest.approx(-0.001)  # c(F20f) - c(F20)
    assert e["E4"]["delta"] == pytest.approx(-0.0008)  # c(F30) - c(F30w)
    assert e["E1"]["comparable"] and e["E2"]["comparable"] and e["E3"]["realized"] and e["E4"]["realized"]
    assert e["E3"]["rings"] == [200, 300] and e["E3"]["ratio"] == pytest.approx(1.5)


def test_at_eta_0p38_the_partner_of_f20_is_f30m():
    p = prisms(c20=-0.10, c30w=-0.20, r30w=200, r20=265, c30m=-0.1002, r30m=265)
    e = R.station_edges(p, 0.38)
    assert e["E1"]["delta"] == pytest.approx(-0.0002) and e["E1"]["comparable"] and e["E1"]["partner"] == "F30m"
    assert R.station_edges(p, 0.40)["E1"]["partner"] == "F30w"


def test_gsc_is_inclusive_at_the_tolerance_and_fails_just_above_for_each_mesh():
    ok = prisms(c20=-0.100, c30w=-0.103)  # |E1| = 3 mm at eta 0.5 (tol 3 mm)
    assert R.gate_gsc_mesh(20, 0.5, ok)["pass"]
    assert not R.gate_gsc_mesh(20, 0.5, prisms(c20=-0.100, c30w=-0.1031))["pass"]
    assert not R.gate_gsc_mesh(20, 0.8, prisms(c20=-0.100, c30w=-0.1021))["pass"]  # tol 2 mm at eta >= 0.70
    assert R.gate_gsc_mesh(20, 0.8, prisms(c20=-0.100, c30w=-0.1020))["pass"]
    assert not R.gate_gsc_mesh(30, 0.5, prisms(c30=-0.1031, c20f=-0.100))["pass"]  # E2 for the N30 mesh
    assert R.gate_gsc_mesh(30, 0.5, prisms(c30=-0.1030, c20f=-0.100))["pass"]


def test_each_mesh_is_judged_on_its_own_edges_only():
    p = prisms(c20=-0.100, c30w=-0.100, c20f=-0.100, c30=-0.110)  # E2 = -10 mm, E4 = -10 mm, E1 = 0, E3 = 0
    assert R.gate_gsc_mesh(20, 0.5, p)["pass"]
    g30 = R.gate_gsc_mesh(30, 0.5, p)
    assert not g30["pass"] and set(g30["failed"]) >= {"E2", "E4"}


def test_a_span_edge_that_is_not_realized_is_not_shown_and_does_not_fail():
    p = prisms(c20=-0.100, c20f=-0.150, r20=379, r20f=379, c30w=-0.100, r30w=379, c30=-0.100, r30=379)  # eta 0.40: rings 379 everywhere; E3 would be -50 mm
    g = R.gate_gsc_mesh(20, 0.40, p)
    assert g["pass"] and "E3" in g["not_shown"]
    g = R.gate_gsc_mesh(20, 0.40, prisms(c20=-0.100, c20f=-0.150, r20=300, r20f=379, c30w=-0.1, r30w=300))  # ratio 1.26 >= 1.2: realized, so the -50 mm fails
    assert not g["pass"] and "E3" in g["failed"]


def test_unequal_spacing_missing_prism_and_nan_fail():
    assert not R.gate_gsc_mesh(20, 0.5, prisms(r20=265, r30w=200))["pass"]  # the eta 0.38 situation without F30m: not an equal-spacing pair
    p = prisms()
    del p["F30w"]
    assert not R.gate_gsc_mesh(20, 0.5, p)["pass"]
    assert not R.gate_gsc_mesh(20, 0.5, prisms(c30w=float("nan")))["pass"]
    p = prisms()
    del p["F20f"]
    assert not R.gate_gsc_mesh(30, 0.5, p)["pass"]


def test_cfg_gate_compares_the_job_rings_with_the_scan_to_five_percent():
    p = prisms()
    scan = {("F20", 0.5): 200, ("F20f", 0.5): 300, ("F30w", 0.5): 200, ("F30", 0.5): 300}
    assert R.gate_gsc_mesh(20, 0.5, p, scan_rings=scan)["pass"]
    scan[("F20", 0.5)] = 150
    g = R.gate_gsc_mesh(20, 0.5, p, scan_rings=scan)
    assert not g["pass"] and "G-cfg" in g["failed"]


# ---------------------------------------------------------------------------------------------------------------- the N40 check at eta 0.25
def test_n40_gate_per_mesh_uses_the_n40_prism_of_the_same_spanwise_size():
    p = prisms(c20=-0.100, c30w=-0.101, c30=-0.200, c20f=-0.2005)
    p["F40w"] = {"c_sc": -0.1029, "rings": 200}
    p["F40x"] = {"c_sc": -0.2031, "rings": 300}
    g20, g30 = R.gate_n40(20, p), R.gate_n40(30, p)
    assert g20["pass"] and g20["delta"] == pytest.approx(-0.0029)  # c(F40w) - c(F20)
    assert not g30["pass"] and g30["delta"] == pytest.approx(-0.0031)  # c(F40x) - c(F30)
    del p["F40w"]
    assert not R.gate_n40(20, p)["pass"]


def test_gsc_at_0p25_includes_the_n40_check():
    p = prisms(c20=-0.100, c30w=-0.1005)
    p["F40w"], p["F40x"] = {"c_sc": -0.110, "rings": 200}, {"c_sc": -0.1, "rings": 300}
    assert not R.gate_gsc_mesh(20, 0.25, p)["pass"] and "G-N40" in R.gate_gsc_mesh(20, 0.25, p)["failed"]
    assert R.gate_gsc_mesh(20, 0.30, p)["pass"]  # the N40 check belongs to eta 0.25 only


def test_richardson_recovers_the_order_and_the_limit_of_a_power_law_and_refuses_a_non_monotone_chain():
    c = lambda n: -0.1 + 0.5 * n**-2.0  # noqa: E731
    r = R.richardson((20, 30, 40), (c(20), c(30), c(40)))
    assert r["p"] == pytest.approx(2.0, abs=1e-6) and r["c_inf"] == pytest.approx(-0.1, abs=1e-7)
    assert r["d1"] == pytest.approx(c(30) - c(20)) and r["d2"] == pytest.approx(c(40) - c(30)) and r["ratio"] == pytest.approx(r["d2"] / r["d1"])
    bad = R.richardson((20, 30, 40), (-0.100, -0.104, -0.102))  # sign change
    assert bad["p"] is None and bad["c_inf"] is None
    assert R.richardson((20, 30, 40), (-0.100, -0.104, -0.110))["p"] is None  # |d2| > |d1|


# ---------------------------------------------------------------------------------------------------------------- radius status, proof, store gate, label
def test_a_radius_needs_every_station_up_to_its_own_to_pass():
    per = {e: {"pass": True} for e in R.ETAS}
    assert R.gsc_radius(0.6, per)["pass"]
    per[0.65] = {"pass": False, "failed": ["E1"]}
    assert R.gsc_radius(0.6, per)["pass"]  # 0.65 is beyond the last station of 0.6 R (0.60)
    assert not R.gsc_radius(0.8, per)["pass"] and R.gsc_radius(0.8, per)["failed_stations"] == [0.65]
    del per[0.38]
    assert not R.gsc_radius(0.5, per)["pass"]  # a missing station fails
    assert R.gsc_radius(0.95, {e: {"pass": True} for e in R.ETAS})["stations"][-1] == pytest.approx(0.95)


def test_proof_gate_passes_for_identical_prisms_and_fails_on_each_quantity():
    a = {"c_sc": -0.2317, "h_sc": 0.0319, "GJ": 4.0561e7, "rings": 191}
    assert R.proof_gate(a, dict(a))["pass"]
    assert not R.proof_gate(a, {**a, "c_sc": -0.2317 + 0.0021})["pass"]
    assert R.proof_gate(a, {**a, "c_sc": -0.2317 + 0.0020})["pass"]
    assert not R.proof_gate(a, {**a, "h_sc": 0.0319 - 0.0021})["pass"]
    assert not R.proof_gate(a, {**a, "GJ": 4.0561e7 * 1.0101})["pass"]
    assert R.proof_gate(a, {**a, "GJ": 4.0561e7 * 1.0099})["pass"]
    assert not R.proof_gate(a, {**a, "rings": 192})["pass"]


def test_store_gate_checks_the_residual_and_the_work_of_the_stored_arrays():
    n, dpn = 4, 6
    u = np.zeros((n, dpn))
    u[:, 0] = [0.0, 0.1, 0.2, 0.3]
    F = np.zeros((n, 3))
    F[:, 0] = [0.0, 10.0, 20.0, 30.0]
    work = 0.5 * float(np.sum(F * u[:, :3]))
    js = {"config": {"residual_rel": 1e-12}, "work_J": work}
    assert R.store_gate(js, {"u": u, "F": F})["pass"]
    assert not R.store_gate({**js, "config": {"residual_rel": 2e-8}}, {"u": u, "F": F})["pass"]
    assert not R.store_gate({**js, "work_J": work * 1.001}, {"u": u, "F": F})["pass"]
    assert not R.store_gate({**js, "config": {"residual_rel": None}}, {"u": u, "F": F})["pass"]


def test_status_label_names_the_first_failed_gate_in_path_order():
    assert R.status_label({"G-ctl": True, "G-sc": True}) == "RESULT"
    assert R.status_label({"G-ctl": True, "G-sc": False, "G-mesh": False}) == "WITHHELD (G-sc)"
    assert R.status_label({"G-ctl": False, "G-sc": False}) == "WITHHELD (G-ctl)"


# ---------------------------------------------------------------------------------------------------------------- T115 (0): ``read`` on the stored T113 products and the K_eff load
# These pin the COMMITTED behaviour of the read stage (the T113 verifier's finding, L247: 5 of 9 mutants survived, ``cmd_read`` untested).  They run ``cmd_read`` on the stored products of
# ``logs/l5_twoway/t113`` (untracked fields, 28 MB) through symlinks in a temporary directory, so that the committed ``result.json`` is never overwritten, and compare with it.
import os  # noqa: E402
from types import SimpleNamespace  # noqa: E402

T113_DIR = REPO / "logs/l5_twoway/t113"
DECK_DIR = REPO / "tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
STORED = [T113_DIR / "fields", T113_DIR / "result.json", T113_DIR / "prism", T113_DIR / "mesh", T113_DIR / "mesh_b", DECK_DIR]
needs_products = pytest.mark.skipif(not all(p.exists() for p in STORED), reason="stored T113 products (fields/ is untracked, 28 MB) or the deck are not present")
VARIANTS = [f"{v}_{op}" for op in ("K", "Keff") for v in ("N20_run", "N20_t14", "N30_t14")]
RADII = ("0.5", "0.6", "0.8", "0.95")


@pytest.fixture(scope="module")
def stored_read(tmp_path_factory):
    """``cmd_read`` of the read stage on the stored T113 products (in a scratch directory of symlinks) and the committed ``result.json``."""
    out = tmp_path_factory.mktemp("t113_read")
    for name in ("prism", "mesh", "mesh_b", "fields", *(p.name for p in T113_DIR.glob("shell_N*.json"))):
        (out / name).symlink_to(T113_DIR / name)
    os.environ.setdefault("IEA15_DECK_DIR", str(DECK_DIR))
    assert R.cmd_read(SimpleNamespace(out=out)) == 0
    return json.loads((out / "result.json").read_text()), json.loads((T113_DIR / "result.json").read_text())


@needs_products
def test_read_on_the_stored_products_reproduces_a_k_a_k_tau_and_the_read_axis_term(stored_read):
    new, old = stored_read
    for v in VARIANTS:
        for r in RADII:
            for key in ("A_K", "A_K_tau", "read_axis_term_deg"):
                assert new["A"][v][r][key] == pytest.approx(old["A"][v][r][key], abs=1e-9), (v, r, key)


@needs_products
def test_read_on_the_stored_products_reproduces_the_g_mesh_gate_and_the_status_of_every_row(stored_read):
    new, old = stored_read
    for op in ("K", "Keff"):
        for r in RADII:
            gn, go = new["gates"]["G-mesh"][op][r], old["gates"]["G-mesh"][op][r]
            assert gn["dA"] == pytest.approx(go["dA"], abs=1e-9) and gn["pass"] == go["pass"], (op, r)
    for v in VARIANTS:
        for r in RADII:
            assert new["A"][v][r]["status"] == old["A"][v][r]["status"] and new["A"][v][r]["failed_gates"] == old["A"][v][r]["failed_gates"], (v, r)
    for g in ("G-T", "G-box-F", "G-ctl", "G-proof"):
        assert new["gates"][g]["pass"] == old["gates"][g]["pass"], g
    for k, v in old["gates"]["G-store"].items():
        assert new["gates"]["G-store"][k]["pass"] == v["pass"] and new["gates"]["G-store"][k]["residual_rel"] == pytest.approx(v["residual_rel"], rel=1e-12), k


@needs_products
def test_the_k_eff_stored_load_is_the_k_aero_load_plus_a_radial_centrifugal_load():
    """Every stored K_eff field carries the K load plus the centrifugal load of ``rotating_system``: resultant z about 1.325e6 N (within 2 %), no y component (the rotation axis is y: the centrifugal
    force of every node lies in the x-z plane), and the K part is the production aero field of the run (the json's own load resultant)."""
    for n, kind in ((20, "run"), (20, "t14"), (30, "t14")):
        k, keff = np.load(T113_DIR / f"fields/N{n}_K_{kind}.npz"), np.load(T113_DIR / f"fields/N{n}_Keff_{kind}.npz")
        cf = keff["F"] - k["F"]
        assert cf.sum(axis=0)[2] == pytest.approx(1.325e6, rel=0.02), (n, kind)
        assert abs(cf.sum(axis=0)[1]) < 1.0 and np.abs(cf[:, 1]).max() < 1.0e-6, (n, kind)
        assert np.all(cf[:, 2] >= 0.0), (n, kind)  # outward along the span
        js = json.loads((T113_DIR / f"shell_N{n}_K_{kind}.json").read_text())
        assert k["F"].sum(axis=0) == pytest.approx(js["load_resultant_rotor_frame_N"], rel=1e-9), (n, kind)


# ---------------------------------------------------------------------------------------------------------------- T115: the read-axis term takes the arclength option (default: the committed form)
def test_the_read_axis_term_takes_the_arclength_option_and_the_committed_form_is_the_default_of_this_stage(monkeypatch):
    """``_read_axis_term(..., arclength=False)`` is the committed T113 term; ``arclength=True`` carries the 1 / N of ``T112.torsion_from_read_rad`` (T115).  The stage's own default stays the committed form."""
    import inspect

    T = R.T112
    ax = T.Axis(ref_xy=lambda eta: np.zeros(2), twist_deg=lambda eta: 0.0, slope_xy=lambda eta: np.array([0.01, 0.05]))
    monkeypatch.setattr(T, "theta_at_z", lambda ref_r, deg, z: 0.0 if z < 30.0 else 1.0)  # 0 deg at the start of the integral, 1 deg at the radius
    slopes = lambda zq: (0.02, -0.01) if zq < 30.0 else (0.05, -0.04)  # noqa: E731  (the slope correction cancels between the two ends if it is the same at both)
    frac = 0.6

    def expected(arclength):
        d = [np.degrees(T.torsion_from_read_rad(np.radians(rd), 0.01, 0.05, *sl, arclength=arclength) - np.radians(rd)) for rd, sl in ((0.0, (0.02, -0.01)), (1.0, (0.05, -0.04)))]
        return d[1] - d[0]

    old, _ = R._read_axis_term(slopes, None, None, ax, frac, arclength=False)
    new, _ = R._read_axis_term(slopes, None, None, ax, frac, arclength=True)
    assert old == pytest.approx(expected(False), rel=1e-12) and new == pytest.approx(expected(True), rel=1e-12)
    assert old != pytest.approx(new, rel=1e-9)
    assert inspect.signature(R._read_axis_term).parameters["arclength"].default is False
