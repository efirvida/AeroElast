"""L5 T82 (logs/l5_twoway/t82/README.md): the discretisation sensitivity of the reference q0 (BeamDyn order_elem / refine / element count under the stored loads, and the DT -> 0 order check).

Pure helpers of ``tools/l5tw_t82_disc.py`` pinned on hand cases and on the stored products of T44 / T68 (read-only), plus one integration test per plumbing path through the real ``beamdyn_driver`` on a zero-load case
(skipped when the driver is not on this node): the node count the variant must produce."""

import json
import os
import sys
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
import l5tw_t82_disc as D  # noqa: E402

REPO = HERE.parent
DECK = REPO / "tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
PRIMARY = (DECK / "IEA-15-240-RWT_BeamDyn.dat").read_text()
SONATA = REPO / "logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat"
BD_T64 = REPO / "logs/l5_twoway/t68/bd_t64.json"
DT_REFS = REPO / "logs/l5_twoway/t44/dt_refs5.json"


def kp_of(text):
    import twist_p1 as tp

    return tp.read_keypoints(text)[:, :3]


# ------------------------------------------------------------------------------------------------------------
# the variant list and the primary-file edit
# ------------------------------------------------------------------------------------------------------------
def test_variant_list_is_the_one_of_the_readme_and_v0_is_q0s_discretisation():
    ids = [v.id for v in D.VARIANTS]
    assert ids == ["V0", "O6", "O8", "O12", "O14", "R1", "R4", "R8", "O14R4", "G1", "G2", "G3", "G4", "V0dt", "G1dt01"]  # the two last are the controls of README addendum 1
    v0 = D.VARIANTS[0]
    assert (v0.quadrature, v0.order, v0.refine, v0.elements) == ("trapezoidal", 10, 2, 1)
    g = {v.id: v for v in D.VARIANTS}
    assert (g["G3"].quadrature, g["G3"].order, g["G3"].elements) == ("gauss", 10, 3)
    assert (g["O14R4"].order, g["O14R4"].refine) == (14, 4)


def test_the_driver_dt_is_the_chains_for_the_trapezoidal_family_and_001_s_for_the_gauss_family_with_its_controls():
    g = {v.id: v for v in D.VARIANTS}
    assert all(g[k].dt == 0.01 for k in ("V0", "O6", "O8", "O12", "O14", "R1", "R4", "R8", "O14R4", "G1dt01"))
    assert all(g[k].dt == 0.001 for k in ("G1", "G2", "G3", "G4", "V0dt"))
    assert (g["V0dt"].quadrature, g["V0dt"].order, g["V0dt"].refine, g["V0dt"].elements) == ("trapezoidal", 10, 2, 1)
    assert (g["G1dt01"].quadrature, g["G1dt01"].elements) == ("gauss", 1)


def test_discretisation_of_the_repository_deck_is_q0s():
    d = D.discretisation_of(PRIMARY)
    assert (d["order_elem"], d["quadrature"], d["refine"], d["member_total"], d["kp_total"]) == (10, 2, 2, 1, 50)
    assert d["kp_member"] == [50] and len(d["keypoints"]) == 50


def test_the_baseline_variant_leaves_the_primary_file_byte_identical():
    assert D.apply_discretisation(PRIMARY, D.VARIANTS[0]) == PRIMARY


def test_an_order_or_refine_variant_changes_only_its_own_line():
    t = D.apply_discretisation(PRIMARY, {v.id: v for v in D.VARIANTS}["O14R4"])
    a, b = D.discretisation_of(PRIMARY), D.discretisation_of(t)
    assert (b["order_elem"], b["refine"]) == (14, 4)
    assert {k: v for k, v in a.items() if k not in ("order_elem", "refine")} == {k: v for k, v in b.items() if k not in ("order_elem", "refine")}
    assert len(PRIMARY.splitlines()) == len(t.splitlines())


@pytest.mark.parametrize("n", [1, 2, 3, 4])
def test_member_counts_share_the_boundary_key_points_and_satisfy_beamdyn_sum_rule(n):
    counts, bounds = D.kp_member_counts(n)
    assert bounds[0] == 0 and bounds[-1] == 49 and len(counts) == n
    assert sum(counts) == 50 + n - 1  # BeamDyn_IO.f90:1570: sum(kp_member) == kp_total + member_total - 1
    assert all(c >= 3 for c in counts)
    assert counts == [b - a + 1 for a, b in zip(bounds[:-1], bounds[1:], strict=True)]


def test_a_gauss_element_count_variant_is_written_in_beamdyns_format_and_keeps_the_key_points():
    v = {v.id: v for v in D.VARIANTS}["G3"]
    t = D.apply_discretisation(PRIMARY, v)
    d = D.discretisation_of(t)
    assert (d["quadrature"], d["order_elem"], d["member_total"], d["kp_total"]) == (1, 10, 3, 50)
    assert sum(d["kp_member"]) == 52 and len(d["kp_member"]) == 3
    assert d["keypoints"] == D.discretisation_of(PRIMARY)["keypoints"]
    assert kp_of(t).shape == (50, 3)  # twist_p1.read_keypoints (used by set_root_orientation) still finds the 50 rows


def test_a_trapezoidal_variant_with_more_than_one_element_is_refused_as_beamdyn_does():
    with pytest.raises(ValueError, match="Trapzoidal quadrature only allows one member"):
        D.Variant("X", "trapezoidal", 10, 2, 2)


# ------------------------------------------------------------------------------------------------------------
# output nodes
# ------------------------------------------------------------------------------------------------------------
def stations_of_sonata():
    lines = SONATA.read_text().splitlines()
    k0 = next(i for i, ln in enumerate(lines) if "DISTRIBUTED PROPERTIES" in ln) + 1
    return np.array([float(ln.split()[0]) for ln in lines[k0:] if len(ln.split()) == 1])


@pytest.mark.parametrize("vid,n", [("V0", 51), ("R1", 26), ("R4", 101), ("R8", 201), ("O14", 51), ("G1", 11), ("G2", 22), ("G3", 33), ("G4", 44)])
def test_expected_output_node_count(vid, n):
    v = {v.id: v for v in D.VARIANTS}[vid]
    assert D.expected_node_count(v, n_stations=26) == n


def test_trapezoidal_node_heights_of_the_baseline_are_the_stored_ones_of_t68():
    z = D.output_node_z(D.VARIANTS[0], kp_of(PRIMARY), stations_of_sonata())
    stored = np.array(json.load(open(BD_T64))["z"])
    assert z.shape == stored.shape and np.max(np.abs(z - stored)) < 1e-9


def test_gauss_node_heights_are_the_gll_nodes_of_each_element_on_the_key_point_z_with_the_joint_node_twice():
    kp = kp_of(PRIMARY)
    g = {v.id: v for v in D.VARIANTS}
    z1 = D.output_node_z(g["G1"], kp, stations_of_sonata())
    assert len(z1) == 11 and z1[0] == 0.0 and z1[-1] == pytest.approx(117.0) and np.all(np.diff(z1) > 0)
    z3 = D.output_node_z(g["G3"], kp, stations_of_sonata())
    _c, bounds = D.kp_member_counts(3)
    assert len(z3) == 33 and np.all(np.diff(z3) >= 0)
    assert z3[10] == z3[11] == pytest.approx(kp[bounds[1], 2]) and z3[21] == z3[22] == pytest.approx(kp[bounds[2], 2]) and z3[-1] == pytest.approx(117.0)


def test_load_node_eta_of_one_element_is_the_gll_eta_of_the_chain_and_of_several_is_continuous():
    import l7c_cone_beamdyn as L7C

    kp = kp_of(PRIMARY)
    g = {v.id: v for v in D.VARIANTS}
    assert np.allclose(D.load_node_eta(g["G1"], kp), L7C.gll_eta(10), atol=1e-14)
    e3 = D.load_node_eta(g["G3"], kp)
    assert len(e3) == 31 and np.all(np.diff(e3) > 0) and e3[0] == 0.0 and e3[-1] == pytest.approx(1.0)
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))])
    _c, bounds = D.kp_member_counts(3)
    assert e3[10] == pytest.approx(arc[bounds[1]] / arc[-1]) and e3[20] == pytest.approx(arc[bounds[2]] / arc[-1])


def test_gll_patch_makes_the_chains_own_snapping_use_the_given_nodes_and_restores_it():
    import l7c_cone_beamdyn as L7C

    kp = kp_of(PRIMARY)
    original = L7C.gll_eta
    rows = np.array([[0.30, 1.0, 2.0, 3.0, 0.0, 0.0, 0.0], [0.71, -4.0, 5.0, 6.0, 0.1, 0.2, 0.3]])
    nodes = np.array([0.0, 0.25, 0.5, 0.75, 1.0])
    with D.snapping_onto(nodes):
        out = L7C.snap_rows_to_nodes(rows, kp, order=10)
    assert L7C.gll_eta is original
    assert set(np.round(out[:, 0], 12)) <= set(nodes)
    assert out[:, 1:4].sum(0) == pytest.approx(rows[:, 1:4].sum(0))  # force conserved


def test_rows_resultant_conserves_force_and_root_moment_through_the_snap():
    import l7c_cone_beamdyn as L7C

    kp = kp_of(PRIMARY)
    rng = np.random.default_rng(3)
    rows = np.column_stack([np.sort(rng.uniform(0.05, 0.98, 40)), rng.normal(size=(40, 6)) * 1e4])
    with D.snapping_onto(L7C.gll_eta(6)):
        snapped = L7C.snap_rows_to_nodes(rows, kp, order=6)
    a, b = D.rows_resultant(rows, kp), D.rows_resultant(snapped, kp)
    chk = D.load_identity_vs(a, b)
    assert chk["pass"] is True and chk["force_rel"] < 1e-9 and chk["moment_rel"] < 5e-3
    bad = D.load_identity_vs(a, {"force": b["force"] * 1.001, "moment": b["moment"]})
    assert bad["pass"] is False


# ------------------------------------------------------------------------------------------------------------
# station readings
# ------------------------------------------------------------------------------------------------------------
def test_gauss_stations_are_read_by_the_element_polynomial_exactly():
    kp = kp_of(PRIMARY)
    v = {v.id: v for v in D.VARIANTS}["G3"]
    z = D.output_node_z(v, kp, stations_of_sonata())
    prof = {"flap": 1e-6 * z**4 - 3e-3 * z, "edge": 0.0 * z, "rdzr": 2e-4 * z**3}
    zq = np.array([0.6 * 120.97 - 3.97, 0.8 * 120.97 - 3.97, 0.95 * 120.97 - 3.97])
    out = D.station_values(v, z, prof, kp)
    assert list(out) == ["0.6", "0.8", "0.95"]
    for x, zz in zip(("0.6", "0.8", "0.95"), zq, strict=True):
        assert out[x]["flap"] == pytest.approx(1e-6 * zz**4 - 3e-3 * zz, rel=1e-9)
        assert out[x]["rdzr"] == pytest.approx(2e-4 * zz**3, rel=1e-9)


def test_trapezoidal_stations_are_linear_interpolation_of_the_profile():
    kp = kp_of(PRIMARY)
    v = D.VARIANTS[0]
    z = D.output_node_z(v, kp, stations_of_sonata())
    prof = {"flap": 0.2 * z, "edge": -0.01 * z, "rdzr": 0.0 * z + 1.0}
    out = D.station_values(v, z, prof, kp)
    assert out["0.95"]["flap"] == pytest.approx(0.2 * (0.95 * 120.97 - 3.97), rel=1e-12)
    assert out["0.8"]["rdzr"] == pytest.approx(1.0)


# ------------------------------------------------------------------------------------------------------------
# the pre-set reading (README 3.1)
# ------------------------------------------------------------------------------------------------------------
BASE = {"F1": 14.922, "E1": -1.529, "W1": -0.900, "W2": -2.426, "W3": -3.817}


def var(**kw):
    out = dict(BASE)
    out.update(kw)
    return out


def test_f1_and_e1_are_read_in_percent_of_the_baseline_against_half_a_percent():
    r = D.preset_reading(BASE, var(F1=14.922 * 1.004, E1=-1.529 * 1.006))
    assert r["dF1_pct"] == pytest.approx(0.4) and r["F1"] == "within"
    assert r["dE1_pct"] == pytest.approx(-0.6) and r["E1"] == "outside"  # signed: E1 is negative, the change is relative to |V0|
    assert D.preset_reading(BASE, var(F1=14.922 * 0.994))["F1"] == "outside"  # sign does not matter


def test_w3_lines_are_005_within_015_limited_and_in_between_not_limited():
    assert D.preset_reading(BASE, var(W3=-3.817 + 0.04))["W3"] == "within"
    assert D.preset_reading(BASE, var(W3=-3.817 - 0.05))["W3"] == "within"  # the line is <= 0.05
    mid = D.preset_reading(BASE, var(W3=-3.817 + 0.10))
    assert mid["W3"] == "outside the 0.05 deg line, not discretisation-limited" and mid["dW3_deg"] == pytest.approx(0.10)
    assert D.preset_reading(BASE, var(W3=-3.817 - 0.151))["W3"] == "discretisation-limited"
    assert D.preset_reading(BASE, var(W3=-3.817 + 0.15))["W3"] != "discretisation-limited"  # the sentence is "> 0.15"


def test_w1_and_w2_have_no_line_and_are_only_reported():
    r = D.preset_reading(BASE, var(W1=-0.5, W2=-2.0))
    assert r["dW1_deg"] == pytest.approx(0.4) and r["dW2_deg"] == pytest.approx(0.426) and "W1" not in r and "W2" not in r


def test_the_sentence_about_the_reference_is_true_if_any_variant_moves_w3_beyond_015_and_lists_which():
    rows = {"V0": D.preset_reading(BASE, BASE), "O6": D.preset_reading(BASE, var(W3=-3.5)), "O12": D.preset_reading(BASE, var(W3=-3.8))}
    s = D.reference_sentence(rows, refinements=("O12",))
    assert s["limited"] is True and s["limited_by"] == ["O6"] and s["limited_by_refinements"] == []
    assert D.reference_sentence({"V0": rows["V0"], "O12": rows["O12"]}, refinements=("O12",))["limited"] is False


# ------------------------------------------------------------------------------------------------------------
# G-D2 against the stored T68 products, and the DT check
# ------------------------------------------------------------------------------------------------------------
def test_baseline_gate_passes_on_the_stored_profile_and_fails_on_a_perturbation_of_1e5():
    stored = json.load(open(BD_T64))
    prof = {k: stored["cases"]["t64_all_nl"]["profile"][k] for k in ("rdzr", "flap", "edge", "axial")}
    ok = D.baseline_gate(prof, stored["cases"]["t64_all_nl"]["profile"], stored["z"], stored["z"])
    assert ok["pass"] is True and ok["max_rel"] == 0.0
    bad_prof = {k: list(np.array(v) * (1.0 + 1e-5)) for k, v in prof.items()}
    bad = D.baseline_gate(bad_prof, stored["cases"]["t64_all_nl"]["profile"], stored["z"], stored["z"])
    assert bad["pass"] is False and bad["max_rel"] == pytest.approx(1e-5, rel=1e-3)
    assert D.baseline_gate(prof, stored["cases"]["t64_all_nl"]["profile"], list(np.array(stored["z"]) + 1e-3), stored["z"])["pass"] is False


def test_dt_check_reproduces_the_stored_q0_of_every_row_and_reports_orders():
    d = json.load(open(DT_REFS))
    out = D.dt_check(d)
    assert set(out["rows"]) == {"F1", "E1", "W1", "W2", "W3"}
    for row, key in (("F1", "tip_flap_m/flex"), ("E1", "tip_edge_m/flex"), ("W1", "twist_0.6/flex"), ("W2", "twist_0.8/flex"), ("W3", "twist_0.95/flex")):
        r, s = out["rows"][row], d["table"][key]["richardson"]
        assert r["q0_last"] == pytest.approx(s["q0_last"], abs=1e-9) and r["reproduces_stored"] is True
        assert r["order_last"] == pytest.approx(s["order_last"], abs=1e-9) and r["order_prev"] == pytest.approx(s["order_prev"], abs=1e-9)
        assert r["remaining_shift"] == pytest.approx(s["q0_last"] - d["table"][key]["values"][3], abs=1e-12)


def test_dt_check_applies_the_lines_to_the_extrapolation_spread():
    synth = {"dts": [0.01, 0.005, 0.0025, 0.00125], "table": {
        "tip_flap_m/flex": {"values": [15.0, 14.9, 14.85, 14.825]}, "tip_edge_m/flex": {"values": [-1.5, -1.45, -1.425, -1.4125]},
        "twist_0.6/flex": {"values": [-1.0, -0.95, -0.925, -0.9125]}, "twist_0.8/flex": {"values": [-2.0, -1.95, -1.925, -1.9125]},
        "twist_0.95/flex": {"values": [-3.0, -2.8, -2.7, -2.65]}}}
    r = D.dt_check(synth)["rows"]
    assert r["F1"]["order_last"] == pytest.approx(1.0) and r["F1"]["q0_last"] == pytest.approx(14.8)
    assert r["F1"]["spread_pct"] == pytest.approx(0.0, abs=1e-9) and r["F1"]["line"] == "within"  # exact first order: all three extrapolations agree
    assert r["W3"]["order_last"] == pytest.approx(1.0) and r["W3"]["line"] == "within"
    synth["table"]["twist_0.95/flex"]["values"] = [-3.0, -2.8, -2.7, -2.64]  # not an exact geometric sequence: the three extrapolations differ
    assert D.dt_check(synth)["rows"]["W3"]["spread"] > 0.0


# ------------------------------------------------------------------------------------------------------------
# plumbing through the real driver (zero-load, node count only; seconds)
# ------------------------------------------------------------------------------------------------------------
DRIVER = Path(os.environ.get("BEAMDYN_DRIVER", "/scratch/leahk/eduardo.donestevez/conda-envs/openfast/bin/beamdyn_driver"))


@pytest.mark.skipif(not DRIVER.exists(), reason="beamdyn_driver of the conda env openfast is not on this node")
@pytest.mark.parametrize("vid", ["V0", "R1", "O12", "G1", "G2", "G3"])
def test_a_zero_load_case_of_each_plumbing_path_gives_the_expected_node_count(vid, tmp_path):
    v = {v.id: v for v in D.VARIANTS}[vid]
    run = D.run_state(v, tmp_path, rows=None)
    assert run["n_nodes"] == D.expected_node_count(v, n_stations=26)
    assert len(run["z"]) == run["n_nodes"] and run["td"].shape == (run["n_nodes"], 3) and run["rd"].shape == (run["n_nodes"], 3)
    assert run["summary"]["Number_of_elements"] == v.elements
