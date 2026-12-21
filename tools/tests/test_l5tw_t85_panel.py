"""L5 T85 (odd/tasks/l5-two-way.md T78 follow-up; README logs/l5_twoway/t85/README.md sections 3-6): the arithmetic of the discrimination between under-resolution (H-R), near-buckling physics (H-B)
and load introduction (H-L) of the outboard trailing-edge-panel mesh dependence.

``tools/l5tw_t85_panel.py``: the elements across a panel from the nodes of a ring, the element-size law of the stored flat-plate anchor (T60), the amplification 1 / (1 - 1 / lambda), the observed order
and Richardson limit of a three-mesh series, the pre-set reading rules (3 % steps, 10 % following of the amplifier, boundaries included) and the case file of a patch mesh (``eta_bounds``).
Synthetic data only; nothing stored is read here."""

import math
import sys
from pathlib import Path

import pytest
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t85_panel as T  # noqa: E402

PLATE = {1: 0.10819541761510809, 2: 0.024944711889754556, 4: 0.005948544203553174, 8: 0.0013035018244089702}


def test_elements_per_side_counts_nodes_behind_the_junction_of_both_skins():
    assert T.elements_per_side(1) == 1  # only the trailing-edge node: one element on each side
    assert T.elements_per_side(19) == 10  # 9 interior nodes per side + the shared edge node
    assert T.elements_per_side(0) == 0  # no panel


def test_half_wave_elements_is_extent_over_size_and_refuses_zero_size():
    assert T.half_wave_elements(1.324, 0.136) == pytest.approx(9.735, abs=1e-3)
    with pytest.raises(ValueError):
        T.half_wave_elements(1.0, 0.0)


def test_amplification_is_the_linear_prestress_pole_and_refuses_lambda_at_or_below_one():
    assert T.amplification(2.0) == pytest.approx(2.0)
    assert T.amplification(1.545) == pytest.approx(2.8349, abs=1e-3)  # T39: 2.83
    with pytest.raises(ValueError):
        T.amplification(1.0)
    with pytest.raises(ValueError):
        T.amplification(0.6)


def test_plate_error_law_returns_the_stored_points_and_is_second_order_between_them():
    for s, e in PLATE.items():
        assert T.plate_error_at(s, PLATE) == pytest.approx(e, rel=1e-12)
    # log-log interpolation: s = 1.5 lies between 1 and 2 on the power law through the two points
    p = math.log(PLATE[1] / PLATE[2]) / math.log(2.0)
    assert p == pytest.approx(2.1168, abs=1e-3)
    assert T.plate_error_at(1.5, PLATE) == pytest.approx(PLATE[1] * 1.5 ** (-p), rel=1e-12)
    # outside the stored range the end segment is extended (s < 1 is a COARSER mesh: larger error)
    assert T.plate_error_at(0.75, PLATE) > PLATE[1]
    assert T.plate_error_at(16.0, PLATE) < PLATE[8]


def test_lambda_from_plate_keeps_the_reference_at_s_one_and_tends_to_the_converged_value():
    assert T.lambda_from_plate(1.532, 1.0, PLATE) == pytest.approx(1.532)
    assert T.lambda_from_plate(1.532, 1e6, PLATE) == pytest.approx(1.532 / (1.0 + PLATE[1]), rel=1e-6)
    assert T.lambda_from_plate(1.532, 2.0, PLATE) < 1.532  # refining lowers a stiff-side eigenvalue
    assert T.lambda_from_plate(1.532, 0.75, PLATE) > 1.532


def test_step_pct_is_signed_relative_change_in_percent():
    assert T.step_pct(2.0, 1.9) == pytest.approx(-5.0)
    assert T.step_pct(1.0, 1.03) == pytest.approx(3.0)
    with pytest.raises(ValueError):
        T.step_pct(0.0, 1.0)


def test_observed_order_recovers_the_exponent_of_a_power_law_series():
    for p in (1.0, 1.5, 2.0):
        ns = (15, 20, 30)
        vs = [3.0 + 7.0 * n ** (-p) for n in ns]
        assert T.observed_order(vs, ns) == pytest.approx(p, abs=1e-6)
    # a series whose steps do not shrink with refinement has no order
    assert T.observed_order([1.0, 2.0, 4.0], (15, 20, 30)) is None


def test_richardson_limit_of_an_exact_power_law_is_its_constant():
    p = 1.5
    ns = (20, 30)
    vs = [3.0 + 7.0 * n ** (-p) for n in ns]
    assert T.richardson_limit(vs, ns, p) == pytest.approx(3.0, abs=1e-9)


def test_series_steps_pair_consecutive_meshes():
    st = T.series_steps({20: 1.55, 30: 1.50, 40: 1.40})
    assert [(s["from"], s["to"]) for s in st] == [(20, 30), (30, 40)]
    assert st[0]["pct"] == pytest.approx(T.step_pct(1.55, 1.50))
    assert st[1]["pct"] == pytest.approx(T.step_pct(1.50, 1.40))


def read(lam, a_keff, a_k, **kw):
    return T.read_hypotheses(lam, a_keff, a_k, **kw)


def test_h_r_is_supported_only_when_lambda_and_amplitude_settle_on_the_finest_pair_after_moving_before():
    lam = {20: 1.53, 30: 1.45, 40: 1.40, 50: 1.39}
    # amplitude of the amplifier: K-only constant, K_eff = amp(lam) x K
    a_k = dict.fromkeys(lam, 1.0)
    a_keff = {n: T.amplification(v) for n, v in lam.items()}
    r = read(lam, a_keff, a_k)
    assert r["H-R"]["verdict"] == "SUPPORTED"
    assert r["finest_pair"] == [40, 50]


def test_h_r_is_not_decided_while_lambda_still_moves_by_the_threshold_on_the_finest_pair():
    lam = {20: 1.53, 30: 1.45, 40: 1.40}
    a_k = dict.fromkeys(lam, 1.0)
    a_keff = {n: T.amplification(v) for n, v in lam.items()}
    r = read(lam, a_keff, a_k)
    assert r["H-R"]["verdict"] == "NOT DECIDED"  # 30 -> 40 is -3.45 %: no plateau reached


def test_threshold_boundary_is_included_as_not_settled():
    lam = {20: 100.0, 30: 97.0}  # exactly -3 %: the step is NOT below the threshold
    a_k = dict.fromkeys(lam, 1.0)
    a_keff = {n: T.amplification(v) for n, v in lam.items()}
    assert read(lam, a_keff, a_k)["H-R"]["verdict"] == "NOT DECIDED"


def test_h_b_needs_lambda_converged_from_the_first_pair_and_the_amplifier_to_follow_within_ten_percent():
    lam = {20: 1.50, 30: 1.49, 40: 1.485}  # steps -0.67 %, -0.34 %
    a_k = dict.fromkeys(lam, 1.0)
    a_keff = {n: T.amplification(v) * (1.0 + 0.02 * i) for i, (n, v) in enumerate(lam.items())}
    r = read(lam, a_keff, a_k)
    assert r["H-B"]["verdict"] == "SUPPORTED"
    assert all(abs(f["deviation"]) <= 0.10 for f in r["H-B"]["follows"])
    # the same lambda but an amplitude that does not follow the amplifier by more than 10 %: not supported
    bad = {n: T.amplification(v) * (1.0 + 0.2 * i) for i, (n, v) in enumerate(lam.items())}
    assert read(lam, bad, a_k)["H-B"]["verdict"] == "NOT SUPPORTED"


def test_h_b_is_not_supported_when_lambda_moves_by_more_than_the_threshold_on_the_first_pair():
    lam = {20: 1.53, 30: 1.45}
    a_k = dict.fromkeys(lam, 1.0)
    a_keff = {n: T.amplification(v) for n, v in lam.items()}
    assert read(lam, a_keff, a_k)["H-B"]["verdict"] == "NOT SUPPORTED"


def test_reading_needs_two_meshes_and_a_ratio_of_at_least_1_25_between_the_finest_pair():
    with pytest.raises(ValueError):
        read({20: 1.5}, {20: 1.0}, {20: 1.0})
    lam = {20: 1.5, 22: 1.5}
    r = read(lam, {20: 3.0, 22: 3.0}, {20: 1.0, 22: 1.0})
    assert r["finest_pair_ratio_ok"] is False  # 22 / 20 = 1.1 < 1.25: not a refinement step the rule can read


def test_case_file_of_a_patch_sets_eta_bounds_and_chord_divisions_and_nothing_else(tmp_path):
    base = tmp_path / "solid.yaml"
    base.write_text(yaml.safe_dump({"mesh": {"generator": {"type": "GmshBladeMesh", "params": {"chord_divisions": 20, "span_aspect": 1.0, "web_min_thickness": 0.001}}, "renumber": "rcm"}, "bem": {"precone": -4.0}}))
    out = T.make_case(base, tmp_path / "case", n=40, eta_lo=0.72)
    cfg = yaml.safe_load(out.read_text())
    p = cfg["mesh"]["generator"]["params"]
    assert p["chord_divisions"] == 40 and p["eta_bounds"] == [0.72, 1.0]
    assert p["span_aspect"] == 1.0 and p["web_min_thickness"] == 0.001 and cfg["mesh"]["renumber"] == "rcm" and cfg["bem"] == {"precone": -4.0}
    # the full blade (eta_lo 0) carries no eta_bounds key: the mesher call is the production one
    full = yaml.safe_load(T.make_case(base, tmp_path / "case_full", n=20, eta_lo=0.0).read_text())
    assert "eta_bounds" not in full["mesh"]["generator"]["params"]
    # the base file is not touched
    assert "eta_bounds" not in yaml.safe_load(base.read_text())["mesh"]["generator"]["params"]


def test_make_case_refuses_an_eta_lo_outside_the_open_interval(tmp_path):
    base = tmp_path / "solid.yaml"
    base.write_text(yaml.safe_dump({"mesh": {"generator": {"params": {"chord_divisions": 20}}}}))
    for bad in (-0.1, 1.0, 1.5):
        with pytest.raises(ValueError):
            T.make_case(base, tmp_path / "c", n=20, eta_lo=bad)


def test_gate_reads_relative_difference_to_the_reference_with_boundary_included():
    assert T.gate_rel(4.0, 5.0, 0.25)["pass"] is True  # |d| / ref = 0.25 exactly: boundary passes
    assert T.gate_rel(4.0, 5.001, 0.25)["pass"] is False
    assert T.gate_rel(4.0, float("nan"), 0.25)["pass"] is False  # a NaN never passes


def test_panel_relative_removes_the_slab_rigid_motion_of_the_box():
    # two slabs (keys 94, 95); the box (cap) moves 10 mm in slab 94 and 40 mm in slab 95; the panel nodes move 15 / 25 and 50 mm
    un_panel = [15.0, 25.0, 50.0]
    slab_panel = [94, 94, 95]
    ref = {94: 10.0, 95: 40.0}
    rel = T.panel_relative(un_panel, slab_panel, ref)
    assert list(rel) == pytest.approx([5.0, 15.0, 10.0])
    # a slab without a box reference is refused: the number would silently include the rigid motion
    with pytest.raises(KeyError):
        T.panel_relative([1.0], [96], ref)


# ---------------------------------------------------------------------------------------------------------------- T89: span_aspect pass-through and output directory of the patch stage
def _base_case(tmp_path):
    base = tmp_path / "solid.yaml"
    base.write_text(yaml.safe_dump({"mesh": {"generator": {"type": "GmshBladeMesh", "params": {"chord_divisions": 20, "span_aspect": 1.0, "web_min_thickness": 0.001}}, "renumber": "rcm"}, "bem": {"precone": -4.0}}))
    return base


def test_case_file_sets_span_aspect_when_given_and_changes_nothing_else(tmp_path):
    base = _base_case(tmp_path)
    plain = yaml.safe_load(T.make_case(base, tmp_path / "plain", n=40, eta_lo=0.72).read_text())
    wide = yaml.safe_load(T.make_case(base, tmp_path / "wide", n=40, eta_lo=0.72, span_aspect=1.35).read_text())
    assert wide["mesh"]["generator"]["params"]["span_aspect"] == 1.35
    wide["mesh"]["generator"]["params"]["span_aspect"] = plain["mesh"]["generator"]["params"]["span_aspect"]
    assert wide == plain  # chord_divisions, eta_bounds, web floor, renumber, bem: all as without the option
    assert yaml.safe_load(base.read_text())["mesh"]["generator"]["params"]["span_aspect"] == 1.0  # the base file is not touched


def test_case_file_without_span_aspect_is_byte_identical_to_the_one_the_tool_always_wrote(tmp_path):
    base = _base_case(tmp_path)
    expected = yaml.safe_load(base.read_text())
    expected["mesh"]["generator"]["params"].update({"chord_divisions": 40, "eta_bounds": [0.72, 1.0]})
    out = T.make_case(base, tmp_path / "case", n=40, eta_lo=0.72)
    assert out.read_text() == yaml.safe_dump(expected)
    assert "span_aspect: 1.0" in out.read_text()  # the base value is kept, not rewritten


def test_case_file_refuses_a_span_aspect_the_mesher_cannot_use(tmp_path):
    base = _base_case(tmp_path)
    for bad in (0.0, -1.0, float("nan"), float("inf")):
        with pytest.raises(ValueError):
            T.make_case(base, tmp_path / "c", n=40, eta_lo=0.72, span_aspect=bad)
    assert not (tmp_path / "c").exists()  # nothing written for a refused value


def test_patch_command_passes_span_aspect_and_out_dir_and_keeps_the_t85_defaults(monkeypatch, tmp_path):
    seen = []
    monkeypatch.setattr(T, "cmd_patch", lambda a: seen.append(a) or 0)
    common = ["patch", "--tag", "x", "--n", "40", "--eta-lo", "0.72", "--base-case", "b.yaml", "--snap", "s"]
    assert T.main(common) == 0
    assert seen[-1].span_aspect is None and seen[-1].out_dir == T.OUT  # T85 behaviour: no option, outputs under logs/l5_twoway/t85
    assert T.main([*common, "--span-aspect", "1.35", "--out-dir", str(tmp_path / "o")]) == 0
    assert seen[-1].span_aspect == 1.35 and seen[-1].out_dir == tmp_path / "o"
