"""L5 T75 (logs/l5_twoway/t75/README.md 0.3, 1): the reading helpers of ``tools/l5tw_t75_read.py`` pinned on hand cases (records, gates of reproduction, the three-term rows, group and compliance tables, the
nonlinearity series, the flap-driven fractions)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t68_bd as B68  # noqa: E402
import l5tw_t75_read as R  # noqa: E402

R_ROTOR, R_HUB = R.SP.R_ROTOR, R.SP.R_HUB


def _prof(scale=1.0):
    z = np.linspace(0.0, 117.0, 51)
    return z, scale * (z / 117.0) ** 2 * 15.0, -scale * (z / 117.0) ** 2 * 1.5, -scale * (z / 117.0) * 4.0


def test_record_reads_the_stations_by_interpolation_and_keeps_the_tip_arguments():
    z, flap, edge, tw = _prof()
    rec = R.record(z, flap, edge, tw, tip_flap=14.9, tip_edge=-1.49)
    assert rec["tip_flap"] == 14.9 and rec["tip_edge"] == -1.49
    zq = 0.8 * R_ROTOR - R_HUB
    assert rec["twist"]["0.8"] == pytest.approx(np.interp(zq, z, tw)) and rec["flap"]["0.6"] == pytest.approx(np.interp(0.6 * R_ROTOR - R_HUB, z, flap))
    assert set(rec["twist"]) == {"0.6", "0.8", "0.95"}


def test_read_vector_has_the_five_reads_of_the_three_term_rows_in_order():
    z, flap, edge, tw = _prof()
    rec = R.record(z, flap, edge, tw, tip_flap=1.0, tip_edge=2.0)
    v = R.read_vector(rec)
    assert R.READS == ("tip_flap", "tip_edge", "tw_0.6", "tw_0.8", "tw_0.95")
    assert v.shape == (5,) and v[0] == 1.0 and v[1] == 2.0 and v[2] == pytest.approx(rec["twist"]["0.6"])


def test_increment_is_the_total_minus_the_base_read_by_read():
    z, flap, edge, tw = _prof()
    a = R.record(z, flap, edge, tw, 15.0, -1.5)
    b = R.record(z, 0.1 * flap, 0.1 * edge, 0.1 * tw, 1.5, -0.15)
    inc = R.increment(a, b)
    assert inc == pytest.approx(R.read_vector(a) - R.read_vector(b))


def test_reproduction_gate_uses_the_absolute_difference_of_every_read_of_every_structure():
    stored = {"shell": np.array([1.0, 2.0, 3.0, 4.0, 5.0]), "BDlin": np.array([1.0, 2.0, 3.0, 4.0, 5.0])}
    new = {"shell": stored["shell"] + 5e-7, "BDlin": stored["BDlin"].copy()}
    g = R.reproduction_gate(new, stored, 1e-6)
    assert g["pass"] is True and g["max_abs"] == pytest.approx(5e-7)
    new["BDlin"][3] += 2e-6
    g = R.reproduction_gate(new, stored, 1e-6)
    assert g["pass"] is False and g["worst"] == "BDlin"
    with pytest.raises(ValueError, match="structures"):
        R.reproduction_gate({"shell": np.zeros(5)}, stored, 1e-6)


def test_profile_gate_is_relative_to_the_largest_stored_value():
    stored = {"flap": np.array([0.0, 5.0, 10.0]), "edge": np.array([0.0, -0.5, -1.0])}
    new = {"flap": np.array([0.0, 5.0, 10.0 + 5e-6]), "edge": np.array([0.0, -0.5, -1.0])}
    g = R.profile_gate(new, stored, 1e-6)
    assert g["pass"] is True and g["max_rel"] == pytest.approx(5e-7)
    new["edge"][1] = -0.5 - 1e-5
    assert R.profile_gate(new, stored, 1e-6)["pass"] is False
    with pytest.raises(ValueError, match="shape"):
        R.profile_gate({"flap": np.zeros(2)}, {"flap": np.zeros(3)}, 1e-6)


def test_rel_l2_of_a_field_against_its_reference():
    ref = np.array([[3.0, 4.0, 0.0]])
    assert R.rel_l2(ref + np.array([[0.0, 0.0, 0.5]]), ref) == pytest.approx(0.1)


def test_row_terms_agree_with_the_t68_split_for_every_read():
    shell, lin, nl, of = (np.array(v, float) for v in ([14.1, -1.29, -0.43, -2.4, -5.1], [15.2, -1.35, -0.66, -2.03, -3.37], [14.9, -1.39, -0.90, -2.43, -3.82], [15.0, -1.42, -0.91, -2.41, -3.67]))
    rows = R.row_terms(shell, lin, nl, of)
    assert list(rows) == list(R.READS)
    for i, k in enumerate(R.READS):
        ref = B68.gap_terms(shell[i], lin[i], nl[i], of[i])
        assert rows[k] == pytest.approx(ref)


def test_nonlinear_series_gives_d_of_s_against_the_zero_load_limit_per_read():
    lin_a, lin_b = np.array([2.0 + 0.4 * 0.005]), np.array([2.0 + 0.4 * 0.01])
    totals = {s: np.array([2.0 + 0.4 * s + 0.1 * s**2]) for s in (-1.0, -0.5, 0.5, 1.0, 1.5)}
    out = R.nonlinear_series(totals, lin_a, 0.005, lin_b, 0.01)
    assert out["lin0"] == pytest.approx([2.0])
    assert out["s"] == [-1.0, -0.5, 0.5, 1.0, 1.5]
    assert np.array(out["d"])[:, 0] == pytest.approx([0.4 * s + 0.1 * s**2 for s in out["s"]])


def test_rho_table_is_shell_over_beam_per_load_and_read():
    shell = {"uedge": np.array([0.0, 1.10, 0.0, 0.0, 0.0])}
    bd = {"uedge": np.array([0.0, 1.00, 0.0, 0.0, 0.0])}
    t = R.rho_table(shell, bd, reads=("tip_edge",))
    assert t["uedge"]["tip_edge"] == pytest.approx(1.10)
    shell0 = {"uedge": np.array([0.0, 1.0, 0.0, 0.0, 0.0])}
    bd0 = {"uedge": np.array([0.0, 1.0, 0.0, 0.0, 0.0])}
    with pytest.raises(ValueError, match="zero"):
        R.rho_table(shell0, bd0, reads=("tw_0.6",))


def test_group_table_splits_each_read_by_group_and_sums_to_the_total():
    shell = {"cf": np.array([0, .1, .0, 0, 0]), "gx": np.array([0, .5, .2, 0, 0]), "gy": np.array([0, .05, 0, 0, 0]), "gz": np.array([0, .01, 0, 0, 0])}
    bd = {"cf": np.array([0, .09, .0, 0, 0]), "gx": np.array([0, .46, .1, 0, 0]), "gy": np.array([0, .05, 0, 0, 0]), "gz": np.array([0, .01, 0, 0, 0])}
    t = R.group_table(shell, bd, reads=("tip_edge", "tw_0.6"))
    assert t["tip_edge"]["total"] == pytest.approx(0.05) and t["tip_edge"]["mechanism"] == "gx"
    assert t["tw_0.6"]["terms"]["gx"] == pytest.approx(0.1) and t["tw_0.6"]["mechanism"] == "gx"


def test_flap_driven_table_gives_the_fraction_of_the_gap_and_of_the_linear_term():
    base_lin, pert_lin = np.array([0.0, -1.40, -0.60, 0.0, 0.0]), np.array([0.0, -1.37, -0.58, 0.0, 0.0])
    base_nl, pert_nl = np.array([0.0, -1.50, -0.90, 0.0, 0.0]), np.array([0.0, -1.46, -0.86, 0.0, 0.0])
    gap = np.array([0.0, 0.135, 0.47, 0.0, 0.0])
    lin_term = np.array([0.0, 0.066, 0.223, 0.0, 0.0])
    t = R.flap_driven_table(base_lin, pert_lin, base_nl, pert_nl, gap, lin_term, reads=("tip_edge", "tw_0.6"))
    assert t["tip_edge"]["phi_nonlinear"] == pytest.approx(0.04 / 0.135) and t["tip_edge"]["class_nonlinear"] == "PART"
    assert t["tip_edge"]["phi_linear"] == pytest.approx(0.03 / 0.066)
    assert t["tw_0.6"]["class_nonlinear"] == "NOT" and t["tw_0.6"]["phi_nonlinear"] == pytest.approx(0.04 / 0.47)
