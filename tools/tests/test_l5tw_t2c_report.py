"""L5 two-way T2 cause: the report logic (``tools/l5tw_t2c_report.py``) on a synthetic run JSON with known twist profiles.

The synthetic run has linear shell twists per channel (a, b, c; full = a + b + c) and BeamDyn twists that are scaled copies, so
the gap shares, the spread shares and the torsion closed form have exact answers."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t2c_report as P  # noqa: E402

N_STRIP = 53
Z = np.linspace(2.0, 116.0, N_STRIP)
R_RAD = Z + 3.97
READS = ("production", "plain_equal_affine", "chord_le_te", "tangent_def_equal")


def field(a, b, c):
    full = a + b + c
    out = {}
    for ch, y in (("full", full), ("a", a), ("b", b), ("c", c)):
        out[ch] = {"tip_flap_y_m": 1.0, "tip_edge_x_m": 0.1,
                   "reads_deg": {k: (y * (1.0 + 0.1 * i)).tolist() for i, k in enumerate(READS)},
                   "rigid_bin": {"z": Z.tolist(), "deg": y.tolist()}}
    out["additivity_max_abs_m"] = 0.0
    return out


def bd(y):
    z = np.linspace(0.0, 117.0, 51)
    return {"z": z.tolist(), "s0.01": {"u": [[0, 0, 0]] * 51, "twist_deg": np.interp(z, Z, y).tolist()},
            "s1": {"u": [[0, 0, 0]] * 51, "twist_deg": (1.2 * np.interp(z, Z, y)).tolist()}}


def realisation(c_scale):
    a, b = -1.0 * Z / 116, -0.5 * (Z / 116) ** 2
    c = c_scale * -0.3 * (Z / 116) ** 3
    st = {"z": Z.tolist(), "r": R_RAD.tolist(), "chord_dz_over_chord": [0.001] * N_STRIP}
    zs = np.arange(0.25, 116, 0.5)
    tab = {"eta": [0.0, 1.0], "z": [0.0, 117.0], "GJ": [5e8, 5e8]}
    states = {s: field(a, b, c) for s in ("rot", "parked")}
    W = {f"{i}|{j}": (1.0 if i == j == "full" else 0.0) for i in ("full", "a", "b", "c") for j in ("full", "a", "b", "c")}
    W["a|a"] = 0.9
    return {"load": {"strips_z": zs.tolist(), "strips_F_mesh": [[0.0, 1000.0, 0.0]] * len(zs), "strips_M_mesh": [[0.0, 0.0, -10.0]] * len(zs),
                     "norm": {"full": 1.0, "a": 0.8, "b": 0.1, "c": 0.5 * c_scale}},
            "strips": st, "fields": states, "W_half_fu_J": {"rot": W, "parked": W},
            "bd": {s: {ch: {bl: bd(y * (1.0 if bl == "sonata" else 1.1)) for bl in ("sonata", "deck")} for ch, y in (("full", a + b), ("a", a), ("b", b))}
                   for s in ("rot", "parked")},
            "bd_tables": {"sonata": tab, "deck": tab}}


def doc():
    kp = [[0.0, 0.0, 0.0], [0.0, 0.0, 117.0]]
    return {"N": 20, "mesh": "synthetic", "n_nodes": 1, "kp_bd": kp, "realisations": {"wall_flow": realisation(1.0), "min_norm": realisation(0.0)}}


def test_at_fractions_reads_the_strip_value_on_the_radius():
    R = realisation(0.0)
    y = np.linspace(0.0, -4.0, N_STRIP)  # linear in strip index
    v = P.at_fractions(R, y)
    r = np.array(R["strips"]["r"])
    for f in P.FRACTIONS:
        assert v[f] == pytest.approx(np.interp(f * r[-1], r, y))


def test_gap_shares_sum_to_one_and_the_spread_is_all_residual():
    s = P.summarise(doc())
    for st in ("rot", "parked"):
        sh = s["shares"][st]
        assert sum(sh["gap"]["wall_flow"]["share"].values()) == pytest.approx(1.0, abs=1e-9)
        assert sh["spread"]["share"]["c"] == pytest.approx(1.0, abs=1e-9)  # the realisations differ in c only
        assert sh["spread"]["share"]["a"] == pytest.approx(0.0, abs=1e-12)
        assert sh["gap"]["min_norm"]["share"]["c"] == pytest.approx(0.0, abs=1e-12)  # no residual in the min-norm field
    assert s["spread_fractions"]["a"][0.8] == pytest.approx(0.0, abs=1e-12)
    assert s["load_resultants"]["max_abs_dF_N"] == pytest.approx(0.0)


def test_read_ambiguity_is_the_range_of_the_rigid_exact_reads_and_excludes_the_chord_read():
    s = P.summarise(doc())
    r = s["reads"]["wall_flow"]["rot"]["a"]
    y95 = r["values"]["production"][0.95]
    # reads are y * (1, 1.1, 1.2, 1.3) for (production, plain, chord, tangent) and rigid_bin = y: range of {1, 1.1, 1.3, 1} y
    assert r["ambiguity_deg"][0.95] == pytest.approx(0.3 * abs(y95), rel=1e-9)


def test_torque_projection_and_the_closed_form_torsion_of_the_b_channel():
    R = realisation(0.0)
    kp = [[0.0, 0.0, 0.0], [0.0, 0.0, 117.0]]
    z, T = P.torque_along_tangent(R, kp)
    assert T == pytest.approx(-10.0)  # straight axis along z: the tangent is e_z, M_z = -10 N m per strip
    t = P.torsion_check(R, kp)
    # T(s) = -10 N m * 2 * (116 - s) per m (strips every 0.5 m), GJ = 5e8: phi(z) = -20 (116 z - z^2/2) / 5e8 rad
    zf = 0.6 * float(R["strips"]["r"][-1])
    z0 = float(np.interp(zf, R["strips"]["r"], R["strips"]["z"]))
    expect = np.rad2deg(-20.0 * (116.0 * z0 - z0**2 / 2) / 5e8)
    assert t["sonata"]["closed_form"][0.6] == pytest.approx(expect, rel=5e-3)


def test_predicted_dphi_closed_form_for_a_constant_gap_and_uniform_shear():
    z_rows = np.array([100.0])  # one strip load at z = 100: V(s) = 2000 N for s < 100, 0 above
    ph = P.predicted_dphi(np.array([50.0, 100.0, 110.0]), z_rows, np.array([2000.0]), np.array([0.0, 120.0]), np.array([4e8, 4e8]),
                          np.array([55.0, 100.0]), np.array([-0.1, -0.1]), hold_inboard=True, hold_outboard=True)
    # dD = -0.1 everywhere (held): phi(z) = +0.1 * 2000 * min(z, 100) / 4e8
    assert ph == pytest.approx([0.1 * 2000 * 50 / 4e8, 0.1 * 2000 * 100 / 4e8, 0.1 * 2000 * 100 / 4e8], rel=2e-3)
    zero = P.predicted_dphi(np.array([100.0]), z_rows, np.array([2000.0]), np.array([0.0, 120.0]), np.array([4e8, 4e8]),
                            np.array([55.0, 100.0]), np.array([-0.1, -0.1]), hold_inboard=False, hold_outboard=False)
    assert zero[0] == pytest.approx(0.1 * 2000 * 45 / 4e8, rel=5e-3)  # only z in [55, 100] contributes


def test_markdown_renders_every_section_for_the_synthetic_run():
    s = {"N20": P.summarise(doc())}
    md = P.markdown(s)
    for token in ("| full |", "| a |", "| b |", "| c (residual) |", "Torsion check", "Work split", "gap wall_flow"):
        assert token in md


def test_trend_table_has_one_row_per_run():
    s = {"N15": P.summarise(doc()), "N20": P.summarise(doc())}
    md = P.trend_markdown(s)
    assert md.count("\n| N15 (1) |") == 1 and md.count("\n| N20 (1) |") == 1
