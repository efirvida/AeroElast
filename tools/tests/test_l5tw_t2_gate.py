"""L5 two-way T2 / S2 S6: the one-way gate tools (``tools/l5tw_t2_run.py`` blade splice, ``tools/l5tw_t2_verdict.py`` quantities and verdicts).

Synthetic inputs with known answers: a linear shell twist profile against BeamDyn profiles that differ by a known factor, so the relative
differences, the r/R interpolation, the profile norms and the pass / red / cause logic are checked against closed forms.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import l5tw_t2_run as RUN  # noqa: E402
import l5tw_t2_verdict as V  # noqa: E402

REPO = TOOLS.parent
SONATA_BLADE = REPO / "logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat"
DECK_BLADE = REPO / "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat"


# --- blade splice ----------------------------------------------------------------------------------------------------------------


def _blade(header_tag, etas, scale):
    k = "\n".join("\t " + " \t ".join(f"{scale * (i + 1):.6e}" for i in range(6)) for _ in range(6))
    body = "\n".join(f"\t {e:.6f} \n{k}\n\n{k}\n" for e in etas)
    return f"title {header_tag}\n{len(etas)}   station_total\n 0   damp_flag\n ---- DISTRIBUTED PROPERTIES ----\n{body}"


def test_splice_keeps_the_deck_header_and_takes_the_sonata_block():
    deck, son = _blade("deck", [0.0, 0.5, 1.0], 1.0), _blade("SONATA", [0.0, 0.5, 1.0], 2.0)
    out = RUN.splice_blade(deck, son)
    assert out.startswith("title deck\n3   station_total\n 0   damp_flag\n")
    assert "SONATA" not in out
    assert out.split("DISTRIBUTED PROPERTIES ----\n", 1)[1] == son.split("DISTRIBUTED PROPERTIES ----\n", 1)[1]


def test_splice_rejects_a_different_station_count_and_a_missing_marker():
    deck = _blade("deck", [0.0, 0.5, 1.0], 1.0)
    with pytest.raises(ValueError, match="station count"):
        RUN.splice_blade(deck, _blade("SONATA", [0.0, 1.0], 2.0))
    with pytest.raises(ValueError, match="DISTRIBUTED PROPERTIES"):
        RUN.splice_blade(deck, "no marker here\n")


@pytest.mark.skipif(not SONATA_BLADE.exists(), reason="logs/ (untracked) holds the T3 SONATA blade")
def test_splice_of_the_real_files_keeps_the_station_grid_and_only_the_matrices_change():
    import twist_p1 as tp

    out = RUN.splice_blade(DECK_BLADE.read_text(), SONATA_BLADE.read_text())
    tmp = Path(__import__("tempfile").mkdtemp())
    try:
        f = tmp / "b.dat"
        f.write_text(out)
        eta, K, _ = tp.parse_blade(f)
        eta_d, K_d, _ = tp.parse_blade(DECK_BLADE)
        eta_s, K_s, _ = tp.parse_blade(SONATA_BLADE)
    finally:
        f.unlink(missing_ok=True)
        tmp.rmdir()
    assert np.array_equal(eta, eta_d) and np.array_equal(eta, eta_s)
    assert np.array_equal(K, K_s) and not np.allclose(K, K_d)


# --- relative differences, interpolation, profile --------------------------------------------------------------------------------


def _strips(n=40, tw_slope=-0.05, hub=4.0):
    z = np.linspace(2.0, 117.0, n)
    r = z + hub
    return {"z": z.tolist(), "r": r.tolist(), "twist_mesh_deg": (tw_slope * z).tolist(), "n_nan": 0}


def _bd(factor, scale_u=1.0, n=53, tw_slope=-0.05):
    z = np.linspace(0.0, 117.0, n)
    u = np.column_stack([scale_u * 1.5 * np.ones(n), scale_u * 17.0 * np.ones(n), np.zeros(n)])
    return {"z": z.tolist(), "u": u.tolist(), "twist_rad": np.deg2rad(factor * tw_slope * z).tolist()}


def test_rel_is_shell_over_beamdyn_minus_one():
    assert V.rel(1.1, 1.0) == pytest.approx(0.1)
    assert V.rel(0.8, 1.0) == pytest.approx(-0.2)


def test_twist_at_uses_strip_radius_over_tip_radius_and_the_z_of_that_radius():
    s = _strips()
    R = s["r"][-1]
    bd = _bd(1.25)
    t = V.twist_at(s, bd["z"], np.rad2deg(bd["twist_rad"]), 0.95)
    z0 = 0.95 * R - 4.0
    assert t["r_m"] == pytest.approx(0.95 * R) and t["z_m"] == pytest.approx(z0)
    assert t["shell_deg"] == pytest.approx(-0.05 * z0)
    assert t["bd_deg"] == pytest.approx(1.25 * -0.05 * z0)
    assert t["rel"] == pytest.approx(1 / 1.25 - 1.0)
    assert t["delta_deg"] == pytest.approx(t["shell_deg"] - t["bd_deg"])


def test_profile_metrics_select_r_over_R_le_095_and_skip_nan():
    s = _strips()
    s["twist_mesh_deg"][3] = float("nan")
    bd = _bd(1.25)
    m = V.profile_metrics(s, bd["z"], np.rad2deg(bd["twist_rad"]))
    r = np.asarray(s["r"])
    sel = (r <= 0.95 * r[-1] + 1e-9) & np.isfinite(s["twist_mesh_deg"])
    assert m["n_strips"] == int(sel.sum()) and m["n_strips"] < len(r) - 1
    assert m["z_max_m"] <= 0.95 * r[-1] - 4.0 + 1e-9
    assert m["rel_l2"] == pytest.approx(abs(1 / 1.25 - 1.0))
    assert m["integral_ratio"] == pytest.approx(1 / 1.25 - 1.0)
    assert m["max_abs_delta_deg"] == pytest.approx(0.05 * 0.25 * m["z_max_m"], rel=1e-9)  # |-0.05 z (1 - 1.25)| at the outermost strip
    assert m["z_at_max_m"] == pytest.approx(m["z_max_m"])


def test_interp_refuses_extrapolation():
    with pytest.raises(ValueError):
        V.interp([0.0, 1.0], [0.0, 1.0], 2.0)


# --- verdicts ----------------------------------------------------------------------------------------------------------------


def test_verdict_pass_red_and_boundary():
    assert V.verdict({"deck": 0.049, "sonata": -0.05})["overall"] == "pass"
    assert V.verdict({"deck": 0.0501, "sonata": 0.0})["overall"] == "pass vs one blade only"
    assert V.verdict({"deck": 0.0501, "sonata": 0.0})["cause_hint"].startswith("input")
    v = V.verdict({"deck": 0.2, "sonata": -0.1})
    assert v["overall"] == "red" and v["cause_hint"].startswith("model form")
    assert V.verdict({"deck": 0.01, "sonata": 0.02})["cause_hint"] is None


def test_verdict_twist_bands_decide_the_cause_of_a_red():
    rels, d = {"deck": 0.2, "sonata": 0.1}, {"deck": 0.15, "sonata": 0.1}
    v = V.verdict(rels, abs_delta_deg=d, bands_deg={"mesh": 0.18, "o3": 0.9})
    assert v["overall"] == "red" and v["cause_hint"].startswith("mesh band")
    d2 = {"deck": 0.5, "sonata": 0.1}
    v = V.verdict(rels, abs_delta_deg=d2, bands_deg={"mesh": 0.18, "o3": 0.9})
    assert v["cause_hint"].startswith("model form inside the l3-v2 o3")
    v = V.verdict(rels, abs_delta_deg={"deck": 1.5, "sonata": 0.1}, bands_deg={"mesh": 0.18, "o3": 0.9})
    assert v["cause_hint"] == "model form (red against both blades)"


# --- whole realisation + T20 equality check ----------------------------------------------------------------------------------------


def _run_r(strips):
    return {"tip_flap_y_m": 16.81, "tip_edge_x_m": 1.565, "tip_twist_mesh_deg": -5.0, "strips": strips,
            "work_half_f_u_J": 2.8e6, "W_shell": 2.8e6, "cases": {"deformed": {"torque": 1.0e7}}, "load_resultant_N": [1.0, 2.0, 3.0]}


def test_realisation_table_signs_and_values():
    s = _strips()
    bd_r = {"deck": _bd(1.0, 1.0), "sonata": _bd(1.25, 1.1)}
    q = V.realisation_table(_run_r(s), bd_r, mesh_band_deg=0.18)
    assert q["tip_flap_m"]["rel"]["deck"] == pytest.approx(16.81 / 17.0 - 1.0)
    assert q["tip_flap_m"]["rel"]["sonata"] == pytest.approx(16.81 / (1.1 * 17.0) - 1.0)
    assert q["tip_edge_m"]["rel"]["deck"] == pytest.approx(1.565 / 1.5 - 1.0)
    assert q["tip_edge_m"]["verdict"]["overall"] == "pass vs one blade only"  # deck +4.3 %, SONATA 1.565/1.65 = -5.2 %
    assert q["twist_095_deg"]["rel"]["deck"] == pytest.approx(0.0, abs=1e-12)
    assert q["twist_095_deg"]["verdict"]["per_blade"] == {"deck": "pass", "sonata": "red"}
    assert q["twist_profile_le_095"]["rel"]["deck"] == pytest.approx(0.0, abs=1e-12)
    assert q["twist_095_deg"]["bands_deg"] == {"mesh": 0.18, "o3": V.O3_BAND_DEG}
    assert set(q["twist_fractions"]) == {f"{f:g}" for f in V.FRACTIONS}


def test_t20_check_is_zero_for_identical_runs_and_flags_a_moved_number():
    s = _strips()
    base = {"mesh": "m", "n_nodes": 10, "revision": "x", "realisations": {t: _run_r(s) for t in V.REALISATIONS}}
    import copy

    assert V.t20_check(base, copy.deepcopy(base))["max_relative_difference"] == 0.0
    moved = copy.deepcopy(base)
    moved["realisations"]["wall_flow"]["tip_flap_y_m"] *= 1.001
    c = V.t20_check(moved, base)
    assert c["max_relative_difference"] == pytest.approx(1e-3, rel=1e-6)


def test_mesh_band_is_the_n20_minus_n30_twist_difference():
    summ = {"wall_flow": {"20": {"tw95": -3.85}, "30": {"tw95": -3.667}}, "min_norm": {"20": {"tw95": -3.274}, "30": {"tw95": -3.212}}}
    b = V.mesh_band(summ)
    assert b["wall_flow"] == pytest.approx(0.183) and b["min_norm"] == pytest.approx(0.062)


def test_read_variants_compare_every_stored_read_against_the_same_beamdyn():
    s = _strips()
    bd_r = {"deck": _bd(1.0), "sonata": _bd(1.25)}
    run_r = _run_r(s)
    run_r["tangent_reads"] = {"tangent_def": {"theta_deg": [1.25 * v for v in s["twist_mesh_deg"]]}, "tangent_ref": {"tz": [1.0]}}
    run_r["bending_leak_rated"] = {"max_abs_leak_deg": 0.3}
    rv = V.read_variants(run_r, bd_r)
    assert set(rv) == {"z_fit", "tangent_def", "bending_leak_max_abs_deg"}
    assert rv["z_fit"]["deck"]["profile"]["rel_l2"] == pytest.approx(0.0, abs=1e-12)
    assert rv["tangent_def"]["sonata"]["profile"]["rel_l2"] == pytest.approx(0.0, abs=1e-12)  # 1.25 x shell = the SONATA profile
    assert rv["tangent_def"]["deck"]["tw095"]["rel"] == pytest.approx(0.25)
    assert rv["bending_leak_max_abs_deg"] == 0.3
