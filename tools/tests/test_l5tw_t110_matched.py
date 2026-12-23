"""L5 T110 (odd/tasks/l5-two-way.md T110, pre-set ``logs/l5_twoway/t110/README.md``): pure functions of ``tools/l5tw_t110_matched.py``.

Nothing here reads a run directory or a product of logs/ : the numbers are the stored T38 / T94 values quoted in README section 3 or synthetic; the decks are built
from a synthetic mini tree under ``tmp_path``.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t110_matched as M  # noqa: E402

# stored T38 means (`logs/l5_twoway/t38/means.json`, last revolution): README section 3
STORED = {
    "flex_bem_g_lc": {"thrust_MN": 2.19699, "power_MW": 15.2521, "tip_flap_m": 14.5091, "tip_edge_m": -1.5091, "tip_twist_deg": -3.6961},
    "rigid_bem_lc": {"thrust_MN": 2.53814, "power_MW": 16.4168},
    "flex_bem_g": {"thrust_MN": 2.20292, "power_MW": 15.3673, "tip_flap_m": 14.5687, "tip_edge_m": -1.5202, "tip_twist_deg": -3.6971},
    "rigid_bem": {"thrust_MN": 2.53459, "power_MW": 16.3475},
    "deck_flex_bem_g": {"thrust_MN": 2.20920, "power_MW": 15.4383, "tip_flap_m": 14.1520, "tip_edge_m": -1.2845, "tip_twist_deg": -3.3878},
    "deck_rigid_bem": {"thrust_MN": 2.53460, "power_MW": 16.3474},
}


# ---------------------------------------------------------------------------------------------------------------
# rows and the placement rule (README section 6)
# ---------------------------------------------------------------------------------------------------------------
def test_rows_carry_the_t94_values_and_resolutions():
    assert list(M.ROWS) == ["Z5", "Z6", "Z7", "Z8", "Z9b", "Z9c"] and M.CLASSED == ["Z5", "Z6", "Z8", "Z9b", "Z9c"]
    assert (M.ROWS["Z5"]["ours"], M.ROWS["Z5"]["zhou"], M.ROWS["Z5"]["rho"]) == (-11.5427, -13.0435, 0.2)
    assert (M.ROWS["Z6"]["ours"], M.ROWS["Z6"]["zhou"], M.ROWS["Z6"]["rho"]) == (-6.8471, -8.3799, 0.2)
    assert (M.ROWS["Z8"]["ours"], M.ROWS["Z8"]["zhou"], M.ROWS["Z8"]["rho"]) == (-1.3919, -1.22, 0.05)
    assert (M.ROWS["Z9b"]["ours"], M.ROWS["Z9b"]["zhou"], M.ROWS["Z9b"]["rho"]) == (-3.3320, -3.60, 0.17)
    assert (M.ROWS["Z9c"]["ours"], M.ROWS["Z9c"]["zhou"], M.ROWS["Z9c"]["rho"]) == (-3.3156, -3.60, 0.17)
    assert M.ROWS["Z7"]["rho"] == 0.24 and M.ROWS["Z7"]["info_only"]  # flap: printed, never classed


def test_split_is_ours_minus_carrier_and_carrier_minus_zhou_and_sums_to_the_gap():
    s = M.split(ours=-11.5427, zhou=-13.0435, m=-13.1932)
    assert s["G"] == pytest.approx(1.5008, abs=1e-9)
    assert s["A"] == pytest.approx(1.6505, abs=1e-9)
    assert s["B"] == pytest.approx(-0.1497, abs=1e-9)
    assert s["A"] + s["B"] == pytest.approx(s["G"], abs=1e-12)


@pytest.mark.parametrize(
    ("ours", "zhou", "m", "rho", "want"),
    [
        (-11.5427, -13.0435, -13.1932, 0.2, "PLACED-OURS"),  # Z5 prediction: |B| 0.15 <= 0.2 < A 1.65
        (-6.8471, -8.3799, -6.6596, 0.2, "PLACED-BETWEEN"),  # Z6 prediction: |A| 0.1875 <= 0.2 < B 1.72
        (-1.3919, -1.22, -1.2734, 0.05, "SPLIT"),  # Z8 prediction: A -0.1185, B -0.0534, both beyond 0.05, the sign of G
        (-3.3320, -3.60, -3.3868, 0.17, "PLACED-BETWEEN"),  # Z9b prediction: A +0.0548, B +0.2132
        (-3.3156, -3.60, -3.3868, 0.17, "PLACED-BETWEEN"),  # Z9c prediction
        (-6.8471, -8.3799, -6.6000, 0.2, "OPPOSED"),  # A -0.2471 against G +1.5328: a cancelling pair, never netted
        (1.0, 0.0, 0.5, 0.6, "UNRESOLVED"),  # |A| = 0.5 and |B| = 0.5, both inside 0.6
    ],
)
def test_placement_classes(ours, zhou, m, rho, want):
    assert M.placement(ours, zhou, m, rho) == want


def test_placement_boundary_is_within_the_resolution():
    # |B| exactly rho counts as within (<= rho); the class is PLACED-OURS
    assert M.placement(2.0, 0.0, 0.5, 0.5) == "PLACED-OURS"  # A 1.5, B 0.5
    assert M.placement(2.0, 0.0, 0.4999, 0.5) == "PLACED-OURS"
    assert M.placement(2.0, 0.0, 0.5001, 0.5) == "SPLIT"  # B just beyond


def test_placement_refuses_a_gap_inside_the_resolution():
    with pytest.raises(ValueError, match="resolution"):
        M.placement(1.0, 0.9, 0.95, 0.2)


# ---------------------------------------------------------------------------------------------------------------
# arithmetic on the means
# ---------------------------------------------------------------------------------------------------------------
def test_delta_pct_is_flex_over_rigid_minus_one_in_percent():
    # inputs are the 6-digit means as printed in README section 3 (the stored 16-digit values give -13.4408 / -7.0941): 5e-4 pp covers the print rounding
    assert M.delta_pct(2.19699, 2.53814) == pytest.approx(-13.4408, abs=5e-4)
    assert M.delta_pct(15.2521, 16.4168) == pytest.approx(-7.0941, abs=5e-4)
    assert M.delta_pct(1.0, 1.0) == 0.0


def test_row_values_reads_thrust_power_tip_rows_from_last_revolution_means():
    new = {"deck_g_lc": {"last": {"thrust_MN": 2.2, "power_MW": 15.0, "tip_flap_m": 14.1, "tip_edge_m": -1.27, "tip_twist_deg": -3.39}}}
    rigid = {"thrust_MN": 2.5, "power_MW": 16.0}
    v = M.row_values(new["deck_g_lc"], rigid)
    assert v["Z5"] == pytest.approx(100 * (2.2 / 2.5 - 1))
    assert v["Z6"] == pytest.approx(100 * (15.0 / 16.0 - 1))
    assert (v["Z7"], v["Z8"], v["Z9b"], v["Z9c"]) == (14.1, -1.27, -3.39, -3.39)  # BeamDyn tip node; both torsion rows read the one OpenFAST value


def test_prediction_is_the_stored_tight_deck_plus_the_stored_scheme_offset_of_style_2():
    """README section 3: M_pred = stored tight deck + (style 2 loose - style 2 tight); the values of the table there."""
    stored = {k: {"last": v} for k, v in STORED.items()}
    p = M.predict(stored)
    assert p["Z5"] == pytest.approx(-13.193, abs=2e-3) and p["Z6"] == pytest.approx(-6.660, abs=2e-3)
    assert p["Z7"] == pytest.approx(14.092, abs=1e-3) and p["Z8"] == pytest.approx(-1.2734, abs=1e-4)
    assert p["Z9b"] == pytest.approx(-3.3868, abs=1e-4) and p["Z9c"] == p["Z9b"]


def _rec(last, t_end=60.0, normal=True):
    return {"last": last, "prev": dict(last), "t_end": t_end, "terminated_normally": normal}


def test_report_excludes_an_incomplete_run_and_reads_the_bracket_from_the_complete_ones():
    stored = {k: _rec(v) for k, v in STORED.items()}
    deck = dict(STORED["deck_flex_bem_g"])
    rigid = dict(STORED["rigid_bem_lc"])
    new = {
        "deck_g_lc": _rec(deck),
        "deck_r_lc": _rec(rigid),
        "deck_g_lc_d015": _rec({**deck, "thrust_MN": deck["thrust_MN"] * 0.9985, "power_MW": deck["power_MW"] * 0.99}),
        "deck_r_lc_d015": _rec(rigid),
        "deck_g_lc_d020": _rec({**deck, "thrust_MN": 0.1}, t_end=12.0, normal=False),  # BeamDyn gave up: not a point
        "deck_r_lc_d020": _rec(rigid),
    }
    rep = M.build_report(new, stored)
    assert "deck_g_lc_d020" not in rep["cases"] and "deck_g_lc_d020" in rep["incomplete"]
    assert rep["lag"]["Z5"]["not_available"] == ["deck_g_lc_d020"] and [dt for dt, _ in rep["lag"]["Z5"]["points"]] == [0.015]
    assert rep["lag"]["Z6"]["reading"] == "SCHEME-SENSITIVE"  # power -1 % of the flexible value: beyond 0.2 pp
    assert rep["cases"]["deck_g_lc"]["rows"]["Z5"]["T104_class_unchanged"] == "NOT EXPLAINED"
    assert rep["cases"]["deck_g_lc"]["rows"]["Z7"].get("placement") is None  # the flap row is information only
    assert rep["gates"]["G4"]["deck_g_lc_d020"]["ok"] is False and rep["gates"]["G4"]["deck_g_lc"]["ok"] is True


def test_diff_decks_lists_the_differing_lines_of_each_file(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    for d in (a, b):
        d.mkdir()
        (d / "same.dat").write_text("x\ny\n")
    (a / "run.fst").write_text("1   ModCoupling  - c\n0.01   DT  - d\n")
    (b / "run.fst").write_text("3   ModCoupling  - c\n0.01   DT  - d\n")
    got = M.diff_decks(a, b)
    assert list(got) == ["run.fst"] and got["run.fst"] == [(1, "1   ModCoupling  - c", "3   ModCoupling  - c")]
    (b / "only_in_b.dat").write_text("z\n")
    assert "only_in_b.dat" in M.diff_decks(a, b)


def test_lag_reading_uses_the_resolution_of_the_row():
    assert M.lag_reading(-13.19, [(0.015, -13.40), (0.020, -13.55)], 0.2) == "SCHEME-SENSITIVE"  # -0.36 beyond 0.2 at 0.020
    assert M.lag_reading(-13.19, [(0.015, -13.25), (0.020, -13.30)], 0.2) == "SCHEME-INSENSITIVE"  # -0.11 at most
    assert M.lag_reading(-13.19, [(0.015, -13.25), (0.020, None)], 0.2) == "SCHEME-INSENSITIVE"  # a failed run is not a point; stated by the report, not here


def test_reproduction_gate_is_relative():
    ok = M.gate_reproduce({"thrust_MN": 2.19699 * (1 + 5e-6), "power_MW": 15.2521}, STORED["flex_bem_g_lc"], 1e-5, ("thrust_MN", "power_MW"))
    assert ok["ok"] and ok["max_rel"] == pytest.approx(5e-6, rel=1e-6)
    bad = M.gate_reproduce({"thrust_MN": 2.19699 * (1 + 2e-5), "power_MW": 15.2521}, STORED["flex_bem_g_lc"], 1e-5, ("thrust_MN", "power_MW"))
    assert not bad["ok"]


# ---------------------------------------------------------------------------------------------------------------
# the case table and the decks (README section 7; synthetic mini tree)
# ---------------------------------------------------------------------------------------------------------------
def test_case_table_is_the_nine_pre_set_cases():
    t = M.case_table()
    assert list(t) == ["s2_g_lc", "deck_g_lc", "deck_r_lc", "s0_g_lc", "s0r_g_lc", "deck_g_lc_d015", "deck_r_lc_d015", "deck_g_lc_d020", "deck_r_lc_d020"]
    assert t["deck_g_lc"] == {"structure": "flex", "table": "deck", "gravity": True, "dt": 0.01}
    assert t["deck_r_lc"] == {"structure": "rigid", "table": "deck", "gravity": False, "dt": 0.01}
    assert t["s2_g_lc"]["table"] == "s2" and t["s0_g_lc"]["table"] == "s0" and t["s0r_g_lc"]["table"] == "s0r"
    assert [(n, t[n]["dt"]) for n in t if "_d0" in n] == [("deck_g_lc_d015", 0.015), ("deck_r_lc_d015", 0.015), ("deck_g_lc_d020", 0.02), ("deck_r_lc_d020", 0.02)]
    assert all(s["gravity"] is False for n, s in t.items() if s["structure"] == "rigid")  # a x1e3 blade: gravity off, as the stored rigid twins
    assert all(s["gravity"] is True for n, s in t.items() if s["structure"] == "flex")


def _kv(text: str, key: str) -> str:
    line = next(ln for ln in text.splitlines() if ln.split()[1:2] == [key])
    return line.split()[0]


@pytest.fixture
def tree(tmp_path, monkeypatch):
    """A synthetic T3 / openfast / table tree with just the keys ``T38.write_deck`` and the T110 post-edit touch."""
    import l5tw_t38_fluid_term as T38

    ofd = tmp_path / "l5_twoway"
    t3 = ofd / "t3"
    for d in ("flex", "rigid", "common"):
        (t3 / d).mkdir(parents=True)
    for d in ("flex", "rigid"):
        (t3 / d / "run.fst").write_text("60.0   TMax  - total\n0.01   DT  - step\n3   ModCoupling  - coupling\n0   Gravity  - g\n\"ES10.3E2\"   OutFmt  - fmt\n2   CompElast  - e\n")
        (t3 / d / "ElastoDyn.dat").write_text("-4.0   PreCone(1)  - c\n-4.0   PreCone(2)  - c\n-4.0   PreCone(3)  - c\n-6.0   ShftTilt  - t\n7.56   RotSpeed  - r\n0.0   BlPitch(1)  - p\n")
        (t3 / d / "BeamDyn.dat").write_text("BD\n")
        (t3 / d / "IEA-15-240-RWT_BeamDyn_blade.dat").write_text(f"sonata {d}\n")
    (ofd / "openfast" / "flex").mkdir(parents=True)
    (ofd / "openfast" / "rigid").mkdir(parents=True)
    (ofd / "openfast" / "flex" / "IEA-15-240-RWT_BeamDyn_blade.dat").write_text("deck flex\n")
    (ofd / "openfast" / "rigid" / "IEA-15-240-RWT_BeamDyn_blade.dat").write_text("deck rigid\n")
    ad = ofd / "t5d" / "of_flex"
    ad.mkdir(parents=True)
    (ad / "AeroDyn15.dat").write_text("1   Wake_Mod  - w\n")
    tables = {}
    for k in ("s2", "s0", "s0r"):
        tables[k] = tmp_path / f"table_{k}.dat"
        tables[k].write_text(f"table {k}\n")
    monkeypatch.setattr(T38, "OFD", ofd)
    monkeypatch.setattr(T38, "T3", t3)
    monkeypatch.setattr(T38, "AD_BASE", ad / "AeroDyn15.dat")
    monkeypatch.setattr(M, "RUNS", ofd / "t110")
    monkeypatch.setattr(M, "TABLES", tables)
    return tmp_path


def test_deck_case_is_loose_gravity_on_cone_tilt_zero_and_uses_the_official_deck_blade(tree):
    spec = M.case_table()["deck_g_lc"]
    info = M.write_case("deck_g_lc", spec)
    d = M.RUNS / "deck_g_lc"
    fst = (d / "run.fst").read_text()
    assert _kv(fst, "ModCoupling") == "1" and _kv(fst, "Gravity") == "9.80665" and _kv(fst, "DT") == "0.010000" and _kv(fst, "TMax") == "60.00"
    ed = (d / "ElastoDyn.dat").read_text()
    assert [_kv(ed, k) for k in ("PreCone(1)", "PreCone(2)", "PreCone(3)", "ShftTilt")] == ["0.0"] * 4 and _kv(ed, "RotSpeed") == "7.56"
    assert (d / "IEA-15-240-RWT_BeamDyn_blade.dat").read_text() == "deck flex\n"  # `openfast/flex`: the file of the stored deck_flex_bem_g
    assert info["table"] == "deck" and info["sha256"]["run.fst"] == M.T38.D.sha256(d / "run.fst")


def test_rigid_deck_case_is_gravity_off_and_the_x1e3_deck_blade(tree):
    M.write_case("deck_r_lc", M.case_table()["deck_r_lc"])
    d = M.RUNS / "deck_r_lc"
    assert _kv((d / "run.fst").read_text(), "Gravity") == "0.0"
    assert (d / "IEA-15-240-RWT_BeamDyn_blade.dat").read_text() == "deck rigid\n"


@pytest.mark.parametrize(("name", "dt"), [("deck_g_lc_d015", "0.015000"), ("deck_g_lc_d020", "0.020000"), ("s2_g_lc", "0.010000")])
def test_glue_step_is_the_only_extra_edit_of_the_bracket_cases(tree, name, dt):
    M.write_case(name, M.case_table()[name])
    fst = (M.RUNS / name / "run.fst").read_text()
    assert _kv(fst, "DT") == dt and _kv(fst, "ModCoupling") == "1" and _kv(fst, "TMax") == "60.00"


def test_sonata_tables_replace_only_the_blade_file(tree):
    for name, table in (("s0_g_lc", "s0"), ("s0r_g_lc", "s0r"), ("s2_g_lc", "s2")):
        info = M.write_case(name, M.case_table()[name])
        blade = (M.RUNS / name / "IEA-15-240-RWT_BeamDyn_blade.dat").read_text()
        assert blade == f"table {table}\n"
        assert info["blade_source"] == str(M.TABLES[table]) and info["blade_sha256"] == M.T38.D.sha256(M.TABLES[table])


def test_decks_of_two_tables_differ_only_in_the_blade_file(tree):
    M.write_case("s2_g_lc", M.case_table()["s2_g_lc"])
    M.write_case("s0_g_lc", M.case_table()["s0_g_lc"])
    a, b = M.RUNS / "s2_g_lc", M.RUNS / "s0_g_lc"
    differing = sorted(p.name for p in a.glob("*.dat") if p.read_bytes() != (b / p.name).read_bytes())
    assert differing == ["IEA-15-240-RWT_BeamDyn_blade.dat"]
    assert (a / "run.fst").read_text() == (b / "run.fst").read_text()


def test_a_missing_table_file_is_refused(tree):
    M.TABLES["s0r"].unlink()
    with pytest.raises(FileNotFoundError, match="s0r"):
        M.write_case("s0r_g_lc", M.case_table()["s0r_g_lc"])
