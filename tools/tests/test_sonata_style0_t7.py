"""sonata-style0-adoption T7 (logs/sonata_style0/t7/README.md): pure helpers of ``tools/sonata_style0_t7.py``.

Decks as copies of the stored ones with only the blade file replaced (G-C2, G-K, G-S), the old-blade reproduction gate on the printed rows (G-C1), the pre-stated classes (README 5.3),
the Z5 / Z6 parts and the 8 D fluid-term rows (T38 README 14.4 rules, imported).  The OpenFAST and participant jobs are verified by their gates, not here."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import sonata_style0_t7 as T  # noqa: E402

MAT = "\t 1.0e+00 \t 2.0e+00 \t 3.0e+00 \t 4.0e+00 \t 5.0e+00 \t 6.0e+00"


def _blade(scale: float = 1.0) -> str:
    rows = [f"\t {1.0 * scale:.16e} \t 2.0e+00 \t 3.0e+00 \t 4.0e+00 \t 5.0e+00 \t 6.0e+00"] + [MAT] * 5
    return "\n".join(["header", " 2   station_total", "0.0", *rows, *rows, "1.0", *rows, *rows, ""])


def _deck(d: Path, blade: str, tmax: str = "318.00") -> None:
    d.mkdir(parents=True)
    (d / "run.fst").write_text(f"{tmax} TMax - Total run time (s)\n8.0 ChkptTime - Amount of time between creating checkpoint files\n")
    (d / "AeroDyn15.dat").write_text("ad\n")
    (d / "OLAF.dat").write_text("olaf\n")
    (d / "IEA-15-240-RWT_BeamDyn_blade.dat").write_text(blade)
    (d / "run.out").write_text("output that must never be copied\n")
    (d / "run.10.chkp").write_text("checkpoint that must never be copied\n")


# ------------------------------------------------------------------------------------------------------------
# decks: copy, replace the blade only (G-C2)
# ------------------------------------------------------------------------------------------------------------
def test_build_deck_copies_inputs_only_and_replaces_only_the_blade(tmp_path):
    src, new_blade = tmp_path / "stored", tmp_path / "new_blade.dat"
    _deck(src, _blade(1.0))
    new_blade.write_text(_blade(2.0))
    rec = T.build_deck(src, tmp_path / "new", blade=new_blade)
    assert sorted(p.name for p in (tmp_path / "new").iterdir()) == ["AeroDyn15.dat", "IEA-15-240-RWT_BeamDyn_blade.dat", "OLAF.dat", "run.fst"]  # no run.out, no checkpoint
    assert T.deck_diff(src, tmp_path / "new") == ["IEA-15-240-RWT_BeamDyn_blade.dat"]
    assert (tmp_path / "new/IEA-15-240-RWT_BeamDyn_blade.dat").read_text() == _blade(2.0)
    assert set(rec["sha256"]) == {"AeroDyn15.dat", "IEA-15-240-RWT_BeamDyn_blade.dat", "OLAF.dat", "run.fst"}
    assert (src / "IEA-15-240-RWT_BeamDyn_blade.dat").read_text() == _blade(1.0)  # the stored deck is untouched


def test_build_deck_refuses_an_existing_directory_and_leaves_it_alone(tmp_path):
    src = tmp_path / "stored"
    _deck(src, _blade())
    (tmp_path / "new").mkdir()
    (tmp_path / "new/keep.txt").write_text("x")
    with pytest.raises(FileExistsError):
        T.build_deck(src, tmp_path / "new")
    assert [p.name for p in (tmp_path / "new").iterdir()] == ["keep.txt"]


def test_prefix_deck_rewrites_only_tmax_and_chkpt_time(tmp_path):
    src = tmp_path / "stored"
    _deck(src, _blade())
    T.build_deck(src, tmp_path / "pre", tmax=4.0)
    assert (tmp_path / "pre/run.fst").read_text().splitlines() == ["4.0 TMax - Total run time (s)", "99999.0 ChkptTime - Amount of time between creating checkpoint files"]
    assert T.deck_diff(src, tmp_path / "pre") == ["run.fst"]


def test_deck_diff_names_a_file_missing_on_one_side(tmp_path):
    _deck(tmp_path / "a", _blade())
    _deck(tmp_path / "b", _blade())
    (tmp_path / "b/OLAF.dat").unlink()
    assert T.deck_diff(tmp_path / "a", tmp_path / "b") == ["OLAF.dat"]


# ------------------------------------------------------------------------------------------------------------
# G-S: the blade differs in the 6x6 matrix lines only
# ------------------------------------------------------------------------------------------------------------
def test_blade_gate_passes_when_only_matrix_lines_differ_and_fails_otherwise():
    ok = T.blade_matrix_only(_blade(1.0), _blade(2.0))
    assert ok["pass"] and ok["n_diff"] == 4 and ok["n_nonmatrix"] == 0  # the first row of each of the 4 matrices
    bad = T.blade_matrix_only(_blade(1.0), _blade(1.0).replace("header", "HEADER"))
    assert not bad["pass"] and bad["n_nonmatrix"] == 1
    short = T.blade_matrix_only(_blade(1.0), _blade(1.0) + "extra\n")
    assert not short["pass"]


def test_rigid_blade_is_the_stiffness_scaled_blade_of_the_decks_tool():
    import l5_twoway_openfast_deck as D

    assert T.rigid_blade(_blade(1.0), 1.0e3) == D.scale_bd_stiffness(_blade(1.0), 1.0e3)


# ------------------------------------------------------------------------------------------------------------
# G-C1: the old-blade deck reproduces the stored rows as text
# ------------------------------------------------------------------------------------------------------------
def _out(rows: list[list[str]], head: str = "preamble") -> str:
    return "\n".join([head, "Time  A  B", "(s)  (-)  (-)", *[" ".join(r) for r in rows], ""])


def test_compare_runs_passes_on_identical_rows_and_reads_only_the_prefix_of_the_stored_run(tmp_path):
    stored, new = tmp_path / "s.out", tmp_path / "n.out"
    stored.write_text(_out([["0.0", "1.0E+00", "2.0E+00"], ["0.01", "1.1E+00", "2.1E+00"], ["0.02", "1.2E+00", "2.2E+00"]], head="written 1"))
    new.write_text(_out([["0.0", "1.0E+00", "2.0E+00"], ["0.01", "1.1E+00", "2.1E+00"]], head="written 2"))  # the preamble (dates) may differ
    r = T.compare_runs(stored, new)
    assert r["pass"] and r["n_rows"] == 2 and r["n_diff_rows"] == 0 and r["max_rel"] == 0.0


def test_compare_runs_fails_on_one_changed_digit_and_reports_the_size(tmp_path):
    stored, new = tmp_path / "s.out", tmp_path / "n.out"
    stored.write_text(_out([["0.0", "1.0E+00", "2.0E+00"], ["0.01", "1.1E+00", "2.1E+00"]]))
    new.write_text(_out([["0.0", "1.0E+00", "2.0E+00"], ["0.01", "1.1E+00", "2.1000001E+00"]]))
    r = T.compare_runs(stored, new)
    assert not r["pass"] and r["n_diff_rows"] == 1 and r["max_rel"] == pytest.approx(1.0e-7 / 2.1, rel=1e-3)


def test_compare_runs_fails_when_the_new_run_has_more_rows_than_the_stored_one_or_other_channels(tmp_path):
    stored, new = tmp_path / "s.out", tmp_path / "n.out"
    stored.write_text(_out([["0.0", "1.0E+00", "2.0E+00"]]))
    new.write_text(_out([["0.0", "1.0E+00", "2.0E+00"], ["0.01", "1.1E+00", "2.1E+00"]]))
    assert not T.compare_runs(stored, new)["pass"]
    new.write_text(_out([["0.0", "1.0E+00", "2.0E+00"]]).replace("Time  A  B", "Time  A  C"))
    assert not T.compare_runs(stored, new)["pass"]


# ------------------------------------------------------------------------------------------------------------
# README 5.3: the classes
# ------------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize(
    "old, new, limit, expected",
    [
        (1.934489, 2.121, 0.2, "unchanged"),  # moved 0.1865 <= 0.2, same sign
        (1.934489, 2.1345, 0.2, "moved"),  # 0.2000 + 1e-5
        (-0.433674, -0.620, 0.2, "unchanged"),
        (0.210931, 0.165, 0.2, "unchanged"),
        (1.0, 0.2, 0.2, "moved"),
        (0.5, -0.5, 0.2, "sign changed"),  # both sides outside the limit
        (0.5, -0.1, 0.2, "crosses the resolution"),  # one side inside
        (0.05, -0.05, 0.2, "crosses the resolution"),
        (-0.3731, 0.0535, 0.05, "sign changed"),  # swap effects: limit 0.05
        (-0.3731, -0.3731, 0.05, "unchanged"),
        (-1.4668, -1.6789, 0.05, "moved"),
    ],
)
def test_classify_move_applies_the_prestated_classes(old, new, limit, expected):
    assert T.classify_move(old, new, limit) == expected


# ------------------------------------------------------------------------------------------------------------
# Z5 / Z6 parts (T86 convention) and the 8 D rows (T38 14.4 rules)
# ------------------------------------------------------------------------------------------------------------
def test_z_parts_reproduce_the_stored_t86_split_from_the_stored_means():
    flex = {"thrust_MN": 2.1960684137279594, "power_MW": 15.258054340050377}
    rigid = {"thrust_MN": 2.538137, "power_MW": 16.416756}
    z = T.z_parts({"D3": -11.542663386946606, "D1": -6.847112236342701}, {"D3": -13.043478260869552, "D1": -8.379888268156423}, flex, rigid)
    assert z["thrust"]["of"] == pytest.approx(-13.477152, abs=5e-6) and z["power"]["of"] == pytest.approx(-7.058043, abs=5e-6)
    assert z["thrust"]["part_a"] == pytest.approx(1.934489, abs=5e-6) and z["thrust"]["part_b"] == pytest.approx(-0.433674, abs=5e-6)
    assert z["power"]["part_a"] == pytest.approx(0.210931, abs=5e-6) and z["power"]["part_b"] == pytest.approx(1.321845, abs=5e-6)
    assert z["thrust"]["part_a"] + z["thrust"]["part_b"] == pytest.approx(-11.542663386946606 + 13.043478260869552)  # the gap is the sum of the parts


def _last(thrust, power, flap=0.0, edge=0.0, twist=0.0):
    return {"thrust_MN": thrust, "power_MW": power, "tip_flap_m": flap, "tip_edge_m": edge, "tip_twist_deg": twist}


def test_fc_rows_use_the_t38_definitions_and_mark_an_incomplete_run_instead_of_a_number():
    last = {"flex_bem_lc": _last(2.0, 15.0, 14.0, -1.5, -3.7), "rigid_bem_lc": _last(2.5, 16.0), "rigid_ed_w8": _last(2.6, 17.0), "rigid_ed_w8z": _last(2.5, 16.0),
            "flex_w8": _last(2.3, 15.6, 14.4, -1.55, -3.74), "flex_w8z": _last(2.2, 15.1, 14.0, -1.47, -3.73)}
    rows = T.fc_rows(last, complete={"flex_bem_lc", "rigid_bem_lc", "rigid_ed_w8", "rigid_ed_w8z", "flex_w8", "flex_w8z"})
    d_bem_thrust = 100 * (2.0 / 2.5 - 1)
    d_w8_thrust = 100 * (2.3 / 2.6 - 1)
    assert rows["delta_thrust"]["terms"]["w8"] == pytest.approx(d_bem_thrust - d_w8_thrust)  # BEM minus OLAF delta, pp
    assert rows["tip_flap"]["terms"]["w8"] == pytest.approx(14.0 - 14.4) and rows["tip_edge"]["terms"]["w8"] == pytest.approx(-1.55 - -1.5)
    assert rows["flex_power"]["terms"]["w8"] == pytest.approx(100 * (15.0 - 15.6) / 14.76)
    assert all(r["verdict"] in ("DOES", "DOES NOT", "NOT DECIDED") for r in rows.values())
    part = T.fc_rows(last, complete={"flex_bem_lc", "rigid_bem_lc", "rigid_ed_w8", "rigid_ed_w8z", "flex_w8"})  # flex_w8z not complete
    assert part["delta_thrust"]["verdict"] == "INCOMPLETE" and part["delta_thrust"]["terms"]["w8z"] is None


# ------------------------------------------------------------------------------------------------------------
# C06: the rebase table the T73 report reads (corrected q0 per D1-D3)
# ------------------------------------------------------------------------------------------------------------
def test_rebase_rows_carry_the_corrected_q0_in_the_t73_report_shape():
    q0 = {"delta_power": {"richardson": {"q0_last": -3.91409}}, "delta_torque": {"richardson": {"q0_last": -3.91408}}, "delta_thrust": {"richardson": {"q0_last": -12.36035}}}
    doc = T.rebase_rows({"table": q0})
    assert {r["id"]: r["q0"] for r in doc["rows"]} == {"D1": -3.91409, "D2": -3.91408, "D3": -12.36035}
