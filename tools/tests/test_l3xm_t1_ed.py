"""Tests of the ElastoDyn additions of the L3 cross-model harness (odd/tasks/l3-cross-model-multiblade.md, T8c, S3):
the scaled-gravity LC1 deck, the parked modal harness copy and its guard, the mode-family labels, the ED-vs-shell-vs-BD comparison and the
relative ``--out-root`` fix.  Text files and JSON only: no OpenFAST run."""

from __future__ import annotations

import dataclasses
import hashlib
import json
import re
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "tools"))

import l3xm_blade as B  # noqa: E402
import l3xm_t1_ed_lc1 as T1  # noqa: E402


def _param(text, label):
    return [ln.split()[0] for ln in text.splitlines() if len(ln.split()) > 1 and ln.split()[1] == label]


def test_scaled_g_deck_has_the_scaled_gravity_and_one_run(tmp_path):
    run = B.Run(B.IEA22, 20, tmp_path)
    T1.build_scaled_g(run)
    out = run.dir(T1.SCALED_CHANNEL)
    fst = (out / "ed_lc1_scaled_g" / "case.fst").read_text()
    assert float(_param(fst, "Gravity")[0]) == pytest.approx(9.81 * B.IEA22.s2_factors["LC1"], rel=1e-12)   # 6.925 m/s^2 (L13)
    assert float(_param(fst, "Gravity")[0]) == pytest.approx(6.925, abs=5e-4)
    assert float(_param(fst, "TMax")[0]) == 1000.0
    assert float(_param((out / "ed_lc1_scaled_g" / "ed.dat").read_text(), "ShftTilt")[0]) == 90.0
    assert sum(ln.startswith(str(T1.BINARY)) for ln in (out / "run.sbatch").read_text().splitlines()) == 1
    assert "TMPDIR=$SCRATCH/tmp" in (out / "run.sbatch").read_text()
    assert not (run.dir("ed_lc1")).exists(), "the three T1 decks are a different channel and are not written"


def test_scaled_g_needs_the_blade_factors(tmp_path):
    blade = dataclasses.replace(B.IEA22, s2_factors=None, todo={**B.IEA22.todo, "s2_factors": "withheld by the test"})
    with pytest.raises(B.MissingBladeInput, match="s2_factors is a TODO"):
        T1.build_scaled_g(B.Run(blade, 20, tmp_path))


def test_modes_build_copies_the_harness_and_leaves_the_repository_case(tmp_path):
    template = B.IEA22.ed_case
    before = {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in template.iterdir() if f.is_file()}
    run = B.Run(B.IEA22, 20, tmp_path)
    T1.build_modes(run)
    out = run.dir(T1.MODAL_CHANNEL)
    assert (out / "ed.dat").read_text() == (template / "ed.dat").read_text()
    fst = (out / "case.fst").read_text()
    assert f'"{out / "ed.dat"}"' in fst and str(template) not in fst.split("EDFile")[0].splitlines()[-1]
    assert out.name.endswith("_0"), "of_bd_blade_modal.post reads a *_0 case as one parked linearization file"
    assert {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in template.iterdir() if f.is_file()} == before


@pytest.mark.parametrize("key", ["iea15", "iea22", "iea34"])
def test_parked_harness_guard_accepts_the_shipped_cases(key):
    blade = B.get_blade(key)
    T1.check_parked_harness((blade.ed_case / "case.fst").read_text(), (blade.ed_case / "ed.dat").read_text())


def test_parked_harness_guard_rejects_what_the_labels_do_not_assume():
    fst = (B.IEA22.ed_case / "case.fst").read_text()
    ed = (B.IEA22.ed_case / "ed.dat").read_text()
    with pytest.raises(ValueError, match="DOFs on"):
        T1.check_parked_harness(fst, ed.replace("False                  GenDOF", "True                   GenDOF"))
    with pytest.raises(ValueError, match="RotSpeed"):
        T1.check_parked_harness(fst, re.sub(r"^\s*0\.0(\s+RotSpeed)", r"7.0\1", ed, flags=re.M))
    with pytest.raises(ValueError, match="Gravity"):
        T1.check_parked_harness(fst.replace("0                   Gravity", "9.81                Gravity", 1), ed)
    with pytest.raises(ValueError, match="Linearize"):
        T1.check_parked_harness(fst.replace("True", "False"), ed)


def test_mode_family_from_the_dominant_dof():
    def mode(label):
        return {"dominant": [{"state": f"ED blade mode (internal DOF index = {label}), m", "amplitude": 1.0}]}
    assert [T1.mode_family(mode(k)) for k in ("DOF_BF(1,1)", "DOF_BE(1,1)", "DOF_BF(1,2)")] == ["1F", "1E", "2F"]
    with pytest.raises(ValueError, match="not a blade-1 mode DOF"):
        T1.mode_family(mode("DOF_TFA1"))


def test_pct_is_signed_and_tolerates_missing_values():
    assert T1.pct(1.1, 1.0) == pytest.approx(10.0) and T1.pct(-2.0, -2.5) == pytest.approx(-20.0)
    assert T1.pct(None, 1.0) is None and T1.pct(1.0, None) is None


def test_compare_reads_the_results_and_signs_the_percentages(tmp_path):
    blade = dataclasses.replace(B.IEA22, bd_modes_parked=None, bd_mass_kg=None)  # the "BD modes not available" path
    run = B.Run(blade, 20, tmp_path / "ed")
    shell_root = tmp_path / "shell"
    f = blade.s2_factors["LC1"]
    bd = blade.bd_static_nominal["LC1"] * f
    shell_tip, ed_tip = 1.05 * bd, 0.9 * bd

    def put(path, obj):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(obj))
    put(run.dir("ed_lc1") / "results.json", {"cases": {"ed_lc1_official": {"TipDxb1_final_m": ed_tip / f}}})
    put(run.dir(T1.SCALED_CHANNEL) / "results.json", {"cases": {"ed_lc1_scaled_g": {"TipDxb1_final_m": ed_tip}}})
    put(run.dir("ed_lc1") / "eb_check.json", {"tip_ux_m": ed_tip / f, "mass": 80000.0,
                                                          "ritz": {"tip_ux_m": 1.1 * ed_tip / f, "freqs_hz": {"1F": 0.41, "1E": 0.56, "2F": 3.4}}})
    put(run.dir(T1.MODAL_CHANNEL) / "modes_summary.json", {"families": {"1F": 0.4, "1E": 0.55, "2F": 1.2}})
    put(B.Run(blade, 20, shell_root).dir("s2_shell") / "result.json", {"mesh": "synthetic", "jobid": "1", "cases": {"LC1": {"test": {"ring": [0.0, shell_tip, 0.0]}}}})
    put(B.Run(blade, 20, shell_root).dir("modal_shell") / "result.json", {"mass_kg": 100000.0, "cases": {"parked": {"jobid": "2", "families": {"1F": 0.38, "1E": 0.5, "2F": 1.0}}}})
    T1.compare(run, shell_root)
    res = json.loads((run.dir("ed_lc1") / "compare.json").read_text())["rows"]
    tip = res["LC1 tip [m]"]
    assert tip["ed_vs_bd_pct"] == pytest.approx(-10.0) and tip["shell_vs_bd_pct"] == pytest.approx(5.0)
    assert tip["ed_vs_shell_pct"] == pytest.approx(100 * (0.9 / 1.05 - 1))
    assert tip["ed_linear_scaled"] == pytest.approx(ed_tip) and tip["eb_ed_data_scaled"] == pytest.approx(ed_tip)
    assert tip["ritz_ed_modes_scaled"] == pytest.approx(1.1 * ed_tip) and res["parked 1F [Hz]"]["ritz_ed_modes"] == 0.41
    assert res["parked 1F [Hz]"]["ed_vs_shell_pct"] == pytest.approx(100 * (0.4 / 0.38 - 1)) and res["parked 1F [Hz]"]["bd"] is None
    assert res["blade mass [kg]"]["ed_vs_shell_pct"] == pytest.approx(-20.0)
    md = (run.dir("ed_lc1") / "compare.md").read_text()
    assert "| parked 1E [Hz] |" in md and "n/a" in md


def test_relative_out_root_is_made_absolute(tmp_path, monkeypatch):
    """A relative --out-root used to put relative paths in the decks and the sbatch lines (job 11765200: file not found)."""
    monkeypatch.chdir(tmp_path)
    T1.main(["--blade", "iea22", "--chord-divisions", "20", "--out-root", "rel_out", "build-scaled-g"])
    fst = (tmp_path / "rel_out/iea22/N20/ed_lc1_scaled/ed_lc1_scaled_g/case.fst").read_text()
    assert f'"{tmp_path / "rel_out/iea22/N20/ed_lc1_scaled/ed_lc1_scaled_g/ed.dat"}"' in fst


def test_iea15_three_decks_and_report_reference_are_unchanged(tmp_path):
    """PRESERVE: the default build is the T1 three-deck set at g = 9.81, and the report's BD reference is the nominal one."""
    run = B.Run(B.IEA15, 20, tmp_path)
    T1.build(run)
    out = run.dir("ed_lc1")
    assert sorted(p.name for p in out.iterdir() if p.is_dir()) == sorted(T1.CASES)
    for name in T1.CASES:
        assert float(_param((out / name / "case.fst").read_text(), "Gravity")[0]) == 9.81
    res = {"gravity_ms2": 9.81, "cases": {"ed_lc1_official": {"shaft_tilt_deg": 90.0, "blade_damping_pct": "official 0.48", "tmax_s": 1000.0,
                                                                "TipDxb1_final_m": -1.950734, "last10s_peak_to_peak_rel": 0.0,
                                                                "time_to_10s_window_p2p_below_0.1pct_s": 0.0}}}
    assert "(-12.58 %" in T1.report_md(run, res)


def test_ed_mode_shape_coefficients_and_ritz_reproduce_the_uniform_beam(tmp_path):
    """A uniform blade with the exact cantilever shape sums are not available in the file format, so the check is structural: the polynomials of the
    shipped blade files sum to 1 at the tip (ElastoDyn normalisation), the Ritz basis gives three labelled finite modes, and the IEA-15 Ritz tip is
    close to its OpenFAST ElastoDyn run (T1: -1.9507 m; Ritz -1.910 m, 2F 1.608 vs 1.612 Hz)."""
    import l3xm_t1_ed_eb_check as EB

    for blade in (B.IEA15, B.IEA22, B.IEA34):
        shapes = EB.read_mode_shapes(blade.ed_blade)
        assert sorted(shapes) == ["E1", "F1", "F2"] and all(len(v) == 5 and sum(v) == pytest.approx(1.0, abs=1e-6) for v in shapes.values())
    r = EB.ritz_modes(B.IEA15.ed_blade, B.IEA15.blade_length_m)
    assert list(r["freqs_hz"]) == ["1F", "1E", "2F"] and r["freqs_hz"]["1F"] < r["freqs_hz"]["1E"] < r["freqs_hz"]["2F"]
    assert r["tip_ux_m"] == pytest.approx(-1.9104, abs=5e-4) and r["freqs_hz"]["2F"] == pytest.approx(1.6076, abs=5e-4)
    assert r["tip_ux_m"] / -1.950734 == pytest.approx(1.0, abs=0.03)
    with pytest.raises(ValueError, match="BldFl1Sh"):
        (tmp_path / "x.dat").write_text("nothing\n")
        EB.read_mode_shapes(tmp_path / "x.dat")


def test_iea34_scaled_g_deck_and_modal_copy(tmp_path):
    """T10c: the IEA-3.4 ElastoDyn harness (v5 layout, PreCone -3 / ShftTilt -5 in the shipped file) builds the same decks as IEA-22: scaled gravity
    9.81 x 1.176699 = 11.543 m/s^2 (L25), tilt 90, cone 0, the shipped case read only."""
    template = B.IEA34.ed_case
    before = {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in template.iterdir() if f.is_file()}
    run = B.Run(B.IEA34, 20, tmp_path)
    T1.build_scaled_g(run)
    T1.build_modes(run)
    d = run.dir(T1.SCALED_CHANNEL) / "ed_lc1_scaled_g"
    assert float(_param((d / "case.fst").read_text(), "Gravity")[0]) == pytest.approx(11.543, abs=5e-4)
    ed = (d / "ed.dat").read_text()
    assert float(_param(ed, "ShftTilt")[0]) == 90.0 and [float(v) for v in (_param(ed, f"PreCone({i})")[0] for i in (1, 2, 3))] == [0.0] * 3
    assert (run.dir(T1.MODAL_CHANNEL) / "ed.dat").read_text() == (template / "ed.dat").read_text()
    assert {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in template.iterdir() if f.is_file()} == before


def test_ed_flex_length_is_tiprad_minus_hubrad():
    """ElastoDyn maps the blade file onto BldFlexL = TipRad - HubRad: equal to the yaml blade length on IEA-15 / IEA-22 (so the extra eb_check readings
    repeat the main ones there), 0.0915 m shorter on IEA-3.4 (precone)."""
    import l3xm_t1_ed_eb_check as EB

    for blade in (B.IEA15, B.IEA22):
        assert EB.ed_flex_length(blade.ed_case / "ed.dat") == pytest.approx(blade.blade_length_m, abs=1e-9)
    flex = EB.ed_flex_length(B.IEA34.ed_case / "ed.dat")
    assert flex == pytest.approx(62.9085211, abs=1e-6) and flex < B.IEA34.blade_length_m


def test_eb_check_flex_length_block_repeats_the_main_readings_on_iea22(tmp_path):
    """PRESERVE: on IEA-22 the new ``at_ed_flex_length`` block equals the existing keys, which keep the yaml length."""
    import l3xm_t1_ed_eb_check as EB

    EB.main(["--blade", "iea22", "--chord-divisions", "20", "--out-root", str(tmp_path)])
    rec = json.loads((tmp_path / "iea22/N20/ed_lc1/eb_check.json").read_text())
    flex = rec["at_ed_flex_length"]
    assert rec["length_m"] == B.IEA22.blade_length_m and rec["ed_flex_length_m"] == pytest.approx(rec["length_m"], abs=1e-9)
    assert flex["tip_ux_m"] == pytest.approx(rec["tip_ux_m"], rel=1e-9) and flex["mass"] == pytest.approx(rec["mass"], rel=1e-9)
    assert flex["ritz"]["tip_ux_m"] == pytest.approx(rec["ritz"]["tip_ux_m"], rel=1e-9)


def test_compare_carries_the_flex_length_readings_when_eb_check_has_them(tmp_path):
    blade = dataclasses.replace(B.IEA22, bd_modes_parked=None, bd_mass_kg=None)
    run = B.Run(blade, 20, tmp_path / "ed")
    shell_root = tmp_path / "shell"

    def put(path, obj):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(obj))
    f = blade.s2_factors["LC1"]
    put(run.dir("ed_lc1") / "results.json", {"cases": {"ed_lc1_official": {"TipDxb1_final_m": -1.0}}})
    put(run.dir(T1.SCALED_CHANNEL) / "results.json", {"cases": {"ed_lc1_scaled_g": {"TipDxb1_final_m": -1.0 * f}}})
    put(run.dir("ed_lc1") / "eb_check.json", {"tip_ux_m": -1.0, "mass": 80000.0, "ritz": {"tip_ux_m": -1.0, "freqs_hz": {"1F": 0.41, "1E": 0.56, "2F": 3.4}},
                                                "at_ed_flex_length": {"tip_ux_m": -0.9, "mass": 79000.0, "ritz": {"tip_ux_m": -0.8, "freqs_hz": {"1F": 0.42, "1E": 0.57, "2F": 3.5}}}})
    put(run.dir(T1.MODAL_CHANNEL) / "modes_summary.json", {"families": {"1F": 0.4, "1E": 0.55, "2F": 1.2}})
    put(B.Run(blade, 20, shell_root).dir("s2_shell") / "result.json", {"mesh": "synthetic", "jobid": "1", "cases": {"LC1": {"test": {"ring": [0.0, -1.0, 0.0]}}}})
    put(B.Run(blade, 20, shell_root).dir("modal_shell") / "result.json", {"mass_kg": 100000.0, "cases": {"parked": {"jobid": "2", "families": {"1F": 0.38, "1E": 0.5, "2F": 1.0}}}})
    T1.compare(run, shell_root)
    rows = json.loads((run.dir("ed_lc1") / "compare.json").read_text())["rows"]
    assert rows["LC1 tip [m]"]["eb_ed_data_flex_length_scaled"] == pytest.approx(-0.9 * f)
    assert rows["LC1 tip [m]"]["ritz_ed_modes_flex_length_scaled"] == pytest.approx(-0.8 * f)
    assert rows["parked 2F [Hz]"]["ritz_ed_modes_flex_length"] == 3.5 and rows["blade mass [kg]"]["ed_flex_length"] == 79000.0
