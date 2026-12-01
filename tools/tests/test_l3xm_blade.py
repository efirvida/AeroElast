"""Unit tests of the L3 cross-model harness configuration (``tools/l3xm_blade.py``) and of the pure helpers of its tools
(odd/tasks/l3-cross-model-multiblade.md, T6): the per-blade configuration against the yaml / deck files it points at, the S-5 load scaling, the
output layout, the TODO mechanism, and that importing any ``tools/l3xm_*.py`` module has no side effect.  Pure functions and text files: no solver, no mesh."""

from __future__ import annotations

import dataclasses
import math
import subprocess
import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
TOOLS = REPO_ROOT / "tools"
sys.path.insert(0, str(TOOLS))

import l3xm_blade as B  # noqa: E402

BLADES = ("iea15", "iea22", "iea34")
MODULES = ("l3xm_blade", "l3xm_t3_common", "l3xm_t3_shell", "l3xm_t3_ccx", "l3xm_t3_report", "l3xm_t3_rootcheck", "l3xm_t1_ed_lc1", "l3xm_t1_ed_eb_check",
           "l3xm_t2_run", "l3xm_mass", "l3xm_shell_s1", "l3xm_shell_s7", "l3xm_mesh_quality", "l3xm_t7_report", "l3xm_t7_labels", "l3xm_t7_s2_attrib", "l3xm_t12_lc2_profile", "l3xm_t13_ei_sonata", "l3xm_t14_rated2e", "l3xm_t10a_tewidth_gate")


def _yaml(path):
    import yaml

    loader = getattr(yaml, "CSafeLoader", yaml.SafeLoader)
    with open(path) as fh:
        return yaml.load(fh, Loader=loader)


@pytest.fixture(scope="module", params=BLADES)
def blade_and_yaml(request):
    blade = B.get_blade(request.param)
    return blade, _yaml(blade.yaml)


# ------------------------------------------------------------------------------------------------ configuration vs the files it names
def test_config_matches_its_yaml(blade_and_yaml):
    blade, d = blade_and_yaml
    assert d["windIO_version"] == blade.windio_version
    z = d["components"]["blade"]["reference_axis"]["z"]["values"]
    assert z[-1] == pytest.approx(blade.blade_length_m, abs=1e-9), "blade length is the reference-axis z extent of the yaml"
    assert d["components"]["hub"]["diameter"] / 2.0 == pytest.approx(blade.hub_radius_m, abs=1e-12)
    rated = d["control"]["rated_rotor_speed"]  # rpm in these windIO files
    # IEA-15 keeps the 3-digit S-4 test constant 7.56 (yaml 7.559987); the other blades carry the yaml value
    assert blade.rated_rpm == pytest.approx(rated, abs=1e-4 if blade.key == "iea15" else 1e-12)


def test_every_configured_file_exists(blade_and_yaml):
    blade, _ = blade_and_yaml
    paths = [blade.yaml, blade.bd_blade, blade.bd_primary_path() if blade.key != "iea15" else None, blade.ed_blade, blade.ed_case, blade.bd_modal_ed_dat]
    for p in paths:
        if p is not None:
            assert Path(p).exists(), f"{blade.key}: {p} does not exist"


def test_iea15_carries_the_recorded_constants():
    """The numbers the IEA-15 tools used to hard-wire (v2 S-2 / S-4 tests, T2 DECK_VALUES), unchanged."""
    b = B.IEA15
    assert b.rated_rpm == 7.56 and b.s7_band == (0.2, 0.85) and b.blade_length_m == 117.0
    assert dict(b.bd_static_nominal) == {"LC1": -2.231483, "LC2": 82.273278, "LC3": 34.469441, "LC4": 9.062631}
    assert dict(b.bd_modes_parked) == {"1F": 0.507082680, "1E": 0.693376286, "2F": 1.480900161, "2E": 2.136559808}
    assert dict(b.bd_modes_rated) == {"1F": 0.532003414, "1E": 0.699413448, "2F": 1.508057474}
    assert b.bd_mass_kg == 66996.9 and b.xlsx_mass_kg == 67921.0
    assert dict(b.s2_factors) == dict.fromkeys(B.LCS, 1.0)
    assert set(b.sonata) == {"adh", "noadh"}


def test_registry_and_lookup():
    assert tuple(B.REGISTRY) == B.BLADES == BLADES
    assert all(B.get_blade(k).key == k for k in BLADES)
    with pytest.raises(ValueError, match="unknown blade"):
        B.get_blade("iea99")


# ------------------------------------------------------------------------------------------------ TODO mechanism
def test_todo_value_raises_with_its_reason():
    with pytest.raises(B.MissingBladeInput, match=r"iea34: xlsx_mass_kg is a TODO - .*not in the repository"):
        B.IEA34.require("xlsx_mass_kg")
    assert B.IEA34.require("ed_case").name == "ed_0"     # supplied by T9 (pinned fa44294b, v5 conversion)
    with pytest.raises(B.MissingBladeInput, match="s2_factors is a TODO"):
        dataclasses.replace(B.IEA34, s2_factors=None, todo={**B.IEA34.todo, "s2_factors": "withheld by the test"}).s2_load_specs()
    assert B.IEA22.require("bd_static_nominal")["LC1"] < 0.0


def test_iea22_s2_factors_are_the_scaled_loads_of_its_measured_deck_response():
    """T7: the stored factors are ``scaled_s2_loads`` of the stored deck response (nothing else), no TODO left for them, and the load specs build."""
    out = B.scaled_s2_loads(B.IEA22.bd_static_nominal, B.IEA22.blade_length_m)
    for lc in B.LCS:
        assert B.IEA22.s2_factors[lc] == pytest.approx(out[lc]["factor"], rel=1e-14)
        # the scaled load on the deck gives the IEA-15 fraction of the length, with the sign of the deck response
        assert abs(out[lc]["expected_bd_tip_m"]) / B.IEA22.blade_length_m == pytest.approx(abs(B.IEA15.bd_static_nominal[lc]) / B.IEA15.blade_length_m, rel=1e-14)
    assert "bd_static_nominal" not in B.IEA22.todo and "s2_factors" not in B.IEA22.todo
    loads = B.IEA22.s2_load_specs()
    assert loads["LC1"]["value"][1] == pytest.approx(-B.GRAVITY_MS2 * B.IEA22.s2_factors["LC1"])
    assert loads["LC2"]["value"][1] == pytest.approx(B.TIP_FORCE_N * B.IEA22.s2_factors["LC2"])


@pytest.mark.parametrize("key", ["iea22", "iea34"])
def test_every_none_field_has_a_todo_reason(key):
    blade = B.get_blade(key)
    for name in blade.__dataclass_fields__:
        if getattr(blade, name) is None:
            assert name in blade.todo or name in blade.notes, f"{key}.{name} is None without a TODO reason"


def test_iea15_has_no_gaps_and_one_open_note():
    assert [n for n in B.IEA15.__dataclass_fields__ if getattr(B.IEA15, n) is None] == []
    assert B.IEA15.open_todos() == {"bd_primary": B.IEA15.todo["bd_primary"]}


def test_bd_primary_env_override(monkeypatch):
    monkeypatch.setenv("L3XM_BD_GEOMETRY", "/x/legacy.dat")
    assert B.IEA15.bd_primary_path() == Path("/x/legacy.dat")
    assert B.IEA22.bd_primary_path() == B.IEA22.bd_primary  # the legacy name applies to iea15 only
    monkeypatch.setenv("L3XM_BD_GEOMETRY_IEA22", "/x/22.dat")
    assert B.IEA22.bd_primary_path() == Path("/x/22.dat")


# ------------------------------------------------------------------------------------------------ S-2 loads
def test_nominal_loads_are_the_iea15_test_loads():
    loads = B.IEA15.s2_load_specs()
    assert loads["LC1"] == {"name": "LC1_gravity", "type": "gravity", "value": (0.0, -9.81, 0.0), "comp": 1}
    assert loads["LC2"]["value"] == (0.0, 1.0e6, 0.0) and loads["LC2"]["distribution"] == "arc" and loads["LC2"]["comp"] == 1
    assert loads["LC3"]["value"] == (1.0e6, 0.0, 0.0) and loads["LC3"]["comp"] == 0
    assert loads["LC4"]["value"] == (0.0, 5.0e3, 0.0) and loads["LC4"]["n_slices"] == 60 and loads["LC4"]["distribution"] == "area"


def test_shell_loads_scale_linearly_and_validate():
    f = {"LC1": 0.5, "LC2": 2.0, "LC3": 0.25, "LC4": 3.0}
    loads = B.shell_loads(f)
    assert loads["LC1"]["value"] == (0.0, -4.905, 0.0)
    assert loads["LC2"]["value"] == (0.0, 2.0e6, 0.0) and loads["LC3"]["value"] == (2.5e5, 0.0, 0.0) and loads["LC4"]["value"] == (0.0, 1.5e4, 0.0)
    with pytest.raises(ValueError, match="missing"):
        B.shell_loads({"LC1": 1.0})
    for bad in (0.0, -1.0, math.nan, math.inf):
        with pytest.raises(ValueError, match="positive and finite"):
            B.shell_loads({**f, "LC2": bad})


def test_scaled_loads_of_iea15_on_itself_are_the_nominal_loads():
    out = B.scaled_s2_loads(B.IEA15.bd_static_nominal, B.IEA15.blade_length_m)
    for lc in B.LCS:
        assert out[lc]["factor"] == pytest.approx(1.0, abs=1e-15)
        assert out[lc]["load"] == pytest.approx(B.S2_CASES[lc]["nominal"], rel=1e-15)
        assert out[lc]["expected_bd_tip_m"] == pytest.approx(B.IEA15.bd_static_nominal[lc], rel=1e-15)
    assert out["LC1"]["unit"] == "m/s^2" and out["LC2"]["unit"] == "N" and out["LC4"]["unit"] == "N/m"


def test_scaled_loads_give_the_iea15_deflection_fraction():
    """Synthetic blade: 1.7x longer, deck 3x / 0.5x / 2x / 11x more flexible per nominal load; the scaled load puts the tip at the same fraction of the length."""
    length = 1.7 * B.IEA15.blade_length_m
    resp = {"LC1": 3.0 * B.IEA15.bd_static_nominal["LC1"], "LC2": 0.5 * B.IEA15.bd_static_nominal["LC2"],
            "LC3": 2.0 * B.IEA15.bd_static_nominal["LC3"], "LC4": 11.0 * B.IEA15.bd_static_nominal["LC4"]}
    out = B.scaled_s2_loads(resp, length)
    for lc in B.LCS:
        frac_ref = abs(B.IEA15.bd_static_nominal[lc]) / B.IEA15.blade_length_m
        assert abs(out[lc]["expected_bd_tip_m"]) / length == pytest.approx(frac_ref, rel=1e-14)
        assert out[lc]["target_fraction"] == pytest.approx(frac_ref, rel=1e-15)
        assert out[lc]["factor"] > 0.0 and out[lc]["load"] == pytest.approx(B.S2_CASES[lc]["nominal"] * out[lc]["factor"], rel=1e-15)
        assert math.copysign(1.0, out[lc]["expected_bd_tip_m"]) == math.copysign(1.0, resp[lc]), "the sign of the response is kept"
    # explicit values: LC2 factor = (82.273278 / 117) / (0.5 * 82.273278 / (1.7 * 117)) = 3.4
    assert out["LC2"]["factor"] == pytest.approx(3.4, rel=1e-13)
    assert out["LC1"]["factor"] == pytest.approx(1.7 / 3.0, rel=1e-13)


def test_scaled_loads_reference_override_and_errors():
    out = B.scaled_s2_loads(dict.fromkeys(B.LCS, 2.0), 10.0, ref_response=dict.fromkeys(B.LCS, 1.0), ref_length_m=10.0)
    assert all(out[lc]["factor"] == pytest.approx(0.5) for lc in B.LCS)
    ok = dict(B.IEA15.bd_static_nominal)
    with pytest.raises(ValueError, match="LC3: deck response missing"):
        B.scaled_s2_loads({k: v for k, v in ok.items() if k != "LC3"}, 100.0)
    for bad in (0.0, math.nan, math.inf):
        with pytest.raises(ValueError, match="finite and non-zero"):
            B.scaled_s2_loads({**ok, "LC2": bad}, 100.0)
    for bad_len in (0.0, -3.0, math.nan):
        with pytest.raises(ValueError, match="blade lengths"):
            B.scaled_s2_loads(ok, bad_len)


def test_bd_response_from_results_picks_the_test_components():
    rec = {lc: {"linear_shell_uy_m": 10.0 + i, "linear_shell_ux_m": -20.0 - i} for i, lc in enumerate(B.LCS)}
    assert B.bd_response_from_results(rec) == {"LC1": 10.0, "LC2": 11.0, "LC3": -22.0, "LC4": 13.0}


# ------------------------------------------------------------------------------------------------ output layout
def test_channel_dir_layout_is_pure(tmp_path):
    root = tmp_path / "out"
    assert B.channel_dir("iea22", 20, "mass", root) == root / "iea22" / "N20" / "mass"
    assert B.channel_dir("iea34", 30, "s2_ccx") == B.DEFAULT_OUT_ROOT / "iea34" / "N30" / "s2_ccx"
    assert B.DEFAULT_OUT_ROOT == REPO_ROOT / "logs" / "l3xm"
    assert not root.exists(), "building a path creates nothing"
    for bad in ("iea99", ""):
        with pytest.raises(ValueError, match="unknown blade"):
            B.channel_dir(bad, 20, "x")
    for bad_n in (0, -1, 2.5):
        with pytest.raises(ValueError, match="positive integer"):
            B.channel_dir("iea15", bad_n, "x")


def test_run_from_args_and_make(tmp_path):
    import argparse

    ap = argparse.ArgumentParser()
    B.add_blade_args(ap)
    a = ap.parse_args([])
    assert (a.blade, a.chord_divisions, a.out_root) == ("iea15", 20, None)
    run = B.Run.from_args(ap.parse_args(["--blade", "iea22", "--chord-divisions", "30", "--out-root", str(tmp_path)]))
    assert run.blade is B.IEA22 and run.n == 30 and run.dir("mass") == tmp_path / "iea22" / "N30" / "mass"
    assert not (tmp_path / "iea22").exists()
    made = run.make("mass")
    assert made.is_dir() and made == run.dir("mass")
    with pytest.raises(SystemExit):
        ap.parse_args(["--blade", "iea99"])


def test_big_dir_reads_scratch_at_call_time(monkeypatch, tmp_path):
    monkeypatch.setenv("SCRATCH", str(tmp_path))
    assert B.big_dir("iea34", 15) == tmp_path / "tmp" / "l3xm" / "iea34" / "N15"
    run = B.Run(B.IEA34, 15)
    assert not run.big().exists() and run.big(create=True).is_dir()


# ------------------------------------------------------------------------------------------------ no import-time side effects
@pytest.mark.parametrize("module", MODULES)
def test_importing_a_tool_has_no_side_effects(module, tmp_path):
    """A fresh interpreter, a scratch working directory and a clean environment: the import creates nothing, sets no V2_BLADE_* variable
    and leaves interpreter flags (``sys.dont_write_bytecode``) alone."""
    code = (f"import os, sys; sys.path.insert(0, {str(TOOLS)!r}); before = set(os.listdir('.')); flag = sys.dont_write_bytecode; import {module}; "
            "after = set(os.listdir('.')); assert before == after, after - before; assert flag == sys.dont_write_bytecode, 'bytecode flag changed'; "
            "assert not [k for k in os.environ if k.startswith('V2_BLADE_')], [k for k in os.environ if k.startswith('V2_BLADE_')]")
    env = {k: v for k, v in __import__("os").environ.items() if not k.startswith("V2_BLADE_")}
    before_logs = sorted(p.name for p in (B.DEFAULT_OUT_ROOT.parent).iterdir()) if B.DEFAULT_OUT_ROOT.parent.exists() else []
    proc = subprocess.run([sys.executable, "-c", code], cwd=tmp_path, env=env, capture_output=True, text=True, check=False)
    assert proc.returncode == 0, proc.stderr[-800:]
    after_logs = sorted(p.name for p in (B.DEFAULT_OUT_ROOT.parent).iterdir()) if B.DEFAULT_OUT_ROOT.parent.exists() else []
    assert before_logs == after_logs


# ------------------------------------------------------------------------------------------------ helpers of the tools (pure parts)
def test_dload_block_gravity_multiplier_and_centrif():
    import l3xm_t3_common as C

    g = C.dload_block("GRAV", 9.81)
    assert g.count("GRAV, 9.810000, 0., -1., 0.") == 2 and g.startswith("*DLOAD, OP=NEW")
    assert "GRAV, 0.000000" in C.dload_block("GRAV", zero_gravity=True)
    assert "GRAV, 3.270000" in C.dload_block("GRAV", 3.27)
    assert "CENTRIF, 6.267600000000e-01, 0., 0., 0., 0., 1., 0." in C.dload_block("CENTRIF", 0.62676)


def test_configure_mesh_env_never_overrides(monkeypatch):
    import l3xm_t3_common as C

    monkeypatch.delenv("V2_BLADE_CHORD_DIVISIONS", raising=False)
    C.configure_mesh_env(30)
    assert __import__("os").environ["V2_BLADE_CHORD_DIVISIONS"] == "30"
    C.configure_mesh_env(30)  # same value: fine
    with pytest.raises(SystemExit, match="V2_BLADE_CHORD_DIVISIONS='30'"):
        C.configure_mesh_env(20)


def test_ccx_channel_and_rpm_resolution():
    import l3xm_t3_ccx as X

    assert X.resolve_rpm("rated", 7.06) == 7.06 and X.resolve_rpm("0", 7.06) == 0.0 and X.resolve_rpm("5.5", 7.06) == 5.5
    assert X.channel_for("static", B.LCS, None, 7.0) == "s2_ccx"
    assert X.channel_for("static", ("LC1", "LC2"), None, 7.0) == "s2_ccx_LC1_LC2"
    assert X.channel_for("modal", (), 0.0, 7.0) == "modal_ccx_parked"
    assert X.channel_for("modal", (), 7.0, 7.0) == "modal_ccx_rated"
    assert X.channel_for("modal", (), 5.0, 7.0) == "modal_ccx_rpm5"


def test_ccx_command_line():
    import l3xm_t3_ccx as X

    p = X.build_parser()
    a = p.parse_args(["static"])
    assert (a.mode, a.cases, a.blade, a.chord_divisions) == ("static", [], "iea15", 20)  # no LC given: main() runs all four
    assert p.parse_args(["--blade", "iea22", "--chord-divisions", "30", "static", "LC1", "LC3"]).cases == ["LC1", "LC3"]
    assert p.parse_args(["modal", "rated"]).rpm == "rated" and p.parse_args(["modal", "0"]).rpm == "0"
    with pytest.raises(SystemExit):
        p.parse_args(["static", "LC9"])


def test_shell_modal_result_accumulates_cases(tmp_path):
    """``modal --cases rated`` after ``modal --cases parked`` adds to the result file; a different mesh replaces it."""
    import json

    import l3xm_t3_shell as S

    path = tmp_path / "result.json"
    head = {"blade": "iea15", "chord_divisions": 20, "mesh": "m", "rated_rpm": 7.56}
    first = {**head, "jobid": "1", "cases": {"parked": {"freqs_hz": [1.0]}}}
    assert S.merged_modal_doc(path, first) is first  # no file yet
    path.write_text(json.dumps(first))
    second = {**head, "jobid": "2", "cases": {"rated": {"freqs_hz": [2.0]}}}
    merged = S.merged_modal_doc(path, second)
    assert set(merged["cases"]) == {"parked", "rated"} and merged["jobid"] == "2"
    redo = {**head, "jobid": "3", "cases": {"parked": {"freqs_hz": [9.0]}}}
    assert S.merged_modal_doc(path, redo)["cases"]["parked"] == {"freqs_hz": [9.0]}  # the same case is re-measured, not kept
    other = {**head, "mesh": "m2", "cases": {"rated": {"freqs_hz": [3.0]}}}
    assert S.merged_modal_doc(path, other) is other


def test_report_helpers_have_no_dead_parameters():
    import inspect

    import l3xm_t3_report as R

    assert list(inspect.signature(R.mode_rows).parameters) == ["shell", "ccx", "bd", "shell_extra"]
    assert list(inspect.signature(R.identity).parameters) == ["shell_npz", "ccx_npz", "shell_json", "ccx_json"]
    rows = R.mode_rows({"families": {"1F": 0.52, "1E": 0.68, "2F": 1.48, "2E": 2.06}}, {"families": {"1F": 0.52, "1E": 0.68, "2F": 1.48, "2E": 2.07}}, None)
    assert [r[0] for r in rows] == ["1F", "1E", "2F", "2E"] and rows[0][4] is None and rows[0][5] == pytest.approx(0.0)
    assert R.pct(1.01, 1.0) == pytest.approx(1.0) and R.pct(1.0, None) is None and R.fp(None) == "n/a" and R.fmt(None) == "n/a"


def test_ed_t1_damping_keys_and_values():
    import l3xm_t1_ed_lc1 as T1

    for blade, keys, value in ((B.IEA15, ["BldFlDmp1", "BldFlDmp2", "BldEdDmp1"], 0.48), (B.IEA34, ["BldFlDmp(1)", "BldFlDmp(2)", "BldEdDmp(1)"], 3.0)):
        text = blade.ed_blade.read_text()
        assert T1.damping_keys(text) == keys
        assert T1.official_damping_pct(text) == value
    assert T1.official_damping_pct(B.IEA22.ed_blade.read_text()) == [0.5, 1.35]  # distinct values: the list, never one invented number
    with pytest.raises(ValueError, match="expected 3"):
        T1.damping_keys("no damping here\n")


@pytest.mark.parametrize("key", ["iea15", "iea22"])
def test_t1_build_writes_the_three_decks(key, tmp_path):
    """Decks only (no OpenFAST): tilt +90 / +90 / -90, PreCone 0, one SumPrint True in ed.dat, the blade's own ElastoDyn blade file (damping 50 % in two cases)."""
    import l3xm_t1_ed_lc1 as T1

    run = B.Run(B.get_blade(key), 20, tmp_path)
    T1.build(run)
    out = run.dir("ed_lc1")
    assert sum(ln.startswith(str(T1.BINARY)) for ln in (out / "run.sbatch").read_text().splitlines()) == 3
    for name, (tilt, damp, tmax) in T1.CASES.items():
        ed = (out / name / "ed.dat").read_text().splitlines()
        param = lambda label: [ln.split()[0] for ln in ed if len(ln.split()) > 1 and ln.split()[1] == label]  # noqa: E731
        assert float(param("ShftTilt")[0]) == tilt and param("SumPrint") == ["True"] and param("OutFile") == ["2"]
        assert [float(v) for v in (param("PreCone(1)") + param("PreCone(2)") + param("PreCone(3)"))] == [0.0, 0.0, 0.0]
        fst = (out / name / "case.fst").read_text()
        assert f"{tmax:g}" in fst and "Gravity" in fst
        blade_txt = (out / name / "ed_blade.dat").read_text()
        assert (blade_txt == run.blade.ed_blade.read_text()) == (damp is None)
        if damp is not None:
            assert T1.official_damping_pct(blade_txt) == damp


def test_t1_build_needs_the_harness_files(tmp_path):
    import dataclasses

    import l3xm_t1_ed_lc1 as T1

    blade = dataclasses.replace(B.IEA34, ed_case=None, todo={**B.IEA34.todo, "ed_case": "withheld by the test"})
    with pytest.raises(B.MissingBladeInput, match="ed_case is a TODO"):
        T1.build(B.Run(blade, 20, tmp_path))
    assert not (tmp_path / "iea34").exists(), "nothing is written before the missing input is detected"


def test_ed_blade_mass_of_a_uniform_blade(tmp_path):
    import l3xm_t1_ed_eb_check as EB

    f = tmp_path / "ed_blade.dat"
    f.write_text("header\n BlFract PitchAxis StrcTwst BMassDen FlpStff EdgStff\n (-) (-) (deg) (kg/m) (Nm^2) (Nm^2)\n"
                 "0.0 0.5 0.0 100.0 1e9 1e9\n1.0 0.5 0.0 100.0 1e9 1e9\n---------\n")
    info = EB.blade_mass(f, 10.0)
    assert info["mass"] == pytest.approx(1000.0, rel=1e-12) and info["first_moment"] == pytest.approx(5000.0, rel=1e-12)
    u, _ = EB.tip_ux(f, 10.0)
    ei = 1e9
    assert u == pytest.approx(-(100.0 * 9.81 * 10.0**4) / (8 * ei), rel=1e-3)  # uniform cantilever: q L^4 / (8 EI), q along -x


def test_t2_variants_and_modal_texts(tmp_path):
    import l3xm_t2_run as T2

    assert T2.variants(B.IEA15) == ("deck", "adh", "noadh") and T2.variants(B.IEA22) == ("deck", "adh", "noadh") and T2.variants(B.IEA34) == ("deck",)
    assert T2.deck_values(B.IEA34) == {"modes_hz": None, "mass_kg": None, **{lc: B.IEA34.bd_static_nominal[lc] for lc in B.LCS}}
    assert T2.deck_values(B.IEA22) == {"modes_hz": [0.38670040961974766, 0.5192245452979565, 1.0663706620576434, 1.4934733156668574], "mass_kg": 82816.28, **{lc: B.IEA22.bd_static_nominal[lc] for lc in B.LCS}}
    process = T2.modal_blade_text()
    for blade in (B.IEA15, B.IEA22, B.IEA34):
        text = process(blade.bd_blade)
        assert text.count("MODAL DAMPING") == 1 and text.count("DISTRIBUTED PROPERTIES") == 1
        assert any(ln.split()[:2] == ["0", "damp_type"] for ln in text.splitlines()), f"{blade.key}: damp_type not set to 0"
    recorded = REPO_ROOT / "tests/IEA15MW/of_bd_modal/bd_blade.dat"
    assert process(B.IEA15.bd_blade) == recorded.read_text(), "the IEA-15 deck blade of the harness is the recorded one, byte for byte"
    for blade in (B.IEA22, B.IEA34):
        bd = T2.modal_bd_primary(blade.bd_primary, Path("/x/bd_blade.dat"))
        assert '"/x/bd_blade.dat"' in bd and " order_elem" in bd and "PITCH ACTUATOR" not in bd
        assert next(ln for ln in bd.splitlines() if "order_elem" in ln).split()[0] == "20"
        assert next(ln for ln in bd.splitlines() if "member_total" in ln).split()[0] == "1"
        assert next(ln for ln in bd.splitlines() if "NNodeOuts" in ln).split()[0] == "0"
        assert next(ln for ln in bd.splitlines() if " OutNd" in ln).split()[0] == "0", "no output nodes: the deck's own list is for another element order (fatal at p20)"
    no_param = tmp_path / "a.dat"
    no_param.write_text("not a BeamDyn blade file\n")
    with pytest.raises(ValueError, match="damp_type"):
        process(no_param)
    no_header = tmp_path / "b.dat"
    no_header.write_text("1   damp_type   - Damping type\n")
    with pytest.raises(ValueError, match="header not found"):
        process(no_header)


def test_t2_modal_primary_reproduces_the_recorded_iea15_case():
    """Where the IEA-15 primary file is available (it lives outside the repo) the generated single-member bd.dat is the recorded bp20_0 one."""
    import l3xm_t2_run as T2

    primary = B.IEA15.bd_primary_path()
    if not primary.is_file():
        pytest.skip(f"{primary} not available")
    rec = B.IEA15.bd_modal_case
    blade_path = rec.parent / "bd_blade.dat"
    assert T2.modal_bd_primary(primary, blade_path) == (rec / "bd.dat").read_text()


# ------------------------------------------------------------------------------------------------ T7 pure helpers (convergence report, label check, EB attribution)
def test_t7_eb_tip_matches_the_closed_forms_for_a_uniform_beam():
    import numpy as np

    import l3xm_t7_s2_attrib as A

    z, length, ei, mu = np.array([0.0, 100.0]), 100.0, np.full(2, 2.0e9), np.full(2, 50.0)
    assert A.eb_tip(z, ei, mu, length, "LC2", 1.0e3) == pytest.approx(1.0e3 * length**3 / (3 * 2.0e9), rel=1e-6)
    assert A.eb_tip(z, ei, mu, length, "LC3", 1.0e3) == pytest.approx(1.0e3 * length**3 / (3 * 2.0e9), rel=1e-6)
    assert A.eb_tip(z, ei, mu, length, "LC4", 10.0) == pytest.approx(10.0 * length**4 / (8 * 2.0e9), rel=1e-6)
    assert A.eb_tip(z, ei, mu, length, "LC1", 9.81) == pytest.approx(9.81 * 50.0 * length**4 / (8 * 2.0e9), rel=1e-6)   # g m L^4 / (8 EI)
    assert A.eb_tip(z, 2.0 * ei, mu, length, "LC2", 1.0e3) == pytest.approx(0.5 * A.eb_tip(z, ei, mu, length, "LC2", 1.0e3), rel=1e-12)


def test_t7_convergence_change_is_signed_and_s1_values_are_deck_relative():
    import l3xm_t7_report as R

    assert R.change_pct("static", 100.0, 100.5) == pytest.approx(0.5)
    assert R.change_pct("modal", 2.0, 1.98) == pytest.approx(-1.0)
    assert R.change_pct("s1", -0.05, -0.04) == pytest.approx(100.0 * (0.96 / 0.95 - 1.0))   # change of the shell value, not of the error
    assert R.change_pct("static", None, 1.0) is None
    assert R.C2_LIMIT_PCT == 1.0


def test_t7_label_check_reads_the_dominant_direction_and_matches_a_mode_with_itself():
    import numpy as np

    import l3xm_t7_labels as L

    z = np.linspace(0.0, 100.0, 400)
    coords = np.stack([np.zeros_like(z), np.zeros_like(z), z], axis=1)
    shape = (z / 100.0) ** 2
    flap, edge, diag = np.zeros((400, 3)), np.zeros((400, 3)), np.zeros((400, 3))
    flap[:, 1], edge[:, 0], diag[:, 0], diag[:, 1] = shape, shape, shape, shape
    prof, beam = L.profile(coords, np.stack([flap, edge, diag]), 20)
    assert [L.direction(p)[1] for p in prof] == ["flap", "edge", "mixed"]
    assert L.direction(prof[2])[0] == pytest.approx(0.5)
    assert beam == pytest.approx([1.0, 1.0, 1.0], abs=3e-3)             # rigid sections: the bin means carry the whole translation (to the bin width)
    mac = L.mac_matrix(prof, prof)
    assert np.diag(mac) == pytest.approx([1.0, 1.0, 1.0]) and mac[0, 1] == pytest.approx(0.0, abs=1e-12)


# ------------------------------------------------------------------------------------------------ IEA-3.4 derived yaml (S11)
_DERIVED = REPO_ROOT / "tests/IEA34/reference/derived"


def _sha256(path):
    import hashlib

    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def test_iea34_uses_the_tracked_width_m_yaml_with_its_provenance():
    """S11: the IEA-3.4 numbers read the tracked ``width_m`` yaml; the recorded sha256 values match the files on disk (derived and official)."""
    import json

    prov = json.loads((_DERIVED / "provenance.json").read_text())
    assert B.IEA34.yaml == _DERIVED / "IEA-3.4-130-RWT_tewidth_m.yaml" and B.IEA34.yaml.is_file()
    assert B.IEA34.windio_version == "2.1.1" and "yaml" in B.IEA34.notes and "provenance.json" in B.IEA34.notes["yaml"]
    assert prov["derived_file"] == str(B.IEA34.yaml.relative_to(REPO_ROOT))
    assert prov["derived_sha256"] == _sha256(B.IEA34.yaml), "the derived yaml was edited without refreshing provenance.json"
    assert prov["official_sha256"] == _sha256(REPO_ROOT / prov["official_file"])
    source = json.loads((REPO_ROOT / "tests/IEA34/reference/upstream/IEA-3.4-130-RWT.source.json").read_text())
    assert prov["official_sha256"] == source["sha256"]
    assert prov["formula"]["ps_start_nd_arc"] == "1 - 0.4 / P(eta)" and prov["formula"]["ss_end_nd_arc"] == "0.4 / P(eta)"
    assert {f["layer"] for f in prov["fields_changed"]} == {"TE_reinforcement_PS", "TE_reinforcement_SS"}
    assert B.IEA15.yaml.name == "IEA-15-240-RWT.yaml" and B.IEA22.yaml.name == "IEA-22-280-RWT.yaml", "IEA-15/22 keep their official files"


def test_iea34_derived_yaml_differs_from_the_official_only_in_the_two_te_anchors():
    """The only structural differences are TE_reinforcement_PS ``start_nd_arc`` and TE_reinforcement_SS ``end_nd_arc``; the recorded per-station values are what the yaml holds
    (PS start = 1 - 0.4 / P, SS end = 0.4 / P on the layer's thickness grid, so they sum to 1 at every station)."""
    import json

    prov = json.loads((_DERIVED / "provenance.json").read_text())
    official_doc, derived_doc = _yaml(REPO_ROOT / prov["official_file"]), _yaml(B.IEA34.yaml)
    official, derived = official_doc["components"]["blade"]["structure"]["anchors"], derived_doc["components"]["blade"]["structure"]["anchors"]
    assert [a["name"] for a in official] == [a["name"] for a in derived]
    changed = []
    for ao, ad in zip(official, derived, strict=True):
        for key in sorted(set(ao) | set(ad)):
            if ao.get(key) != ad.get(key):
                changed.append((ao["name"], key))
    assert changed == [("TE_reinforcement_PS", "start_nd_arc"), ("TE_reinforcement_SS", "end_nd_arc")]
    # nothing else in the document moved: blank the two anchors and compare the whole parsed file
    for doc in (official_doc, derived_doc):
        for a in doc["components"]["blade"]["structure"]["anchors"]:
            if a["name"] == "TE_reinforcement_PS":
                a.pop("start_nd_arc")
            if a["name"] == "TE_reinforcement_SS":
                a.pop("end_nd_arc")
    assert official_doc == derived_doc
    by_name = {a["name"]: a for a in _yaml(B.IEA34.yaml)["components"]["blade"]["structure"]["anchors"]}
    layers = {layer["name"]: layer for layer in _yaml(B.IEA34.yaml)["components"]["blade"]["structure"]["layers"]}
    ps, ss = by_name["TE_reinforcement_PS"]["start_nd_arc"], by_name["TE_reinforcement_SS"]["end_nd_arc"]
    v = prov["values_per_station"]
    assert ps["grid"] == v["eta"] == ss["grid"] == layers["TE_reinforcement_PS"]["thickness"]["grid"]
    assert ps["values"] == pytest.approx(v["ps_start_nd_arc"], rel=1e-12) and ss["values"] == pytest.approx(v["ss_end_nd_arc"], rel=1e-12)
    for p, a, b in zip(v["perimeter_m"], ps["values"], ss["values"], strict=True):
        assert a == pytest.approx(1.0 - 0.4 / p, rel=1e-12) and b == pytest.approx(0.4 / p, rel=1e-12) and a + b == pytest.approx(1.0, rel=1e-12)
    # the width / defines definition stays as in the official file
    assert by_name["TE_reinforcement_PS"]["width"] == {"grid": [0.1, 0.8], "values": [0.4, 0.4], "defines": ["start_nd_arc"]}
    assert by_name["TE_reinforcement_SS"]["width"] == {"grid": [0.1, 0.8], "values": [0.4, 0.4], "defines": ["end_nd_arc"]}


def test_iea34_s2_factors_are_the_scaled_loads_of_its_measured_deck_response():
    """T10b: the stored factors are ``scaled_s2_loads`` of the stored deck response (SLURM 11765415), the todos for them are closed, the load specs build."""
    out = B.scaled_s2_loads(B.IEA34.bd_static_nominal, B.IEA34.blade_length_m)
    for lc in B.LCS:
        assert B.IEA34.s2_factors[lc] == pytest.approx(out[lc]["factor"], rel=1e-14)
        assert abs(out[lc]["expected_bd_tip_m"]) / B.IEA34.blade_length_m == pytest.approx(abs(B.IEA15.bd_static_nominal[lc]) / B.IEA15.blade_length_m, rel=1e-14)
    for name in ("bd_static_nominal", "s2_factors", "rated_rpm", "hub_radius_m"):
        assert name not in B.IEA34.todo and name in B.IEA34.notes
    loads = B.IEA34.s2_load_specs()
    assert loads["LC1"]["value"][1] == pytest.approx(-B.GRAVITY_MS2 * B.IEA34.s2_factors["LC1"])
    assert loads["LC2"]["value"][1] == pytest.approx(B.TIP_FORCE_N * B.IEA34.s2_factors["LC2"])
    # rated speed against the tip-speed limit of the yaml and the ElastoDyn radius (notes["rated_rpm"])
    tip_speed = B.IEA34.rated_rpm * 2 * math.pi / 60 * 64.90852112228899
    assert tip_speed == pytest.approx(79.078, abs=1e-3) and tip_speed < 80.0
