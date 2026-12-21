"""Tests of ``tools/sonata_style0_t6.py`` (sonata-style0-adoption T6: C3 verdicts of IEA-15 / IEA-22 / IEA-3.4 under SONATA ``cutoff_style`` 0 beside style 2, and the spar-cap area deficit).

Every number pinned below is either printed in ``docs/validation_cross_model.md`` (the stored style-2 C3 table) or measured by the stored T84 run (``logs/l5_twoway/t84``); nothing is tuned.
No SONATA, OpenFAST or SLURM is needed: the pure functions and the stored files only.  Run explicitly (``scripts/check.sh quick`` does not select ``tools/tests``):

    scripts/aeroenv.sh python -m pytest tools/tests/test_sonata_style0_t6.py -q
"""

from __future__ import annotations

import json
import math
import re
import sys
from pathlib import Path

import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tools"))
import sonata_style0_t6 as T6  # noqa: E402

#: docs/validation_cross_model.md, C3 row of the per-blade table: shell vs BD+SONATA, % (SON-a / SON-w); the stored style-2 reading, reproduced from the stored result files
DOC = {
    "iea15": {"mass": (1.94, 2.26), "1F": (3.09, 3.06), "1E": (0.68, 0.85), "2F": (-0.66, -0.14), "2E": (-1.08, -0.51), "LC2": (0.16, -0.13), "LC3": (-4.82, -6.25), "LC1": (-5.93, -5.62), "LC4": (-9.11, -9.31)},
    "iea22": {"mass": (1.11, 1.36), "1F": (0.01, -0.21), "1E": (-1.95, -1.98), "2F": (0.29, 0.0), "2E": (-1.42, -1.46), "LC2": (7.49, 7.49), "LC3": (-3.50, -4.05), "LC1": (-0.96, -0.50), "LC4": (-4.56, -4.57)},
    "iea34": {"mass": (1.22, 1.96), "1F": (-4.29, -4.88), "1E": (-3.60, -3.03), "2F": (-2.13, -2.84), "2E": (-4.22, -3.55), "LC2": (29.79, 29.74), "LC3": (5.94, 2.23), "LC1": (7.33, 8.65), "LC4": (4.35, 4.32)},
}
FAILS = {"iea15": [], "iea22": ["LC2"], "iea34": ["LC2"]}


def _case(shell_ratio_a, shell_ratio_w=None):
    """A one-quantity (mass) shell / BD pair whose shell-over-BD ratios are the arguments."""
    shell_ratio_w = shell_ratio_a if shell_ratio_w is None else shell_ratio_w
    shell = {"mass_kg": 100.0, "modes": dict.fromkeys(("1F", "1E", "2F", "2E"), 1.0), "tips": dict.fromkeys(("LC1", "LC2", "LC3", "LC4"), 1.0)}
    bd = {v: {"mass_kg": 100.0 / r, "modes": dict.fromkeys(("1F", "1E", "2F", "2E"), 1.0), "tips": dict.fromkeys(("LC1", "LC2", "LC3", "LC4"), 1.0)} for v, r in (("adh", shell_ratio_a), ("noadh", shell_ratio_w))}
    return shell, bd


# ------------------------------------------------------------------------------------------------------------
# the stored style-2 verdict is reproduced from the stored files before any style-0 number is believed (control)
# ------------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("blade", ["iea15", "iea22", "iea34"])
def test_stored_style2_c3_numbers_are_reproduced(blade):
    rows = {r["quantity"]: r for r in T6.c3_rows(T6.shell_stored(blade), T6.bd_stored(blade))}
    assert set(rows) == set(DOC[blade])
    for q, (a, w) in DOC[blade].items():
        assert round(rows[q]["pct"]["adh"], 2) == pytest.approx(a, abs=0.0051), (blade, q)
        assert round(rows[q]["pct"]["noadh"], 2) == pytest.approx(w, abs=0.0051), (blade, q)


@pytest.mark.parametrize("blade", ["iea15", "iea22", "iea34"])
def test_stored_style2_c3_verdict(blade):
    v = T6.c3_verdict(T6.c3_rows(T6.shell_stored(blade), T6.bd_stored(blade)))
    assert v["failed"] == FAILS[blade]
    assert v["pass"] is (not FAILS[blade])
    assert v["sign_reported"] == ["LC1", "LC4"]


def test_iea15_lc3_passes_on_one_variant_only_as_in_the_parent_reading():
    rows = {r["quantity"]: r for r in T6.c3_rows(T6.shell_stored("iea15"), T6.bd_stored("iea15"))}
    assert rows["LC3"]["inside"] == {"adh": True, "noadh": False}  # -4.82 inside 5 %, -6.25 outside (docs: "LC3 inside 5 % of SON-a only")


def test_bd_from_root_reads_the_raw_result_files_like_the_stored_report():
    stored = T6.bd_stored("iea22")["adh"]
    raw = T6.bd_from_root(REPO / "logs/l3xm/iea22/bd", "iea22", "adh", T6.shell_stored("iea22")["factors"])
    assert raw["mass_kg"] == stored["mass_kg"]
    assert raw["modes"] == pytest.approx(stored["modes"], rel=1e-12)
    assert raw["tips"] == pytest.approx(stored["tips"], rel=1e-12)


# ------------------------------------------------------------------------------------------------------------
# the verdict rule: C3 as written in the feature document L9 (5 %, one variant suffices), nothing widened
# ------------------------------------------------------------------------------------------------------------
def test_band_is_five_percent_and_is_not_widened():
    assert T6.C3_BAND == 5.0
    for ratio, ok in ((1.0499, True), (1.05, True), (1.0501, False), (0.9501, True), (0.9499, False)):
        shell, bd = _case(ratio)
        assert T6.c3_verdict(T6.c3_rows(shell, bd))["pass"] is ok, ratio


def test_one_variant_inside_the_band_is_enough_and_both_outside_fails():
    shell, bd = _case(1.04, 1.09)
    v = T6.c3_verdict(T6.c3_rows(shell, bd))
    assert v["pass"] and v["failed"] == []
    shell, bd = _case(1.06, 1.09)
    v = T6.c3_verdict(T6.c3_rows(shell, bd))
    assert not v["pass"] and v["failed"] == ["mass"]


def test_lc1_and_lc4_are_sign_reported_never_failed():
    shell, bd = _case(1.0)
    bd["adh"]["tips"]["LC1"] = 0.5  # shell tip is 2x the beam: +100 %
    bd["noadh"]["tips"]["LC4"] = 2.0  # shell tip is half the beam: -50 %
    rows = {r["quantity"]: r for r in T6.c3_rows(shell, bd)}
    assert rows["LC1"]["kind"] == rows["LC4"]["kind"] == "sign"
    v = T6.c3_verdict(list(rows.values()))
    assert v["pass"] and v["sign_reported"] == ["LC1", "LC4"]
    assert rows["LC1"]["reading"]["adh"] == "shell softer" and rows["LC4"]["reading"]["noadh"] == "shell stiffer"


def test_both_variant_reading_is_reported_as_information():
    shell, bd = _case(1.04, 1.09)
    v = T6.c3_verdict(T6.c3_rows(shell, bd))
    assert v["both_variants_failed"] == ["mass"]  # the stricter reading the feature document's own note (L40) mentions, information only


# ------------------------------------------------------------------------------------------------------------
# controls and small pure helpers
# ------------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize(("x", "cls"), [(0.0, "PASS"), (1e-6, "PASS"), (5e-4, "CLOSE"), (1e-3, "CLOSE"), (1.1e-3, "FAIL"), (math.nan, "FAIL")])
def test_control_class(x, cls):
    assert T6.control_class(x) == cls


def test_relative_difference_is_symmetric_in_sign_and_uses_the_reference_scale():
    assert T6.rel_diff(1.1, 1.0) == pytest.approx(0.1)
    assert T6.rel_diff(0.9, 1.0) == pytest.approx(0.1)


def test_deficit_is_model_over_yaml_minus_one():
    assert T6.deficit(0.13872, 0.15114) == pytest.approx(-0.08217, abs=1e-5)  # T84 style 2 at eta 0.25: -8.22 %
    assert T6.deficit(0.15114, 0.15114) == 0.0


def test_transfer_arithmetic_of_the_derived_values():
    # inventory D27: shell/BD LC1 -5.93 % moves with the BD tip ratio r = BD(style 0) / BD(style 2) = 0.9476 (or 1/1.0661) to -0.7 % (or +0.3 %), labelled derived
    assert T6.transfer(-5.93, 0.9476) == pytest.approx(-0.7, abs=0.05)
    assert T6.transfer(-5.93, 1 / 1.0661) == pytest.approx(0.3, abs=0.05)
    assert T6.transfer(-9.11, 0.9476) == pytest.approx(-4.1, abs=0.05)
    assert T6.transfer(-9.11, 1 / 1.0661) == pytest.approx(-3.1, abs=0.05)


# ------------------------------------------------------------------------------------------------------------
# spar-cap area: the yaml side (login) and the layer identification (SONATA side)
# ------------------------------------------------------------------------------------------------------------
def test_yaml_caps_reproduces_t84_for_iea15_and_restores_the_module_constant():
    import l5tw_t84_cap as C

    before = C.CAPS
    got = T6.yaml_caps(REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml", ("Spar_Cap_SS", "Spar_Cap_PS"), [0.25, 0.5, 0.8])
    assert C.CAPS == before
    ref = {r["eta"]: r["carbonud_a_off"] for r in json.loads((REPO / "logs/l5_twoway/t84/cap_yaml.json").read_text())}
    for eta in (0.25, 0.5, 0.8):
        assert got[f"{eta:.6f}"]["a_off"] == pytest.approx(ref[eta], rel=1e-9)


def test_yaml_caps_reads_the_lower_case_layer_names_of_iea22():
    got = T6.yaml_caps(REPO / "tests/IEA22MW/reference/upstream/IEA-22-280-RWT.yaml", ("spar_cap_ss", "spar_cap_ps"), [0.5])
    assert got["0.500000"]["a_off"] == pytest.approx(0.130501, rel=1e-5)
    assert got["0.500000"]["orientation"] in ("forward", "reversed")


def test_deficit_table_reports_both_readings_and_the_lost_area_over_t_squared():
    yc = {"stations": {"0.500000": {"a_off": 0.16, "t": 0.05}}}
    layers = [{"segment": 0, "id": 3, "material": "ud", "thickness": 0.05, "cells_area": 0.07, "region_area": 0.08}, {"segment": 0, "id": 4, "material": "ud", "thickness": 0.05, "cells_area": 0.075, "region_area": 0.08},
              {"segment": 0, "id": 5, "material": "ud", "thickness": 0.012, "cells_area": 0.01, "region_area": 0.01}]
    areas = {2: {"stations": {"0.500000": {"status": "ok 1s", "layers": layers, "total_area_by_material": {"ud": 0.155}}}}}
    row = T6.deficit_table("iea34", yc, areas)["0.500000"]["style2"]
    assert row["cap_layers_found"] and row["layers_cells"] == pytest.approx(0.145)
    assert row["layers_deficit"] == pytest.approx(0.145 / 0.16 - 1.0) and row["material_deficit"] == pytest.approx(0.155 / 0.16 - 1.0)
    assert row["lost_over_t2"] == pytest.approx((0.16 - 0.145) / 0.05**2)


def test_area_control_classes_against_the_stored_t84_areas():
    t84 = json.loads((REPO / "logs/l5_twoway/t84/sonata_areas_style0.json").read_text())
    same = {"stations": {tag: {"total_area_by_material": {"CarbonUD": st["areas"]["CarbonUD"]}} for tag, st in t84["stations"].items()}}
    assert {r["class"] for r in T6.area_control(same, t84).values()} == {"PASS"}
    moved = {"stations": {tag: {"total_area_by_material": {"CarbonUD": 1.01 * st["areas"]["CarbonUD"]}} for tag, st in t84["stations"].items()}}
    assert {r["class"] for r in T6.area_control(moved, t84).values()} == {"FAIL"}


LAYERS = [  # [segment, ID, S1, S2, thickness, MatID, name] as ``tools/l5tw_t84_sonata.py areas`` records them, plus the material name
    {"segment": 0, "id": 1, "material": "paint", "thickness": 0.001},
    {"segment": 0, "id": 2, "material": "triax", "thickness": 0.01},
    {"segment": 0, "id": 3, "material": "ud", "thickness": 0.05},
    {"segment": 0, "id": 4, "material": "ud", "thickness": 0.05},
    {"segment": 0, "id": 5, "material": "ud", "thickness": 0.012},  # LE reinforcement: same material, other thickness
    {"segment": 1, "id": 1, "material": "ud", "thickness": 0.05},  # a web layer with the same material and thickness: another segment, not a cap
]


def test_identify_caps_picks_the_two_layers_of_the_cap_thickness_in_the_outer_segment():
    assert T6.identify_caps(LAYERS, "ud", 0.05) == [2, 3]


@pytest.mark.parametrize("t_yaml", [0.2, 0.012])
def test_identify_caps_refuses_what_is_not_exactly_two(t_yaml):
    assert T6.identify_caps(LAYERS, "ud", t_yaml) is None  # none, or one: not guessed


# ------------------------------------------------------------------------------------------------------------
# station directories: read-back gate and the N03 comparison
# ------------------------------------------------------------------------------------------------------------
def _station_dir(root: Path, etas, *, style=0, variant="base", mesh=400, sha="s" * 64, dat="X_BeamDyn_Blade.dat", failed=(), skip_stamp=()):
    status = {}
    for e in etas:
        tag = f"{e:.6f}"
        status[tag] = "FAILED RuntimeError: x" if tag in failed else "ok 5s"
        d = root / f"eta_{tag}"
        d.mkdir(parents=True)
        if tag not in failed:
            (d / dat).write_text("x")
            if tag not in skip_stamp:
                (d / "cache_stamp.json").write_text(json.dumps({"yaml_sha256": sha, "cutoff_style": style, "mesh_resolution": mesh, "variant": variant}))
    (root / "status.json").write_text(json.dumps({"sha256": sha, "cutoff_style": style, "mesh_resolution": mesh, "variant": variant, "status": status}))


def test_readback_accepts_a_consistent_directory(tmp_path):
    _station_dir(tmp_path / "d", [0.0, 0.5])
    r = T6.readback(tmp_path / "d", style=0, variant="base", mesh=400, yaml_sha="s" * 64, etas=[0.0, 0.5], dat="X_BeamDyn_Blade.dat")
    assert r["ok"] and r["failed"] == [] and r["problems"] == []


def test_readback_refuses_another_style_mesh_variant_or_yaml(tmp_path):
    _station_dir(tmp_path / "d", [0.0], style=2)
    for kw in ({"style": 0}, {"mesh": 800}, {"variant": "noadh"}, {"yaml_sha": "t" * 64}):
        args = {"style": 2, "variant": "base", "mesh": 400, "yaml_sha": "s" * 64, **kw}
        r = T6.readback(tmp_path / "d", etas=[0.0], dat="X_BeamDyn_Blade.dat", **args)
        assert not r["ok"] and r["problems"], kw


def test_readback_refuses_a_missing_station_or_stamp_and_never_reads_a_bool_as_the_style(tmp_path):
    _station_dir(tmp_path / "a", [0.0, 0.5], skip_stamp={"0.500000"})
    r = T6.readback(tmp_path / "a", style=0, variant="base", mesh=400, yaml_sha="s" * 64, etas=[0.0, 0.5, 0.6], dat="X_BeamDyn_Blade.dat")
    assert not r["ok"] and any("0.500000" in p and "stamp" in p for p in r["problems"]) and any("0.600000" in p for p in r["problems"])
    _station_dir(tmp_path / "b", [0.0], style=False)
    assert not T6.readback(tmp_path / "b", style=0, variant="base", mesh=400, yaml_sha="s" * 64, etas=[0.0], dat="X_BeamDyn_Blade.dat")["ok"]


def test_readback_lists_a_failed_station_only_when_the_caller_allows_it(tmp_path):
    _station_dir(tmp_path / "d", [0.0, 0.5], failed={"0.500000"})
    kw = {"style": 0, "variant": "base", "mesh": 400, "yaml_sha": "s" * 64, "etas": [0.0, 0.5], "dat": "X_BeamDyn_Blade.dat"}
    assert not T6.readback(tmp_path / "d", **kw)["ok"]
    r = T6.readback(tmp_path / "d", allow_failed=True, **kw)
    assert r["ok"] and r["failed"] == ["0.500000"]


def test_compare_station_classes_follow_the_two_class_rule_of_t2():
    k = np.diag([1.0, 2, 3, 4, 5, 6]) * 1e9
    m = np.diag([1.0, 1, 1, 2, 2, 2]) * 1e2
    assert T6.compare_station((k, m), (k, m))["class"] == "reproducible"
    assert T6.compare_station((k * (1 + 1e-5), m), (k, m))["class"] == "scattered-accepted"
    assert T6.compare_station((k * (1 + 1e-2), m), (k, m))["class"] == "finding"


def test_load_dir_reads_stored_station_files_by_the_blade_dat_name():
    cfg = T6.BLADES["iea22"]
    got = T6.load_dir(REPO / "logs/l3xm/iea22/sonata/base", [0.206897], cfg["dat"])
    k, m = got[0.206897]
    assert k.shape == (6, 6) and m.shape == (6, 6) and k[2, 2] > 0 and m[0, 0] > 0


# ------------------------------------------------------------------------------------------------------------
# what the sbatch files may ask for (AGENTS.md): --ntasks only, dev partition under 20 min, TMPDIR under $SCRATCH/tmp, README hash guard
# ------------------------------------------------------------------------------------------------------------
SBATCH = sorted((REPO / "scripts/slurm").glob("sonata_style0_t6_*.sbatch"))


def test_sbatch_files_exist():
    assert SBATCH, "no scripts/slurm/sonata_style0_t6_*.sbatch written yet"


@pytest.mark.parametrize("path", SBATCH, ids=lambda p: p.name)
def test_sbatch_requests_ntasks_only_and_a_dev_time_limit(path):
    text = path.read_text()
    directives = re.findall(r"^#SBATCH\s+(--[a-z-]+)", text, flags=re.M)
    assert directives.count("--ntasks") == 1
    assert not {"--nodes", "--ntasks-per-node", "--cpus-per-task", "--mem", "--mem-per-cpu", "--exclusive"} & set(directives)
    limit = re.search(r"^#SBATCH\s+--time=(\d+):(\d+):(\d+)", text, flags=re.M)
    assert limit and int(limit[1]) * 60 + int(limit[2]) + (int(limit[3]) > 0) <= 19, "dev partition: under 20 min"
    assert "TMPDIR=$SCRATCH/tmp/" in text
    assert "git " not in re.sub(r"#.*", "", text).replace("git -C", "")  # no git write; only read-only rev-parse of the SONATA source


@pytest.mark.parametrize("path", SBATCH, ids=lambda p: p.name)
def test_sbatch_embeds_the_sha256_of_the_preset_readme(path):
    sha_file = REPO / "logs/sonata_style0/t6/README.sha256"
    if not sha_file.exists():
        pytest.skip("README.sha256 not written yet")
    sha = sha_file.read_text().split()[0]
    assert sha in path.read_text()


# ------------------------------------------------------------------------------------------------------------
# the commands at the boundary: the style-0 read-back gate on the real T2 products, and the SONATA-side `areas` with SONATA stubbed
# ------------------------------------------------------------------------------------------------------------
def test_gates_command_passes_on_t2_replicate_1_and_refuses_a_set_that_does_not_exist_yet(tmp_path):
    assert T6.main(["gates", "--blade", "iea15", "--out", str(tmp_path / "g15.json")]) == 0
    assert (tmp_path / "g15.json").exists()
    if not (REPO / "logs/sonata_style0/t6/sonata/iea22/base/status.json").exists():
        assert T6.main(["gates", "--blade", "iea22", "--out", str(tmp_path / "g22.json")]) == 1


def test_gates_command_never_overwrites_its_output(tmp_path):
    (tmp_path / "g.json").write_text("x")
    with pytest.raises(FileExistsError):
        T6.main(["gates", "--blade", "iea15", "--out", str(tmp_path / "g.json")])


def test_areas_command_records_style_sha_reader_and_failures_without_retrying(tmp_path, monkeypatch):
    import l3xm_t9_sonata as T9
    import l7n_sonata as L7

    built = []

    class FakeJob:
        def __init__(self, **kw):
            self.kw = kw
            built.append((kw["cutoff_style"], kw["stations"][0]))

        def blade_gen_section(self, **kw):
            if self.kw["stations"][0] == 0.6:
                raise RuntimeError("meshing failed")

    class FakeReader:
        SPLIT_PAIRS: dict = {}

        @staticmethod
        def install_split_recorder():
            return None

        @staticmethod
        def read_section(job, mesh):
            return {"mesh": mesh, "layers": [], "total_area_by_material": {"ud": 1.0}}

    monkeypatch.setattr(T6, "_load_layer_reader", lambda: (FakeReader, "f" * 64))
    monkeypatch.setattr(T9, "load_sonata", lambda: (FakeJob, None, None))
    monkeypatch.setattr(L7, "verify_cutoff_style", lambda job, style, eta: None)
    out = tmp_path / "a.json"
    yaml_path = REPO / "tests/IEA22MW/reference/upstream/IEA-22-280-RWT.yaml"
    assert T6.main(["areas", str(yaml_path), str(out), "2", "0.5,0.6", "400"]) == 0
    rec = json.loads(out.read_text())
    assert rec["cutoff_style"] == 2 and rec["mesh_resolution"] == 400 and rec["layer_reader_sha256"] == "f" * 64
    assert rec["yaml_sha256"] == "6b844389cdf34df398a51d201efb849c4317b8e84b977af2a788b2c61f95231a"
    assert rec["stations"]["0.500000"]["status"].startswith("ok") and rec["stations"]["0.600000"]["status"].startswith("FAILED RuntimeError")
    assert built == [(2, 0.5), (2, 0.6)]  # style passed explicitly, each station built once
    with pytest.raises(FileExistsError):
        T6.main(["areas", str(yaml_path), str(out), "2", "0.5", "400"])


# ------------------------------------------------------------------------------------------------------------
# T13 chain wrapper (README_t13.md): run-time setting of the driver's SONATA_BLADES / BD_RESULTS, the style-2 control, the style-0 gates
# ------------------------------------------------------------------------------------------------------------
def _stored_t13(blade):
    return json.loads((REPO / f"logs/l3xm/{blade}/N20/ei_sonata/result.json").read_text())


def test_compare_result_is_exact_outside_the_provenance_keys():
    a = {"z": [1.0, 2.0], "eb": {"LC2": {"chain": {"adh": {"ei_side": 0.9453318439705158}}}}, "mesh": "m", "jobid": None, "elapsed_s": 1.0, "shell_source": "x", "fe_source": "p", "bd_source": "q"}
    b = json.loads(json.dumps(a))
    b.update({"jobid": 5, "elapsed_s": 9.0, "shell_source": "y", "fe_source": "r", "bd_source": "s"})
    r = T6.compare_result(b, a)
    assert r["ok"] and r["max_rel"] == 0.0 and r["differences"] == []
    b["eb"]["LC2"]["chain"]["adh"]["ei_side"] *= 1 + 1e-9
    r = T6.compare_result(b, a)
    assert not r["ok"] and r["differences"] == ["eb.LC2.chain.adh.ei_side"] and r["max_rel"] == pytest.approx(1e-9, rel=1e-3)


def test_compare_result_refuses_other_strings_shapes_and_keys():
    a = {"mesh": "m", "z": [1.0, 2.0], "k": 1.0}
    for b in ({"mesh": "n", "z": [1.0, 2.0], "k": 1.0}, {"mesh": "m", "z": [1.0], "k": 1.0}, {"mesh": "m", "z": [1.0, 2.0]}, {"mesh": "m", "z": [1.0, 2.0], "k": 1.0, "extra": 1}):
        assert not T6.compare_result(b, a)["ok"], b


def test_patched_t13_sets_and_restores_the_driver_dictionaries_even_on_error():
    class Mod:
        SONATA_BLADES = {"iea22": {"adh": "old_a", "noadh": "old_w"}, "iea34": {"adh": "x", "noadh": "y"}}
        BD_RESULTS = {"iea22": "old.json", "iea34": "z.json"}

    before = (json.dumps(Mod.SONATA_BLADES, sort_keys=True), dict(Mod.BD_RESULTS))
    with T6.patched_t13(Mod, "iea22", {"adh": "/new/a", "noadh": "/new/w"}, "/new/r.json"):
        assert Mod.SONATA_BLADES["iea22"] == {"adh": "/new/a", "noadh": "/new/w"} and Mod.BD_RESULTS["iea22"] == "/new/r.json"
        assert Mod.SONATA_BLADES["iea34"] == {"adh": "x", "noadh": "y"} and Mod.BD_RESULTS["iea34"] == "z.json"
    assert (json.dumps(Mod.SONATA_BLADES, sort_keys=True), Mod.BD_RESULTS) == before
    with pytest.raises(RuntimeError), T6.patched_t13(Mod, "iea22", {"adh": "/n", "noadh": "/n"}, "/n.json"):
        raise RuntimeError("boom")
    assert (json.dumps(Mod.SONATA_BLADES, sort_keys=True), Mod.BD_RESULTS) == before


def test_copy_shell_inputs_copies_the_two_stored_files_and_never_overwrites(tmp_path):
    rec = T6.copy_shell_inputs("iea22", tmp_path)
    for name in ("ei_sonata", "s2_shell"):
        src = REPO / f"logs/l3xm/iea22/N20/{name}/result.json"
        dst = tmp_path / f"iea22/N20/{name}/result.json"
        assert dst.read_bytes() == src.read_bytes() and rec[name]["sha256"] == T6.S2._sha256(src)
    with pytest.raises(FileExistsError):
        T6.copy_shell_inputs("iea22", tmp_path)


@pytest.mark.parametrize("blade", ["iea15", "iea22", "iea34"])
def test_style2_control_reproduces_the_stored_chain_exactly(blade, tmp_path):
    out = T6.run_t13(blade, tmp_path, style=2)
    res = json.loads((tmp_path / f"{blade}/N20/ei_sonata/result.json").read_text())
    cmp = T6.compare_result(res, _stored_t13(blade))
    assert cmp["ok"], cmp
    assert out["control"]["ok"] and out["control"]["max_rel"] <= T6.T13_TOL


def test_run_t13_style0_is_refused_without_a_passing_control_for_the_blade(tmp_path):
    with pytest.raises(SystemExit, match="control"):
        T6.run_t13("iea22", tmp_path / "out", style=0, control_file=tmp_path / "missing.json")


def test_gate_style0_inputs_accepts_the_t6_roots_and_refuses_a_style2_station_or_a_changed_blade(tmp_path):
    root = REPO / "logs/sonata_style0/t6/bd/s0"
    if not (root / "iea15/N20/bd_prep/provenance.json").exists():
        pytest.skip("style-0 BeamDyn roots not present")
    assert T6.gate_style0_inputs("iea15", root)["ok"]
    bad = tmp_path / "s0/iea15/N20"
    (bad / "bd_prep").mkdir(parents=True)
    (bad / "report_bd").mkdir()
    prov = json.loads((root / "iea15/N20/bd_prep/provenance.json").read_text())
    prov["variants"]["adh"]["station_source"]["0.200000"] = "logs/l3v2/p7n71/sonata/eta_0.200000/IEA-15-240-RWT_BeamDyn_Blade.dat"
    (bad / "bd_prep/provenance.json").write_text(json.dumps(prov))
    r = T6.gate_style0_inputs("iea15", tmp_path / "s0", check_stations=False)
    assert not r["ok"] and any("style-2" in p or "outside" in p for p in r["problems"])


def test_chain_gates_g_s_and_g_c3():
    st = _stored_t13("iea22")
    assert T6.gate_g_s(st, st)["ok"]
    other = json.loads(json.dumps(st))
    other["eb"]["LC2"]["chain"]["adh"]["shell_only_excess"] *= 1 + 1e-6
    assert not T6.gate_g_s(other, st)["ok"]
    c3 = {"rows": {"style 0 (this unit)": [{"quantity": "LC2", "pct": {"adh": 100.0 * (st["eb"]["LC2"]["chain"]["adh"]["measured"] - 1.0), "noadh": 100.0 * (st["eb"]["LC2"]["chain"]["noadh"]["measured"] - 1.0)}},
                                           {"quantity": "LC3", "pct": {"adh": 100.0 * (st["eb"]["LC3"]["chain"]["adh"]["measured"] - 1.0), "noadh": 100.0 * (st["eb"]["LC3"]["chain"]["noadh"]["measured"] - 1.0)}}]}}
    assert T6.gate_g_c3(st, c3)["ok"]
    c3["rows"]["style 0 (this unit)"][0]["pct"]["adh"] += 0.01
    assert not T6.gate_g_c3(st, c3)["ok"]


def test_chain_rows_give_the_three_factors_in_percent():
    rows = T6.chain_rows(_stored_t13("iea15"))
    r = next(x for x in rows if x["lc"] == "LC2" and x["variant"] == "adh")
    assert (round(r["shell_only_excess_pct"], 2), round(r["ei_side_pct"], 2), round(r["beam_model_residual_pct"], 2)) == (10.15, -5.47, -3.81)
    assert round(r["product_pct"], 2) == 0.16
