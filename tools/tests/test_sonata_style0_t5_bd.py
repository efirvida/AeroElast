"""sonata-style0-adoption T5 BeamDyn driver (tools/sonata_style0_t5_bd.py): the T71 / T80 harnesses (tools/l7n_bd.py, tools/l7w_bd.py, unmodified) pointed at the station directories of one table.

BeamDyn, SONATA and the shell mesh are never run here: the harness ``main`` functions are replaced by recorders.  Pre-set rules: logs/sonata_style0/t5/README.md.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import sonata_style0_t5 as T  # noqa: E402
import sonata_style0_t5_bd as BD  # noqa: E402

REPO = Path(__file__).resolve().parents[2]


def test_resolve_names_the_stored_style_2_and_the_t2_style_0_products():
    s2, s0 = BD.resolve(2), BD.resolve(0)
    assert s2["base"] == REPO / "logs/l3v2/p7n71/sonata" and s2["noadh"] == REPO / "logs/l3v2/p7n71/sonata_noadh"
    assert s2["table"] == REPO / "logs/l3v2/p7n71/sections/sonata_yaml.json" and s2["table_noadh"] == REPO / "logs/l3v2/p7n71/sections/sonata_noadh.json"
    assert s0["base"] == REPO / "logs/sonata_style0/t2/base/r1" and s0["noadh"] == REPO / "logs/sonata_style0/t2/noadh/r1"
    assert s0["table"] == REPO / "logs/sonata_style0/t2/products/sonata_style0_base_r1.json" and s0["table_noadh"] == REPO / "logs/sonata_style0/t2/products/sonata_style0_noadh_r1.json"


def test_resolve_refuses_any_other_style():
    with pytest.raises(ValueError):
        BD.resolve(1)


def test_argv_of_the_t71_main_run_is_the_documented_command_with_up_0_only():
    argv = BD.build_argv("main", work="W", out="O", ntasks=12, variants=None)
    assert argv[:2] == ["l7n_bd.py", "main"]
    assert argv[argv.index("--ups") + 1] == "0" and "-4" not in argv
    v = argv[argv.index("--variants") + 1 : argv.index("--variants") + 1 + len(BD.MAIN_VARIANTS)]
    assert tuple(v) == BD.MAIN_VARIANTS
    assert argv[argv.index("--ntasks") + 1] == "12"


def test_argv_of_the_comp_run_uses_the_tip_station_117_and_the_three_variants():
    argv = BD.build_argv("comp", work="W", out="O", ntasks=12, variants=None)
    assert argv[:2] == ["l7n_bd.py", "comp"] and argv[argv.index("--stations") + 1] == "117"
    assert tuple(argv[argv.index("--variants") + 1 : argv.index("--variants") + 4]) == BD.COMP_VARIANTS


def test_argv_of_the_s7_run_leaves_the_t80_defaults():
    argv = BD.build_argv("s7", work="W", out="O", ntasks=12, variants=None)
    assert argv[0] == "l7w_bd.py" and "--variants" not in argv


def test_refuses_an_output_that_exists(tmp_path):
    out = tmp_path / "x.json"
    out.write_text("{}")
    with pytest.raises(FileExistsError):
        BD.check_paths(tmp_path / "work", out)


def test_refuses_a_work_directory_that_exists_and_is_not_empty(tmp_path):
    w = tmp_path / "w"
    w.mkdir()
    (w / "f").write_text("x")
    with pytest.raises(FileExistsError):
        BD.check_paths(w, tmp_path / "o.json")


def test_s7_needs_the_stated_shell_mesh_configuration(monkeypatch):
    monkeypatch.delenv("V2_BLADE_CHORD_DIVISIONS", raising=False)
    with pytest.raises(RuntimeError):
        BD.check_env("s7")
    monkeypatch.setenv("V2_BLADE_CHORD_DIVISIONS", "20")
    monkeypatch.setenv("V2_BLADE_MESHER", "gmsh")
    BD.check_env("s7")
    BD.check_env("main")


def test_run_installs_the_directories_calls_the_harness_and_stamps_the_output(tmp_path, monkeypatch):
    import l7n_bd as N

    seen = {}

    def fake_main():
        seen["argv"] = list(sys.argv)
        seen["dirs"] = (N.SONATA_DIR, N.NOADH_DIR)
        out = Path(sys.argv[sys.argv.index("--out") + 1])
        out.write_text(json.dumps({"cases": {}}))

    monkeypatch.setattr(N, "main", fake_main)
    monkeypatch.setattr(BD, "gates", lambda style: {"ok": True, "tables": {}})
    old = (N.SONATA_DIR, N.NOADH_DIR)
    monkeypatch.setenv("T5_README_SHA256", "f" * 64)
    out = tmp_path / "o.json"
    try:
        rc = BD.run("main", style=0, work=tmp_path / "work", out=out, ntasks=3, variants=None)
    finally:
        N.SONATA_DIR, N.NOADH_DIR = old
    assert rc == 0
    assert seen["dirs"] == (BD.resolve(0)["base"], BD.resolve(0)["noadh"])
    stamped = json.loads(out.read_text())["t5"]
    assert stamped["style"] == 0 and stamped["readme_sha256"] == "f" * 64 and stamped["base_dir"] == str(BD.resolve(0)["base"])


def test_run_does_not_call_the_harness_when_a_gate_fails(tmp_path, monkeypatch):
    import l7n_bd as N

    called = []
    monkeypatch.setattr(N, "main", lambda: called.append(1))
    monkeypatch.setattr(BD, "gates", lambda style: {"ok": False, "tables": {}})
    rc = BD.run("main", style=0, work=tmp_path / "w", out=tmp_path / "o.json", ntasks=1, variants=None)
    assert rc == 3 and not called and not (tmp_path / "o.json").exists()


def test_gates_of_the_stored_style_2_directories_hold_against_the_stored_tables():
    need = [BD.resolve(2)[k] for k in ("base", "noadh", "table", "table_noadh")]
    if not all(p.exists() for p in need):
        pytest.skip("stored style-2 products absent")
    g = BD.gates(2)
    assert g["ok"], g


def test_gates_of_the_t2_style_0_directories_hold_against_the_t2_tables():
    need = [BD.resolve(0)[k] for k in ("base", "noadh", "table", "table_noadh")]
    if not all(p.exists() for p in need):
        pytest.skip("T2 style-0 products absent")
    g = BD.gates(0)
    assert g["ok"], g
    assert all(v["readback_ok"] for v in g["tables"].values())


def test_table_gate_uses_the_t5_reader():
    assert BD.T.gate_tables is T.gate_tables
