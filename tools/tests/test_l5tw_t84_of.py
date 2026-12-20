"""L5 T84 step 3(b): corrected-blade OpenFAST q0 (tools/l5tw_t84_of.py), pure parts: deck copy with only the blade replaced, the q0 table from the DT ladder, the rows beside q0 / ours."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t84_of as O  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
FILES = ("AeroDyn15.dat", "BeamDyn.dat", "ElastoDyn.dat", "IEA-15-240-RWT_BeamDyn_blade.dat", "run.fst")


def make_case(d: Path, tag: str) -> Path:
    d.mkdir(parents=True)
    for f in FILES:
        (d / f).write_text(f"{f} {tag}\n")
    (d / "run.out").write_text("big output\n")
    (d / "run.log").write_text("log\n")
    return d


def test_copy_deck_replaces_only_the_blade_and_never_copies_outputs(tmp_path):
    src = make_case(tmp_path / "src", "q0")
    blade = tmp_path / "new_blade.dat"
    blade.write_text("corrected blade\n")
    dst = tmp_path / "dst"
    O.copy_deck(src, dst, blade)
    assert sorted(p.name for p in dst.iterdir()) == sorted(FILES)
    assert (dst / "IEA-15-240-RWT_BeamDyn_blade.dat").read_text() == "corrected blade\n"
    assert O.file_diff(src, dst) == ["IEA-15-240-RWT_BeamDyn_blade.dat"]


def test_file_diff_flags_any_other_changed_input(tmp_path):
    src = make_case(tmp_path / "src", "q0")
    dst = make_case(tmp_path / "dst", "q0")
    assert O.file_diff(src, dst) == []
    (dst / "BeamDyn.dat").write_text("edited\n")
    assert O.file_diff(src, dst) == ["BeamDyn.dat"]


def test_copy_deck_refuses_to_overwrite_an_existing_deck(tmp_path):
    src = make_case(tmp_path / "src", "q0")
    blade = tmp_path / "b.dat"
    blade.write_text("x\n")
    O.copy_deck(src, tmp_path / "dst", blade)
    with pytest.raises(FileExistsError):
        O.copy_deck(src, tmp_path / "dst", blade)


def _reads(scale: float):
    base = {"power_MW": 15.0, "thrust_MN": 2.0, "torque_MNm": 19.0, "tip_flap_m": 14.0, "tip_edge_m": -1.5, "tip_rot_deg": -1.0, "twist_deg": {"0.6": -0.9, "0.8": -2.4, "0.95": -3.7}}

    def f(q):
        return {**base, **{k: v + scale * 0.1 * abs(v) for k, v in base.items() if k != "twist_deg"}, "twist_deg": {k: v + scale * 0.1 for k, v in base["twist_deg"].items()}}[q]

    return {k: f(k) for k in base}


def test_q0_table_is_the_richardson_of_the_ladder_and_delta_is_flex_over_rigid():
    dts = [0.01, 0.005, 0.0025, 0.00125]
    flex = {dt: _reads(dt) for dt in dts}  # first-order in DT: q(dt) = q0 (1 + 0.1 dt / dt) -> linear in dt
    rigid = {dt: _reads(0.0) for dt in dts}
    t = O.q0_table(flex, rigid)
    assert t["power_MW/flex"]["richardson"]["q0_last"] == pytest.approx(15.0, abs=1e-9)
    assert t["tip_flap_m/flex"]["richardson"]["q0_last"] == pytest.approx(14.0, abs=1e-9)
    assert t["twist_0.95/flex"]["richardson"]["q0_last"] == pytest.approx(-3.7, abs=1e-9)
    assert t["delta_power"]["richardson"]["q0_last"] == pytest.approx(0.0, abs=1e-9)
    assert t["power_MW/rigid"]["richardson"]["q0_last"] == pytest.approx(15.0 + 0.0, abs=1e-9)
    assert t["delta_thrust"]["values"][0] == pytest.approx(100.0 * (_reads(0.01)["thrust_MN"] / _reads(0.0)["thrust_MN"] - 1.0))


def test_rows_beside_with_the_stored_q0_reproduce_the_stored_relative_differences():
    coupled = json.loads((REPO / "logs/l5_twoway/t68/coupled.json").read_text())
    refs = json.loads((REPO / "logs/l5_twoway/t44/dt_refs5.json").read_text())
    q0 = {k: v["richardson"]["q0_last"] for k, v in refs["table"].items()}
    rows = O.rows_beside(q0, coupled)
    prod = {(r["id"], r["definition"]): r for r in coupled["rows"]["production"]}
    for r in rows:
        s = prod[(r["id"], r["definition"])]
        assert r["q0_old"] == pytest.approx(s["q0"], rel=1e-9)
        assert r["variants"]["production"]["rel_new"] == pytest.approx(s["rel_q0"], abs=1e-9)
        assert r["variants"]["production"]["verdict_new"] == s["verdict_q0"]
    assert {r["id"] for r in rows} == {"P1", "P2", "P3", "D1", "D2", "D3", "F1", "E1", "W1", "W2", "W3"}
