"""Post-processing of the L5 two-way T14 run JSONs (tools/l5tw_t14_report.py), on a synthetic run with known numbers."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t14_report as R  # noqa: E402

FR = ("0.4", "0.5", "0.6", "0.7", "0.8", "0.95")


def fr(v: float) -> dict:
    return dict.fromkeys(FR, v)


def synthetic_run(n: int = 20, shell_t=-0.10, shell_b=0.02, shell_s=-0.05, shell_i=0.01, bd_t=-0.32, bd_b=0.26, bd_s=-0.39, base_bd=-0.204, base_sh=-0.210, closure=-0.004) -> dict:
    z = np.linspace(0.0, 117.0, 40)
    tw = 0.0004 * z  # BD tip torque response: 3e4 N m / GJ of 4.3e9 N m^2 per deg... any linear profile
    states = {"torque": shell_t, "bend": shell_b, "shear": shell_s, "intro": shell_i}
    z06 = 0.6 * 120.97 - 3.97

    def lin(v):  # a profile growing linearly with z and reaching v at r/R 0.6
        return (v * z / z06).tolist()

    prof_sh = {g: {"slab": fr(v), "prod": fr(v * 0.9), "slab_z": z.tolist(), "slab_deg": lin(v), "prod_z": z.tolist(), "prod_deg": lin(v * 0.9)} for g, v in states.items()}
    prof_bd = {"torque": bd_t, "bend": bd_b, "shear": bd_s}
    k = np.array([[1.0e8 + 1e6 * i] for i in range(0, 26)]).ravel()
    return {
        "config": {"chord_divisions": float(n), "tip_loads": {"Mz": [[0, 0, 0], [0, 0, 3.0e4]], "Fy": [[0, 2.0e4, 0], [0, 0, 0]]}},
        "strips": {"n": 236, "sum_groups_max_abs_err": 1e-11,
                   "resultants_at_06R": {"0.6": {"z0": 68.6, "V_N": [4.0e4, 4.4e5, 3.0e4], "torque_Nm": -3.9e4, "strip_Mz_only_Nm": -5.5e4, "bending_Nm": [-1e7, 9e5, 0.0]}}},
        "shell": {"intro_force_norm_rel": 0.2, "intro_net_wrench_rel_max": 1e-12, "base": {"slab": fr(base_sh), "prod": fr(base_sh + 0.01)},
                  "groups": prof_sh,
                  "tip": {"Mz": {"slab": fr(0.2), "prod": fr(0.19)}, "Fy": {"slab": fr(0.0005), "prod": fr(0.0004)}}},
        "bd": {"variants": {"full": {"base": fr(base_bd), "total": fr(base_bd + bd_t + bd_b + bd_s + closure), "inc": fr(bd_t + bd_b + bd_s + closure)},
                            "k66_shell/torque": {"base": fr(base_bd), "total": fr(base_bd + shell_t), "inc": fr(shell_t)},
                            "k66_shell/full": {"base": fr(base_bd), "total": fr(base_bd), "inc": fr(-0.3)}},
               "groups": {g: {"inc": fr(v), "z": z.tolist(), "inc_twist_deg": lin(v)} for g, v in prof_bd.items()},
               "group_variants": {"no_shear_twist/shear": {"inc": fr(-0.06)}},
               "tip": {"Mz": {"inc": fr(0.25), "z": z.tolist(), "inc_twist_deg": tw.tolist()}, "Fy": {"inc": fr(0.001), "z": z.tolist(), "inc_twist_deg": tw.tolist()}}},
        "gj": {"z": (np.arange(26) * 4.5).tolist(), "gj_shell": (0.9 * k).tolist(), "k66": k.tolist(), "factor": [0.9] * 26},
        "sonata": {"z": (np.arange(26) * 4.5).tolist(), "k16_k11": [0.08] * 26, "k26_k22": [0.04] * 26, "k34_k33": [0.2] * 26, "k35_k33": [-0.01] * 26, "max_abs_twist_bend_coupling": [0.0, 0.0]},
    }


def test_split_parts_telescope_to_the_gap_exactly_for_both_reads():
    run = synthetic_run()
    for read in R.READS:
        s = R.split(run, read)
        assert s["parts_sum"] == pytest.approx(s["gap"], abs=1e-12)
        assert s["gap"] == pytest.approx(s["bd_total"] - s["shell_total"], abs=1e-12)
    s = R.split(run, "slab")
    assert s["parts"]["(a) torque state (torsional stiffness)"] == pytest.approx(-0.32 - (-0.10))
    assert s["parts"]["(c') load introduction (shell only, min-norm vs production field)"] == pytest.approx(-0.01)
    assert s["parts"]["(d) preload state (cone + centrifugal, no aero)"] == pytest.approx(-0.204 - (-0.210))
    assert s["parts"]["(d') BeamDyn superposition closure (full - sum of states)"] == pytest.approx(-0.004)


def test_production_read_uses_the_shell_production_numbers_and_the_same_beamdyn():
    run = synthetic_run()
    a, b = R.split(run, "slab"), R.split(run, "prod")
    assert a["bd_total"] == b["bd_total"] and a["shell_total"] != b["shell_total"]
    assert b["shell_states"]["torque"] == pytest.approx(-0.10 * 0.9)


def test_shear_split_separates_the_beamdyn_k16_k26_effect():
    s = R.shear_split(synthetic_run())
    assert s["bd_K16_K26_effect"] == pytest.approx(-0.39 - (-0.06))


def test_region_split_adds_root_and_mid_to_the_state_gap_for_both_reads():
    run = synthetic_run()
    frac = R.Z_CUT / R.K.z_at(0.6)
    for read in R.READS:
        rg = R.region_split(run, read)
        s = R.split(run, read)
        k = 0.9 if read == "prod" else 1.0
        assert rg["torque"]["gap_root"] == pytest.approx((-0.32 - (-0.10 * k)) * frac, rel=1e-9)
        assert rg["torque"]["gap_mid"] == pytest.approx((-0.32 - (-0.10 * k)) * (1 - frac), rel=1e-9)
        for g in (*R.STATES, "intro"):
            assert rg[g]["gap_root"] + rg[g]["gap_mid"] == pytest.approx(rg[g]["bd_root"] + rg[g]["bd_mid"] - rg[g]["shell_root"] - rg[g]["shell_mid"], abs=1e-12)
        # states only: the region sums add up to the state part of the split (everything but preload and closure)
        state_parts = (s["parts"]["(a) torque state (torsional stiffness)"] + s["parts"]["(b) bend state (bend-twist coupling)"] + s["parts"]["(c) shear state (elastic axis)"]
                       + s["parts"]["(c') load introduction (shell only, min-norm vs production field)"])
        assert rg["gap_root_sum"] + rg["gap_mid_sum"] == pytest.approx(state_parts, abs=1e-9)
        assert rg["gap_bend_plus_shear_mid"] == pytest.approx(rg["bend"]["gap_mid"] + rg["shear"]["gap_mid"], abs=1e-15)


def test_gj_table_reports_shell_over_k66_and_the_beamdyn_extraction_check_in_the_band():
    run = synthetic_run()
    bredt = {"est": {"c_thin_wall": {"z": [0.0, 117.0], "gj": [2.0e8, 2.0e8]}}}
    rows = R.gj_table(run, bredt)
    assert rows and all(R.K.z_at(0.35) <= w["z"] <= R.K.z_at(0.75) for w in rows)
    assert all(w["shell_over_k66"] == pytest.approx(0.9) for w in rows)
    assert all(w["bredt"] == pytest.approx(2.0e8) for w in rows)
    # BD extraction: T0 / slope of the synthetic profile (0.0004 deg per m)
    expect = 3.0e4 / np.radians(0.0004)
    assert all(w["bd_extracted"] == pytest.approx(expect, rel=1e-9) for w in rows)
    assert R.gj_table({"bd": run["bd"], "config": run["config"]}, None) == []


def test_end_to_end_writes_markdown_and_json_with_the_gap_row(tmp_path, monkeypatch):
    monkeypatch.setattr(R, "CROSS", tmp_path / "none.json")
    monkeypatch.setattr(R, "BREDT", tmp_path / "none2.json")
    p20, p30 = tmp_path / "r20.json", tmp_path / "r30.json"
    p20.write_text(json.dumps(synthetic_run(20)))
    p30.write_text(json.dumps(synthetic_run(30, shell_t=-0.11)))
    out = tmp_path / "rep"
    assert R.main([str(p20), str(p30), "--out", str(out)]) == 0
    md = out.with_suffix(".md").read_text()
    assert "Where along the span the gap is generated" in md and "(b) + (c) together" in md
    assert "## N20" in md and "## N30" in md and "**gap (BD total - shell total)**" in md and "Mesh sensitivity N20 -> N30" in md
    doc = json.loads(out.with_suffix(".json").read_text())
    assert set(doc["runs"]) == {"N20", "N30"}
    d20, d30 = doc["runs"]["N20"]["split"]["slab"], doc["runs"]["N30"]["split"]["slab"]
    assert d30["parts"]["(a) torque state (torsional stiffness)"] - d20["parts"]["(a) torque state (torsional stiffness)"] == pytest.approx(0.01)


def test_closure_json_next_to_the_run_is_rendered(tmp_path, monkeypatch):
    monkeypatch.setattr(R, "CROSS", tmp_path / "none.json")
    monkeypatch.setattr(R, "BREDT", tmp_path / "none2.json")
    (tmp_path / "r20.json").write_text(json.dumps(synthetic_run(20)))
    v = {"inc": fr(-0.24), "total": fr(-0.4233), "base": fr(-0.2)}
    (tmp_path / "closure_n20.json").write_text(json.dumps({"factor": {"f": 0.269, "shell_bend_plus_shear": 0.0843, "bd_bend_plus_shear": -0.1342, "bd_bend_plus_shear_no_k16_k26": 0.1648}, "variants": {"k16k26_scaled": v},
                                                           "shell": {"inc_slab": -0.2154, "base_slab": -0.2099, "total_slab": -0.4253}}))
    assert R.main([str(tmp_path / "r20.json"), "--out", str(tmp_path / "rep")]) == 0
    md = (tmp_path / "rep.md").read_text()
    assert "One-parameter closure" in md and "f = (shell (bend + shear)" in md and "| k16k26_scaled | -0.2400 | -0.4233 | +0.0020 |" in md
    assert json.loads((tmp_path / "rep.json").read_text())["runs"]["N20"]["closure"]["factor"]["f"] == 0.269
