"""L5 T92: the chain tool (tools/l5tw_t92_chain.py): the products of a station directory, the control verdict, the OpenFAST run plan and decks, the BeamDyn terms against a chosen reference,
and the three-reference closing table with its predicted-against-measured score.  SONATA and OpenFAST are exercised by the jobs; here only stored files and synthetic ones are read."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t84_of as OF  # noqa: E402
import l5tw_t92_chain as C  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
T2 = REPO / "logs/sonata_style0/t2"


# --------------------------------------------------------------------------------------------- products of a station directory
def test_products_of_the_stored_style0_stations_reproduce_the_stored_adopted_blade_byte_for_byte(tmp_path):
    out = C.build_products(T2 / "base/r1", tmp_path / "p", "ctl")
    stored = T2 / "products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_t2.dat"
    assert out["blade"].read_bytes() == stored.read_bytes()  # the same builders (G.build_table, T3B.write_blade) as T2's products
    table = json.loads(out["table"].read_text())
    stored_table = json.loads((T2 / "products/sonata_style0_base_r1.json").read_text())
    assert table["eta"] == stored_table["eta"] and table["K"] == stored_table["K"] and table["M"] == stored_table["M"]


def test_products_refuse_to_overwrite(tmp_path):
    C.build_products(T2 / "base/r1", tmp_path / "p", "ctl")
    with pytest.raises(FileExistsError):
        C.build_products(T2 / "base/r1", tmp_path / "p", "ctl")


def test_products_refuse_a_directory_without_the_deck_stations(tmp_path):
    with pytest.raises(FileNotFoundError):
        C.build_products(tmp_path / "nothing", tmp_path / "p", "ctl")
    assert not (tmp_path / "p").exists()


# --------------------------------------------------------------------------------------------- the control verdict
def test_control_summary_is_met_when_no_station_is_a_finding_and_lists_the_scattered_ones():
    cmp = {"0.100000": {"K": 9.3e-6, "M": 1.0e-6, "class": "scattered-accepted"}, "0.200000": {"K": 5e-14, "M": 0.0, "class": "reproducible"}, "0.300000": {"K": 0.0, "M": 0.0, "class": "reproducible"}}
    s = C.control_summary(cmp)
    assert s["verdict"] == "met" and s["counts"] == {"reproducible": 2, "scattered-accepted": 1, "finding": 0}
    assert s["scattered"] == ["0.100000"] and s["worst"] == pytest.approx(9.3e-6)


def test_control_summary_is_void_when_one_station_is_a_finding():
    cmp = {"0.100000": {"K": 2e-3, "M": 0.0, "class": "finding"}, "0.200000": {"K": 0.0, "M": 0.0, "class": "reproducible"}}
    s = C.control_summary(cmp)
    assert s["verdict"] == "VOID" and s["findings"] == ["0.100000"]


def test_control_against_the_stored_replicates_is_reproducible_everywhere_but_may_scatter_at_eta_01():
    cmp = C.T2.compare_dirs(T2 / "base/r2", T2 / "base/r1", C.BASE_ETAS)
    s = C.control_summary(cmp)
    assert s["verdict"] == "met" and s["counts"]["finding"] == 0  # the stored replicates of T2 are the control's own expectation


# --------------------------------------------------------------------------------------------- run plan and decks
def fake_q0(root: Path) -> Path:
    for name in OF.DT_DIRS.values():
        for fl in ("flex", "rigid"):
            d = root / name / fl
            d.mkdir(parents=True)
            for f in OF.INPUTS:
                (d / f).write_text(f"{name} {fl} {f}\n")
        (root / name / "common").mkdir()
        (root / name / "common" / "x.dat").write_text("common\n")
    return root


def test_case_plan_has_the_two_ladders_and_the_flexible_control_in_two_groups(tmp_path):
    plan = C.case_plan(tmp_path / "runs", q0_root=tmp_path / "q0")
    ids = [c["id"] for c in plan]
    assert ids == ["flex_dt010", "flex_dt005", "flex_dt0025", "flex_dt00125", "rig_dt010", "rig_dt005", "rig_dt0025", "rig_dt00125", "ctl_flex_dt010"]
    assert {c["id"] for c in plan if c["group"] == "B"} == {"flex_dt00125", "rig_dt00125"}
    assert sum(c["group"] == "A" for c in plan) == 7
    assert {c["blade"] for c in plan if c["flavour"] == "flex" and c["kind"] == "ladder"} == {"R"} and {c["blade"] for c in plan if c["flavour"] == "rigid"} == {"rigidR"}
    assert next(c for c in plan if c["id"] == "ctl_flex_dt010")["blade"] == "C"
    assert all(str(c["dst"]).startswith(str(tmp_path / "runs")) for c in plan)


def test_build_decks_changes_only_the_blade_file_and_links_common(tmp_path):
    q0 = fake_q0(tmp_path / "q0")
    blades = {k: tmp_path / f"{k}.dat" for k in ("R", "rigidR", "C")}
    for k, p in blades.items():
        p.write_text(f"blade {k}\n")
    plan = C.case_plan(tmp_path / "runs", q0_root=q0)
    rep = C.build_decks(plan, blades)
    assert rep["ok"] and all(r["differing"] == [OF.BLADE] for r in rep["cases"].values())
    for c in plan:
        assert (c["dst"] / OF.BLADE).read_text() == f"blade {c['blade']}\n"
        assert (c["dst"].parent / "common").is_symlink()
        assert (c["dst"] / "run.fst").read_text() == (Path(c["src"]) / "run.fst").read_text()


def test_build_decks_refuse_an_existing_deck(tmp_path):
    q0 = fake_q0(tmp_path / "q0")
    blades = {k: tmp_path / f"{k}.dat" for k in ("R", "rigidR", "C")}
    for p in blades.values():
        p.write_text("b\n")
    plan = C.case_plan(tmp_path / "runs", q0_root=q0)
    C.build_decks(plan, blades)
    with pytest.raises(FileExistsError):
        C.build_decks(plan, blades)


def test_runs_of_a_group_are_listed_relative_to_the_runs_root(tmp_path):
    plan = C.case_plan(tmp_path / "runs", q0_root=tmp_path / "q0")
    assert C.group_runs(plan, "B", tmp_path / "runs") == ["flex_dt00125/flex", "rig_dt00125/rigid"]
    assert len(C.group_runs(plan, "A", tmp_path / "runs")) == 7


# --------------------------------------------------------------------------------------------- BeamDyn terms against a chosen reference
def test_terms_against_the_old_q0_reproduce_the_stored_t84_terms():
    bd = json.loads((REPO / "logs/l5_twoway/t84/bd_style0.json").read_text())
    stored = json.loads((REPO / "logs/l5_twoway/t84/terms_style0/terms.json").read_text())["terms"]
    old = C.old_q0_for_terms()
    t = C.terms_for(bd, old)
    for k in ("flap", "edge", "twist_0.95"):
        for q in ("shell", "BDlin", "BDnl", "lin", "nl", "clo"):
            assert t[k][q] == pytest.approx(stored[k][q], rel=1e-12, abs=1e-15)


def test_terms_against_another_reference_change_only_the_closure_and_the_ruler():
    bd = json.loads((REPO / "logs/l5_twoway/t84/bd_style0.json").read_text())
    old = C.old_q0_for_terms()
    new = dict(old, flap=14.150891866846017)
    a, b = C.terms_for(bd, old), C.terms_for(bd, new)
    assert b["flap"]["lin"] == a["flap"]["lin"] and b["flap"]["nl"] == a["flap"]["nl"]
    assert b["flap"]["clo"] == pytest.approx(a["flap"]["BDnl"] - 14.150891866846017)
    assert b["flap"]["q0_old"] == 14.150891866846017


# --------------------------------------------------------------------------------------------- the three-reference closing table
def row(i, n20, n30, inside=True, definition="T64 table definition", diag=False):
    return {"id": i, "definition": definition, "diagnostic": diag, "ours_n20": n20, "ours_n30": n30, "s6_change": 0.0, "s6_unit": "%", "s6_inside": inside}


def summary(**kv):
    return {k: {"q0": v, "unc": 1e-3} for k, v in kv.items()}


def test_closing_reads_every_row_against_every_reference_at_both_meshes_with_one_rule():
    rows = [row("F1", 14.12, 14.07), row("D1", -4.336, -4.349, definition="nodal at X+U (reported)")]
    refs = {"style2": summary(**{"tip_flap_m/flex": 15.0, "delta_power": -3.96}), "style0": summary(**{"tip_flap_m/flex": 14.15, "delta_power": -3.914}), "style0R": summary(**{"tip_flap_m/flex": 13.2, "delta_power": -3.9})}
    out = C.closing(rows, refs)
    f = out[0]
    assert f["key"] == "tip_flap_m/flex"
    assert f["reads"]["style2"]["n20"]["class"] == "RED-" and f["reads"]["style0"]["n20"]["class"] == "PASS" and f["reads"]["style0R"]["n20"]["class"] == "RED+"
    assert f["labels"]["style0R"] == "RED+ / mesh-stable"
    assert f["moved_0_to_0R"] is True and f["moved_2_to_0"] is True
    d = out[1]
    assert d["reads"]["style0R"]["n20"]["class"] == "resolved-" and d["reads"]["style0R"]["n20"]["gap"] == pytest.approx(-4.336 + 3.9)
    assert d["moved_0_to_0R"] is False


def test_closing_marks_a_row_whose_mesh_band_is_outside():
    out = C.closing([row("W2", -2.19, -2.07, inside=False)], {"style2": summary(**{"twist_0.8/flex": -2.4}), "style0": summary(**{"twist_0.8/flex": -2.5}), "style0R": summary(**{"twist_0.8/flex": -2.6})})
    assert out[0]["labels"]["style0R"] == "diag RED- / mesh-open (S6 outside)"


def test_score_compares_the_predicted_class_and_the_predicted_change_with_the_measured_ones():
    rows = C.closing([row("F1", 14.12, 14.07)], {"style2": summary(**{"tip_flap_m/flex": 15.0}), "style0": summary(**{"tip_flap_m/flex": 14.15}), "style0R": summary(**{"tip_flap_m/flex": 13.55})})
    pred = {"refs": {"tip_flap_m/flex": {"unit": "%", "pred_change": -4.35, "resolution": 0.011, "q0_pred": 13.53}},
            "rows": [{"id": "F1", "definition": "T64 table definition", "read_pred": {"n20": {"class": "PASS", "rel": 4.3, "gap": 0.58}, "n30": {"class": "PASS", "rel": 3.9, "gap": 0.5}}}]}
    s = C.score(rows, pred)[0]
    assert s["class_pred"] == "PASS" and s["class_meas"] == "PASS" and s["class_hit"] is True
    assert s["change_meas"] == pytest.approx(100 * (13.55 / 14.15 - 1)) and s["change_hit"] is True
    pred["refs"]["tip_flap_m/flex"]["pred_change"] = -1.0
    assert C.score(rows, pred)[0]["change_hit"] is False


# --------------------------------------------------------------------------------------------- symmetrisation of a table by rule (parent's decision on the 0.50 asymmetry of the 0R table)
def spd(n=6, seed=0, scale=1.0):
    import numpy as np

    rng = np.random.default_rng(seed)
    a = rng.normal(size=(n, n))
    return (a @ a.T + n * np.eye(n)) * scale


def asym_table(asym_at: dict):
    """A 3-station table of symmetric positive definite K, with the 6-1 entry pair perturbed at the stations of ``asym_at`` ({index: relative size of the scaled asymmetry})."""
    import numpy as np

    K = np.stack([spd(seed=i) * 1e8 for i in range(3)])
    for i, eps in asym_at.items():
        s = np.sqrt(K[i, 1, 1] * K[i, 5, 5])
        K[i, 1, 5] += eps * s
    return np.array([0.1, 0.5, 0.9]), K


def test_symmetrise_table_symmetrises_only_the_stations_beyond_the_guard_and_records_them():
    import numpy as np

    eta, K = asym_table({1: 5e-6, 2: 2e-7})  # 0.5 beyond the guard (1e-6), 0.9 below it
    K0 = K.copy()
    K2, rep = C.symmetrise_table(eta, K)
    assert np.array_equal(K, K0)  # the input is not mutated
    assert np.array_equal(K2[0], K[0]) and np.array_equal(K2[2], K[2])  # symmetric and below-guard stations are bit-identical: the rule, not a hand edit
    assert np.array_equal(K2[1], 0.5 * (K[1] + K[1].T)) and np.array_equal(K2[1], K2[1].T)
    assert rep["symmetrised"] == ["0.500000"]
    r = rep["stations"]["0.500000"]
    assert r["asymmetry_before"] == pytest.approx(5e-6, rel=1e-3) and r["asymmetry_after"] == 0.0
    ch = r["entries_changed"]
    assert [(c["i"], c["j"]) for c in ch] == [(1, 5)]
    assert ch[0]["K_ij_before"] == K[1, 1, 5] and ch[0]["K_ji_before"] == K[1, 5, 1] and ch[0]["K_after"] == K2[1, 1, 5]
    assert rep["stations"]["0.900000"]["asymmetry_before"] == pytest.approx(2e-7, rel=1e-3) and "0.900000" not in rep["symmetrised"]


def test_symmetrise_table_passes_the_builders_own_guard_afterwards():
    import l5tw_t3_blade as T3B

    eta, K = asym_table({0: 4e-6, 1: 9e-6, 2: 0.0})
    K2, rep = C.symmetrise_table(eta, K)
    T3B.check_matrices("K", K2, eta)  # raises on a violation: the guard itself is not weakened
    with pytest.raises(ValueError, match="not symmetric"):
        T3B.check_matrices("K", K, eta)
    assert rep["symmetrised"] == ["0.100000", "0.500000"]


def test_build_products_symmetrises_the_0R_stations_keeps_the_raw_table_and_leaves_the_control_blade_untouched(tmp_path):
    import numpy as np
    import twist_p1 as tp

    out = C.build_products(C.OUT / "sonata/R", tmp_path / "p", "R")
    raw, sym = json.loads(out["table"].read_text()), json.loads(out["table_sym"].read_text())
    rep = json.loads(out["report"].read_text())
    st = tp.parse_blade(C.OUT / "sonata/R/eta_0.500000/IEA-15-240-RWT_BeamDyn_Blade.dat")[1][0]
    i = raw["eta"].index(0.5)
    assert np.array_equal(np.array(raw["K"][i]), st)  # the raw SONATA table stays as SONATA wrote it
    assert rep["symmetrised"] == ["0.500000"] and not np.array_equal(np.array(sym["K"][i]), st) and np.array_equal(np.array(sym["K"][i]), 0.5 * (st + st.T))
    assert all(raw["K"][j] == sym["K"][j] for j in range(len(raw["eta"])) if j != i) and raw["M"] == sym["M"]
    eta, K, M = tp.parse_blade(out["blade"])
    assert np.array_equal(K[i], 0.5 * (st + st.T))
    ctl = C.build_products(T2 / "base/r1", tmp_path / "c", "ctl")
    assert json.loads(ctl["report"].read_text())["symmetrised"] == [] and json.loads(ctl["table_sym"].read_text())["K"] == json.loads(ctl["table"].read_text())["K"]


# --------------------------------------------------------------------------------------------- the table-level reading: predicted B / A against measured, per quantity and station
def test_table_hits_use_the_pre_set_tolerance_per_quantity_and_separate_in_from_out_of_sample_stations():
    etas = [0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65]
    pred = {"EI_flap": [1.016, 1.110, 1.088, 1.110, 1.035, 1.135, 1.070, 1.139, 1.000], "EA": [1.001] * 9}
    meas = {"EI_flap": [1.017, 1.080, 1.090, 1.110, 1.100, 1.136, 1.070, 1.139, 1.001], "EA": [1.001, 1.0065, 1.001, 1.001, 1.001, 1.001, 1.001, 1.001, 1.001]}
    h = C.table_hits(etas, pred, meas, (0.25, 0.65), (0.25, 0.40, 0.50, 0.60))
    f = h["EI_flap"]
    assert f["tol_pp"] == 3.0 and h["EA"]["tol_pp"] == 0.5
    assert f["stations"]["0.300"]["diff_pp"] == pytest.approx(-3.0, abs=1e-9) and f["stations"]["0.300"]["hit"] is True  # exactly at the tolerance counts as a hit
    assert f["stations"]["0.450"]["hit"] is False and f["stations"]["0.450"]["sample"] == "out"  # +6.5 pp
    assert f["stations"]["0.500"]["sample"] == "in" and f["stations"]["0.550"]["sample"] == "out"
    assert f["n_out"] == 5 and f["n_hit_out"] == 4 and f["n_in"] == 4 and f["n_hit_in"] == 4
    assert h["EA"]["stations"]["0.300"]["hit"] is False and h["EA"]["stations"]["0.300"]["diff_pp"] == pytest.approx(0.55, abs=1e-9)
    assert f["band_mean_diff_pp"] == pytest.approx(100 * (sum(meas["EI_flap"]) - sum(pred["EI_flap"])) / 9, abs=1e-9)


def test_table_hits_refuse_a_missing_quantity_or_unequal_lengths():
    with pytest.raises(ValueError, match="same length"):
        C.table_hits([0.25, 0.3], {"EA": [1.0, 1.0]}, {"EA": [1.0]}, (0.25, 0.65), (0.25,))
    with pytest.raises(ValueError, match="tolerance"):
        C.table_hits([0.25], {"foo": [1.0]}, {"foo": [1.0]}, (0.25, 0.65), (0.25,))


# --------------------------------------------------------------------------------------------- the control run: row-value reads and window diagnostics reported apart
def test_control_reads_report_the_literal_maximum_and_the_two_parts_apart():
    a = {"power_MW": 15.0, "tip_flap_m": 14.0, "n_samples": 794, "drift_pct": {"power_MW": 1.0e-2, "tip_flap_m": 4.0e-3}, "rel_std_pct": {"power_MW": 0.07}, "twist_deg": {"0.6": -0.94}}
    b = {"power_MW": 15.0 * (1 + 3e-7), "tip_flap_m": 14.0 * (1 + 6e-7), "n_samples": 794, "drift_pct": {"power_MW": 1.0e-2 * 1.001, "tip_flap_m": 4.0e-3 * 1.01}, "rel_std_pct": {"power_MW": 0.07 * (1 + 9e-5)}, "twist_deg": {"0.6": -0.94 * (1 + 3e-6)}}
    r = C.control_reads(b, a)
    assert r["all"]["max_rel"] == pytest.approx(1.0e-2, rel=1e-6) and r["all"]["where"] == "drift_pct/tip_flap_m"
    assert r["row_values"]["max_rel"] == pytest.approx(3e-6, rel=1e-6) and r["row_values"]["where"] == "twist_deg/0.6" and r["row_values"]["n"] == 3
    assert r["window_diagnostics"]["where"] == "drift_pct/tip_flap_m" and r["window_diagnostics"]["n"] == 3
