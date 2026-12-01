"""Ratio, band and chain functions of ``tools/l3xm_t13_ei_sonata.py`` on synthetic inputs: no mesh, no solver, no result files
(odd/tasks/l3-cross-model-multiblade.md, T13, S9)."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

import l3xm_t13_ei_sonata as T  # noqa: E402
from l3xm_t7_s2_attrib import eb_tip  # noqa: E402

L, F, EI = 100.0, 2.0e5, 3.0e9


def test_import_has_no_side_effect():
    r = subprocess.run([sys.executable, "-c", "import l3xm_t13_ei_sonata"], cwd=str(TOOLS), capture_output=True, text=True, check=False)
    assert r.returncode == 0, r.stderr
    assert r.stdout == "" and r.stderr == ""


def test_ratio_pct():
    np.testing.assert_allclose(T.ratio_pct([1.1, 0.9, 2.0], [1.0, 1.0, 1.0]), [10.0, -10.0, 100.0])


def test_band_stats_edges_counts_and_nan():
    frac = np.array([0.0, 0.05, 0.1, 0.19, 0.2, 0.5, 0.84, 0.85, 1.0])
    ratio = np.array([1.0, 3.0, 2.0, np.nan, 4.0, 5.0, 6.0, 7.0, 9.0])
    b = T.band_stats(frac, ratio)
    assert [x["n"] for x in b] == [2, 2, 1, 2, 2]  # [0,.1) [.1,.2) [.2,.5) [.5,.85) [.85,1]: 0.5 and 0.85 open the next band, 1.0 sits in the closed last one
    assert [x["n_nan"] for x in b] == [0, 1, 0, 0, 0]
    assert b[0]["mean"] == pytest.approx(2.0) and b[0]["min"] == 1.0 and b[0]["max"] == 3.0
    assert b[1]["mean"] == pytest.approx(2.0)  # the NaN station is skipped, not zeroed
    assert b[2]["mean"] == pytest.approx(4.0)
    assert b[3]["mean"] == pytest.approx(5.5)
    assert b[4]["mean"] == pytest.approx(8.0)


def test_band_stats_empty_band_is_none():
    b = T.band_stats(np.array([0.3, 0.4]), np.array([1.0, 2.0]))
    assert b[0]["n"] == 0 and b[0]["mean"] is None and b[2]["mean"] == pytest.approx(1.5)


@pytest.mark.parametrize("lc, exact", [("LC2", F * L**3 / (3 * EI)), ("LC3", F * L**3 / (3 * EI)), ("LC4", F * L**4 / (8 * EI))])
def test_eb_cumulative_constant_ei_is_the_textbook_tip(lc, exact):
    z = np.array([1.0, 50.0, 99.0])
    s, cum = T.eb_cumulative(z, np.full(3, EI), L, lc, F)
    assert s[0] == 0.0 and s[-1] == L and cum[0] == 0.0
    assert cum[-1] == pytest.approx(exact, rel=1e-6)
    # the same number as the function the tool reuses
    assert cum[-1] == pytest.approx(eb_tip(z, np.full(3, EI), np.zeros(3), L, lc, F), rel=1e-12)


def test_eb_cumulative_refuses_gravity():
    with pytest.raises(ValueError, match="LC1"):
        T.eb_cumulative(np.array([1.0, 2.0]), np.array([1.0, 1.0]), L, "LC1", 9.81)


def test_band_contributions_partition_the_tip_and_match_analytic_bands():
    z = np.linspace(1.0, 99.0, 30)
    ei = EI * (1.0 + 0.5 * np.sin(z / 17.0))  # a varying EI: only the partition is checked
    c = T.eb_band_contributions(z, ei, L, "LC2", F)
    assert c.shape == (len(T.BANDS),)
    assert c.sum() == pytest.approx(eb_tip(z, ei, np.zeros_like(z), L, "LC2", F), rel=1e-12)
    c0 = T.eb_band_contributions(z, np.full_like(z, EI), L, "LC2", F)
    for k, (lo, hi) in enumerate(T.BANDS):
        assert c0[k] == pytest.approx(F / (3 * EI) * ((L - lo * L) ** 3 - (L - hi * L) ** 3), rel=1e-5)  # trapezoid on 4000 intervals


def test_band_contributions_locate_a_local_softening():
    """EI halved only in 0.5-0.85 doubles that band's contribution and leaves the others: the per-band split says where an EI difference sits."""
    z = np.linspace(0.5, 99.5, 400)
    ei = np.full_like(z, EI)
    soft = np.where((z / L >= 0.5) & (z / L < 0.85), 0.5 * EI, EI)
    base, mod = T.eb_band_contributions(z, ei, L, "LC3", F), T.eb_band_contributions(z, soft, L, "LC3", F)
    d = mod - base
    assert d[3] == pytest.approx(base[3], rel=2e-2)  # +100 % there (the edges are resolved to one station spacing)
    np.testing.assert_allclose(d[[0, 1, 2, 4]], 0.0, atol=2e-2 * base[3])


def test_chain_factors_product_equals_measured():
    c = T.chain_factors(fe_shell=113.6, eb_shell=104.6, eb_sonata=103.8, bd_sonata=105.7)
    assert c["shell_only_excess"] == pytest.approx(113.6 / 104.6)
    assert c["ei_side"] == pytest.approx(104.6 / 103.8)
    assert c["beam_model_residual"] == pytest.approx(103.8 / 105.7)
    assert c["measured"] == pytest.approx(113.6 / 105.7)
    assert c["product"] == pytest.approx(c["measured"], rel=1e-14)
    assert abs(c["product_over_measured_minus_1"]) < 1e-14


def test_chain_factors_use_magnitudes():
    a = T.chain_factors(-2.7, 2.76, 2.7, -2.745)
    b = T.chain_factors(2.7, 2.76, 2.7, 2.745)
    assert a == b


def _cols(ei_flap, ei_edge, z_native):
    return {"principal": (ei_flap, ei_edge), "load_case": (0.9 * ei_flap, 0.9 * ei_edge), "z_native": z_native, "native": (ei_flap, ei_edge)}


def test_analyse_identical_ei_gives_unit_ratios_and_closed_chain():
    z = np.linspace(2.0, 98.0, 25)
    ei = EI * (1.0 + z / L)
    blade = SimpleNamespace(blade_length_m=L)
    cols = {"deck": _cols(1.1 * ei, 1.2 * ei, z), "adh": _cols(ei, ei, z), "noadh": _cols(ei, ei, z)}
    fe = dict.fromkeys(("LC1", "LC2", "LC3", "LC4"), 5.0)
    bd = {v: dict.fromkeys(("LC1", "LC2", "LC3", "LC4"), 4.5) for v in ("deck", "adh", "noadh")}
    r = T.analyse(blade, z, {"flap": ei, "edge": ei}, cols, fe, bd, {"LC2": F, "LC3": F})
    np.testing.assert_allclose(r["ratios"]["shell_over_adh"]["flap"], 1.0)
    np.testing.assert_allclose(r["ratios"]["shell_over_deck"]["edge"], 1.0 / 1.2)
    np.testing.assert_allclose(r["ratios"]["adh_over_deck"]["flap"], 1.0 / 1.1)
    np.testing.assert_allclose(r["ratios"]["shell_over_adh_lc"]["flap"], 1.0 / 0.9)  # the load-case column is carried separately
    assert all(b["mean"] == pytest.approx(1.0) for b in r["bands"]["shell_over_adh"]["flap"] if b["n"])
    for lc, key in (("LC2", "flap"), ("LC3", "edge")):
        e = r["eb"][lc]
        assert e["ei"] == key
        assert e["tips_m"]["shell"] == pytest.approx(e["tips_m"]["adh"], rel=1e-12)
        assert e["tips_m"]["deck"] < e["tips_m"]["shell"]  # a stiffer deck gives a smaller tip
        assert e["tips_m"]["adh"] == pytest.approx(eb_tip(z, ei, np.zeros_like(z), L, lc, F), rel=1e-12)
        assert e["chain"]["adh"]["ei_side"] == pytest.approx(1.0)
        assert e["chain"]["adh"]["product"] == pytest.approx(5.0 / 4.5)
        assert sum(e["band_delta_m"]["adh"]) == pytest.approx(0.0, abs=1e-12)
        assert sum(e["band_m"]["shell"]) == pytest.approx(e["tips_m"]["shell"], rel=1e-12)
        assert set(e["native_m"]) == {"deck", "adh", "noadh"}


def test_analyse_band_delta_places_the_difference_in_the_softer_band():
    z = np.linspace(1.0, 99.0, 99)
    ei = np.full_like(z, EI)
    soft = np.where(z / L >= 0.85, 0.5 * EI, EI)  # the shell is softer only over the outer 15 %
    blade = SimpleNamespace(blade_length_m=L)
    cols = {v: _cols(ei, ei, z) for v in ("deck", "adh", "noadh")}
    fe = dict.fromkeys(("LC1", "LC2", "LC3", "LC4"), 1.0)
    bd = {v: dict(fe) for v in ("deck", "adh", "noadh")}
    r = T.analyse(blade, z, {"flap": soft, "edge": soft}, cols, fe, bd, {"LC2": F, "LC3": F})
    d = r["eb"]["LC2"]["band_delta_m"]["adh"]
    # the excess sits in 0.85-1; the station spacing (1 m) smears the step into the band below by < 15 %
    assert d[4] > 0 and abs(sum(d[:4])) < 0.15 * d[4]
    assert sum(d) == pytest.approx(r["eb"]["LC2"]["tips_m"]["shell"] - r["eb"]["LC2"]["tips_m"]["adh"], rel=1e-12)


def test_render_table_reports_every_factor():
    z = np.linspace(2.0, 98.0, 25)
    ei = EI * np.ones_like(z)
    blade = SimpleNamespace(blade_length_m=L)
    cols = {v: _cols(ei, ei, z) for v in ("deck", "adh", "noadh")}
    fe = dict.fromkeys(("LC1", "LC2", "LC3", "LC4"), 5.0)
    bd = {v: dict.fromkeys(fe, 4.5) for v in ("deck", "adh", "noadh")}
    r = T.analyse(blade, z, {"flap": ei, "edge": ei}, cols, fe, bd, {"LC2": F, "LC3": F})
    r.update({"blade": "synthetic", "chord_divisions": 20, "mesh": "m", "shell_source": "s", "axes": "a", "fe_source": "fe.json", "bd_source": "bd.json"})
    md = T.render_table(r)
    for token in ("## LC2 (flap EI)", "## LC3 (edge EI)", "FE/EB_shell", "EB_shell/EB_X", "EB_X/BD_X", "measured FE/BD", "shell / SONATA-adh", "SONATA-noadh / deck"):
        assert token in md
    assert "+11.11 %" in md  # 5.0 / 4.5 = measured FE/BD


# ------------------------------------------------------------------------------------------------ IEA-3.4 configuration (T10d, S9 / S11)
REPO = TOOLS.parent


def test_blade_configuration_iea15_iea22_unchanged_and_iea34_added():
    """IEA-15 / IEA-22 entries are pinned byte-for-byte (the T13 run of those blades must not move); IEA-3.4 reads the blade files of the T10c BD+SONATA runs."""
    assert T.SONATA_BLADES["iea15"] == {"adh": "logs/l3xm/t2/blades/blade_adh.dat", "noadh": "logs/l3xm/t2/blades/blade_noadh.dat"}
    assert T.SONATA_BLADES["iea22"] == {"adh": "logs/l3xm/iea22/bd/iea22/N20/bd_prep/blades/blade_adh.dat",
                                        "noadh": "logs/l3xm/iea22/bd/iea22/N20/bd_prep/blades/blade_noadh.dat"}
    assert T.BD_RESULTS["iea15"] == "logs/l3xm/t2/results.json"
    assert T.BD_RESULTS["iea22"] == "logs/l3xm/iea22/bd/iea22/N20/report_bd/results.json"
    assert T.SONATA_BLADES["iea34"] == {"adh": "logs/l3xm/iea34/bd/iea34/N20/bd_prep/blades/blade_adh.dat",
                                        "noadh": "logs/l3xm/iea34/bd/iea34/N20/bd_prep/blades/blade_noadh.dat"}
    assert T.BD_RESULTS["iea34"] == "logs/l3xm/iea34/bd/iea34/N20/report_bd/results.json"
    assert set(T.SONATA_BLADES) == set(T.BD_RESULTS) == {"iea15", "iea22", "iea34"}
    assert set(T.SONATA_BLADES["iea34"]) == set(T.VARIANTS)


def test_iea34_blade_is_registered_with_s2_factors_for_the_t13_loads():
    import l3xm_blade as B

    b = B.get_blade("iea34")
    f = b.require("s2_factors")
    assert set(f) == {"LC1", "LC2", "LC3", "LC4"}
    loads = b.s2_load_specs()
    assert loads["LC2"]["value"][1] == pytest.approx(f["LC2"] * 1.0e6)  # the IEA-15 tip flap force is 1 MN along +Y
    assert loads["LC3"]["value"][0] == pytest.approx(f["LC3"] * 1.0e6)  # the tip edge force along +X


def test_bd_tips_iea34_reads_the_scaled_load_key_not_the_unit_load_table(tmp_path):
    """The IEA-3.4 report holds unit-load rows in ``table`` and the tips at the scaled loads in ``s2_tip_at_scaled_load_m``; T13 compares with the shell at the scaled loads."""
    import json

    rel = Path(T.BD_RESULTS["iea34"])
    (tmp_path / rel).parent.mkdir(parents=True)
    scaled = {v: {"LC1": -1.0 + k, "LC2": 40.0 + k, "LC3": 18.0 + k, "LC4": 5.0 + k} for k, v in enumerate(("deck", "adh", "noadh"))}
    table = [{"quantity": f"S-2 {lc} tip", "values": dict.fromkeys(scaled, 1000.0)} for lc in ("LC1", "LC2", "LC3", "LC4")]
    (tmp_path / rel).write_text(json.dumps({"table": table, "s2_tip_at_scaled_load_m": scaled}))
    tips, src = T.bd_tips("iea34", tmp_path)
    assert src == str(tmp_path / rel)
    assert tips["deck"] == {"LC1": 1.0, "LC2": 40.0, "LC3": 18.0, "LC4": 5.0}  # magnitudes, from the scaled key
    assert tips["noadh"]["LC2"] == 42.0


def test_main_names_every_configured_blade_when_one_is_missing(monkeypatch):
    monkeypatch.delitem(T.SONATA_BLADES, "iea22")
    with pytest.raises(SystemExit, match=r"iea22: no BD\+SONATA blade files configured \(iea15, iea34\)"):
        T.main(["--blade", "iea22", "--chord-divisions", "20"])


RESULTS34 = REPO / T.BD_RESULTS["iea34"]


@pytest.mark.skipif(not RESULTS34.exists(), reason="IEA-3.4 BeamDyn report (untracked logs/) not present")
def test_iea34_sonata_files_are_the_ones_the_t10c_bd_runs_read_and_tips_are_at_the_scaled_loads():
    import hashlib
    import json

    d = json.loads(RESULTS34.read_text())
    for v in T.VARIANTS:
        p = REPO / T.SONATA_BLADES["iea34"][v]
        assert hashlib.sha256(p.read_bytes()).hexdigest() == d["modal"][v]["blade_sha256"]
        assert d["modal"][v]["blade_file"] == str(p)
    tips, _ = T.bd_tips("iea34", REPO)
    import l3xm_blade as B

    f = B.get_blade("iea34").require("s2_factors")
    rows = {r["quantity"].split()[1]: r for r in d["table"] if r["quantity"].startswith("S-2 LC")}
    for v in ("deck", *T.VARIANTS):
        for lc in ("LC1", "LC2", "LC3", "LC4"):
            # the table is at the unit load: tip(scaled) = tip(unit) x s2_factor (linear, scale spread <= 3.9e-4)
            assert tips[v][lc] == pytest.approx(abs(float(rows[lc]["values"][v])) * f[lc], rel=5e-4)


def test_mass_band_table_partitions_the_integral_and_ratios_the_first_model():
    z = np.linspace(1.0, 99.0, 50)
    m1 = np.full_like(z, 100.0)
    m2 = np.where(z / L >= 0.85, 50.0, 100.0)
    rows = T.mass_band_table(z, {"shell": m1, "deck": m2}, L)
    assert [r["band"] for r in rows] == [list(b) for b in T.BANDS]
    # constant 100 kg/m over the station range [1, 99]: each band integrates to 100 x covered length
    for r in rows:
        assert r["kg"]["shell"] == pytest.approx(100.0 * r["covered_m"], rel=1e-12)
    assert rows[0]["covered_m"] == pytest.approx(9.0) and rows[-1]["covered_m"] == pytest.approx(14.0)  # clipped to the station range
    assert rows[1]["first_over"]["deck"] == pytest.approx(1.0)
    assert rows[4]["first_over"]["deck"] == pytest.approx(2.0, rel=0.05)  # the deck holds half the mass per length over 0.85-1 (smeared by one station spacing)


def test_mass_band_table_band_outside_the_stations_is_none():
    rows = T.mass_band_table(np.array([10.0, 20.0]), {"shell": np.array([1.0, 1.0]), "deck": np.array([2.0, 2.0])}, L)
    assert rows[4]["covered_m"] == 0.0 and rows[4]["kg"] == {"shell": None, "deck": None} and rows[4]["first_over"] == {"deck": None}
    assert rows[1]["first_over"]["deck"] == pytest.approx(0.5)


def test_mass_profile_flag_writes_only_mass_profile_json(tmp_path, monkeypatch):
    """``--mass-profile`` runs compute_s1 (stubbed here) and writes ``ei_sonata/mass_profile.json``; result.json / table.md are not created or touched."""
    import json

    import l3xm_shell_s1 as S1

    zm = np.linspace(1.0, 62.0, 40)
    monkeypatch.setattr(S1, "compute_s1", lambda run: ("mesh-id", {"z_mass": zm, "mass": np.full_like(zm, 200.0)}))
    monkeypatch.setattr(T, "load_mass_column", lambda path, length, z: np.full_like(np.asarray(z, float), 100.0))
    out = tmp_path / "iea34" / "N20" / "ei_sonata"
    out.mkdir(parents=True)
    (out / "result.json").write_text("sentinel")
    T.main(["--blade", "iea34", "--chord-divisions", "20", "--out-root", str(tmp_path), "--mass-profile"])
    assert (out / "result.json").read_text() == "sentinel" and not (out / "table.md").exists()
    d = json.loads((out / "mass_profile.json").read_text())
    assert d["mesh"] == "mesh-id" and set(d["mass_per_length"]) == {"shell", "deck", "adh", "noadh"}
    assert all(r["first_over"][v] == pytest.approx(2.0) for r in d["bands"] if r["covered_m"] > 0 for v in ("deck", "adh", "noadh"))
    assert d["blade_length_m"] == 63.0 and d["z_first_m"] == 1.0 and d["z_last_m"] == 62.0


def test_mass_profile_rejects_reuse_shell(tmp_path, capsys):
    """``--mass-profile`` always re-runs the shell (the mass profile is not stored in result.json), so combining it with ``--reuse-shell`` is an argparse error, not a silently ignored flag; nothing is written."""
    with pytest.raises(SystemExit) as exc:
        T.main(["--blade", "iea34", "--chord-divisions", "20", "--out-root", str(tmp_path), "--mass-profile", "--reuse-shell"])
    assert exc.value.code == 2
    assert "--mass-profile cannot be combined with --reuse-shell" in capsys.readouterr().err
    assert not any(tmp_path.rglob("*.json"))
