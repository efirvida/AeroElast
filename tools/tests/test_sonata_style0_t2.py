"""sonata-style0-adoption T2 helper (tools/sonata_style0_t2.py): replicate spread and its two-class reading, read-back gate of the station directories, checksum manifest, T84 comparison,
products from replicate 1 (tables, centres, BeamDyn blade), mesh-convergence table, deck copies and the arithmetic behind the 1e-3 bound.

Pre-set rules: logs/sonata_style0/t2/README.md (written before any job).  SONATA is never run here: station directories are synthetic files in the format ``beam_struct_eval`` writes.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t3_blade as T3B  # noqa: E402
import l5tw_t84_gate as G  # noqa: E402
import l5tw_t84_of as OF  # noqa: E402
import sonata_style0_t2 as S  # noqa: E402
import twist_p1 as tp  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
DAT = "IEA-15-240-RWT_BeamDyn_Blade.dat"
SHA = "a" * 64


def spd(scale=1.0, bump=0.0):
    """A symmetric positive definite 6x6 with mild couplings; ``bump`` is added to entry [5, 5]."""
    k = np.diag([3.0, 4.0, 9.0, 5.0, 8.0, 7.0]) * scale + 0.01 * scale * (np.ones((6, 6)) - np.eye(6))
    k[5, 5] += bump
    return k


def station_text(eta, K, M):
    rows = lambda A: ["\t " + " \t ".join(f"{v:.16e}" for v in r) for r in A]  # noqa: E731
    return "\n".join(["header", "DISTRIBUTED PROPERTIES", f"\t {eta:.6f} ", *rows(K), "", *rows(M), ""]) + "\n"


def write_station(root, eta, K, M, *, style=0, variant="base", mesh=400, sha=SHA, stamp=True):
    d = Path(root) / f"eta_{eta:.6f}"
    d.mkdir(parents=True, exist_ok=True)
    (d / DAT).write_text(station_text(eta, K, M))
    if stamp:
        (d / "cache_stamp.json").write_text(json.dumps({"yaml_sha256": sha, "mesh_resolution": mesh, "variant": variant, "cutoff_style": style}))


def write_status(root, etas, *, style=0, variant="base", mesh=400, sha=SHA, status=None):
    st = {f"{e:.6f}": "ok 5s" for e in etas}
    st.update(status or {})
    Path(root, "status.json").write_text(json.dumps({"yaml": "y.yaml", "sha256": sha, "mesh_resolution": mesh, "variant": variant, "cutoff_style": style, "status": st}))


def synthetic_dir(root, etas, scale=1.0, **kw):
    """A complete driver output directory (stations, stamps, status.json) with K = spd(scale) and M = spd(scale / 10)."""
    for e in etas:
        write_station(root, e, spd(scale), spd(scale / 10), **{k: v for k, v in kw.items() if k in ("style", "variant", "mesh", "sha")})
    write_status(root, etas, **{k: v for k, v in kw.items() if k in ("style", "variant", "mesh", "sha")})


def deck_etas():
    return tp.parse_blade(G.DECK)[0].tolist()


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# the metric and the two-class rule
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
def test_rel_is_the_difference_over_the_largest_entry_of_the_reference():
    ref = np.diag([1.0, 2.0, 10.0, 1.0, 1.0, 1.0])
    new = ref.copy()
    new[2, 2] += 1e-4
    assert S.rel(new, ref) == pytest.approx(1e-5, rel=1e-12)


@pytest.mark.parametrize(
    ("x", "cls"),
    [(0.0, "reproducible"), (1e-9, "reproducible"), (1.0000001e-9, "scattered-accepted"), (8.1e-5, "scattered-accepted"), (1e-3, "scattered-accepted"), (1.0000001e-3, "finding"), (0.2, "finding")],
)
def test_classify_applies_the_two_class_rule_with_inclusive_bounds(x, cls):
    assert S.classify(x) == cls


def test_station_sets_are_the_deck_grid_and_the_t84_set():
    assert list(S.NOADH_ETAS) == deck_etas() and len(S.NOADH_ETAS) == 26
    assert list(S.BASE_ETAS) == sorted(deck_etas() + [0.555]) and len(S.BASE_ETAS) == 27
    assert set(S.CONV_ETAS) >= {0.1, 0.25, 0.5, 0.8, 0.95} and set(S.CONV_ETAS) <= set(S.BASE_ETAS)


def test_the_pre_set_constants_are_those_of_the_readme():
    assert (S.TOL_REPRODUCIBLE, S.BOUND_SCATTERED, S.REPLICATES, S.MESH) == (1e-9, 1e-3, 3, 400)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# replicate spread
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
def reps_with(k_bumps):
    """{replicate: {eta: (K, M)}} at one station, K of replicate j = spd(bump=bumps[j]), M identical."""
    return {j + 1: {0.5: (spd(bump=b), spd(0.1))} for j, b in enumerate(k_bumps)}


def test_spread_is_the_largest_pairwise_difference_over_the_stations_replicates_not_against_a_chosen_one():
    reps = reps_with([0.0, 1e-4, -3e-4])  # pairs: 1e-4, 3e-4, 4e-4 on the [5, 5] entry; the largest entry of K is [2, 2] = 9
    r = S.replicate_spread(reps, [0.5])["0.500000"]
    assert r["K"] == pytest.approx(4e-4 / 9.0, rel=1e-9)
    assert r["worst_pair_K"] == [2, 3]
    assert r["M"] == 0.0
    assert r["class"] == "scattered-accepted"


def test_spread_of_identical_replicates_is_zero_and_reproducible():
    r = S.replicate_spread(reps_with([0.0, 0.0, 0.0]), [0.5])["0.500000"]
    assert (r["K"], r["M"], r["class"]) == (0.0, 0.0, "reproducible")


def test_the_class_of_a_station_is_set_by_the_worse_of_K_and_M():
    reps = {1: {0.5: (spd(), spd(0.1))}, 2: {0.5: (spd(), spd(0.1, bump=1.0))}}  # M differs by about 1 / 0.7 in the [5, 5] entry, K does not
    r = S.replicate_spread(reps, [0.5])["0.500000"]
    assert r["K"] == 0.0 and r["M"] > 1e-3 and r["class"] == "finding"


def test_spread_needs_at_least_two_replicates():
    with pytest.raises(ValueError, match="two replicates"):
        S.replicate_spread({1: {0.5: (spd(), spd())}}, [0.5])


def test_spread_names_a_station_a_replicate_lacks():
    reps = {1: {0.5: (spd(), spd())}, 2: {}}
    with pytest.raises(KeyError, match="0.500000"):
        S.replicate_spread(reps, [0.5])


def test_load_station_dir_reads_K_and_M_of_each_requested_station(tmp_path):
    K, M = spd(2.0), spd(0.2)
    write_station(tmp_path, 0.25, K, M)
    got = S.load_station_dir(tmp_path, [0.25])
    assert np.array_equal(got[0.25][0], K) and np.array_equal(got[0.25][1], M)


def test_load_station_dir_lists_the_missing_stations(tmp_path):
    write_station(tmp_path, 0.25, spd(), spd())
    with pytest.raises(FileNotFoundError, match=r"0\.500000"):
        S.load_station_dir(tmp_path, [0.25, 0.5])


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# read-back gate
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
ETAS = [0.0, 0.5, 1.0]


def gate(root, **kw):
    args = {"style": 0, "variant": "base", "mesh": 400, "yaml_sha": SHA, "etas": ETAS}
    args.update(kw)
    return S.readback(root, **args)


def test_readback_passes_for_a_complete_style_0_directory(tmp_path):
    synthetic_dir(tmp_path, ETAS)
    r = gate(tmp_path)
    assert r["ok"] is True and r["problems"] == []


def test_readback_reports_a_style_2_status(tmp_path):
    synthetic_dir(tmp_path, ETAS, style=2)
    r = gate(tmp_path)
    assert r["ok"] is False and any("cutoff_style" in p for p in r["problems"])


def test_readback_reports_one_station_stamped_with_another_style(tmp_path):
    synthetic_dir(tmp_path, ETAS)
    write_station(tmp_path, 0.5, spd(), spd(), style=2)
    r = gate(tmp_path)
    assert r["ok"] is False and any("eta_0.500000" in p and "cutoff_style" in p for p in r["problems"])


def test_readback_reports_a_failed_station_and_a_missing_one(tmp_path):
    synthetic_dir(tmp_path, ETAS)
    write_status(tmp_path, ETAS, status={"0.500000": "FAILED ValueError: x"})
    assert gate(tmp_path)["ok"] is False
    write_status(tmp_path, ETAS[:2])
    assert any("1.000000" in p for p in gate(tmp_path)["problems"])


def test_readback_reports_a_station_without_stamp_and_without_status_json(tmp_path):
    synthetic_dir(tmp_path, ETAS)
    (tmp_path / "eta_0.500000" / "cache_stamp.json").unlink()
    assert gate(tmp_path)["ok"] is False
    (tmp_path / "status.json").unlink()
    assert any("status.json" in p for p in gate(tmp_path)["problems"])


@pytest.mark.parametrize("kw", [{"variant": "noadh"}, {"mesh": 800}, {"yaml_sha": "b" * 64}])
def test_readback_reports_another_variant_mesh_or_yaml(tmp_path, kw):
    synthetic_dir(tmp_path, ETAS)
    assert gate(tmp_path, **kw)["ok"] is False


def test_readback_does_not_take_a_boolean_for_style_0(tmp_path):
    synthetic_dir(tmp_path, ETAS)
    write_status(tmp_path, ETAS, style=False)
    assert gate(tmp_path)["ok"] is False


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# checksum manifest (stored style-2 products must not change)
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
def test_manifest_lists_every_file_and_detects_change_addition_and_removal(tmp_path):
    (tmp_path / "d").mkdir()
    (tmp_path / "d" / "a.txt").write_text("a")
    (tmp_path / "d" / "b.txt").write_text("b")
    (tmp_path / "f.txt").write_text("f")
    before = S.manifest([tmp_path / "d", tmp_path / "f.txt"])
    assert len(before) == 3 and all(len(v) == 64 for v in before.values())
    assert S.compare_manifests(before, S.manifest([tmp_path / "d", tmp_path / "f.txt"])) == {"added": [], "removed": [], "changed": [], "identical": True}
    (tmp_path / "d" / "a.txt").write_text("A")
    (tmp_path / "d" / "c.txt").write_text("c")
    (tmp_path / "d" / "b.txt").unlink()
    c = S.compare_manifests(before, S.manifest([tmp_path / "d", tmp_path / "f.txt"]))
    assert c["identical"] is False
    assert [Path(p).name for p in c["changed"]] == ["a.txt"] and [Path(p).name for p in c["added"]] == ["c.txt"] and [Path(p).name for p in c["removed"]] == ["b.txt"]


def test_manifest_refuses_a_path_that_does_not_exist(tmp_path):
    with pytest.raises(FileNotFoundError):
        S.manifest([tmp_path / "nope"])


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# comparisons against T84 (tables, station files, blade) under the same two-class rule
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
def table(etas, K, M):
    return {"eta": list(etas), "K": [K.tolist()] * len(etas), "M": [M.tolist()] * len(etas)}


def test_compare_tables_reports_the_class_of_every_station():
    ref = table([0.1, 0.2], spd(), spd(0.1))
    new = {"eta": [0.1, 0.2], "K": [spd(bump=1e-4).tolist(), spd().tolist()], "M": ref["M"]}
    r = S.compare_tables(new, ref)
    assert r["0.100000"]["class"] == "scattered-accepted" and r["0.100000"]["K"] > 1e-9
    assert r["0.200000"] == {"K": 0.0, "M": 0.0, "class": "reproducible"}


def test_compare_tables_refuses_different_station_lists():
    with pytest.raises(ValueError, match="eta"):
        S.compare_tables(table([0.1], spd(), spd()), table([0.2], spd(), spd()))


def test_compare_dirs_compares_the_station_files_of_two_directories(tmp_path):
    write_station(tmp_path / "a", 0.1, spd(bump=1e-3), spd(0.1))
    write_station(tmp_path / "b", 0.1, spd(), spd(0.1))
    r = S.compare_dirs(tmp_path / "a", tmp_path / "b", [0.1])
    assert r["0.100000"]["class"] == "scattered-accepted" and r["0.100000"]["M"] == 0.0


def test_compare_blades_reads_two_blade_files(tmp_path):
    a, b = tmp_path / "a.dat", tmp_path / "b.dat"
    a.write_text(station_text(0.1, spd(), spd(0.1)))
    b.write_text(station_text(0.1, spd(bump=1e-3), spd(0.1)))
    r = S.compare_blades(a, b)
    assert r["0.100000"]["class"] == "scattered-accepted" and r["0.100000"]["M"] == 0.0


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# products of replicate 1
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
@pytest.fixture
def two_dirs(tmp_path):
    etas = deck_etas()
    base, noadh = tmp_path / "base_r1", tmp_path / "noadh_r1"
    synthetic_dir(base, etas)
    synthetic_dir(noadh, etas, scale=0.9, variant="noadh")
    return base, noadh, tmp_path / "out"


def test_build_products_writes_the_five_products_with_replicate_1_numbers(two_dirs):
    base, noadh, out = two_dirs
    paths = S.build_products(base, noadh, out)
    assert sorted(p.name for p in out.iterdir()) == sorted(
        ["sonata_style0_base_r1.json", "sonata_style0_noadh_r1.json", "centres_deck_sonata_style0.json", "centres_deck_noadh_style0.json", "IEA-15-240-RWT_BeamDyn_blade_sonata_style0_t2.dat"]
    )
    eta, K, M, meta = T3B.load_sonata(paths["base_table"])
    assert eta.tolist() == deck_etas() and np.array_equal(K[0], spd()) and np.array_equal(M[0], spd(0.1))
    assert meta["notes"][1].endswith("[]")  # no interpolated station: every deck station was built
    _, Kn, Mn, _ = T3B.load_sonata(paths["noadh_table"])
    assert np.array_equal(Kn[0], spd(0.9)) and np.array_equal(Mn[0], spd(0.09))


def test_build_products_blade_file_carries_the_k_and_m_of_the_base_table(two_dirs):
    base, noadh, out = two_dirs
    paths = S.build_products(base, noadh, out)
    eta, K, M = tp.parse_blade(paths["blade"])
    assert eta.tolist() == deck_etas() and np.array_equal(K[3], spd()) and np.array_equal(M[3], spd(0.1))
    assert paths["blade"].read_text().splitlines()[: 5] == T3B.header_of(G.DECK)[:5]  # the deck header, as T3 / T84


def test_build_products_provenance_says_what_was_built(two_dirs):
    base, noadh, out = two_dirs
    paths = S.build_products(base, noadh, out)
    pb, pn = (json.loads(paths[k].read_text())["provenance"] for k in ("base_table", "noadh_table"))
    assert "cutoff_style 0" in pb and "replicate 1" in pb and "mesh 400" in pb and "variant base" in pb
    assert "cutoff_style 0" in pn and "replicate 1" in pn and "noadh" in pn and "own TE adhesive" not in pn


def test_build_products_centres_follow_the_l7n_tables_definitions(two_dirs):
    base, noadh, out = two_dirs
    paths = S.build_products(base, noadh, out)
    c = json.loads(paths["centres_base"].read_text())
    assert c["eta"] == deck_etas() and set(c["sonata"]) == {"sc", "tc", "gj", "ei_x", "ei_y"} and set(c["deck"]) == set(c["sonata"])
    assert c["sonata"]["gj"][0] == pytest.approx(1.0 / np.linalg.inv(spd())[5, 5], rel=1e-12)
    assert c["cutoff_style"] == 0 and c["replicate"] == 1


def test_build_products_never_overwrites(two_dirs):
    base, noadh, out = two_dirs
    S.build_products(base, noadh, out)
    first = {p.name: p.read_bytes() for p in out.iterdir()}
    with pytest.raises(FileExistsError):
        S.build_products(base, noadh, out)
    assert {p.name: p.read_bytes() for p in out.iterdir()} == first


def test_build_products_refuses_an_incomplete_station_set_before_writing(two_dirs):
    base, noadh, out = two_dirs
    for f in (noadh / "eta_0.500000").iterdir():
        f.unlink()
    (noadh / "eta_0.500000").rmdir()
    with pytest.raises((FileNotFoundError, KeyError, ValueError)):
        S.build_products(base, noadh, out)
    assert not out.exists() or list(out.iterdir()) == []


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# convergence table
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
def test_convergence_reports_values_per_mesh_and_the_steps_between_them(tmp_path):
    roots = {}
    for mesh, f in ((200, 0.9), (400, 1.0), (800, 1.01)):
        roots[mesh] = tmp_path / f"m{mesh}"
        write_station(roots[mesh], 0.5, spd(f), spd(f / 10), mesh=mesh)
    r = S.convergence(roots, [0.5])["0.500000"]
    assert r["400"]["K_diag"] == spd().diagonal().tolist() and r["400"]["M11"] == spd(0.1)[0, 0]
    assert r["step_400_800"]["K_diag"][2] == pytest.approx(0.01, rel=1e-9)  # 800 / 400 - 1
    assert r["step_200_400"]["M11"] == pytest.approx(1.0 / 0.9 - 1.0, rel=1e-9)


def test_convergence_marks_a_station_the_mesh_did_not_build_as_not_measured_and_keeps_the_other_steps(tmp_path):
    roots = {}
    for mesh, f in ((200, 0.9), (400, 1.0), (800, 1.01)):
        roots[mesh] = tmp_path / f"m{mesh}"
        for eta in (0.5, 0.8):
            if (mesh, eta) != (800, 0.5):  # SONATA failed there: no station file
                write_station(roots[mesh], eta, spd(f), spd(f / 10), mesh=mesh)
    r = S.convergence(roots, [0.5, 0.8])
    assert r["0.500000"]["800"] is None and r["0.500000"]["step_400_800"] is None
    assert r["0.500000"]["step_200_400"]["M11"] == pytest.approx(1.0 / 0.9 - 1.0, rel=1e-9)
    assert r["0.800000"]["step_400_800"]["K_diag"][2] == pytest.approx(0.01, rel=1e-9)


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# deck copies
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
def fake_q0(root, names):
    for n in names:
        d = root / n / "flex"
        d.mkdir(parents=True)
        for f in OF.INPUTS:
            (d / f).write_text(f"{n} {f}")
        (d / "run.out").write_text("big output that is never copied")
        (root / n / "common").mkdir()


def test_build_decks_replaces_only_the_blade_file_and_links_common(tmp_path):
    q0 = tmp_path / "q0"
    fake_q0(q0, ["ref_a", "ref_b"])
    blade = tmp_path / "blade.dat"
    blade.write_text("new blade")
    rep = S.build_decks(blade, tmp_path / "decks", q0, {0.01: "ref_a", 0.005: "ref_b"})
    assert rep["ok"] is True and rep["differing"] == {"ref_a": [OF.BLADE], "ref_b": [OF.BLADE]}
    d = tmp_path / "decks" / "ref_a" / "flex"
    assert (d / OF.BLADE).read_text() == "new blade" and not (d / "run.out").exists()
    assert (tmp_path / "decks" / "ref_a" / "common").resolve() == (q0 / "ref_a" / "common").resolve()
    assert (q0 / "ref_a" / "flex" / OF.BLADE).read_text() == "ref_a " + OF.BLADE  # the source deck is untouched


def test_build_decks_refuses_an_existing_deck_directory(tmp_path):
    q0 = tmp_path / "q0"
    fake_q0(q0, ["ref_a"])
    blade = tmp_path / "blade.dat"
    blade.write_text("new blade")
    S.build_decks(blade, tmp_path / "decks", q0, {0.01: "ref_a"})
    with pytest.raises(FileExistsError):
        S.build_decks(blade, tmp_path / "decks", q0, {0.01: "ref_a"})


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# the arithmetic behind the 1e-3 bound, on the STORED T84 numbers
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
STEP2 = REPO / "logs/l5_twoway/t84/step2_report.json"


@pytest.mark.skipif(not STEP2.exists(), reason="logs/l5_twoway/t84/step2_report.json is git-ignored and absent from a clean clone: the arithmetic is checked against it only where it exists")
def test_bound_arithmetic_on_the_stored_t84_numbers():
    b = S.bound_arithmetic(STEP2)
    assert b["bound"] == 1e-3 and b["t1_largest_spread"] == 8.1e-5
    assert b["one_order_above_t1"] == pytest.approx(8.1e-4) and b["bound_covers_t1_by_an_order"] is True
    assert b["bound_over_t1"] == pytest.approx(1e-3 / 8.1e-5)
    bm = b["band_mean_effect_0.25_0.65"]
    assert bm["GJ"] == pytest.approx(0.0142673, abs=1e-6) and bm["EA"] == pytest.approx(0.0846884, abs=1e-6)
    assert b["smallest_band_mean_effect"] == pytest.approx(0.0135628, abs=1e-6)  # GJ, 0.20-0.85
    assert b["band_mean_over_bound_min"] > 10 and b["bound_an_order_below_band_means"] is True
    assert b["smallest_station_effect_in_0.20_0.85"]["GJ"]["effect"] == pytest.approx(7.55e-3, rel=1e-2)
    assert b["smallest_station_effect_in_0.20_0.85"]["GJ"]["eta"] == 0.85
    assert b["station_effect_in_band_an_order_above_bound"] is False  # GJ at 0.85 is 7.6 times the bound, not 10
    assert b["smallest_station_effect_all"]["EI_edge"]["eta"] == 0.01 and b["smallest_station_effect_all"]["EI_edge"]["effect"] < 1e-5


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# post-hoc (verifier's defects A2, A5): per-diagonal relative spread, and probes of the stored T2 replicates (committed under logs/sonata_style0/t2/)
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
def test_classify_sends_nan_to_finding():
    assert S.classify(float("nan")) == "finding"


def test_diag_spread_is_relative_to_each_diagonal_not_to_the_largest_entry():
    reps = reps_with([0.0, 1e-4, -3e-4])  # K66 = 7 + bump; the largest entry of K is [2, 2] = 9
    r = S.diag_spread(reps, [0.5])["0.500000"]
    assert set(r) == set(S.QUANTITIES) and S.QUANTITIES == ("K11", "K22", "K33", "K44", "K55", "K66", "M11")
    assert r["K66"]["spread"] == pytest.approx(4e-4 / (7.0 - 3e-4), rel=1e-9)  # pair (2, 3), both orderings -> the smaller denominator
    assert r["K11"]["spread"] == 0.0 and r["M11"]["spread"] == 0.0


def test_diag_spread_states_what_the_normalised_bound_is_in_each_diagonal():
    reps = reps_with([0.0, 1e-4, -3e-4])
    r = S.diag_spread(reps, [0.5], bound=1e-3)["0.500000"]
    # the bound is on max|dX| / max|X| = 1e-3 with max|K| = 9: in K66 (= 7) that is 1e-3 * 9 / 7 of the diagonal, in K33 (= 9) it is 1e-3
    assert r["K66"]["bound_as_relative"] == pytest.approx(1e-3 * 9.0 / 7.0, rel=1e-3)
    assert r["K33"]["bound_as_relative"] == pytest.approx(1e-3, rel=1e-3)


def test_diag_spread_needs_two_replicates():
    with pytest.raises(ValueError, match="two replicates"):
        S.diag_spread({1: {0.5: (spd(), spd())}}, [0.5])


T2_STORED = REPO / "logs/sonata_style0/t2"


def stored_reps(variant, etas):
    return {j: S.load_station_dir(T2_STORED / variant / f"r{j}", etas) for j in (1, 2, 3)}


def test_stored_base_replicates_are_26_reproducible_and_1_scattered_accepted_at_eta_0_1():
    sp = S.replicate_spread(stored_reps("base", S.BASE_ETAS), S.BASE_ETAS)
    cls = [r["class"] for r in sp.values()]
    assert (cls.count("reproducible"), cls.count("scattered-accepted"), cls.count("finding")) == (26, 1, 0)
    assert sp["0.100000"]["class"] == "scattered-accepted" and sp["0.100000"]["K"] == pytest.approx(1.257e-5, rel=1e-2)


def test_stored_noadh_replicates_are_all_reproducible():
    sp = S.replicate_spread(stored_reps("noadh", S.NOADH_ETAS), S.NOADH_ETAS)
    assert len(sp) == 26 and all(r["class"] == "reproducible" for r in sp.values())


def test_stored_station_0_555_anomaly_is_recorded():
    d = S.load_station_dir(T2_STORED / "base/r1", [0.55, 0.555, 0.6])
    (k0, m0), (k1, m1), (k2, m2) = d[0.55], d[0.555], d[0.6]
    assert m1[0, 0] / m0[0, 0] > 1.15 and k1[0, 0] / k0[0, 0] > 4.0
    assert m1[0, 0] / m2[0, 0] > 1.15 and k1[0, 0] / k2[0, 0] > 4.0


def test_stored_per_diagonal_spread_is_far_from_the_bound_but_its_largest_value_is_at_eta_0_1():
    ds = S.diag_spread(stored_reps("base", S.BASE_ETAS), S.BASE_ETAS)
    worst = max(((r[q]["spread"], k, q) for k, r in ds.items() for q in S.QUANTITIES))
    assert worst[1] == "0.100000" and worst[0] < S.BOUND_SCATTERED  # verified numbers: RESULT.md, post-hoc section
    # in GJ the normalised 1e-3 is a much larger fraction of the diagonal than 1e-3 where GJ is a small part of max|K| (mid-span)
    assert ds["0.500000"]["K66"]["bound_as_relative"] > 0.05


def test_manifest_command_takes_extra_paths_and_never_overwrites(tmp_path):
    extra = tmp_path / "extra"
    extra.mkdir()
    (extra / "x.txt").write_text("x")
    out = tmp_path / "m.json"
    assert S.main(["manifest", str(out), str(extra)]) == 0
    m = json.loads(out.read_text())
    assert str((extra / "x.txt").absolute()) in m and any(k.endswith("tools/l7n_sonata.py") for k in m)  # the stored paths of the unit are still there
    with pytest.raises(FileExistsError):
        S.main(["manifest", str(out), str(extra)])


# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# mass probe (2026-12-21): the exact region between a layer's two boundaries (``region_area``) and the per-layer row (``layer_row``)
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
def circle(r, n=4000, a0=0.0, a1=2 * np.pi, centre=(0.0, 0.0)):
    th = np.linspace(a0, a1, n)
    return np.column_stack([centre[0] + r * np.cos(th), centre[1] + r * np.sin(th)])


def test_region_area_of_two_closed_curves_is_the_annulus():
    r = S.region_area(circle(0.9), circle(1.0))
    assert r["area"] == pytest.approx(np.pi * (1.0 - 0.81), rel=1e-5) and r["closed"] is True
    assert r["L_a"] == pytest.approx(2 * np.pi * 0.9, rel=1e-5) and r["L_b"] == pytest.approx(2 * np.pi, rel=1e-5)


def test_region_area_of_an_open_layer_with_square_ends_is_the_annular_sector():
    th0, th1 = np.deg2rad(30), np.deg2rad(150)
    arc = circle(0.9, 800, th0, th1)
    a = np.vstack([[np.cos(th0), np.sin(th0)], arc, [np.cos(th1), np.sin(th1)]])  # connector to the outer boundary at both ends, as cutoff style 0 builds
    r = S.region_area(a, circle(1.0))
    assert r["area"] == pytest.approx(0.5 * (1.0 - 0.81) * (th1 - th0), rel=1e-4) and r["closed"] is False


def test_region_area_takes_the_long_way_round_when_the_layer_spans_more_than_half_the_boundary():
    th0, th1 = np.deg2rad(-100), np.deg2rad(170)  # 270 degrees
    a = np.vstack([[np.cos(th0), np.sin(th0)], circle(0.9, 1500, th0, th1), [np.cos(th1), np.sin(th1)]])
    assert S.region_area(a, circle(1.0))["area"] == pytest.approx(0.5 * (1.0 - 0.81) * (th1 - th0), rel=1e-4)
    assert S.region_area(a[::-1], circle(1.0))["area"] == pytest.approx(0.5 * (1.0 - 0.81) * (th1 - th0), rel=1e-4)  # orientation of a does not matter


def test_region_area_projects_on_the_segments_of_a_sparse_boundary_not_on_its_vertices():
    square = np.array([[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [0.0, 2.0], [0.0, 0.0]])  # four vertices only: the nearest vertex of the strip's ends is 0.5 away
    a = np.array([[0.5, 2.0], [0.5, 1.9], [1.5, 1.9], [1.5, 2.0]])
    r = S.region_area(a, square)
    assert r["area"] == pytest.approx(0.1, rel=1e-9) and r["L_b"] == pytest.approx(1.0, rel=1e-9)


def test_region_area_with_an_open_boundary():
    b = np.array([[0.0, 0.0], [1.0, 0.0], [3.0, 0.0], [4.0, 0.0]])
    a = np.array([[1.0, 0.0], [1.0, 0.2], [3.0, 0.2], [3.0, 0.0]])
    assert S.region_area(a, b)["area"] == pytest.approx(0.4, rel=1e-9)


def test_layer_row_ratio_excess_cell_equivalents_and_mass():
    row = S.layer_row({"id": 3001, "segment": 3, "matid": 7, "material": "glass_biax", "thickness": 0.0012, "cells_area": 0.0102, "n_cells": 40, "region_area": 0.0010}, minlen=0.02, rho=1940.0)
    assert row["ratio"] == pytest.approx(10.2) and row["excess_area"] == pytest.approx(0.0092)
    assert row["excess_cell_equivalents"] == pytest.approx(0.0092 / (0.0012 * 0.02)) and row["excess_mass"] == pytest.approx(0.0092 * 1940.0)


def test_layer_row_without_a_region_reports_none_not_zero():
    row = S.layer_row({"id": 1, "segment": 0, "matid": 1, "material": "Gelcoat", "thickness": 0.001, "cells_area": 0.01, "n_cells": 9, "region_area": None}, minlen=0.02, rho=1235.0)
    assert row["ratio"] is None and row["excess_area"] is None and row["excess_mass"] is None
