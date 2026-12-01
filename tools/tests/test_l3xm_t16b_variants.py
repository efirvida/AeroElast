"""Pure functions of ``tools/l3xm_t16b_variants.py`` on synthetic decks and constants: no mesh build, no FE solve, no CalculiX run
(odd/tasks/l3-cross-model-multiblade.md, T16, S13 b).  Run with ``scripts/aeroenv.sh python -m pytest tools/tests/test_l3xm_t16b_variants.py``."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

import l3xm_t16b_variants as V  # noqa: E402

# the cards ``write_ccx_mesh`` wrote for IEA-3.4 (triax, paint, balsa, ud), copied from a real deck prefix
DECK = """*MATERIAL, NAME=MAT_SEC0_P0
*ELASTIC, TYPE=ENGINEERING CONSTANTS
2.179000E+10, 1.467000E+10, 1.467000E+10, 0.480000, 0.323157, 0.480000, 9.413000E+09, 9.413000E+09
9.413000E+09
*DENSITY
1.845000E+03
**
*MATERIAL, NAME=MAT_SEC0_P1
*ELASTIC, TYPE=ENGINEERING CONSTANTS
4.560000E+06, 4.560000E+06, 4.560000E+06, 0.490000, 0.490000, 0.490000, 1.530201E+06, 1.530201E+06
1.530201E+06
*DENSITY
1.100000E+03
*MATERIAL, NAME=BALSA
*ELASTIC, TYPE=ENGINEERING CONSTANTS
5.000000E+07, 5.000000E+07, 5.000000E+07, 0.490000, 0.490000, 0.490000, 1.677852E+07, 1.677852E+07
1.677852E+07
*DENSITY
1.000000E+02
*MATERIAL, NAME=UD
*ELASTIC, TYPE=ENGINEERING CONSTANTS
4.200000E+10, 1.230000E+10, 1.230000E+10, 0.310000, 0.090786, 0.310000, 3.470000E+09, 3.470000E+09
3.470000E+09
*DENSITY
1.920000E+03
*SHELL SECTION, ELSET=ESEC0, COMPOSITE
6.450287E-02, , MAT_SEC0_P0, ORI_P0_0
"""


def cards(text):
    """``[(nine constants)]`` of every engineering-constants card of ``text``."""
    lines = text.split("\n")
    out = []
    for i, ln in enumerate(lines):
        if ln.strip() == V.HEADER:
            out.append(tuple(float(x) for x in (lines[i + 1] + "," + lines[i + 2]).split(",") if x.strip()))
    return out


def test_import_has_no_side_effect():
    r = subprocess.run([sys.executable, "-c", "import l3xm_t16b_variants"], cwd=str(TOOLS), capture_output=True, text=True, check=False)
    assert r.returncode == 0, r.stderr
    assert r.stdout == "" and r.stderr == ""


def test_base_leaves_the_deck_byte_identical():
    new, stats = V.rewrite_elastic_cards(DECK, "base")
    assert new == DECK
    assert stats == {"cards": 4, "changed": 0}


def test_nu_eq12_sets_nu13_and_nu23_to_nu12_and_touches_nothing_else():
    new, stats = V.rewrite_elastic_cards(DECK, "nu_eq12")
    old_c, new_c = cards(DECK), cards(new)
    assert stats == {"cards": 4, "changed": 2}  # triax (nu13 0.323 -> 0.48) and ud (nu13 0.0908 -> 0.31); paint and balsa already equal
    for o, n in zip(old_c, new_c, strict=True):
        assert n[4] == pytest.approx(o[3], abs=1e-6) and n[5] == pytest.approx(o[3], abs=1e-6)
        assert n[:3] == o[:3] and n[3] == o[3] and n[6:] == o[6:]  # E1-3, nu12, G12-23 unchanged
    # every other line (materials, density, sections) is byte for byte the same
    other = lambda t: [ln for ln in t.split("\n") if not (ln[:1].isdigit())]  # noqa: E731
    assert other(new) == other(DECK)


def test_g_eq12_is_a_noop_when_every_material_has_a_single_g():
    new, stats = V.rewrite_elastic_cards(DECK, "g_eq12")
    assert new == DECK and stats["changed"] == 0


def test_g_eq12_changes_a_material_with_distinct_g():
    deck = DECK.replace("9.413000E+09, 9.413000E+09\n9.413000E+09", "9.413000E+09, 3.000000E+09\n2.000000E+09", 1)
    new, stats = V.rewrite_elastic_cards(deck, "g_eq12")
    assert stats["changed"] == 1
    assert cards(new)[0][6:] == (9.413e9, 9.413e9, 9.413e9)


def test_core_gts_x10_scales_only_the_core_transverse_shear():
    new, stats = V.rewrite_elastic_cards(DECK, "core_gts_x10")
    assert stats == {"cards": 4, "changed": 1}
    old_c, new_c = cards(DECK), cards(new)
    assert new_c[2][7] == pytest.approx(10 * old_c[2][7], rel=1e-6) and new_c[2][8] == pytest.approx(10 * old_c[2][8], rel=1e-6)
    assert new_c[2][6] == old_c[2][6]  # in-plane G12 of the core is not touched
    for k in (0, 1, 3):
        assert new_c[k] == old_c[k]


def test_e3_soft_scales_only_e3_of_every_card_and_is_the_identity_for_the_shell():
    new, stats = V.rewrite_elastic_cards(DECK, "e3_soft")
    assert stats == {"cards": 4, "changed": 4}
    for o, n in zip(cards(DECK), cards(new), strict=True):
        assert n[2] == pytest.approx(o[2] * V.E3_FACTOR, rel=1e-5)
        assert n[:2] == o[:2] and n[3:] == o[3:]
    args = (4.2e10, 1.23e10, 1.23e10, 3.47e9, 3.47e9, 3.47e9, 0.31, 0.31, 0.0908, 1920.0)
    assert V.shell_material_args(args, "e3_soft") == args


def test_e3_soft_core_and_rest_split_the_cards():
    core, st_c = V.rewrite_elastic_cards(DECK, "e3_soft_core")
    rest, st_r = V.rewrite_elastic_cards(DECK, "e3_soft_rest")
    assert st_c["changed"] == 1 and st_r["changed"] == 3
    allv, _ = V.rewrite_elastic_cards(DECK, "e3_soft")
    for k in range(4):  # each card is softened by exactly one of the two variants, and the union is the all-materials variant
        a, b, c = cards(core)[k][2], cards(rest)[k][2], cards(allv)[k][2]
        assert min(a, b) == pytest.approx(c, rel=1e-5) and max(a, b) == pytest.approx(cards(DECK)[k][2], rel=1e-5)


def test_e3_factors_order_the_plane_stress_limit():
    assert V.E3_FACTORS["e3_soft_1e2"] > V.E3_FACTORS["e3_soft"] > V.E3_FACTORS["e3_soft_1e4"]
    new, _ = V.rewrite_elastic_cards(DECK, "e3_soft_1e4")
    assert cards(new)[0][2] == pytest.approx(1.467e10 * 1e-4, rel=1e-5)


def test_is_core_selects_balsa_and_foam_only():
    assert V.is_core(5.0e7, 5.0e7, 5.0e7)
    assert not V.is_core(4.56e6, 4.56e6, 4.56e6)  # paint
    assert not V.is_core(4.56e9, 4.56e9, 4.56e9)  # adhesive
    assert not V.is_core(2.179e10, 1.467e10, 1.467e10)  # triax
    assert not V.is_core(5.0e7, 4.0e7, 5.0e7)  # anisotropic


def test_unknown_variant_and_malformed_card_are_errors():
    with pytest.raises(ValueError, match="unknown variant"):
        V.ccx_variant(dict.fromkeys(V.KEYS, 1.0), "nope")
    with pytest.raises(ValueError, match="unknown variant"):
        V.shell_material_args((1.0,) * 10, "nope")
    bad = V.HEADER + "\n1.0, 2.0, 3.0\n4.0\n"
    with pytest.raises(ValueError, match="4 values"):
        V.rewrite_elastic_cards(bad, "nu_eq12")


@pytest.mark.parametrize("variant", ["nu_eq12", "g_eq12", "core_gts_x10"])
def test_shell_and_ccx_variants_are_the_same_physical_change(variant):
    # windIO ud: E = (42, 12.3, 12.3) GPa, G = 3.47 GPa, nu = 0.31 for all three; element order (G12, G23, G31), nu (nu12, nu23, nu31 = nu13 E3 / E1)
    e1, e2, e3, g, nu = 42e9, 12.3e9, 12.3e9, 3.47e9, 0.31
    shell = V.shell_material_args((e1, e2, e3, g, g * 1.1, g * 1.2, nu, nu, nu * e3 / e1, 1920.0), variant)
    ccx = V.ccx_variant({"e1": e1, "e2": e2, "e3": e3, "nu12": nu, "nu13": nu, "nu23": nu, "g12": g, "g13": g * 1.2, "g23": g * 1.1}, variant)
    assert shell[:3] == (e1, e2, e3) and shell[9] == 1920.0
    assert shell[3] == pytest.approx(ccx["g12"])  # G12
    assert shell[4] == pytest.approx(ccx["g23"]) and shell[5] == pytest.approx(ccx["g13"])  # G23, G31 = G13
    assert shell[6] == pytest.approx(ccx["nu12"]) and shell[7] == pytest.approx(ccx["nu23"])
    assert shell[8] == pytest.approx(ccx["nu13"] * e3 / e1)  # nu31 by reciprocity


def test_shell_base_is_the_identity():
    args = (4.2e10, 1.23e10, 1.23e10, 3.47e9, 3.47e9, 3.47e9, 0.31, 0.31, 0.0908, 1920.0)
    assert V.shell_material_args(args, "base") == args


def test_share_closed_and_gap_pct():
    assert V.share_closed(1.77, 0.177) == pytest.approx(0.9)
    assert V.share_closed(1.77, 1.77) == 0.0
    assert V.share_closed(1.77, 2.0) < 0.0  # the gap grew
    assert V.share_closed(0.0, 1.0) is None
    assert V.gap_pct([0.0, -1.0206, 0.0], [0.0, -1.0, 0.0], 1) == pytest.approx(2.06)


def test_constraint_ratio_isotropic_matches_the_closed_form():
    nu = 0.49
    m = {"e1": 5e7, "e2": 5e7, "e3": 5e7, "nu12": nu, "nu13": nu, "nu23": nu, "g12": 5e7 / (2 * (1 + nu)), "g13": 1.0, "g23": 1.0}
    c11, c22, c12 = V.constraint_ratio(m)
    assert c11 == pytest.approx((1 - nu) ** 2 / (1 - 2 * nu), rel=1e-9) and c22 == pytest.approx(c11)
    assert c12 == pytest.approx((1 - nu) / (1 - 2 * nu), rel=1e-9)  # C12 constrained E nu / ((1 + nu)(1 - 2 nu)) over plane stress E nu / (1 - nu^2)
    soft = dict(m, e3=m["e3"] * 1e-9)
    assert V.constraint_ratio(soft) == pytest.approx((1.0, 1.0, 1.0), abs=1e-6)  # E3 -> 0: plane stress


def test_constraint_ratio_is_one_for_a_vanishing_poisson_coupling():
    m = {"e1": 4e10, "e2": 1e10, "e3": 1e10, "nu12": 0.0, "nu13": 0.0, "nu23": 0.0, "g12": 3e9, "g13": 3e9, "g23": 3e9}
    r = V.constraint_ratio(m)
    assert r[0] == pytest.approx(1.0) and r[1] == pytest.approx(1.0)
    assert r[2] != r[2]  # C12 is 0 / 0 here: NaN


def test_constraint_ratio_flags_a_non_positive_definite_compliance():
    m = {"e1": 1e9, "e2": 1e9, "e3": 1e9, "nu12": 0.9, "nu13": 0.9, "nu23": 0.9, "g12": 1e9, "g13": 1e9, "g23": 1e9}
    assert V.constraint_ratio(m) is None


def test_writer_constants_follow_the_production_translation():
    iso = V.writer_constants({"name": "balsa", "E": 5.0e7, "nu": 0.49, "G": 1.0})
    assert iso["e3"] == 5.0e7 and iso["nu13"] == 0.49 and iso["g12"] == pytest.approx(5.0e7 / (2 * 1.49))  # the yaml G is ignored
    ud = V.writer_constants({"name": "ud", "E": [4.2e10, 1.23e10, 1.23e10], "G": [3.47e9] * 3, "nu": [0.31] * 3})
    assert ud["nu13"] == pytest.approx(0.31 * 1.23e10 / 4.2e10) and ud["nu12"] == 0.31 and ud["nu23"] == 0.31  # the card of the production deck: 0.090786
    assert round(ud["nu13"], 6) == 0.090786


# ------------------------------------------------------------------------------------------------ T17: blade switch (default IEA-3.4), cases, identity status
def test_blade_defaults_to_iea34_and_the_t16b_command_lines_parse_unchanged():
    ap = V.build_parser()
    for argv, mode in ((["ccx", "--variant", "nu_eq12", "--out-dir", "o"], "ccx"), (["shell", "--variant", "core_gts_x10", "--out-dir", "o"], "shell"),
                       (["segment", "--variant", "base", "--eta-max", "0.2", "--out-dir", "o"], "segment"), (["report", "--pair", "shell:base:ccx:nu_eq12", "--out-dir", "o"], "report")):
        a = ap.parse_args(argv)
        assert (a.mode, a.blade, a.chord_divisions) == (mode, "iea34", 20)
    # the sbatch of T16b passed the blade explicitly: same namespace
    assert ap.parse_args(["--blade", "iea34", "--chord-divisions", "20", "ccx", "--variant", "e3_soft", "--out-dir", "o"]) == ap.parse_args(["ccx", "--variant", "e3_soft", "--out-dir", "o"])
    # the new options default to the old behaviour
    assert ap.parse_args(["ccx", "--variant", "base", "--out-dir", "o"]).cases == "LC1"
    assert ap.parse_args(["report", "--out-dir", "o"]).case == "LC1"


@pytest.mark.parametrize("blade", ["iea15", "iea22", "iea34"])
def test_blade_switch_selects_the_blade(blade):
    a = V.build_parser().parse_args(["--blade", blade, "ccx", "--variant", "e3_soft", "--out-dir", "o"])
    assert a.blade == blade and V.B.Run.from_args(a).blade is V.B.get_blade(blade)


def test_unknown_blade_is_rejected():
    with pytest.raises(SystemExit):
        V.build_parser().parse_args(["--blade", "iea99", "ccx", "--variant", "base", "--out-dir", "o"])


def test_parse_cases():
    assert V.parse_cases("LC1") == ("LC1",)
    assert V.parse_cases("LC1, LC2") == ("LC1", "LC2")
    for bad in ("", "LC5", "LC1,LC1"):
        with pytest.raises(SystemExit, match="--cases"):
            V.parse_cases(bad)


def test_mesh_identity_status_separates_the_cache_key_from_a_real_difference():
    base = "v2 mesh: mesher=gmsh chord N=20 nodes=50075 elements=51749 cache=eceb7ebfac77d90c env={'V2_BLADE_CHORD_DIVISIONS': '20'}"
    assert V.mesh_identity_status(base, base) == "identical"
    assert V.mesh_identity_status(base.replace("eceb7ebfac77d90c", "0123456789abcdef"), base) == "cache_key_differs"
    assert V.mesh_identity_status(base.replace("50075", "50076"), base) == "differs"
    assert V.mesh_identity_status(base.replace("50075", "50076").replace("eceb7ebfac77d90c", "0123456789abcdef"), base) == "differs"


def test_check_identity_adds_nothing_when_identical_and_stops_on_a_real_difference():
    line = "mesh nodes=1 cache=aa"
    assert V._check_identity(line, shell=line, ccx=line) == {}  # IEA-3.4 records keep their exact old shape
    assert V._check_identity(line, shell="mesh nodes=1 cache=bb", ccx=line) == {"mesh_identity_status": {"shell": "cache_key_differs", "ccx": "identical"}}
    with pytest.raises(SystemExit, match="mesh identity differs"):
        V._check_identity(line, shell="mesh nodes=2 cache=aa")


@pytest.mark.parametrize("layout", ["nested", "flat"])
def test_stored_base_finds_the_ccx_record_in_both_layouts(tmp_path, monkeypatch, layout):
    """IEA-22 / IEA-3.4 keep the CalculiX S-2 record under ccx/<blade>/N<N>/s2_ccx, IEA-15 directly under s2_ccx."""
    import json

    import numpy as np

    monkeypatch.setenv("SCRATCH", str(tmp_path / "scratch"))
    big = tmp_path / "scratch" / "tmp" / "l3xm" / "iea15" / "N20"
    big.mkdir(parents=True)
    np.savez(big / "shell_static_fields.npz", LC1=np.ones((2, 3)), LC2=2 * np.ones((2, 3)))
    np.savez(big / "ccx_static_LC1_LC2_LC3_LC4_fields.npz", LC1=3 * np.ones((2, 3)), LC2=4 * np.ones((2, 3)))
    root = tmp_path / "logs"
    d = root / "iea15" / "N20"
    (d / "s2_shell").mkdir(parents=True)
    (d / "s2_shell" / "result.json").write_text(json.dumps({"mesh": "S"}))
    cdir = d / "ccx" / "iea15" / "N20" / "s2_ccx" if layout == "nested" else d / "s2_ccx"
    cdir.mkdir(parents=True)
    (cdir / "result.json").write_text(json.dumps({"mesh": "C"}))
    run = V.B.Run(V.B.get_blade("iea15"), 20, root)
    shell, ccx, sdoc, cdoc = V._stored_base(run, "LC2")
    assert shell[0, 0] == 2.0 and ccx[0, 0] == 4.0 and sdoc["mesh"] == "S" and cdoc["mesh"] == "C"
    assert V._stored_base(run)[0][0, 0] == 1.0  # default case LC1


# ------------------------------------------------------------------------------------------------ T18a (S14): the writer's plane_stress law vs the e3_soft rewrite
def _writer_cards(through_thickness):
    """Material cards of ``write_ccx_mesh`` for IEA-3.4 materials (triax, paint, balsa, ud of ``DECK``: one laminate of four plies) under ``through_thickness``."""
    import io

    ae = pytest.importorskip("_aeroelast")
    from aeroelast.core.mesh.io.writers import _write_ccx_materials

    def mat(e1, e2, e3, g, nu12, nu23, nu31, rho):
        return ae.OrthotropicMaterial(e1, e2, e3, g, g, g, nu12, nu23, nu31, rho)

    triax = mat(2.179e10, 1.467e10, 1.467e10, 9.413e9, 0.48, 0.48, 0.323157, 1845.0)
    paint = mat(4.56e6, 4.56e6, 4.56e6, 1.530201e6, 0.49, 0.49, 0.49, 1100.0)
    balsa = mat(5.0e7, 5.0e7, 5.0e7, 1.677852e7, 0.49, 0.49, 0.49, 100.0)
    ud = mat(4.2e10, 1.23e10, 1.23e10, 3.47e9, 0.31, 0.31, 0.090786, 1920.0)
    lam = ae.Laminate([ae.Ply(m, 0.004, 0.0) for m in (triax, paint, balsa, ud)], 5.0 / 6.0)
    buf = io.StringIO()
    _write_ccx_materials(buf, {"SEC0": lam}, through_thickness=through_thickness)
    return buf.getvalue()


def test_writer_plane_stress_equals_the_e3_soft_rewrite_of_the_3d_deck():
    d3, ps = _writer_cards("3d"), _writer_cards("plane_stress")
    assert d3 != ps
    rewritten, stats = V.rewrite_elastic_cards(d3, "e3_soft")
    assert stats["cards"] == stats["changed"] > 0  # every card, plies and the equivalent laminate
    assert rewritten == ps  # byte for byte: the same constants, the same formats
    assert V.E3_FACTOR == pytest.importorskip("aeroelast.core.mesh.io.writers").PLANE_STRESS_E3_SCALE


def test_t16b_variant_base_is_the_3d_deck_of_the_writer(monkeypatch):
    seen = {}

    def fake(mesh, props, deck, through_thickness="plane_stress"):
        seen["law"] = through_thickness
        return DECK

    monkeypatch.setattr(V.C, "deck_prefix", fake)
    assert V.base_deck_prefix(None, None, Path("x.inp")) == DECK
    assert seen["law"] == "3d" and V.BASE_THROUGH_THICKNESS == "3d"
