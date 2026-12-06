"""L5 two-way T10: pure helpers of ``tools/l5tw_t10_core.py`` (deck cards, FRD blocks, increments, tables)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t10_core as K  # noqa: E402

F3 = np.array([[0.0, 0.0, 0.0], [1.5, -2.0, 0.0], [0.0, 0.0, 4.0]])


def test_centrif_block_normalises_axis_and_covers_both_sets():
    txt = K.centrif_block(0.5, (0.0, 0.0, -3.97), (0.0, 2.0, 0.0))
    lines = txt.strip().splitlines()
    assert lines[0] == "*DLOAD"
    assert [ln.split(",")[0] for ln in lines[1:]] == list(K.SETS)
    p = [x.strip() for x in lines[1].split(",")]
    assert p[1] == "CENTRIF" and float(p[2]) == pytest.approx(0.5)
    assert [float(v) for v in p[3:6]] == [0.0, 0.0, -3.97] and [float(v) for v in p[6:9]] == [0.0, 1.0, 0.0]


def test_centrif_block_rejects_bad_axis():
    with pytest.raises(ValueError):
        K.centrif_block(1.0, (0, 0, 0), (0, 0, 0))


def test_cload_block_labels_scale_and_skips_zeros():
    lines = K.cload_block(F3, 0.1, "MOD").strip().splitlines()
    assert lines[0] == "*CLOAD, OP=MOD"
    parsed = [(int(a.split(",")[0]), int(a.split(",")[1]), float(a.split(",")[2])) for a in lines[1:]]
    assert parsed == [(2, 1, pytest.approx(0.15)), (2, 2, pytest.approx(-0.2)), (3, 3, pytest.approx(0.4))]


def test_static_step_rejects_nlgeom_perturbation():
    with pytest.raises(ValueError):
        K.static_step(nlgeom=True, perturbation=True, body="")


def test_static_step_variants():
    assert K.static_step(nlgeom=False, body="B\n").startswith("*STEP\n*STATIC\n")
    nl = K.static_step(nlgeom=True, body="B\n")
    assert nl.startswith("*STEP, NLGEOM, INC=300\n") and K.FIELD_CONTROLS not in nl and nl.rstrip().endswith("*END STEP")
    assert K.FIELD_CONTROLS in K.static_step(nlgeom=True, body="B\n", controls=True)
    assert K.static_step(nlgeom=False, perturbation=True, body="B\n").startswith("*STEP, PERTURBATION\n")
    assert K.FIELD_CONTROLS not in K.static_step(nlgeom=False, body="B\n")


def kinds(txt):
    return [ln for ln in txt.splitlines() if ln.startswith("*STEP")]


def test_case_steps_parked_nl_one_step_per_factor_and_labels():
    txt, labels = K.case_steps(state="parked", kind="nl", lams=[0.1, 0.5, 1.0], f3=F3, omega2=0.6, point=(0, 0, -4), axis=(0, 1, 0))
    assert labels == [0.1, 0.5, 1.0]
    assert kinds(txt) == ["*STEP, NLGEOM, INC=300"] * 3
    assert "CENTRIF" not in txt and txt.count("*CLOAD, OP=NEW") == 3  # a parked step replaces the previous load


def test_case_steps_rot_nl_centrifugal_block_first_and_dload_kept():
    txt, labels = K.case_steps(state="rot", kind="nl", lams=[0.01, 1.0], f3=F3, omega2=0.6, point=(0, 0, -4), axis=(0, 1, 0))
    assert labels == [0.0, 0.01, 1.0]
    assert kinds(txt) == ["*STEP, NLGEOM, INC=300"] * 3
    assert txt.count("CENTRIF") == 2  # once, in the first step only (both element sets)
    assert txt.index("CENTRIF") < txt.index("*CLOAD")
    assert txt.count("*CLOAD, OP=NEW") == 1 and txt.count("*CLOAD, OP=MOD") == 1


def test_case_steps_rot_lin_is_linear_preload_then_perturbation():
    txt, labels = K.case_steps(state="rot", kind="lin", lams=[1.0], f3=F3, omega2=0.6, point=(0, 0, -4), axis=(0, 1, 0))
    assert labels == [0.0, 1.0]
    assert kinds(txt) == ["*STEP", "*STEP, PERTURBATION"]
    assert "NLGEOM" not in txt


def test_case_steps_parked_lin_has_no_nlgeom_or_perturbation():
    txt, labels = K.case_steps(state="parked", kind="lin", lams=[1.0], f3=F3, omega2=0.6, point=(0, 0, -4), axis=(0, 1, 0))
    assert labels == [1.0] and kinds(txt) == ["*STEP"]


@pytest.mark.parametrize("kw", [{"state": "x", "kind": "lin", "lams": [1.0]}, {"state": "rot", "kind": "y", "lams": [1.0]},
                                {"state": "rot", "kind": "nl", "lams": []}, {"state": "rot", "kind": "nl", "lams": [0.0, 1.0]},
                                {"state": "rot", "kind": "nl", "lams": [1.0, 0.5]}])
def test_case_steps_rejects_bad_input(kw):
    with pytest.raises(ValueError):
        K.case_steps(f3=F3, omega2=0.6, point=(0, 0, -4), axis=(0, 1, 0), **kw)


def test_cut_before_boundary_drops_comment_header_and_rest():
    txt = "*NODE\n1,0,0,0\n**\n** header\n*BOUNDARY\nA,1,6\n*STEP\n"
    assert K.cut_before_boundary(txt) == "*NODE\n1,0,0,0\n"
    with pytest.raises(ValueError):
        K.cut_before_boundary("*NODE\n")


def frd_block(rows):
    out = [" -4  DISP        4    1", " -5  D1          1    2    1    0", " -5  D2          1    2    2    0", " -5  D3          1    2    3    0"]
    for nid, u in rows:
        out.append(" -1" + f"{nid:10d}" + "".join(f"{v:12.5E}" for v in u))
    out.append(" -3")
    return out


def test_frd_blocks_fixed_width_negative_components_and_midside_skipped():
    lines = ["    1C  x", *frd_block([(1, (-1.0e-3, -2.0e-3, 3.0e-3)), (2, (0.1, -0.2, -0.3)), (7, (9.0, 9.0, 9.0))]),
             *frd_block([(1, (1.0, 2.0, 3.0)), (2, (-1.0, -2.0, -3.0))])]
    b = K.frd_disp_blocks(lines, 3)
    assert len(b) == 2 and b[0].shape == (3, 3)
    np.testing.assert_allclose(b[0][0], [-1.0e-3, -2.0e-3, 3.0e-3])
    np.testing.assert_allclose(b[0][1], [0.1, -0.2, -0.3])
    assert np.isnan(b[0][2]).all()  # node 3 absent; node 7 (mid-side) ignored
    np.testing.assert_allclose(b[1][1], [-1.0, -2.0, -3.0])


def test_increments_parked_and_rot():
    b0, b1, b2 = np.full((2, 3), 1.0), np.full((2, 3), 3.0), np.full((2, 3), 7.0)
    par = K.increments([b1, b2], [0.5, 1.0], rot=False)
    np.testing.assert_allclose(par[0.5], b1)
    rot = K.increments([b0, b1, b2], [0.0, 0.5, 1.0], rot=True)
    assert sorted(rot) == [0.5, 1.0]
    np.testing.assert_allclose(rot[1.0], b2 - b0)
    with pytest.raises(ValueError):
        K.increments([b1], [0.5, 1.0], rot=False)
    with pytest.raises(ValueError):
        K.increments([b1, b2], [0.5, 1.0], rot=True)


def test_per_unit_linear_scaling_and_error():
    np.testing.assert_allclose(K.per_unit(np.array([2.0, 4.0]), 0.5), [4.0, 8.0])
    with pytest.raises(ValueError):
        K.per_unit(1.0, 0.0)


def test_at_stations_interpolates_at_fractions_and_drops_nan():
    r = np.linspace(0.0, 100.0, 11)
    y = 2.0 * r
    y[3] = np.nan
    out = K.at_stations(r, y)
    assert out == {0.6: pytest.approx(120.0), 0.8: pytest.approx(160.0), 0.95: pytest.approx(190.0)}


def test_rel_gap():
    assert K.rel_gap(1.1, 1.0) == pytest.approx(0.1)
    assert K.rel_gap(1.0, 0.0) is None


def reading(flap, edge, tw):
    return {"tip_flap": flap, "tip_edge": edge, "twist": dict(zip(K.FRACTIONS, tw, strict=True))}


def test_nl_minus_lin_gap_and_ratio():
    out = K.nl_minus_lin_gap(reading(18.0, 1.0, (0.0, -1.0, -3.0)), reading(18.5, 1.1, (0.0, -0.5, -2.0)),
                             reading(17.0, 1.0, (-0.6, -2.0, -3.2)), reading(17.8, 1.1, (-0.2, -1.2, -2.4)))
    assert out["ccx"]["tip_flap"] == pytest.approx(-0.5) and out["bd"]["tip_flap"] == pytest.approx(-0.8)
    assert out["ratio"]["tip_flap"] == pytest.approx(0.625)
    assert out["ratio"]["twist"][0.95] == pytest.approx(-1.0 / -0.8)
    assert out["ratio"]["twist"][0.6] == pytest.approx(0.0 / -0.4)
    z = K.nl_minus_lin_gap(reading(1, 1, (0, 0, 0)), reading(1, 1, (0, 0, 0)), reading(1, 1, (0, 0, 0)), reading(1, 1, (0, 0, 0)))
    assert z["ratio"]["tip_flap"] is None and z["ratio"]["twist"][0.8] is None


def test_shell_and_bd_readings_use_the_same_stations():
    r = np.linspace(0.0, 120.0, 25)
    z = r - 4.0
    sh = K.shell_reading(r, 0.1 * r, 3.0, -1.0)
    assert sh["twist"][0.6] == pytest.approx(7.2) and sh["tip_flap"] == 3.0 and sh["tip_edge"] == -1.0
    bz = np.linspace(0.0, 116.0, 40)
    u = np.zeros((40, 3))
    u[-1] = (-1.0, 3.0, 0.0)
    bd = K.bd_reading(r, z, bz, u, 0.1 * (bz + 4.0))
    assert bd["tip_flap"] == 3.0 and bd["tip_edge"] == -1.0
    for f in K.FRACTIONS:  # BeamDyn twist 0.1 r is read at the same r as the shell profile
        assert bd["twist"][f] == pytest.approx(sh["twist"][f], abs=1e-9)


def test_reading_row_format():
    row = K.reading_row("x", reading(1.0, -2.0, (0.1, 0.2, 0.3)), "n")
    assert row == "| x | +1.000 | -2.000 | +0.100 | +0.200 | +0.300 | n |"


SECTIONS = ("*SHELL SECTION, ELSET=ESEC0, COMPOSITE\n4.0E-02, , MAT_A, ORI\n1.0E-03, , MAT_B, ORI\n**\n"
            "*SHELL SECTION, ELSET=ESEC1, COMPOSITE\n2.0E-02, , MAT_A, ORI\n")


def test_section_thickness_and_iso_sections():
    assert K.section_thickness(SECTIONS) == {"ESEC0": pytest.approx(0.041), "ESEC1": pytest.approx(0.02)}
    per = K.iso_sections(SECTIONS)
    assert "COMPOSITE" not in per and "*SHELL SECTION, ELSET=ESEC0, MATERIAL=ISO\n4.100000E-02\n" in per
    uni = K.iso_sections(SECTIONS, 0.05)
    assert uni.count("5.000000E-02") == 2


def test_isotropic_plies_and_material_definition():
    deck = "*MATERIAL, NAME=A\n*ELASTIC, TYPE=ENGINEERING CONSTANTS\n1, 2, 3, 4, 5, 6, 7, 8\n9\n*DENSITY\n1\n"
    iso = K.isotropic_plies(deck, 3.0e10, 0.3)
    assert "ENGINEERING" not in iso and "*ELASTIC\n3.000000E+10, 0.300000\n" in iso and iso.endswith("*DENSITY\n1\n")
    withmat = K.define_iso_material(deck, 2.0e11, 0.3, 7800.0)
    assert withmat.startswith("*MATERIAL, NAME=ISO\n*ELASTIC\n2.000000E+11, 0.300000\n*DENSITY\n7.800000E+03\n")


def test_scale_loads_touches_only_data_lines():
    txt = "*CLOAD, OP=NEW\n1, 2, 4.0\n3, 1, -2.5e-1\n*STATIC\n0.25, 1., 1e-05, 0.25\n"
    out = K.scale_loads(txt, 0.5)
    assert "1, 2, 2.0000000000E+00" in out and "3, 1, -1.2500000000E-01" in out and "0.25, 1., 1e-05, 0.25" in out


def test_first_step_only_cuts_after_first_end_step():
    deck = "HEAD\n** ===== T10 steps =====\n*STEP\nA\n*END STEP\n*STEP\nB\n*END STEP\n"
    out = K.first_step_only(deck)
    assert out.endswith("*END STEP\n") and "B" not in out and out.count("*STEP") == 1


def test_newton_corrections_parse():
    so = (" largest correction to disp= 1.165757e+01 in node 59928 and dof 2\n no convergence\n"
          " largest correction to disp= 3.5e-07 in node 59928 and dof 2\n convergence\n"
          " largest correction to disp= 1.0e+02 in node 7 and dof 3\n divergence; the increment size is decreased to 6.25e-02\n"
          " largest correction to disp= 2.0 in node 1 and dof 1\n")
    out = K.newton_corrections(so)
    assert [o["verdict"] for o in out] == ["no convergence", "convergence", "divergence", ""]
    assert out[0] == {"max_correction": pytest.approx(11.65757), "node": 59928, "dof": 2, "verdict": "no convergence"}
