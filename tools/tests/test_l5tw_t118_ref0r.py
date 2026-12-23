"""L5 T118 (S20): the OpenFAST 0R reference pair of the Trigaux point, ``tools/l5tw_t118_ref0r.py``.

Step A (T114) ran the 0R blade table flexible only (``table0r_flex``; its rigid reference was the nominal rigid twin by the Step A pre-set).  T118 completes the pair: the 0R table with the
BeamDyn stiffness x1e3 (``table0r_rigid``), the same twin recipe as ``tools/l5_twoway_openfast_deck.py``.  Nothing here reads a run directory or a stored deck: the decks are built from a
synthetic mini tree under ``tmp_path`` and the pair report is tested on synthetic window means.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5_twoway_openfast_deck as D  # noqa: E402
import l5tw_t114_trigaux_stepa as S  # noqa: E402
import l5tw_t118_ref0r as R  # noqa: E402
from test_l5tw_t114 import BASE_FILES, INFLOW, blade_text  # noqa: E402


def stations_text(k_scale: float = 1.0) -> str:
    """A BeamDyn blade file with two stations: the header, then per station the eta line, six stiffness rows, a blank line, six mass rows."""
    head = blade_text(1.0).split(" ---- DISTRIBUTED")[0] + " ---- DISTRIBUTED PROPERTIES\n"
    out = [head.rstrip("\n")]
    for eta in (0.0, 1.0):
        out.append(f"  {eta}")
        for i in range(6):
            out.append("\t " + " \t ".join(f"{(i + 1) * (j + 2) * k_scale:.16e}" for j in range(6)))
        out.append("")
        for i in range(6):
            out.append("\t " + " \t ".join(f"{(i + 1) * (j + 3):.16e}" for j in range(6)))
        out.append("")
    return "\n".join(out) + "\n"


@pytest.fixture()
def tree(tmp_path):
    base = tmp_path / "openfast"
    for flavour, scale in (("flex", 1.0), ("rigid", 1000.0)):
        d = base / flavour
        d.mkdir(parents=True)
        for name, text in BASE_FILES.items():
            (d / name).write_text(text)
        (d / S.BLADE).write_text(stations_text(scale))
    (base / "common").mkdir()
    (base / "common" / "IEA-15-240-RWT_InflowFile.dat").write_text(INFLOW)
    table = tmp_path / "style0R.dat"
    table.write_text(stations_text(1.3))  # a table that is not the deck's own, so the swap is visible
    return {"base": base, "runs": tmp_path / "t118", "tables": {"s0r": table}, "table": table}


def test_case_name_and_scale_are_the_ones_of_the_deck_generator():
    assert R.CASE == "table0r_rigid"
    assert R.RIGID_SCALE == 1.0e3  # the generator's --rigid-scale default (tools/l5_twoway_openfast_deck.py:216)


def test_rigid_0r_blade_is_the_0r_table_with_every_stiffness_matrix_x1000_and_masses_unchanged(tree):
    R.write_table0r_rigid(base=tree["base"], runs=tree["runs"], tables=tree["tables"])
    got = (tree["runs"] / R.CASE / S.BLADE).read_text()
    assert got == D.scale_bd_stiffness(tree["table"].read_text(), 1.0e3)
    rows = [ln.split() for ln in got.splitlines() if re.fullmatch(r"\s*[-+0-9.eE]+(\s+[-+0-9.eE]+){5}\s*", ln)][1:]  # [0] is the mu line of the header
    src = [ln.split() for ln in tree["table"].read_text().splitlines() if re.fullmatch(r"\s*[-+0-9.eE]+(\s+[-+0-9.eE]+){5}\s*", ln)][1:]
    assert len(rows) == len(src) == 24  # 2 stations x (6 stiffness + 6 mass) rows
    for k, (a, b) in enumerate(zip(rows, src, strict=True)):
        stiffness = (k % 12) < 6
        assert float(a[0]) == pytest.approx(float(b[0]) * (1.0e3 if stiffness else 1.0), rel=1e-14)


def test_rigid_0r_deck_differs_from_the_nominal_rigid_deck_only_in_the_blade_table(tree):
    S.write_case("nom_rigid", S.case_table()["nom_rigid"], base=tree["base"], runs=tree["runs"], tables=tree["tables"])
    R.write_table0r_rigid(base=tree["base"], runs=tree["runs"], tables=tree["tables"])
    for name in ("run.fst", "ElastoDyn.dat", "AeroDyn15.dat", "BeamDyn.dat", "InflowFile.dat"):
        assert (tree["runs"] / R.CASE / name).read_text() == (tree["runs"] / "nom_rigid" / name).read_text(), name
    assert (tree["runs"] / R.CASE / S.BLADE).read_text() != (tree["runs"] / "nom_rigid" / S.BLADE).read_text()


def test_rigid_0r_deck_carries_the_step_a_operating_point(tree):
    R.write_table0r_rigid(base=tree["base"], runs=tree["runs"], tables=tree["tables"])
    fst = (tree["runs"] / R.CASE / "run.fst").read_text()
    assert S.read_key(fst, "TMax").split()[0] == "120.0" and S.read_key(fst, "ModCoupling").split()[0] == "1" and S.read_key(fst, "DT").split()[0] == "0.01"
    assert S.read_key((tree["runs"] / R.CASE / "ElastoDyn.dat").read_text(), "RotSpeed").split()[0] == "6.45"


def test_the_manifest_records_the_hash_of_the_rigid_blade(tree):
    rec = R.write_table0r_rigid(base=tree["base"], runs=tree["runs"], tables=tree["tables"])
    assert rec["sha256"][S.BLADE] == S.sha256_file(tree["runs"] / R.CASE / S.BLADE)
    assert rec["case"] == R.CASE and rec["structure"] == "rigid" and rec["switch"] == "table0r"


# ---------------------------------------------------------------------------------------------------------------
# the pair report on synthetic window means (the layout of ``read_case``)
# ---------------------------------------------------------------------------------------------------------------
def rec(flap, edge, torsion, thrust, power, ct, cp, t_end=120.0, drift=0.0):
    last = {"flap": flap, "edge": edge, "torsion": torsion, "thrust_N": thrust, "power_W": power, "ct": ct, "cp": cp}
    prev = {k: v + drift for k, v in last.items()}
    return {"t_end": t_end, "last": last, "prev": prev, "terminated_normally": True}


def test_pair_rows_are_the_flexible_tip_values_the_dimensional_deltas_and_the_rigid_n1_coefficients():
    flex = rec(11.12, -1.11, -3.19, 1.6433e6, 9.6402e6, 0.7278, 0.4770)
    rigid = rec(0.0149, -0.001, -0.003, 1.80e6, 9.7486e6, 0.8055, 0.4874)
    rep = R.pair_report(flex, rigid, rigid)
    assert rep["rows"]["flap"] == 11.12 and rep["rows"]["edge"] == -1.11 and rep["rows"]["torsion"] == -3.19
    assert rep["rows"]["d_ct"] == pytest.approx(100 * (1.6433e6 / 1.80e6 - 1), rel=1e-12)
    assert rep["rows"]["d_cp"] == pytest.approx(100 * (9.6402e6 / 9.7486e6 - 1), rel=1e-12)
    assert rep["rows"]["ct_rigid"] == 0.8055 and rep["rows"]["cp_rigid"] == 0.4874
    # the delta of the ratio of OpenFAST's own CT / CP channels (their area follows the deflected blade): the definition Step A's diagnostic identified (STEP_A_RESULT section 6)
    assert rep["rows"]["d_ct_n1"] == pytest.approx(100 * (0.7278 / 0.8055 - 1), rel=1e-12)
    assert rep["rows"]["d_cp_n1"] == pytest.approx(100 * (0.4770 / 0.4874 - 1), rel=1e-12)
    assert rep["gates"]["G1_complete"] and rep["gates"]["G2_settled"]["ok"] and rep["gates"]["G3_rigid_residual"]["ok"]


def test_pair_report_fails_the_gates_it_should():
    flex = rec(11.12, -1.11, -3.19, 1.6433e6, 9.6402e6, 0.7278, 0.4770)
    good = rec(0.0149, -0.001, -0.003, 1.80e6, 9.7486e6, 0.8055, 0.4874)
    # G3: the x1e3 blade deflects more than 0.1 m
    assert not R.pair_report(flex, rec(0.2, 0, 0, 1.8e6, 9.7e6, 0.8, 0.48), good)["gates"]["G3_rigid_residual"]["ok"]
    # G2: the flexible tip flap moved by more than one fifth of the 5 % band (0.1176 m) between the last and the previous four rotations
    assert not R.pair_report(rec(11.12, -1.11, -3.19, 1.6e6, 9.6e6, 0.72, 0.47, drift=0.2), good, good)["gates"]["G2_settled"]["ok"]
    # G1: a run that is shorter than TMax or did not terminate normally
    short = rec(11.12, -1.11, -3.19, 1.6e6, 9.6e6, 0.72, 0.47, t_end=60.0)
    assert not R.pair_report(short, good, good)["gates"]["G1_complete"]
    bad = dict(rec(11.12, -1.11, -3.19, 1.6e6, 9.6e6, 0.72, 0.47), terminated_normally=False)
    assert not R.pair_report(bad, good, good)["gates"]["G1_complete"]


def test_pair_report_states_how_far_the_0r_rigid_twin_is_from_the_nominal_rigid_twin():
    flex = rec(11.12, -1.11, -3.19, 1.6433e6, 9.6402e6, 0.7278, 0.4770)
    nom = rec(0.0149, -0.001, -0.003, 1.80e6, 9.7486e6, 0.8055, 0.4874)
    twin = rec(0.0140, -0.001, -0.003, 1.80018e6, 9.7490e6, 0.80555, 0.48741)
    rep = R.pair_report(flex, twin, nom)
    d = rep["rigid_vs_nominal_rigid"]
    assert d["thrust_N"] == pytest.approx(1.80018e6 / 1.80e6 - 1, rel=1e-9) and d["ct"] == pytest.approx(0.80555 / 0.8055 - 1, rel=1e-9)
    assert rep["rows_against_nominal_rigid"]["d_ct"] == pytest.approx(100 * (1.6433e6 / 1.80e6 - 1), rel=1e-12)  # Step A's own treatment of the 0R switch, kept beside



def test_n1_floors_use_the_paired_rigid_twin_for_aerodynamic_switches_and_the_nominal_one_for_structural_ones():
    def m(ct, cp, thrust=1.0e6, power=1.0e7):
        return {"kind": "run", "last": {"ct": ct, "cp": cp, "thrust_N": thrust, "power_W": power, "flap": 1.0, "edge": -1.0, "torsion": -1.0}}

    means = {"nom_flex": m(0.73, 0.48), "nom_rigid": m(0.80, 0.49), "pitchp1_flex": m(0.70, 0.47), "pitchp1_rigid": m(0.76, 0.48), "table0r_flex": m(0.72, 0.47), "tors10_flex": m(0.73, 0.48)}
    fl = R.n1_floors(means)
    nominal = {"d_ct_n1": 100 * (0.73 / 0.80 - 1), "d_cp_n1": 100 * (0.48 / 0.49 - 1)}
    cases = {"pitchp1": {"d_ct_n1": 100 * (0.70 / 0.76 - 1), "d_cp_n1": 100 * (0.47 / 0.48 - 1)},  # its own rigid twin
             "table0r": {"d_ct_n1": 100 * (0.72 / 0.80 - 1), "d_cp_n1": 100 * (0.47 / 0.49 - 1)},  # the nominal rigid twin (structural switch)
             "tors10": nominal}
    for row in ("d_ct_n1", "d_cp_n1"):
        vals = [nominal[row]] + [c[row] for c in cases.values()]
        paper = S.paper_delta(row[2:4])
        assert fl[row]["floor"] == pytest.approx(max(abs(nominal[row] - paper), max(vals) - min(vals)), rel=1e-12)
        assert fl[row]["nominal"] == pytest.approx(nominal[row], rel=1e-12) and fl[row]["paper"] == pytest.approx(paper, rel=1e-12)
