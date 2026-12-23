"""L5 T114 Step A (S5 S14 S17; pre-set ``logs/l5_twoway/trigaux/STEP_A_PRESET.md``): the OpenFAST decks and the reading of ``tools/l5tw_t114_trigaux_stepa.py``.

Nothing here reads a run directory, a stored deck or a product of ``logs/``: the decks are built from a synthetic mini tree under ``tmp_path`` that carries the keys the tool edits,
and the reading is tested on synthetic OpenFAST text outputs and on closed-form beams.  The paper numbers are the explorer's unverified read (README section 1).
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t114_trigaux_stepa as S  # noqa: E402

# ---------------------------------------------------------------------------------------------------------------
# a synthetic base tree with the keys the tool edits (same layout as the generated decks under $SCRATCH/l5_twoway/openfast)
# ---------------------------------------------------------------------------------------------------------------
FST = """------- OpenFAST INPUT FILE -------------------------------------------
IEA 15 MW offshore reference model monopile configuration
60.0                 TMax        - Total run time (s)
0.01                  DT          - Recommended module time step (s)
3                      ModCoupling - Module coupling method (switch)
2                      CompElast   - Compute structural dynamics (switch)
1                      CompInflow  - Compute inflow wind velocities (switch)
2                      CompAero    - Compute aerodynamic loads (switch)
0.0                   Gravity     - Gravitational acceleration (m/s^2)
1.225                  AirDens     - Air density (kg/m^3)
"../common/IEA-15-240-RWT_InflowFile.dat" InflowFile  - Name of file containing inflow wind input parameters (quoted string)
99999.0                ChkptTime   - Amount of time between creating checkpoint files for potential restart (s)
"ES10.3E2"             OutFmt      - Format used for text tabular output, excluding the time channel.
"""
ED = """------- ELASTODYN INPUT FILE
False                  TwFADOF1    - First fore-aft tower bending-mode DOF (flag)
False                  TwSSDOF1    - First side-to-side tower bending-mode DOF (flag)
0.0                    BlPitch(1)  - Blade 1 initial pitch (degrees)
0.0                    BlPitch(2)  - Blade 2 initial pitch (degrees)
0.0                    BlPitch(3)  - Blade 3 initial pitch (degrees) [unused for 2 blades]
0.0                    Azimuth     - Initial azimuth angle for blade 1 (degrees)
7.56                   RotSpeed    - Initial or fixed rotor speed (rpm)
120.97                 TipRad      - The distance from the rotor apex to the blade tip (meters)
3.97                   HubRad      - The distance from the rotor apex to the blade root (meters)
-4.0                   PreCone(1)  - Blade 1 cone angle (degrees)
-4.0                   PreCone(2)  - Blade 2 cone angle (degrees)
-4.0                   PreCone(3)  - Blade 3 cone angle (degrees) [unused for 2 blades]
-6.0                   ShftTilt    - Rotor shaft tilt angle (degrees)
"""
AD = """------- AERODYN v15.03.* INPUT FILE
0                      TwrPotent   - Type tower influence on wind based on potential flow around the tower (switch)
0                      TwrShadow   - Calculate tower influence on wind based on downstream tower shadow (switch)
False                   TwrAero     - Calculate tower aerodynamic loads? (flag)
1                      Skew_Mod    - Skew model {0=No skew model, -1=Remove non-normal component for linearization, 1=skew model active}
3                      UA_Mod      - Unsteady Aero Model Switch (switch)
True                   TipLoss     - Use the Prandtl tip-loss model? (flag)
                   OutList             - The next line(s) contains a list of output parameters.
"RtAeroFxh"
"RtAeroCt"
END of input file (the word "END" must appear in the first 3 columns of this last OutList line)
====== Outputs for all blade stations (same ending as above for B1N1.... ===========================
   1              BldNd_BladesOut     - Number of blades to output all node information at.
   "All"          BldNd_BlOutNd       - Future feature will allow selecting a portion of the nodes to output.
                  OutList             - The next line(s) contains a list of output parameters.
Vrel
Alpha
Vindx
Fn
END (the word "END" must appear in the first 3 columns of this last OutList line in the optional nodal output section)
"""
BD = """--------- BEAMDYN with OpenFAST INPUT FILE
 2            quadrature      - Quadrature method: 1=Gaussian; 2=Trapezoidal (switch)
 2            refine          - Refinement factor for trapezoidal quadrature (-)
 10           order_elem     - Order of interpolation (basis) function (-)
"""


def blade_text(scale: float = 1.0, mu=(0.003, 0.002, 0.0008, 0.002, 0.003, 0.0008)) -> str:
    return (
        " ------- BEAMDYN V1.00.* INDIVIDUAL BLADE INPUT FILE --------------------------\n"
        "26   station_total    - Number of blade input stations (-)\n"
        " 1   damp_type        - Damping type: 0: no damping; 1: damped\n"
        "   mu1        mu2        mu3        mu4        mu5        mu6\n"
        "   (-)        (-)        (-)        (-)        (-)        (-)\n"
        "\t " + " ".join(repr(float(m)) for m in mu) + "\n"
        f" ---- DISTRIBUTED PROPERTIES ---  stiffness scale {scale}\n"
    )


INFLOW = """------- InflowWind v3.01.* INPUT FILE
1                      WindType    - switch for wind file type (1=steady; 2=uniform)
10.59                  HWindSpeed  - Horizontal windspeed                            (m/s)
150.0                  RefHt       - Reference height for horizontal wind speed      (m)
0.12                   PLexp       - Power law exponent                              (-)
"""

BASE_FILES = {"run.fst": FST, "ElastoDyn.dat": ED, "AeroDyn15.dat": AD, "BeamDyn.dat": BD}


@pytest.fixture()
def tree(tmp_path):
    base = tmp_path / "openfast"
    for flavour, scale in (("flex", 1.0), ("rigid", 1000.0)):
        d = base / flavour
        d.mkdir(parents=True)
        for name, text in BASE_FILES.items():
            (d / name).write_text(text)
        (d / S.BLADE).write_text(blade_text(scale))
    (base / "common").mkdir()
    (base / "common" / "IEA-15-240-RWT_InflowFile.dat").write_text(INFLOW)
    table = tmp_path / "style0R.dat"
    table.write_text(blade_text(1.0, mu=(0.01,) * 6) + "style 0R table marker\n")
    return SimpleTree(base=base, runs=tmp_path / "t114", tables={"s0r": table}, tmp=tmp_path)


class SimpleTree:
    def __init__(self, **kw):
        self.__dict__.update(kw)

    def write(self, name: str, tmax=None):
        spec = S.case_table()[name]
        return S.write_case(name, spec, base=self.base, runs=self.runs, tables=self.tables, **({} if tmax is None else {"tmax": tmax}))

    def read(self, name: str, file: str) -> str:
        return (self.runs / name / file).read_text()


def key(text: str, k: str) -> str:
    return S.read_key(text, k)


# ---------------------------------------------------------------------------------------------------------------
# the base case (every setting of README section 2A that the tool writes)
# ---------------------------------------------------------------------------------------------------------------
def test_constants_are_the_paper_operating_point_and_the_nominal_run():
    assert (S.WIND, S.RPM, S.TMAX, S.DT, S.GRAVITY) == (9.0, 6.45, 120.0, 0.01, 9.80665)
    assert S.T_REV == pytest.approx(60.0 / 6.45, abs=1e-12) and 4 * S.T_REV == pytest.approx(37.2093, abs=1e-4)


def test_nominal_flex_deck_values(tree):
    tree.write("nom_flex")
    fst, ed, inflow = tree.read("nom_flex", "run.fst"), tree.read("nom_flex", "ElastoDyn.dat"), tree.read("nom_flex", "InflowFile.dat")
    assert float(key(inflow, "HWindSpeed")) == 9.0 and float(key(inflow, "PLexp")) == 0.0
    assert key(fst, "InflowFile") == '"InflowFile.dat"'
    assert float(key(ed, "RotSpeed")) == 6.45
    assert [float(key(ed, f"PreCone({i})")) for i in (1, 2, 3)] == [-4.0] * 3 and float(key(ed, "ShftTilt")) == -6.0  # deck tilt / cone untouched
    assert float(key(ed, "HubRad")) == 3.97 and float(key(ed, "TipRad")) == 120.97 and [float(key(ed, f"BlPitch({i})")) for i in (1, 2, 3)] == [0.0] * 3
    assert float(key(fst, "Gravity")) == 9.80665 and float(key(fst, "AirDens")) == 1.225
    assert (float(key(fst, "TMax")), float(key(fst, "DT")), int(key(fst, "ModCoupling")), float(key(fst, "ChkptTime"))) == (120.0, 0.01, 1, 20.0)
    assert key(fst, "OutFmt") == '"ES16.8E3"'
    ad = tree.read("nom_flex", "AeroDyn15.dat")
    assert (int(key(ad, "UA_Mod")), int(key(ad, "Skew_Mod")), int(key(ad, "TwrPotent")), int(key(ad, "TwrShadow")), key(ad, "TwrAero")) == (3, 1, 0, 0, "False")
    assert key(tree.read("nom_flex", "BeamDyn.dat"), "order_elem") == "10" and key(tree.read("nom_flex", "BeamDyn.dat"), "refine") == "2"


def test_the_common_inflow_file_is_not_edited(tree):
    before = (tree.base / "common" / "IEA-15-240-RWT_InflowFile.dat").read_text()
    tree.write("nom_flex")
    assert (tree.base / "common" / "IEA-15-240-RWT_InflowFile.dat").read_text() == before and float(key(before, "HWindSpeed")) == 10.59
    assert (tree.runs / "common").resolve() == (tree.base / "common").resolve()  # the decks' ../common resolves to the surviving common/


def test_rigid_twin_differs_from_the_flexible_nominal_only_in_the_blade_table(tree):
    tree.write("nom_flex")
    tree.write("nom_rigid")
    for f in ("run.fst", "ElastoDyn.dat", "AeroDyn15.dat", "BeamDyn.dat", "InflowFile.dat"):
        assert tree.read("nom_flex", f) == tree.read("nom_rigid", f), f
    assert tree.read("nom_rigid", S.BLADE) == (tree.base / "rigid" / S.BLADE).read_text()
    assert tree.read("nom_flex", S.BLADE) == (tree.base / "flex" / S.BLADE).read_text()


def test_blade_node_outputs_are_theta_and_alpha_and_the_rotor_outputs_are_kept(tree):
    tree.write("nom_flex")
    ad = tree.read("nom_flex", "AeroDyn15.dat").splitlines()
    i = next(k for k, ln in enumerate(ad) if "BldNd_BlOutNd" in ln)
    block = ad[i + 2 : next(k for k in range(i + 2, len(ad)) if ad[k].startswith("END"))]
    assert block == ["Theta", "Alpha"]
    first = ad[next(k for k, ln in enumerate(ad) if "OutList" in ln) + 1]
    assert first == '"RtAeroFxh"'


# ---------------------------------------------------------------------------------------------------------------
# the bracket: one switch per case
# ---------------------------------------------------------------------------------------------------------------
SWITCH_VALUES = [  # (switch, file, key, expected value written)
    ("pitchm1", "ElastoDyn.dat", "BlPitch(2)", -1.0),
    ("pitchp1", "ElastoDyn.dat", "BlPitch(3)", 1.0),
    ("rho1200", "run.fst", "AirDens", 1.2),
    ("ua0", "AeroDyn15.dat", "UA_Mod", 0),
    ("skew0", "AeroDyn15.dat", "Skew_Mod", 0),
    ("bdord12", "BeamDyn.dat", "order_elem", 12),
    ("bdref4", "BeamDyn.dat", "refine", 4),
    ("hub3", "ElastoDyn.dat", "HubRad", 3.0),
    ("hub3", "ElastoDyn.dat", "TipRad", 120.0),
    ("dt020", "run.fst", "DT", 0.02),
    ("towerflex", "ElastoDyn.dat", "TwFADOF1", "True"),
    ("towerflex", "ElastoDyn.dat", "TwSSDOF1", "True"),
    ("toweraero", "AeroDyn15.dat", "TwrPotent", 1),
    ("toweraero", "AeroDyn15.dat", "TwrShadow", 1),
    ("toweraero", "AeroDyn15.dat", "TwrAero", "True"),
]


@pytest.mark.parametrize(("switch", "file", "k", "want"), SWITCH_VALUES)
def test_each_switch_writes_its_value(tree, switch, file, k, want):
    tree.write(f"{switch}_flex")
    got = key(tree.read(f"{switch}_flex", file), k)
    if isinstance(want, int):  # OpenFAST reads these as integers: "0", not "0.0"
        assert got == str(want)
    elif isinstance(want, float):
        assert float(got) == want
    else:
        assert got == want


@pytest.mark.parametrize("switch", sorted(S.SWITCHES))
def test_a_switch_changes_nothing_but_its_own_keys(tree, switch):
    """The deck of ``<switch>_flex`` differs from ``nom_flex`` only on the lines of the keys the switch names (blade-file switches: only the blade file)."""
    tree.write("nom_flex")
    tree.write(f"{switch}_flex")
    changed = set()
    for f in ("run.fst", "ElastoDyn.dat", "AeroDyn15.dat", "BeamDyn.dat", "InflowFile.dat", S.BLADE):
        a, b = tree.read("nom_flex", f).splitlines(), tree.read(f"{switch}_flex", f).splitlines()
        if f == S.BLADE:
            changed |= {f"{f}:*"} if a != b else set()
            continue
        assert len(a) == len(b)
        changed |= {f"{f}:{y.split()[1]}" for x, y in zip(a, b, strict=True) if x != y}
    assert changed == S.SWITCHES[switch]["touches"], (switch, changed)


def test_torsional_damping_scales_mu6_only_and_all_scales_all(tree):
    tree.write("tors10_flex")
    tree.write("mu10_flex")
    base = [float(v) for v in (tree.base / "flex" / S.BLADE).read_text().splitlines()[5].split()]
    tors = [float(v) for v in tree.read("tors10_flex", S.BLADE).splitlines()[5].split()]
    allm = [float(v) for v in tree.read("mu10_flex", S.BLADE).splitlines()[5].split()]
    assert tors[:5] == base[:5] and tors[5] == pytest.approx(10 * base[5], rel=1e-12)
    assert allm == pytest.approx([10 * v for v in base], rel=1e-12)
    assert tree.read("tors10_flex", S.BLADE).splitlines()[6:] == (tree.base / "flex" / S.BLADE).read_text().splitlines()[6:]  # stiffness rows untouched


def test_blade_table_switch_copies_the_table_bytes(tree):
    tree.write("table0r_flex")
    assert tree.read("table0r_flex", S.BLADE) == tree.tables["s0r"].read_text()


def test_case_table_pairs_every_aerodynamic_switch_and_runs_structural_ones_flexible_only():
    t = S.case_table()
    runs = {n for n, s in t.items() if s["kind"] == "run"}
    assert {"nom_flex", "nom_rigid"} <= runs and len(runs) == 25
    for sw, spec in S.SWITCHES.items():
        assert (f"{sw}_flex" in t) and ((f"{sw}_rigid" in t) == spec["paired"]), sw
    assert {sw for sw, s in S.SWITCHES.items() if not s["paired"]} == {"tors10", "mu10", "bdord12", "bdref4", "table0r"}
    assert {n for n, s in t.items() if s["kind"] == "check"} == {"chk_edge90", "chk_edge270", "chk_tilt", "chk_cone"}


def test_manifest_lists_the_changed_lines_against_the_base_deck_and_the_hashes(tree):
    rec = tree.write("ua0_flex")
    assert rec["structure"] == "flex" and rec["switch"] == "ua0" and set(rec["sha256"]) >= {"run.fst", "ElastoDyn.dat", "AeroDyn15.dat", "BeamDyn.dat", "InflowFile.dat", S.BLADE}
    ad = rec["diff_vs_base"]["AeroDyn15.dat"]
    assert [(ln, new.split()[0]) for ln, old, new in ad if "UA_Mod" in new] == [(next(i for i, r in enumerate(AD.splitlines(), 1) if "UA_Mod" in r), "0")]
    assert rec["diff_vs_base"]["ElastoDyn.dat"] and rec["diff_vs_base"]["run.fst"]  # the common nominal edits are listed too


# ---------------------------------------------------------------------------------------------------------------
# the parked frame checks (README section 3.0 proof of the frame)
# ---------------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize(
    ("name", "az", "tilt", "cone"),
    [("chk_edge90", 90.0, 0.0, 0.0), ("chk_edge270", 270.0, 0.0, 0.0), ("chk_tilt", 0.0, -6.0, 0.0), ("chk_cone", 0.0, 0.0, -4.0)],
)
def test_parked_check_decks(tree, name, az, tilt, cone):
    tree.write(name)
    fst, ed = tree.read(name, "run.fst"), tree.read(name, "ElastoDyn.dat")
    assert (int(key(fst, "CompAero")), int(key(fst, "CompInflow")), float(key(fst, "Gravity")), float(key(fst, "TMax"))) == (0, 0, 9.80665, 40.0)
    assert float(key(ed, "RotSpeed")) == 0.0 and float(key(ed, "Azimuth")) == az and float(key(ed, "ShftTilt")) == tilt
    assert [float(key(ed, f"PreCone({i})")) for i in (1, 2, 3)] == [cone] * 3 and [float(key(ed, f"BlPitch({i})")) for i in (1, 2, 3)] == [0.0] * 3


# ---------------------------------------------------------------------------------------------------------------
# reading: windows, whole rotations, units, rotation vector
# ---------------------------------------------------------------------------------------------------------------
def test_window_mean_is_exact_for_piecewise_linear_signals_off_the_grid():
    t = np.linspace(0.0, 10.0, 11)
    assert S.window_mean(t, 2.0 * t + 1.0, 2.5, 7.25) == pytest.approx(2.0 * (2.5 + 7.25) / 2 + 1.0, abs=1e-12)
    tt = np.arange(0.0, 80.0 + 1e-9, 0.01)
    assert S.window_mean(tt, np.sin(2 * math.pi * tt / S.T_REV), 80.0 - 4 * S.T_REV, 80.0) == pytest.approx(0.0, abs=2e-5)  # whole rotations: the 1P part drops out


def test_window_outside_the_record_is_an_error():
    t = np.linspace(0.0, 10.0, 11)
    with pytest.raises(ValueError):
        S.window_mean(t, t, -0.1, 5.0)
    with pytest.raises(ValueError):
        S.window_mean(t, t, 5.0, 10.1)


def test_rotation_windows_are_the_last_four_and_the_previous_four_whole_rotations():
    w = S.rotation_windows(80.0)
    assert w["last"] == pytest.approx((80.0 - 4 * S.T_REV, 80.0)) and w["prev"] == pytest.approx((80.0 - 8 * S.T_REV, 80.0 - 4 * S.T_REV))
    assert w["prev"][0] == pytest.approx(5.5814, abs=1e-4)
    assert S.rotation_windows(120.0)["prev"][0] == pytest.approx(120.0 - 8 * S.T_REV)
    with pytest.raises(ValueError):
        S.rotation_windows(74.0)  # 8 rotations need 74.419 s


def test_rotation_vector_z_from_wiener_milenkovic_parameters():
    assert S.rotation_z_deg(0.0, 0.0, 4.0 * math.tan(math.radians(-3.0) / 4)) == pytest.approx(-3.0, abs=1e-12)
    # a flap rotation about y (slope) with a small z part: the z component of the rotation VECTOR, not 4 atan(cz / 4)
    cx, cy, cz = 0.01, -0.35, 0.05
    nrm = math.sqrt(cx * cx + cy * cy + cz * cz)
    want = math.degrees(4 * math.atan(nrm / 4) * cz / nrm)
    assert S.rotation_z_deg(cx, cy, cz) == pytest.approx(want, abs=1e-12)
    assert S.rotation_z_deg(0.0, 0.0, 0.0) == 0.0


OUT_TEXT = (
    "\n".join(["Predictions were generated on x"] + ["header"] * 5)
    + "\nTime\tB1TipTDxr\tB1TipTDyr\tB1TipRDxr\tB1TipRDyr\tB1TipRDzr\tRtAeroFxh\tRtAeroPwr\tRtAeroCt\tRtAeroCp\tRtArea\tRtVAvgxh\tAB1N050Theta\n"
    + "(s)\t(m)\t(m)\t(-)\t(-)\t(-)\t(N)\t(W)\t(-)\t(-)\t(m^2)\t(m/s)\t(deg)\n"
)


def write_out(path: Path, rows: list[list[float]], text: str = OUT_TEXT) -> Path:
    path.write_text(text + "\n".join("\t".join(f"{v:.8E}" for v in r) for r in rows) + "\n")
    return path


def test_read_out_returns_columns_units_and_time(tmp_path):
    p = write_out(tmp_path / "run.out", [[0.0, 1, 2, 0, 0, 0, 5, 6, 7, 8, 9, 10, 11], [0.01, 1.5, 2.5, 0, 0, 0, 5.5, 6.5, 7.5, 8.5, 9.5, 10.5, 11.5]])
    t, ch, units = S.read_out(p, ["B1TipTDxr", "RtAeroFxh"])
    assert t.tolist() == [0.0, 0.01] and ch["B1TipTDxr"].tolist() == [1.0, 1.5] and ch["RtAeroFxh"].tolist() == [5.0, 5.5]
    assert units == {"B1TipTDxr": "(m)", "RtAeroFxh": "(N)"}
    with pytest.raises(KeyError):
        S.read_out(p, ["NoSuchChannel"])


def test_si_scale_is_checked_against_the_unit_string_not_assumed():
    assert S.si_scale("(N)", "force") == 1.0 and S.si_scale("(kN)", "force") == 1e3 and S.si_scale("(W)", "power") == 1.0 and S.si_scale("(kW)", "power") == 1e3
    with pytest.raises(ValueError):
        S.si_scale("(lbf)", "force")


def test_reading_a_run_gives_window_means_for_the_last_and_the_previous_four_rotations(tmp_path):
    t = np.arange(0.0, 80.0 + 1e-9, 0.5)
    ramp = 1.0 + 0.001 * t  # a slow drift: the previous window mean is lower than the last
    cols = [t, ramp * 10, -ramp, 0 * t, 0 * t, 4.0 * math.tan(math.radians(-2.0) / 4) + 0 * t, 2.0e6 + 0 * t, 1.5e7 + 0 * t, 0.8 + 0 * t, 0.5 + 0 * t, 4.5e4 + 0 * t, 8.95 + 0 * t, 1.0 + 0 * t]
    p = write_out(tmp_path / "run.out", np.column_stack(cols).tolist())
    r = S.read_case(p)
    w = S.rotation_windows(80.0)
    assert r["t_end"] == 80.0
    assert r["last"]["flap"] == pytest.approx(10 * (1 + 0.001 * np.mean(w["last"])), rel=1e-9)
    assert r["prev"]["flap"] < r["last"]["flap"] and r["last"]["edge"] == pytest.approx(-(1 + 0.001 * np.mean(w["last"])), rel=1e-9)
    assert r["last"]["torsion"] == pytest.approx(-2.0, abs=1e-6) and r["last"]["thrust_N"] == pytest.approx(2.0e6) and r["last"]["power_W"] == pytest.approx(1.5e7)
    assert r["last"]["ct"] == pytest.approx(0.8) and r["last"]["area"] == pytest.approx(4.5e4) and len(r["rotations"]["flap"]) == 8
    assert r["units"]["B1TipRDzr"] == "(-)"


# ---------------------------------------------------------------------------------------------------------------
# rows, normalisation candidates, deltas
# ---------------------------------------------------------------------------------------------------------------
def test_paper_values_are_the_explorers_table_and_the_paper_deltas_follow_from_them():
    assert S.PAPER == {"flap": 11.76, "edge": -1.02, "torsion": -2.83, "ct_rigid": 0.804, "cp_rigid": 0.488, "ct_flex": 0.732, "cp_flex": 0.479}
    assert S.paper_delta("ct") == pytest.approx(-8.9552, abs=1e-4)
    assert S.paper_delta("cp") == pytest.approx(-1.8443, abs=1e-4)
    assert S.PAPER_CONTEXT["ALM"]["flap"] == 11.92 and S.PAPER_CONTEXT["OLAF"]["ct_rigid"] == 0.836


def test_delta_is_the_dimensional_flexible_over_rigid_ratio_in_pp_of_rigid_and_negative_when_flexible_loses():
    flex = {"thrust_N": 1.8e6, "power_W": 11.0e6}
    rigid = {"thrust_N": 2.0e6, "power_W": 12.0e6}
    d = S.deltas(flex, rigid)
    assert d["d_ct"] == pytest.approx(-10.0) and d["d_cp"] == pytest.approx(100 * (11 / 12 - 1))


def test_normalisation_candidates_are_computed_from_dimensional_outputs():
    rec = {"thrust_N": 1.0e6, "power_W": 8.0e6, "ct": 0.7, "cp": 0.45, "area": 4.4e4, "vx": 8.9507}
    n = S.normalisations(rec, rho=1.225, u=9.0, tip_rad=120.97, tilt_deg=-6.0, rigid_area=4.5e4)
    assert n["N1_openfast"] == (0.7, 0.45)
    q = 0.5 * 1.225
    assert n["N2_R120_U"][0] == pytest.approx(1.0e6 / (q * math.pi * 120.0**2 * 81.0)) and n["N2_R120_U"][1] == pytest.approx(8.0e6 / (q * math.pi * 120.0**2 * 729.0))
    assert n["N3_Rtip_U"][0] == pytest.approx(1.0e6 / (q * math.pi * 120.97**2 * 81.0))
    assert n["N4_rigidarea_U"][0] == pytest.approx(1.0e6 / (q * 4.5e4 * 81.0))
    v = 9.0 * math.cos(math.radians(6.0))
    assert n["N5_rigidarea_Ucos"][0] == pytest.approx(1.0e6 / (q * 4.5e4 * v**2)) and n["N5_rigidarea_Ucos"][1] == pytest.approx(8.0e6 / (q * 4.5e4 * v**3))
    n2 = S.normalisations(rec, rho=1.2, u=9.0, tip_rad=120.0, tilt_deg=-6.0, rigid_area=4.5e4)  # a 1.2 run normalised by 1.225 (the density candidate)
    assert n2["N6_R120_U_rho1225"][0] == pytest.approx(1.0e6 / (0.5 * 1.225 * math.pi * 120.0**2 * 81.0)) and n2["N2_R120_U"][0] == pytest.approx(1.0e6 / (0.5 * 1.2 * math.pi * 120.0**2 * 81.0))


# ---------------------------------------------------------------------------------------------------------------
# the reproduction rule (draft README section 2A) and the gates (STEP_A_PRESET)
# ---------------------------------------------------------------------------------------------------------------
def test_tolerances_are_five_percent_of_the_paper_value_and_0p2_pp_for_the_deltas():
    assert S.tolerance("flap") == pytest.approx(0.588) and S.tolerance("edge") == pytest.approx(0.051) and S.tolerance("torsion") == pytest.approx(0.1415)
    assert S.tolerance("ct_rigid") == pytest.approx(0.0402) and S.tolerance("cp_rigid") == pytest.approx(0.0244) and S.tolerance("d_ct") == 0.2 and S.tolerance("d_cp") == 0.2


@pytest.mark.parametrize(("row", "ours", "want"), [("flap", 11.76 + 0.588, "REPRODUCED"), ("flap", 11.76 + 0.5881, "NOT REPRODUCED"), ("edge", -1.02 + 0.05, "REPRODUCED"),
                                                   ("torsion", -2.83 - 0.15, "NOT REPRODUCED"), ("d_ct", S.paper_delta("ct") + 0.2, "REPRODUCED"), ("d_cp", S.paper_delta("cp") - 0.2001, "NOT REPRODUCED")])
def test_reproduction_verdict_boundaries(row, ours, want):
    assert S.verdict(row, ours) == want


def test_floor_is_the_larger_of_the_nominal_gap_and_the_bracket_spread():
    assert S.floor("flap", nominal=12.0, bracket=[11.9, 12.4, 12.1]) == pytest.approx(max(abs(12.0 - 11.76), 12.4 - 11.9))
    assert S.floor("flap", nominal=12.0, bracket=[]) == pytest.approx(0.24)


def test_settled_gate_is_one_fifth_of_the_reproduction_tolerance():
    assert S.gate_tolerance("flap") == pytest.approx(0.1176) and S.gate_tolerance("edge") == pytest.approx(0.0102) and S.gate_tolerance("d_ct") == pytest.approx(0.04)
    ok = S.settled_gate("flap", last=11.80, prev=11.80 + 0.1176)
    assert ok["ok"] and ok["drift"] == pytest.approx(0.1176)
    assert not S.settled_gate("edge", last=-1.0, prev=-1.0 + 0.0103)["ok"]


def test_bracket_effect_is_switch_minus_nominal_and_the_largest_move_is_ranked_in_units_of_the_band():
    nominal = {"flap": 12.0, "edge": -1.0, "torsion": -2.9}
    cases = {"a": {"flap": 12.3, "edge": -1.0, "torsion": -2.9}, "b": {"flap": 12.0, "edge": -1.2, "torsion": -2.9}}
    eff = S.bracket_effects(nominal, cases)
    assert eff["a"]["flap"] == pytest.approx(0.3) and eff["b"]["edge"] == pytest.approx(-0.2) and eff["a"]["edge"] == 0.0
    assert S.largest_move(eff, "edge") == ("b", pytest.approx(-0.2 / 0.051))
    assert S.largest_move(eff, "flap")[0] == "a"


def test_dt_extrapolation_is_twice_the_fine_value_minus_the_coarse_one():
    assert S.dt_extrapolate(fine=10.0, coarse=10.4) == pytest.approx(9.6)


# ---------------------------------------------------------------------------------------------------------------
# frame proof: closed-form beams, the checks' predictions and their pass rule
# ---------------------------------------------------------------------------------------------------------------
def uniform_profile(n=801, L=100.0, mu=10.0, ei=1.0e6, twist=0.0, lean=0.0):
    z = np.linspace(0.0, L, n)
    return {"z": z, "mu": np.full(n, mu), "ei_x": np.full(n, ei), "ei_y": np.full(n, ei), "twist_deg": np.full(n, twist), "x": -lean * z / L, "y": np.zeros(n)}


def test_eb_uniform_cantilever_matches_q_L4_over_8EI_with_the_direction_of_the_load():
    p = uniform_profile()
    ux, uy = S.eb_tip_deflection(p, (0.0, -2.0, 0.0))  # acceleration 2 m/s^2 toward -y: load q = mu a = -20 N/m
    q, L, EI = -20.0, 100.0, 1.0e6
    assert uy[0] == pytest.approx(q * L**4 / (8 * EI), rel=2e-3) and abs(ux[0]) < 1e-9
    assert uy[0] < 0 and uy[0] == pytest.approx(uy[1])  # isotropic: the sign of the twist convention does not matter


def test_eb_uses_the_stiffness_of_the_deflection_direction_and_the_twist_couples_the_axes():
    p = uniform_profile()
    p["ei_x"] = np.full_like(p["z"], 0.5e6)  # soft in x (flap), stiff in y
    ux, uy = S.eb_tip_deflection(p, (3.0, 0.0, 0.0))
    assert ux[0] == pytest.approx(30.0 * 100.0**4 / (8 * 0.5e6), rel=2e-3) and abs(uy[0]) < 1e-9
    p["twist_deg"] = np.full_like(p["z"], 20.0)  # principal axes rotated: a pure-x load now moves y as well, with the sign set by the twist sign convention
    ux2, uy2 = S.eb_tip_deflection(p, (3.0, 0.0, 0.0))
    assert abs(uy2[0]) > 1e-3 and uy2[0] == pytest.approx(-uy2[1]) and ux2[0] == pytest.approx(ux2[1])


def test_eb_axial_load_on_a_leaning_blade_bends_it_further_the_way_it_leans():
    """a_z mu c L^3 / (8 EI) for x(s) = -c s / L (c m upwind at the tip) under axial acceleration a_z (closed form, README: gravity on a pre-bent blade)."""
    c, L, mu, EI, az = 4.0, 100.0, 10.0, 1.0e6, -9.80665
    p = uniform_profile(lean=c, L=L, mu=mu, ei=EI)
    ux, uy = S.eb_tip_deflection(p, (0.0, 0.0, az))
    assert ux[0] == pytest.approx(az * mu * c * L**3 / (8 * EI), rel=3e-3) and ux[0] < 0 and abs(uy[0]) < 1e-9


@pytest.mark.parametrize(
    ("name", "acc"),
    [("chk_edge90", (0.0, -9.80665, 0.0)), ("chk_edge270", (0.0, 9.80665, 0.0)),
     ("chk_tilt", (9.80665 * math.sin(math.radians(6.0)), 0.0, -9.80665 * math.cos(math.radians(6.0)))),
     ("chk_cone", (-9.80665 * math.sin(math.radians(4.0)), 0.0, -9.80665 * math.cos(math.radians(4.0))))],
)
def test_parked_check_acceleration_in_the_blade_root_frame(name, acc):
    assert S.check_acceleration(name) == pytest.approx(acc, abs=1e-12)


def test_frame_check_passes_on_the_predicted_sign_and_magnitude_and_fails_on_a_flipped_axis():
    est = ((-0.0, -1.20), (-0.0, -1.30))  # (ux, uy) for the + and - twist conventions
    assert S.frame_check("chk_edge90", measured=(0.05, -1.25), estimates=est)["ok"]
    bad = S.frame_check("chk_edge90", measured=(0.0, 1.25), estimates=est)
    assert not bad["ok"] and "sign" in bad["why"]
    assert not S.frame_check("chk_edge90", measured=(0.0, -2.0), estimates=est)["ok"]  # 60 % too large
    assert not S.frame_check("chk_edge90", measured=(-1.0, -1.25), estimates=est)["ok"]  # the minor component is not minor
    assert S.frame_check("chk_tilt", measured=(0.45, 0.01), estimates=((0.5, 0.0), (0.52, 0.0)))["ok"]
    assert not S.frame_check("chk_cone", measured=(0.3, 0.0), estimates=((-0.3, 0.0), (-0.3, 0.0)))["ok"]  # cone sign flipped


def test_twist_check_compares_the_beamdyn_tip_rotation_with_minus_the_aerodyn_elastic_twist():
    assert S.twist_check(rdz_deg=-2.8, theta_deg=-1.24 + 2.85, bl_twist_deg=-1.24)["ok"]  # elastic = +2.85 (feather direction) <-> BD rotation -2.8: nose-down
    assert not S.twist_check(rdz_deg=2.8, theta_deg=-1.24 + 2.85, bl_twist_deg=-1.24)["ok"]
    assert not S.twist_check(rdz_deg=-1.0, theta_deg=-1.24 + 2.85, bl_twist_deg=-1.24)["ok"]


def test_rigid_residual_gate_is_a_tenth_of_a_metre():
    assert S.rigid_residual_gate(0.012)["ok"] and not S.rigid_residual_gate(0.101)["ok"]


def test_flap_sign_proof_in_the_nominal_run_needs_flap_and_thrust_of_one_sign():
    assert S.flap_thrust_check(flap=11.0, thrust_N=1.5e6)["ok"] and not S.flap_thrust_check(flap=-11.0, thrust_N=1.5e6)["ok"]


def test_decks_command_writes_every_case_and_a_manifest_with_the_hash_of_each_file(tree, tmp_path):
    out = tmp_path / "step_a"
    S.cmd_decks_for(base=tree.base, runs=tree.runs, tables=tree.tables, out=out)
    man = json.loads((out / "decks_manifest.json").read_text())
    assert len(man) == 29 and (tree.runs / "ua0_rigid" / "run.fst").exists() and (tree.runs / "chk_cone" / "run.fst").exists()
    assert man["nom_flex"]["sha256"]["run.fst"] == S.sha256_file(tree.runs / "nom_flex" / "run.fst")


# ---------------------------------------------------------------------------------------------------------------
# profile parsing, the window reader and the report assembly (synthetic inputs)
# ---------------------------------------------------------------------------------------------------------------
def station(eta: float, mu: float, ei_y_defl: float, ei_x_defl: float) -> str:
    k = np.zeros((6, 6))
    k[3, 3], k[4, 4], k[5, 5] = ei_y_defl, ei_x_defl, 1.0e6
    m = np.zeros((6, 6))
    m[0, 0] = mu
    row = lambda r: "\t " + " \t ".join(f"{v:.8e}" for v in r)  # noqa: E731
    return f"\t {eta:.6f} \n" + "\n".join(row(r) for r in k) + "\n\n" + "\n".join(row(r) for r in m) + "\n\n"


def test_blade_profile_reads_mass_the_two_stiffnesses_twist_and_prebend():
    bd = "header\n kp_xr kp_yr kp_zr initial_twist\n (m) (m) (m) (deg)\n 0.0 0.0 0.0 10.0\n -2.0 0.0 50.0 5.0\n -4.0 0.0 100.0 0.0\n--- MESH\n"
    blade = blade_text() + station(0.0, 100.0, 4.0e6, 2.0e6) + station(1.0, 50.0, 2.0e6, 1.0e6)
    p = S.blade_profile(bd, blade, n=11)
    assert p["z"][-1] == 100.0 and p["mu"][0] == 100.0 and p["mu"][-1] == 50.0 and p["mu"][5] == pytest.approx(75.0)
    assert p["ei_y"][0] == 4.0e6 and p["ei_x"][0] == 2.0e6  # deflection in x uses K[4,4], in y uses K[3,3]
    assert p["twist_deg"][5] == pytest.approx(5.0) and p["x"][5] == pytest.approx(-2.0) and p["x"][-1] == pytest.approx(-4.0)


def test_read_window_is_the_time_average_of_the_named_channels(tmp_path):
    t = np.arange(0.0, 40.0 + 1e-9, 0.5)
    cols = [t, 2.0 * t, -t] + [0 * t] * 10
    p = write_out(tmp_path / "run.out", np.column_stack(cols).tolist())
    v = S.read_window(p, ["B1TipTDxr", "B1TipTDyr"], 20.0, 40.0)
    assert v == {"B1TipTDxr": pytest.approx(60.0), "B1TipTDyr": pytest.approx(-30.0)}


def test_ad_blade_twist_reads_the_bl_twist_column(tmp_path):
    p = tmp_path / "ad_blade.dat"
    p.write_text("\n".join(["h"] * 6 + [f"{i:.1f} 0 0 0 {1.0 - 0.1 * i:.3f} 5 1 0 0" for i in range(50)]) + "\n")
    assert S.ad_blade_twist(p) == pytest.approx(1.0 - 0.1 * 49) and S.ad_blade_twist(p, node=1) == 1.0


def run_rec(flap, edge, tors, thrust, power, ct, cp, area=4.5e4, drift=0.0, theta50=None, complete=True):
    last = {"flap": flap, "edge": edge, "torsion": tors, "thrust_N": thrust, "power_W": power, "ct": ct, "cp": cp, "area": area, "vx": 8.95}
    if theta50 is not None:
        last["theta50"] = theta50
    prev = {**last, "flap": flap - drift}
    return {"kind": "run", "t_end": S.TMAX, "terminated_normally": complete, "last": last, "prev": prev}


@pytest.fixture()
def synthetic_means(monkeypatch, tmp_path):
    pred = {n: [[v[0], v[0]], [v[1], v[1]]] for n, v in {"chk_edge90": (0.0, -1.2), "chk_edge270": (0.0, 1.2), "chk_tilt": (0.5, 0.0), "chk_cone": (-0.3, 0.0)}.items()}
    monkeypatch.setattr(S, "predict_cached", lambda: pred)
    blade = tmp_path / "ad_blade.dat"
    blade.write_text("\n".join(["h"] * 6 + [f"{i:.1f} 0 0 0 {-1.24 if i == 49 else 0.0} 5 1 0 0" for i in range(50)]) + "\n")
    monkeypatch.setattr(S, "AD_BLADE", blade)
    m = {
        "nom_flex": run_rec(11.9, -1.0, -2.9, 1.82e6, 11.9e6, 0.73, 0.49, theta50=-1.24 + 2.9),
        "nom_rigid": run_rec(0.012, -0.001, -0.003, 2.0e6, 12.2e6, 0.80, 0.50),
        "ua0_flex": run_rec(12.5, -1.05, -2.8, 1.80e6, 11.7e6, 0.72, 0.48),
        "ua0_rigid": run_rec(0.012, -0.001, -0.003, 2.0e6, 12.0e6, 0.80, 0.50),
        "tors10_flex": run_rec(11.95, -1.0, -2.85, 1.82e6, 11.9e6, 0.73, 0.49),
        "chk_edge90": {"kind": "check", "ux": 0.02, "uy": -1.25, "terminated_normally": True},
        "chk_edge270": {"kind": "check", "ux": -0.02, "uy": 1.25, "terminated_normally": True},
        "chk_tilt": {"kind": "check", "ux": 0.48, "uy": 0.0, "terminated_normally": True},
        "chk_cone": {"kind": "check", "ux": -0.31, "uy": 0.0, "terminated_normally": True},
    }
    return m


def test_report_applies_the_draft_rule_the_gates_and_ranks_the_bracket(synthetic_means):
    rep = S.build_report(synthetic_means)
    v = rep["verdict"]
    assert rep["gates"]["G4_frame_proven"] and rep["gates"]["G3_rigid_residual"]["ok"]
    assert v["flap"]["final"] == "REPRODUCED" and v["edge"]["final"] == "REPRODUCED" and v["torsion"]["final"] == "REPRODUCED"
    assert v["d_ct"]["ours"] == pytest.approx(100 * (1.82 / 2.0 - 1)) and v["d_cp"]["final"] == "NOT REPRODUCED"  # -3.0 pp (ours) against -1.84 pp (paper): gap -1.16 pp > 0.2 pp
    assert v["flap"]["floor"] == pytest.approx(max(abs(11.9 - 11.76), 12.5 - 11.95))  # bracket = ua0 and tors10 only
    assert rep["bracket"]["effects"]["ua0"]["flap"] == pytest.approx(0.6) and rep["bracket"]["effects"]["tors10"]["flap"] == pytest.approx(0.05)
    assert v["flap"]["largest_move"][0] == "ua0"
    assert "ct_rigid" not in rep["bracket"]["effects"]["tors10"]  # a structural-only switch has no rigid twin of its own


def test_report_pairs_a_structural_only_switch_with_the_nominal_rigid_twin(synthetic_means):
    rep = S.build_report(synthetic_means)
    # tors10_flex 11.95 / nominal rigid thrust 2.0e6 -> same thrust as nominal flex, so the same delta as the nominal
    assert rep["bracket"]["values"]["tors10"]["d_ct"] == pytest.approx(rep["base"]["d_ct"])
    # an aerodynamic switch is paired with ITS rigid twin: ua0 power ratio 11.7 / 12.0
    assert rep["bracket"]["values"]["ua0"]["d_cp"] == pytest.approx(100 * (11.7 / 12.0 - 1))


def test_a_row_is_withheld_when_the_frame_is_not_proven_or_the_run_has_not_settled(synthetic_means):
    m = {k: dict(v) for k, v in synthetic_means.items()}
    m["chk_cone"] = {"kind": "check", "ux": +0.31, "uy": 0.0, "terminated_normally": True}  # cone sign flipped
    rep = S.build_report(m)
    assert not rep["gates"]["G4_frame_proven"]
    for r in ("flap", "edge", "torsion"):
        assert rep["verdict"][r]["final"] == "WITHHELD" and "G4" in rep["verdict"][r]["withheld_by"]
    assert rep["verdict"]["d_ct"]["final"] != "WITHHELD"  # the deltas do not depend on the frame
    m2 = dict(synthetic_means)
    m2["nom_flex"] = run_rec(11.9, -1.0, -2.9, 1.82e6, 11.9e6, 0.73, 0.49, drift=0.2, theta50=-1.24 + 2.9)  # flap drifts 0.2 m > 0.1176 m
    rep2 = S.build_report(m2)
    assert not rep2["gates"]["G2_settled_nominal"]["flap"]["ok"] and rep2["verdict"]["flap"]["final"] == "WITHHELD" and "G2" in rep2["verdict"]["flap"]["withheld_by"]
    m3 = dict(synthetic_means)
    m3["nom_rigid"] = run_rec(0.012, -0.001, -0.003, 2.0e6, 12.2e6, 0.80, 0.50, complete=False)
    assert S.build_report(m3)["verdict"]["d_ct"]["final"] == "WITHHELD"


def test_normalisation_is_pinned_only_when_exactly_one_candidate_reproduces_all_four_values(synthetic_means):
    rep = S.build_report(synthetic_means)
    assert set(rep["norm"]["nom"]["rigid"]) >= {"N1_openfast", "N2_R120_U", "N5_rigidarea_Ucos"}
    n_ok = [k for k, v in rep["norm_within"].items() if v["all_four_within_5pct"]]
    assert rep["normalisation_pinned"] == (n_ok[0] if len(n_ok) == 1 else None)


def test_an_unsettled_bracket_case_is_reported_but_left_out_of_the_floor_and_the_ranking(synthetic_means):
    m = dict(synthetic_means)
    m["ua0_flex"] = run_rec(12.5, -1.05, -2.8, 1.80e6, 11.7e6, 0.72, 0.48, drift=0.5)  # flap drifts 0.5 m: its own gate fails on the flap row
    rep = S.build_report(m)
    v = rep["verdict"]["flap"]
    assert v["bracket_excluded_unsettled"] == ["ua0"] and not rep["gates"]["G2_settled_ua0"]["flap"]["ok"]
    assert rep["bracket"]["effects"]["ua0"]["flap"] == pytest.approx(0.6)  # still reported in the bracket table
    assert v["floor"] == pytest.approx(max(abs(11.9 - 11.76), 0.0)) and v["largest_move"][0] == "tors10"  # only tors10 is left
    assert rep["verdict"]["edge"]["bracket_excluded_unsettled"] == []


def test_post_freeze_diagnostic_delta_under_each_normalisation(synthetic_means):
    """Diagnostic added after the nominal data were read (not a pre-set rule, no verdict uses it): flexible over rigid CT / CP under each candidate. Fixed-area candidates equal the dimensional
    delta; N1 (OpenFAST's own channels, area of the deflected blade) is the ratio of the channels."""
    rep = S.build_report(synthetic_means)
    d = rep["diagnostic_delta_by_normalisation"]
    assert d["N1_openfast"]["d_ct"] == pytest.approx(100 * (0.73 / 0.80 - 1)) and d["N1_openfast"]["d_cp"] == pytest.approx(100 * (0.49 / 0.50 - 1))
    for k in ("N2_R120_U", "N3_Rtip_U", "N4_rigidarea_U", "N5_rigidarea_Ucos", "N6_R120_U_rho1225"):
        assert d[k]["d_ct"] == pytest.approx(rep["base"]["d_ct"]) and d[k]["d_cp"] == pytest.approx(rep["base"]["d_cp"])
    assert rep["verdict"]["d_ct"]["rule"] == S.verdict("d_ct", rep["base"]["d_ct"])  # the verdict still uses the dimensional definition
