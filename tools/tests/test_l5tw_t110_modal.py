"""L5 T110 (pre-set ``logs/l5_twoway/t110/README.md`` sections 2 and 6): pure functions of ``tools/l5tw_t110_modal.py``.

The mode lists are the stored deck modes of ``logs/check/of_bd/bp20_{0,7.56}/modes.json`` and the T6 SONATA ``adh`` modes quoted in README section 3 (literals); the case
builder reads only the tracked templates under ``tests/IEA15MW/of_bd_modal`` and writes under ``tmp_path``.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t110_modal as MM  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
X = "BD_1 finite element node 21 (number of elements = 1; element order = 20) translational displacement in X, m"
Y = "BD_1 finite element node 21 (number of elements = 1; element order = 20) translational displacement in Y, m"
RZ = "BD_1 finite element node 20 (number of elements = 1; element order = 20) rotational displacement in Z, rad"
# deck parked, the 8 stored modes: 1F 1E 2F 2E 3F 1T 3E 4F
DECK_PARKED = [(0.5071, X), (0.6934, Y), (1.4809, X), (2.1366, Y), (2.9355, X), (4.0937, RZ), (4.3798, Y), (4.8448, X)]
DECK_ROT = [(0.5320, X), (0.7118, Y), (1.5081, X), (2.1668, Y), (2.9604, X), (4.0676, RZ), (4.4059, Y), (4.8667, X)]
ZHOU = {"1F": 0.523, "1E": 0.665, "2F": 1.475, "2E": 2.124, "1T": 4.072}


def test_zhou_table_3_present_column_is_the_paper_p8():
    assert MM.ZHOU_TABLE3 == ZHOU


def test_modes_are_identified_by_the_dominant_state():
    got = MM.identify(DECK_PARKED)
    assert got == pytest.approx({"1F": 0.5071, "1E": 0.6934, "2F": 1.4809, "2E": 2.1366, "1T": 4.0937})
    assert MM.identify(DECK_ROT)["1T"] == 4.0676


def test_torsion_is_the_first_rotation_dominated_mode_not_the_sixth():
    # a table whose torsion lies below a 3rd flap mode: the first rotation-dominated mode is still 1T, the flap modes keep their own order
    modes = [(0.50, X), (0.68, Y), (1.49, X), (2.09, Y), (2.80, RZ), (2.95, X), (4.2, Y)]
    got = MM.identify(modes)
    assert got["1T"] == 2.80 and got["2E"] == 2.09 and got["2F"] == 1.49


def test_identify_refuses_a_list_without_the_five_modes():
    with pytest.raises(ValueError, match="1T"):
        MM.identify([(0.5, X), (0.68, Y), (1.49, X), (2.09, Y)])


def test_zhou_over_table_minus_one_in_percent_and_the_within_one_percent_count():
    e = MM.rel_to_zhou(MM.identify(DECK_PARKED))
    assert e["1F"] == pytest.approx(3.14, abs=0.01) and e["1E"] == pytest.approx(-4.10, abs=0.01) and e["1T"] == pytest.approx(-0.53, abs=0.01)
    assert MM.n_within(e) == 3  # 2F, 2E, 1T
    assert MM.n_within(MM.rel_to_zhou(MM.identify(DECK_ROT))) == 1  # 1T only
    assert MM.within(1.0) and MM.within(-1.0) and not MM.within(1.0001)  # <= 1 %


def test_identity_statement_tie_at_three_is_not_established():
    counts = {("deck", "parked"): 3, ("deck", "rot"): 1, ("s2", "parked"): 1, ("s2", "rot"): 3, ("s0", "parked"): 1, ("s0", "rot"): 1}
    s = MM.identity_statement(counts)
    assert s["status"] == "NOT ESTABLISHED" and s["tie"] and s["best"] == 3
    assert s["refuted"] == ["s0"]  # a table whose best over both states is <= 1


def test_identity_statement_supported_needs_four_and_a_gap_of_two_to_every_other_table_in_that_state():
    counts = {("deck", "parked"): 4, ("deck", "rot"): 1, ("s2", "parked"): 2, ("s2", "rot"): 3}
    s = MM.identity_statement(counts)
    assert s["status"] == "SUPPORTED" and s["table"] == "deck" and s["state"] == "parked" and not s["tie"]
    # another table within one mode in the same state spoils it
    counts[("s2", "parked")] = 3
    assert MM.identity_statement(counts)["status"] == "NOT ESTABLISHED"
    # a competitor in the OTHER state does not (README section 6 reads "in that state")
    counts[("s2", "parked")] = 2
    counts[("s2", "rot")] = 3
    assert MM.identity_statement(counts)["status"] == "SUPPORTED"


def test_torsion_stiffness_bound_is_twice_the_frequency_error_times_the_twist():
    # twist ~ 1 / GJ ~ 1 / f^2: a Zhou / table frequency ratio r changes GJ by r^2 and the twist by 1 / r^2
    assert MM.twist_bound_deg(rel_pct=1.3, twist_deg=3.4) == pytest.approx(3.4 * (1 - 1 / 1.013**2), abs=1e-9)
    assert MM.twist_bound_deg(rel_pct=-1.3, twist_deg=3.4) == pytest.approx(3.4 * (1 / 0.987**2 - 1), abs=1e-9)


# ---------------------------------------------------------------------------------------------------------------
# the cases: templates of the recorded bp20 campaign, paths re-pointed, the table swapped
# ---------------------------------------------------------------------------------------------------------------
def test_case_ids_are_four_tables_in_two_states():
    # the id ends in the rotor speed ("_0" parked, "_7.56" rotating): of_bd_blade_modal.post expects one linearisation file for a name ending in "_0", twelve otherwise
    assert MM.case_ids() == ["deck_0", "deck_7.56", "s2_0", "s2_7.56", "s0_0", "s0_7.56", "s0r_0", "s0r_7.56"]
    assert MM.state_of("deck_0") == "parked" and MM.state_of("s0r_7.56") == "rot" and MM.table_of("s0r_7.56") == "s0r"


def test_modal_blade_text_of_the_official_deck_is_the_recorded_bd_blade():
    deck = REPO / "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat"
    assert MM.modal_blade_text(deck) == (REPO / "tests/IEA15MW/of_bd_modal/bd_blade.dat").read_text()


V5_TABLE = """ ------- BEAMDYN V1.00.* INDIVIDUAL BLADE INPUT FILE --------------------------
IEA 15 MW Offshore Reference Turbine
 ---------------------- BLADE PARAMETERS --------------------------------------
26   station_total    - Number of blade input stations (-)
 1   damp_type        - Damping type: 0: no damping; 1: damped
  ---------------------- DAMPING COEFFICIENT------------------------------------
   mu1        mu2        mu3        mu4        mu5        mu6
   (-)        (-)        (-)        (-)        (-)        (-)
\t 0.00299005 0.00218775 0.00084171 0.00218775 0.00299005 0.00084171
------ Modal Damping [used only if damp_type=2] --------------------------------
1                        n_modes    - Number of modal damping coefficients (-)
0.0
 ---------------------- DISTRIBUTED PROPERTIES---------------------------------
\t 0.000000
"""


def test_a_v5_table_that_already_has_the_modal_damping_block_only_gets_damp_type_zero(tmp_path):
    """The SONATA tables of the L5 decks carry the block as 'Modal Damping' (mixed case): a second block is a BeamDyn read error (job 11797048, T110 addendum 1)."""
    table = tmp_path / "t.dat"
    table.write_text(V5_TABLE)
    out = MM.modal_blade_text(table)
    assert sum(1 for ln in out.splitlines() if re.match(r"^-+\s*modal damping", ln.strip(), flags=re.I)) == 1  # one block, not two
    assert out == V5_TABLE.replace(" 1   damp_type", "0   damp_type")  # damp_type 0 and nothing else


@pytest.mark.parametrize("rpm", ["0", "7.56"])
def test_build_case_repoints_the_recorded_template_and_swaps_the_blade(tmp_path, rpm):
    table = tmp_path / "table.dat"
    table.write_text((REPO / "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat").read_text())
    case = MM.build_case(tmp_path / "run", f"s2_{rpm}", table)
    fst, bd, ed = (case / "case.fst").read_text(), (case / "bd.dat").read_text(), (case / "ed.dat").read_text()
    assert f'"{case / "ed.dat"}"' in fst and f'"{case / "bd.dat"}"' in fst
    assert f'"{case / "bd_blade.dat"}"' in bd
    assert (case / "bd_blade.dat").read_text() == MM.modal_blade_text(table)
    rot = next(ln for ln in ed.splitlines() if ln.split()[1:2] == ["RotSpeed"]).split()[0]
    assert float(rot) == float(rpm)
    assert "of_bd_modal/bp20" not in fst + bd  # no path into the recorded template directories is left for the run to write beside
    assert str(REPO / "tests/IEA15MW/of_bd_modal/tower.dat") in ed  # the shared tower and blade files of the harness stay


def test_build_case_refuses_an_unknown_id(tmp_path):
    with pytest.raises(KeyError):
        MM.build_case(tmp_path, "s9_0", tmp_path / "x.dat")
