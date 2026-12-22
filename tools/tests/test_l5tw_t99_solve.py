"""L5 T99 (logs/l5_twoway/t99/README.md section 4): the verification cases V1-V4 the installed solver must reproduce BEFORE the blade, with the PRE-SET tolerances (not changed after seeing a result).

Needs dolfinx and b3_secfem: ``$SCRATCH/envs/t99_secfem/bin/python -I -m pytest tools/tests/test_l5tw_t99_solve.py`` (the project environment has neither: the module is skipped there).  Written BEFORE
``tools/l5tw_t99_verify.py`` / ``tools/l5tw_t99_solve.py`` could run a case (RED first).  The level of the mesh is the finest verification level, ``m3``; the cases print their numbers.
"""

import sys
from pathlib import Path

import pytest

pytest.importorskip("dolfinx")
pytest.importorskip("b3_secfem")

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))
import l5tw_t99_verify as VF  # noqa: E402

LEVEL = "m3"


def check(rows: dict, tols: dict):
    """``rows[q] = (value, reference, error)`` with the error in the unit of the tolerance (relative, or absolute / extent for centres)."""
    bad = {q: (rows[q], tols[q]) for q in tols if not abs(rows[q][2]) <= tols[q]}
    assert not bad, f"outside the pre-set tolerance: {bad}"


def test_v1_isotropic_rectangle(tmp_path):
    rows = VF.run_v1(LEVEL, tmp_path)
    check(rows, {"EA": 2e-3, "EI_edge": 5e-3, "EI_flap": 5e-3, "GJ": 1e-2, "ec_c": 2e-3, "ec_h": 2e-3, "c_sc": 2e-3, "h_sc": 2e-3})
    print("informational (pre-set 3 %):", {k: round(rows[k][2], 4) for k in ("K11_over_cowper", "K22_over_cowper")})


def test_v2_thin_tube(tmp_path):
    rows = VF.run_v2(LEVEL, tmp_path)
    check(rows, {"EA": 2e-3, "EI_edge": 5e-3, "EI_flap": 5e-3, "GJ": 1e-2, "c_sc": 2e-3, "h_sc": 2e-3})
    print("informational (pre-set 3 %):", {k: round(rows[k][2], 4) for k in ("K11_over_cowper",)})


@pytest.mark.parametrize("rot", [0.0, 90.0])
def test_v3_unequal_wall_box_in_both_orientations(tmp_path, rot):
    rows = VF.run_v3(LEVEL, tmp_path, rot_deg=rot)
    check(rows, {"c_sc": 5e-3, "h_sc": 5e-3, "EA": 5e-3, "EI_edge": 1e-2, "EI_flap": 1e-2})


def test_v4_two_cell_composite_box_against_the_thin_wall_tool(tmp_path):
    rows = VF.run_v4(LEVEL, tmp_path)
    check(rows, {"c_sc": 5e-3, "h_sc": 5e-3, "EA": 1e-2, "EI_edge": 1.5e-2, "EI_flap": 1.5e-2, "GJ": 3e-2})
