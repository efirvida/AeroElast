"""T11c report tables: the pure formatting of the paired comparisons."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t11c_report as R  # noqa: E402


def _strip(ew, eu):
    return {"meshes": {"16": [{"alpha": 1.0, "phi": 0.4614, "ew": ew, "eu": eu}, {"alpha": 2.0, "phi": 0.7817, "ew": 2 * ew, "eu": 2 * eu}]}}


def test_strip_table_has_one_row_per_load_and_both_codes():
    t = R.strip_table(_strip(0.1, -0.2), _strip(-0.05, 0.1)).splitlines()
    assert len(t) == 4 and "ours 16 w / u" in t[0] and "ccx 16 w / u" in t[0]
    assert "+0.10 / -0.20" in t[2] and "-0.05 / +0.10" in t[2] and t[3].startswith("| 2 |")


def test_paired_table_percent_difference_and_unmatched_loads_are_skipped():
    ours = {"meshes": {"40x4": [{"P": 0.8, "A": [0, 0, 17.0], "B": [0, 0, 13.0]}, {"P": 0.4, "A": [0, 0, 1.0], "B": [0, 0, 1.0]}]}}
    ccx = {"meshes": {"40x4": [{"P": 0.8, "A": [0, 0, 20.0], "B": [0, 0, 13.0]}], "80x8": []}}
    t = R.paired_table(ours, ccx, "P").splitlines()
    assert len(t) == 3  # header, separator, the one matched load
    assert "-15.00" in t[2] and "+0.00" in t[2]


def test_tube_table_separates_the_linear_gap_from_the_nonlinear_part():
    row = lambda a, w: {"alpha": a, "phi": 0.1, "w": w}  # noqa: E731
    ours = {"meshes": {"24x80": [row(0.05, 0.98), row(1.0, 0.98 * 3.0)]}}
    ccx = {"meshes": {"24x80": [row(0.05, 1.0), row(1.0, 3.0)]}}
    t = R.tube_table(ours, ccx).splitlines()
    assert len(t) == 4
    assert "-2.00" in t[2] and "+0.00" in t[2]  # constant ratio: all of the gap is linear
    assert "-2.00" in t[3] and "+0.00" in t[3]
    ours["meshes"]["24x80"][1] = row(1.0, 0.98 * 3.0 * 1.01)
    assert "+1.00" in R.tube_table(ours, ccx).splitlines()[3]
