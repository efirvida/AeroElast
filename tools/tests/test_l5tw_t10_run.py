"""L5 two-way T10: the pure helpers of ``tools/l5tw_t10_run.py`` (no aeroelast import at module level)."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t10_run as T  # noqa: E402

STA = """
SUMMARY OF JOB INFORMATION
  STEP      INC     ATT  ITRS     TOT TIME     STEP TIME      INC TIME
     1          1     1U    4  0.000000E+00  0.000000E+00  0.250000E+00
     1          1     2U    4  0.000000E+00  0.000000E+00  0.625000E-01
     1          1     3     3  0.156250E-01  0.156250E-01  0.156250E-01
     1          2     1U    5  0.156250E-01  0.156250E-01  0.156250E-01
     1          2     2     2  0.195312E-01  0.195312E-01  0.390625E-02
"""


def test_sta_summary_reads_cutback_attempts():
    s = T.sta_rows_summary(STA)
    assert s["rows"] == 5 and s["steps"] == [1] and s["max_attempt"] == 3
    assert s["total_iterations"] == 4 + 4 + 3 + 5 + 2 and s["cutbacks"] == 3 and s["last"] == [1, 2, 2, 2]


def test_sta_summary_empty():
    assert T.sta_rows_summary("")["last"] is None


def test_case_list_groups_and_only():
    names = [c[0] for c in T.case_list(["study", "main"], [0.01, 1.0], set())]
    assert "s4_ps_parked_lin_full" in names and "s8r_ps_rot_nl_a" in names and len(names) == len(set(names)) == 12  # 6 study + 8 main, the two parked linear s8r_ps cases are shared
    only = T.case_list(["main"], [0.5, 1.0], {"s8r_ps_rot_nl_full"})
    assert [c[0] for c in only] == ["s8r_ps_rot_nl_full"] and only[0][5] == [0.5, 1.0]
    # a linear case is one factor, a nonlinear one the whole list
    lin = [c for c in T.case_list(["main"], [0.1, 1.0], set()) if c[3] == "lin"]
    assert all(c[5] == [1.0] for c in lin)
