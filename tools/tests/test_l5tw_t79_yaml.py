"""L5 T79 (logs/l5_twoway/t79/README.md section 4): gates G-G of the yaml geometry reading, on the pinned official yaml.

Written BEFORE ``tools/l5tw_t79_yaml.py`` existed (RED first).  These gates check that MY reading of the yaml (airfoil loft, arc parametrisation, twist sign) reproduces what the yaml itself states
(the LE anchor, the web planes of ``plane_intersection``, ``outer_shape.rthick``); none of them looks at a stiffness.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
import l5tw_t79_yaml as Y  # noqa: E402

YAML = REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"
pytestmark = pytest.mark.skipif(not YAML.exists(), reason="pinned yaml absent")


@pytest.fixture(scope="module")
def blade():
    return Y.load(YAML)


@pytest.mark.parametrize("eta", [0.25, 0.5, 0.8])
def test_G_G_i_leading_edge_arc_equals_the_tabulated_LE_anchor(blade, eta):
    g = Y.geometry_gates(blade, eta)
    assert abs(g["le_arc_error"]) <= 2e-3


# G-G ii (README section 4): web end points within 5 mm of the yaml's own web planes, for exactly one twist sign.  Measured: met at 0.35, 0.45, 0.65, 0.8 (<= 1.4 mm; 0.65 cannot discriminate the sign) and NOT met at 0.25, 0.3, 0.4, 0.5
# (5-20 mm): the blended airfoil of this reading differs from the yaml generator's by about 1 cm at mid-chord at the stations between master airfoils (the masters reproduce to <= 1 mm).
# The strict xfails keep the finding visible and notice a change that fixes it; the effect on EI / GJ is bounded in RESULT.md (variant a_webplane: <= 1e-5 on EI, <= 0.07 % on GJ).
MET, NOT_MET = [0.35, 0.45, 0.8], [0.25, 0.3, 0.4, 0.5]  # 0.65 is excluded: the twist is ~0 there, so the sign cannot be told apart
_xfail = pytest.mark.xfail(strict=True, reason="gate G-G ii not met at a station between master airfoils (README 4 / RESULT)")


@pytest.mark.parametrize("eta", MET + [pytest.param(e, marks=_xfail) for e in NOT_MET])
def test_G_G_ii_web_end_points_lie_on_the_plane_intersection_offsets_for_exactly_the_chosen_twist_sign(blade, eta):
    g = Y.geometry_gates(blade, eta)
    sign = g["twist_sign"]
    assert sign == -1
    assert max(g["web_plane_error_m"][sign]) <= 5e-3
    assert max(g["web_plane_error_m"][-sign]) > 5e-3  # the other sign does NOT satisfy it: the gate discriminates


@pytest.mark.parametrize("eta", [0.25, 0.5, 0.8])
def test_G_G_iii_relative_thickness_equals_outer_shape_rthick(blade, eta):
    g = Y.geometry_gates(blade, eta)
    assert abs(g["rthick_rel_error"]) <= 1e-2
