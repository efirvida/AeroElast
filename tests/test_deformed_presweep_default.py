"""Default of the edge feedback channel ``bem.deformed_presweep`` (odd/tasks/l5-two-way.md S7; user decision 2026-12-15).

The key defaults to ``true``.  It is independent of the other ``deformed_*`` keys, so a case that feeds no deformation to
the BEM (a one-way case) must say ``deformed_presweep: false`` itself, exactly as it says ``structural_velocity: false``
(``tests/test_structural_velocity_default.py``); a two-way case leaves the key to the default.
"""

import re
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]

# (path of the fluid yaml, the case carries deformation feedback to the BEM)
CASES = [
    ("cases/l5_twoway_rated/fluid/fluid.yaml", True),
    ("cases/l5_twoway_rated/smoke/fluid.yaml", True),
    ("tools/l5tw_t5_cases/fluid.yaml.in", True),
    ("cases/l5_oneway_rated/fluid/fluid.yaml", False),
    ("cases/l5_oneway_rated/smoke/fluid.yaml", False),
]
# tools/ladder_case3_cases is not listed: its participant is ``SyntheticStripParticipant`` (a strip law that never reads the sweep), so the
# default moves none of its numbers.


def _key(text: str) -> list[str]:
    """Values of ``deformed_presweep`` set in the text (the templates are not valid yaml); empty = key absent = default on."""
    return re.findall(r"^\s+deformed_presweep:\s*(true|false)\b", text, flags=re.MULTILINE)


@pytest.mark.parametrize(("path", "two_way"), CASES, ids=[c[0] for c in CASES])
def test_case_edge_channel_matches_what_the_case_feeds(path, two_way):
    found = _key((REPO / path).read_text())
    if two_way:
        assert found in ([], ["true"]), f"{path}: a two-way case runs the production default, not {found}"
    else:
        assert found == ["false"], f"{path}: a case without deformation feedback must pin deformed_presweep: false"


GEN = REPO / "scripts/slurm/l5_t24_tight.sbatch"


def test_generator_one_way_switch_pins_the_edge_channel_off():
    """``ONEWAY=true`` switches every deformation feedback off, the edge one with them."""
    text = GEN.read_text()
    assert re.search(r'if \[ "\$ONEWAY" = true \]; then[^\n]*PRESWEEP=false', text)


def test_generator_presweep_unset_writes_no_key_and_false_pins_it():
    """Unset: the case inherits the code default (no key written); ``PRESWEEP=false`` writes the explicit false."""
    text = GEN.read_text()
    assert '"${PRESWEEP:=}"' in text
    assert re.search(r'if \[ "\$PRESWEEP" = false \]; then', text)
    assert "deformed_presweep: false" in text
