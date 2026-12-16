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


# ---------------------------------------------------------------------------------------------------------------
# the other four case generators (T54: found by the verifier of 7735daa5)
# ---------------------------------------------------------------------------------------------------------------
SLURM = REPO / "scripts/slurm"
ONE_WAY_GENERATORS = ["l5_t18_run.sbatch", "l5_t19_run.sbatch", "l5_t20_run.sbatch", "l5_t26_run.sbatch"]
TEMPLATE = REPO / "tools/l5tw_t5_cases/fluid.yaml.in"


def _feedback_block(script: str) -> str:
    """The generator lines from the ``ONEWAY=true`` switch to the ``RADIUS=false`` edit: they only touch ``$RUN/case/fluid.yaml``."""
    lines = (SLURM / script).read_text().splitlines()
    start = next(i for i, ln in enumerate(lines) if ln.startswith('if [ "$ONEWAY" = true ]; then'))
    stop = next(i for i, ln in enumerate(lines) if i > start and ln.startswith('if [ "$RADIUS" = false ]'))
    return "\n".join(lines[start : stop + 1])


def _generate(script: str, tmp_path: Path, oneway: str) -> str:
    """Run the generator's own feedback block on the rendered case template; return the generated fluid.yaml."""
    import subprocess

    run = tmp_path / oneway
    (run / "case").mkdir(parents=True)
    (run / "case/fluid.yaml").write_text(TEMPLATE.read_text())
    env = {"PATH": "/usr/bin:/bin", "RUN": str(run), "ONEWAY": oneway, "PRECURVE": "true", "TWIST": "true", "RADIUS": "true"}
    subprocess.run(["bash", "-c", "set -e\n" + _feedback_block(script)], env=env, check=True, capture_output=True, timeout=60)
    return (run / "case/fluid.yaml").read_text()


@pytest.mark.parametrize("script", ONE_WAY_GENERATORS)
def test_one_way_generators_pin_the_edge_channel_off(script, tmp_path):
    """``ONEWAY=true`` writes ``deformed_presweep: false`` with the other three keys, once, on the line after ``deformed_precurve``."""
    text = _generate(script, tmp_path, "true")
    assert _key(text) == ["false"]
    for k in ("twist", "radius", "precurve"):
        assert re.search(rf"^  deformed_{k}: false\b", text, flags=re.MULTILINE), k
    lines = text.splitlines()
    i = next(n for n, ln in enumerate(lines) if ln.startswith("  deformed_precurve:"))
    assert lines[i + 1].startswith("  deformed_presweep: false")


@pytest.mark.parametrize("script", ONE_WAY_GENERATORS)
def test_two_way_generators_leave_the_edge_channel_to_the_default(script, tmp_path):
    """``ONEWAY=false``: the generated fluid.yaml is the template, byte for byte (no key written, default on)."""
    assert _generate(script, tmp_path, "false") == TEMPLATE.read_text()


def test_real_constructor_key_absent_is_true_and_false_differs_from_both(monkeypatch):
    """The verifier's second probe: participants built by the real constructor, an edge-only displacement field."""
    import numpy as np

    pytest.importorskip("_aeroelast", reason="Rust backend not available")
    from aeroelast.solvers.bem import fsi_participant as fp
    from tests.validation.bem.test_load_frame_local_tangent import _prebent_blade
    from tests.validation.bem.test_prebend_guard import BEM_CONFIG, _mesh

    class _Recorder:  # the constructor only stores the solver; the presweep of a displacement field needs no CCBlade
        def __init__(self, blade_aero, **kwargs):
            pass

    monkeypatch.setattr(fp, "BEMSolver", _Recorder)

    def build(**cfg):
        return fp.BEMFSIParticipant(_mesh(), _prebent_blade(-1.5), {**BEM_CONFIG, **cfg})

    absent, on, off = build(), build(deformed_presweep=True), build(deformed_presweep=False)
    t = on._projector._rotor_tangential_dir  # the leading-edge side: a displacement along -t is toward the trailing edge
    z = on._ref_coords[:, 2]
    u = -np.outer(0.01 * (z - z.min()), t)  # edge only: no flap, no axial component
    p_absent, p_on = absent._compute_deformed_presweep(u), on._compute_deformed_presweep(u)
    assert p_absent is not None and p_on is not None
    np.testing.assert_array_equal(p_absent, p_on)
    assert np.max(np.abs(p_on - on._blade_aero.sweep)) > 0.0  # the field really moved the sweep
    assert off._compute_deformed_presweep(u) is None  # false: no presweep at all, not the reference sweep
