"""L5 T118 (S20): the Step B case builder, ``tools/l5tw_t118_cases.py``.

The cases are the case of run 11790528 (the L5 production N20 case: T64) with a short list of named lines changed.  The tests build from a synthetic copy of the reference lines (nothing of a run
directory is read) and pin: exactly the named lines change, N30 changes the two chord-division lines only, the gravity vector is the one of ``tools/l5tw_t117_gravity.py`` bit for bit,
the rotor speed is 6.45 rpm in rad/s, a reference that does not carry a line to edit is refused, and the precice configuration is copied byte for byte.
"""

from __future__ import annotations

import difflib
import math
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import l5tw_t117_gravity as G  # noqa: E402
import l5tw_t118_cases as C  # noqa: E402

FLUID = """# header line 1
# header line 2
participant: Fluid
mesh:
  generator:
    params:
      chord_divisions: 20         # gmsh chord-scaled, span AR 1 (L7: N20 converged for flap/edge/W, N30 = mesh band)
bem:
  wind_speed: 10.59               # m/s, rated, uniform
  omega:
    initial: 0.7916813487046279   # 7.56 rpm in rad/s; replaced each window by the Solid's AngularVelocity
  tilt: -6.0                      # deck value
  precone: -4.0                   # deck value
"""
SOLID = """# header line 1
mesh:
  generator:
    params:
      chord_divisions: 20
solver:
  rotor:
    omega: 0.7916813487046279     # 7.56 rpm, fixed
    rotation_axis: [0.0, 1.0, 0.0]
    gravity: [0.0, 0.0, 0.0]      # gravity off
output:
  write_interval: 2.0             # nodal fields every 2 s (cross-check only; the strip twist is read from the BEM sectional csv)
performance:
  flow_velocity: 10.59
"""
PRECICE = "<precice-configuration>\n  <max-time value=\"60\" />\n</precice-configuration>\n"


@pytest.fixture()
def ref(tmp_path):
    d = tmp_path / "ref"
    d.mkdir()
    (d / "fluid.yaml").write_text(FLUID)
    (d / "solid.yaml").write_text(SOLID)
    (d / "precice-config.xml").write_text(PRECICE)
    return d


def changed(a: str, b: str) -> list[tuple[str, str]]:
    out = []
    for ln in difflib.unified_diff(a.splitlines(), b.splitlines(), lineterm="", n=0):
        if ln.startswith(("---", "+++", "@@")):
            continue
        out.append((ln[0], ln[1:]))
    return out


def test_constants():
    assert C.RPM == 6.45 and C.WIND == 9.0 and C.WRITE_INTERVAL == 2.33
    assert C.OMEGA == 6.45 * 2.0 * math.pi / 60.0 and C.OMEGA == pytest.approx(0.6754424205218056, rel=1e-15)
    assert C.TILT_DEG == -6.0


def test_n20_changes_exactly_the_named_lines(tmp_path, ref):
    out = C.build(ref, 20, tmp_path / "n20")
    f = changed(FLUID, (out / "fluid.yaml").read_text())
    s = changed(SOLID, (out / "solid.yaml").read_text())
    assert sorted(k for k, _ in f) == ["+", "+", "-", "-"]
    removed_f = [t for k, t in f if k == "-"]
    assert any(t.strip().startswith("wind_speed: 10.59") for t in removed_f) and any(t.strip().startswith("initial: 0.7916813487046279") for t in removed_f)
    removed_s = [t for k, t in s if k == "-"]
    assert len(removed_s) == 4 and {t.strip().split(":")[0] for t in removed_s} == {"omega", "gravity", "write_interval", "flow_velocity"}
    assert len([1 for k, _ in s if k == "+"]) == 4
    assert (out / "precice-config.xml").read_bytes() == PRECICE.encode()


def test_new_values_in_the_files(tmp_path, ref):
    out = C.build(ref, 20, tmp_path / "n20")
    fluid, solid = (out / "fluid.yaml").read_text(), (out / "solid.yaml").read_text()
    assert f"wind_speed: {C.WIND!r}" in fluid and f"initial: {C.OMEGA!r}" in fluid
    assert f"omega: {C.OMEGA!r}" in solid and f"write_interval: {C.WRITE_INTERVAL!r}" in solid and f"flow_velocity: {C.WIND!r}" in solid
    assert "tilt: -6.0" in fluid and "precone: -4.0" in fluid  # untouched: the production values are already the Trigaux point's
    assert "chord_divisions: 20" in fluid and "chord_divisions: 20" in solid


def test_gravity_line_is_the_t117_vector_bit_for_bit(tmp_path, ref):
    out = C.build(ref, 20, tmp_path / "n20")
    line = next(ln for ln in (out / "solid.yaml").read_text().splitlines() if ln.strip().startswith("gravity:"))
    vals = [float(x) for x in line[line.index("[") + 1 : line.index("]")].split(",")]
    assert vals == [float(x) for x in G.tilted_gravity(-6.0, [0, 1, 0], [0, 0, 1])]
    assert vals[0] == 0.0 and vals[1] > 0.0 and vals[2] < 0.0


def test_n30_differs_from_n20_in_the_two_chord_division_lines_only(tmp_path, ref):
    n20, n30 = C.build(ref, 20, tmp_path / "n20"), C.build(ref, 30, tmp_path / "n30")
    for name in ("fluid.yaml", "solid.yaml"):
        d = changed((n20 / name).read_text(), (n30 / name).read_text())
        assert len(d) == 2 and all("chord_divisions" in t for _, t in d), (name, d)
        assert "chord_divisions: 30" in (n30 / name).read_text()
    assert (n20 / "precice-config.xml").read_bytes() == (n30 / "precice-config.xml").read_bytes()


def test_control_variant_has_the_t32_gravity_vector_and_nothing_else_different(tmp_path, ref):
    a, b = C.build(ref, 20, tmp_path / "a"), C.build(ref, 20, tmp_path / "b", gravity="untilted")
    d = changed((a / "solid.yaml").read_text(), (b / "solid.yaml").read_text())
    assert len(d) == 2 and all("gravity" in t for _, t in d)
    line = next(ln for ln in (b / "solid.yaml").read_text().splitlines() if ln.strip().startswith("gravity:"))
    assert "[0.0, 0.0, -9.81]" in line
    assert (a / "fluid.yaml").read_bytes() == (b / "fluid.yaml").read_bytes()


@pytest.mark.parametrize("name, old", [("fluid.yaml", "wind_speed: 10.59"), ("solid.yaml", "gravity: [0.0, 0.0, 0.0]"), ("solid.yaml", "write_interval: 2.0")])
def test_a_reference_without_a_line_to_edit_is_refused(tmp_path, ref, name, old):
    p = ref / name
    p.write_text(p.read_text().replace(old, "# removed " + old))
    with pytest.raises(ValueError, match="exactly once"):
        C.build(ref, 20, tmp_path / "out")


def test_unknown_n_and_gravity_are_refused(tmp_path, ref):
    with pytest.raises(ValueError):
        C.build(ref, 25, tmp_path / "out")
    with pytest.raises(ValueError):
        C.build(ref, 20, tmp_path / "out", gravity="maybe")


def test_expected_diff_lists_every_changed_line(tmp_path, ref):
    out = C.build(ref, 30, tmp_path / "n30")
    text = C.expected_diff(ref, out)
    assert text.count("\n+") + text.startswith("+") >= 6 and "gravity" in text and "chord_divisions: 30" in text
