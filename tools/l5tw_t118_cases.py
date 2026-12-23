"""L5 T118 (odd/tasks/l5-two-way.md S20): the Step B coupled cases at the Trigaux point, built from the L5 production case by exact-line edits.

The production case is the ``case/`` of run 11790528 (T64: the L5 closing-table N20 run; follower keys off, twist estimator ``ring`` (default), ``deformed_precurve`` / ``deformed_presweep`` on, structural velocity on,
``cone_structure true``, tilt -6 / precone -4 already the deck values, pitch 0, ``kg_use_deformed_coords false``).  The Trigaux point (9 m/s, 6.45 rpm, tilt -6, cone 4, prebend, pitch 0) differs from the rated point in:

    fluid.yaml  bem.wind_speed 10.59 -> 9.0;  bem.omega.initial 0.7916813487046279 -> 6.45 rpm in rad/s;  [N30: mesh chord_divisions 20 -> 30]
    solid.yaml  solver.rotor.omega -> 6.45 rpm in rad/s;  solver.rotor.gravity [0, 0, 0] -> the tilted vector of ``tools/l5tw_t117_gravity.py`` (``gravity="untilted"``: T32's [0, 0, -9.81], the smoke control);
                performance.flow_velocity 10.59 -> 9.0;  output.write_interval 2.0 -> 2.33 s (a quarter of 60 / 6.45 s: the 1P gravity content cancels in a four-snapshot mean, the reading's
                requirement; at 2.0 s the snapshots are 0.215 rev apart and leave 7 % of it);  [N30: mesh chord_divisions 20 -> 30]
    precice-config.xml  unchanged (60 s, dt 0.01 s, coupling limit 1e-6)

Every edit matches exactly one line of the reference or the build is refused.

    scripts/aeroenv.sh python -I tools/l5tw_t118_cases.py build --n 20 --out cases/l5_twoway_rated/t118_n20
"""

from __future__ import annotations

import argparse
import difflib
import math
import os
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t117_gravity as G  # noqa: E402

SCRATCH = Path(os.environ.get("SCRATCH", "/scratch/leahk/eduardo.donestevez"))
REF_CASE = SCRATCH / "l5_twoway/t64/n20_sv_tight60_t64_kgu_false-11790528/case"
RPM = 6.45
OMEGA = RPM * 2.0 * math.pi / 60.0
WIND = 9.0
TILT_DEG = -6.0
WRITE_INTERVAL = 2.33
AXIS, UP = [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]  # the L5 solid: rotation_axis and the blade at theta = 0
FILES = ("fluid.yaml", "solid.yaml", "precice-config.xml")


def _vec(v) -> str:
    return "[" + ", ".join(repr(float(x)) for x in v) + "]"


def _edits(n: int, gravity: str) -> dict[str, list[tuple[str, str]]]:
    if n not in (20, 30):
        raise ValueError(f"n must be 20 or 30, got {n!r}")
    if gravity not in ("tilted", "untilted"):
        raise ValueError(f"gravity must be 'tilted' or 'untilted', got {gravity!r}")
    g = G.tilted_gravity(TILT_DEG, AXIS, UP) if gravity == "tilted" else G.tilted_gravity(0.0, AXIS, UP)
    gtxt = f"gravity: {_vec(g)}" + ("   # T118 (S20): g = 9.81 rotated about the lateral axis +X by the shaft tilt -6 deg (tools/l5tw_t117_gravity.py, logs/l5_twoway/t117/DERIVATION.md)" if gravity == "tilted"
                                    else "   # T118 smoke CONTROL: T32's untilted vector")
    fluid = [
        ("  wind_speed: 10.59               # m/s, rated, uniform", f"  wind_speed: {WIND!r}                 # m/s, uniform (T118, S20: the Trigaux point)"),
        ("    initial: 0.7916813487046279   # 7.56 rpm in rad/s; replaced each window by the Solid's AngularVelocity", f"    initial: {OMEGA!r}   # 6.45 rpm in rad/s (T118); replaced each window by the Solid's AngularVelocity"),
    ]
    solid = [
        ("    omega: 0.7916813487046279     # 7.56 rpm, fixed", f"    omega: {OMEGA!r}     # 6.45 rpm, fixed (T118)"),
        ("    gravity: [0.0, 0.0, 0.0]      # gravity off", f"    {gtxt}"),
        ("  write_interval: 2.0             # nodal fields every 2 s (cross-check only; the strip twist is read from the BEM sectional csv)",
         f"  write_interval: {WRITE_INTERVAL!r}            # T118: a quarter of the revolution 60 / 6.45 s (the reading's four-snapshot mean cancels the 1P gravity content)"),
        ("  flow_velocity: 10.59", f"  flow_velocity: {WIND!r}"),
    ]
    if n == 30:
        fluid.append(("      chord_divisions: 20         # gmsh chord-scaled, span AR 1 (L7: N20 converged for flap/edge/W, N30 = mesh band)",
                      "      chord_divisions: 30         # gmsh chord-scaled, span AR 1 (L7: N20 converged for flap/edge/W, N30 = mesh band)"))
        solid.append(("      chord_divisions: 20", "      chord_divisions: 30"))
    return {"fluid.yaml": fluid, "solid.yaml": solid}


def _apply(text: str, edits: list[tuple[str, str]], name: str) -> str:
    lines = text.split("\n")
    for old, new in edits:
        idx = [i for i, ln in enumerate(lines) if ln == old]
        if len(idx) != 1:
            raise ValueError(f"{name}: the line {old!r} must match exactly once in the reference, found {len(idx)}")
        lines[idx[0]] = new
    return "\n".join(lines)


def build(ref_case: Path, n: int, out: Path, gravity: str = "tilted") -> Path:
    """Write ``out/{fluid.yaml, solid.yaml, precice-config.xml}`` from ``ref_case``: the named lines edited, the precice configuration copied byte for byte."""
    edits = _edits(n, gravity)
    out.mkdir(parents=True, exist_ok=True)
    for name in ("fluid.yaml", "solid.yaml"):
        (out / name).write_text(_apply((ref_case / name).read_text(), edits[name], name))
    shutil.copyfile(ref_case / "precice-config.xml", out / "precice-config.xml")
    return out


def expected_diff(ref_case: Path, case: Path, files: tuple[str, ...] = FILES) -> str:
    """The unified diff of ``ref_case`` against ``case`` over ``files`` (default the three case files): what the job compares with the run's own case copy."""
    parts = []
    for name in files:
        a, b = (ref_case / name).read_text().splitlines(), (case / name).read_text().splitlines()
        parts.extend(difflib.unified_diff(a, b, fromfile=f"ref/{name}", tofile=f"case/{name}", lineterm="", n=0))
    return "\n".join(parts) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    b = sub.add_parser("build")
    b.add_argument("--n", type=int, required=True, choices=(20, 30))
    b.add_argument("--out", type=Path, required=True)
    b.add_argument("--ref", type=Path, default=REF_CASE)
    b.add_argument("--gravity", default="tilted", choices=("tilted", "untilted"))
    b.add_argument("--diff-out", type=Path, default=None)
    a = ap.parse_args(argv)
    out = build(a.ref, a.n, a.out, a.gravity)
    text = expected_diff(a.ref, out)
    if a.diff_out:
        a.diff_out.write_text(text)
    print(text)
    return 0


if __name__ == "__main__":
    sys.exit(main())
