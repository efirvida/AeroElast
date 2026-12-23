"""L5 T117 (odd/tasks/l5-two-way.md S20): the inertial-frame gravity vector of a rotor whose shaft is tilted, for ``solver.rotor.gravity`` of the corotational rotor solver.

Derivation (every step tagged DERIVED / ASSUMED): ``logs/l5_twoway/t117/DERIVATION.md``.  In short: the solid has no tilt; its rotation axis ``a`` (``solver.rotor.rotation_axis``) is the shaft,
pointing DOWNWIND, and ``u`` (``span_direction``) is the blade at azimuth 0.  The deck tilt ``t`` (negative = nose up) turns the rotor about the lateral axis ``a x u``; the world's up is then
``cos(t) u + sin(t) a`` in the solid frame, so

    g_inertial = -g * (cos(t) * u + sin(t) * a)

with ``t = -6 deg``: shaft component ``+g sin 6`` (downwind, steady in the rotating frame), blade-up component ``-g cos 6`` (turns once per revolution once the Rust loop applies ``R^T(theta)``).
Pure function; nothing here touches ``src/`` or ``crates/``: the vector goes into the case YAML.

    python tools/l5tw_t117_gravity.py --tilt-deg -6            # prints the case-yaml line ``gravity: [...]``
"""

from __future__ import annotations

import argparse
import math
import sys

import numpy as np

G_DEFAULT = 9.81  # the value of the T32 gravity case (``gravity: [0.0, 0.0, -9.81]``)
ORTHOGONAL_TOL = 1e-9


def _unit(vec, name: str) -> np.ndarray:
    v = np.asarray(vec, dtype=np.float64)
    if v.shape != (3,) or not np.all(np.isfinite(v)):
        raise ValueError(f"{name} must be a finite 3-vector, got {vec!r}")
    n = float(np.linalg.norm(v))
    if n < 1e-12:
        raise ValueError(f"{name} cannot be the zero vector")
    return v / n


def tilted_gravity(tilt_deg: float, rotation_axis, blade_up, g: float = G_DEFAULT) -> np.ndarray:
    """Inertial-frame gravity of a rotor with deck shaft tilt ``tilt_deg`` (negative = nose up), as the 3-vector ``solver.rotor.gravity`` takes.

    ``rotation_axis``: the solid's ``rotation_axis`` (shaft, pointing downwind); ``blade_up``: the span direction of the blade at azimuth 0 (perpendicular to the axis).  Both are normalised.
    ``tilt_deg = 0`` returns ``[0.0, 0.0, -g]`` for the L5 axes bit for bit (no ``-0.0``).
    """
    t = float(tilt_deg)
    if not math.isfinite(t):
        raise ValueError(f"tilt_deg must be finite, got {tilt_deg!r}")
    g = float(g)
    if not (math.isfinite(g) and g > 0.0):
        raise ValueError(f"g must be a positive finite number, got {g!r}")
    a = _unit(rotation_axis, "rotation_axis")
    u = _unit(blade_up, "blade_up")
    if abs(float(a @ u)) > ORTHOGONAL_TOL:
        raise ValueError(f"rotation_axis and blade_up must be perpendicular (cosine {float(a @ u):.3e})")
    rad = math.radians(t)
    return -g * (math.cos(rad) * u + math.sin(rad) * a) + 0.0  # + 0.0 turns -0.0 into 0.0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--tilt-deg", type=float, required=True, help="deck shaft tilt in degrees (negative = nose up); the L5 / Trigaux point is -6")
    ap.add_argument("--axis", type=float, nargs=3, default=[0.0, 1.0, 0.0], help="solver.rotor.rotation_axis (default the L5 solid's [0, 1, 0])")
    ap.add_argument("--up", type=float, nargs=3, default=[0.0, 0.0, 1.0], help="blade direction at azimuth 0 (default the L5 solid's span [0, 0, 1])")
    ap.add_argument("--g", type=float, default=G_DEFAULT)
    a = ap.parse_args(argv)
    v = tilted_gravity(a.tilt_deg, a.axis, a.up, a.g)
    axis = _unit(a.axis, "axis")
    print(f"tilt {a.tilt_deg} deg, g {a.g}: shaft component {float(v @ axis)!r}, |g| {float(np.linalg.norm(v))!r}")
    print("gravity: [" + ", ".join(repr(float(x)) for x in v) + "]")
    return 0


if __name__ == "__main__":
    sys.exit(main())
