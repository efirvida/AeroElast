"""L5 T84 step 1: the CarbonUD spar-cap area of the windIO v2 yaml by direct arithmetic (no stiffness integral, no shell, no SONATA).

Per station and per cap (Spar_Cap_SS, Spar_Cap_PS; both CarbonUD, same thickness grid):

* ``width = (end_nd_arc - start_nd_arc) * S``, S = length of the OPEN airfoil outline scaled by the chord (the yaml's ``nd_arc`` is the fraction of the open outline's
  arc; T79 gate G-G ii refuted the closed-outline reading);
* ``a_flat = t * width`` (the "hand" number of L19);
* ``a_off = t * width - (t^2 / 2) * dtheta``: the area of a ply of thickness t grown INWARD along the OML normal over the arc, ``dtheta`` the signed tangent turning angle of
  the outline over the cap arc (convex positive).  This is the area of a layer as the windIO schema defines it (OML, layers grow inward) and as SONATA and the L3 solid build it.

The orientation of the airfoil list relative to ``nd_arc`` is decided by the yaml's own ``LE`` anchor (the arc fraction of the leading-edge point); the other orientation is reported as a sensitivity.

    scripts/aeroenv.sh python tools/l5tw_t84_cap.py <yaml> <out.json> [eta ...]
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import yaml as _yaml
from scipy.interpolate import PchipInterpolator

CAPS = ("Spar_Cap_SS", "Spar_Cap_PS")
N_ARC = 2001  # arc-fraction samples of an outline
H_TAN = 0.004  # half window (arc fraction) of the chord tangent


# ------------------------------------------------------------------------------------------------------------
# pure geometry
# ------------------------------------------------------------------------------------------------------------
def interp(grid, values, x, method: str = "linear") -> float:
    """Grid interpolation clamped to the grid ends: ``linear`` (np.interp) or ``pchip``."""
    g, v = np.asarray(grid, float), np.asarray(values, float)
    if method == "pchip":
        return float(PchipInterpolator(g, v, extrapolate=False)(min(max(x, g[0]), g[-1])))
    return float(np.interp(x, g, v))


def polyline_length(xy) -> float:
    xy = np.asarray(xy, float)
    return float(np.sum(np.hypot(*np.diff(xy, axis=0).T)))


def resample_arc_fraction(xy, n: int) -> np.ndarray:
    """``n`` points at uniform arc fraction 0 .. 1 of the open polyline (linear between vertices)."""
    xy = np.asarray(xy, float)
    seg = np.hypot(*np.diff(xy, axis=0).T)
    s = np.r_[0.0, np.cumsum(seg)] / seg.sum()
    u = np.linspace(0.0, 1.0, n)
    return np.c_[np.interp(u, s, xy[:, 0]), np.interp(u, s, xy[:, 1])]


def blend_outlines(xy_a, xy_b, w: float, n: int = N_ARC) -> np.ndarray:
    """``(1 - w) A + w B`` on a common arc-fraction grid."""
    return (1.0 - w) * resample_arc_fraction(xy_a, n) + w * resample_arc_fraction(xy_b, n)


def _point_at(xy, u: float) -> np.ndarray:
    r = resample_arc_fraction(xy, N_ARC)
    g = np.linspace(0.0, 1.0, N_ARC)
    return np.array([np.interp(u, g, r[:, 0]), np.interp(u, g, r[:, 1])])


def _tangent_angle(xy, u: float) -> float:
    a, b = _point_at(xy, max(u - H_TAN, 0.0)), _point_at(xy, min(u + H_TAN, 1.0))
    d = b - a
    return float(np.arctan2(d[1], d[0]))


def interior_is_left(xy) -> bool:
    """True when the closed polygon (open outline closed by the chord TE) is counter-clockwise: the interior lies on the left of travel."""
    p = np.asarray(xy, float)
    x, y = p[:, 0], p[:, 1]
    return bool(0.5 * np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y) > 0.0)


def cap_turning(xy, s0: float, s1: float, interior_left: bool | None = None) -> float:
    """Signed tangent turning angle between arc fractions ``s0 < s1``, convex (for the material side) positive."""
    left = interior_is_left(xy) if interior_left is None else interior_left
    d = _tangent_angle(xy, s1) - _tangent_angle(xy, s0)
    d = (d + np.pi) % (2.0 * np.pi) - np.pi
    return float(d if left else -d)


def cap_area(t: float, s0: float, s1: float, xy, interior_left: bool | None = None) -> dict:
    """Flat and inward-grown area of a ply of constant thickness ``t`` over the arc fractions ``s0 .. s1`` of the (scaled) open outline ``xy``."""
    width = (s1 - s0) * polyline_length(xy)
    dth = cap_turning(xy, s0, s1, interior_left)
    a_flat = t * width
    return {"width": width, "a_flat": a_flat, "dtheta": dth, "a_off": a_flat - 0.5 * t * t * dth}


# ------------------------------------------------------------------------------------------------------------
# the yaml
# ------------------------------------------------------------------------------------------------------------
def load_yaml(path) -> dict:
    return _yaml.safe_load(Path(path).read_text())


def _blade(y):
    return y["components"]["blade"]


def cap_layers(y) -> list[dict]:
    by = {ly["name"]: ly for ly in _blade(y)["structure"]["layers"]}
    return [by[n] for n in CAPS]


def _anchor(y, name):
    return next(a for a in _blade(y)["structure"]["anchors"] if a["name"] == name)


def _masters(y):
    """``[(spanwise_position, name, xy)]`` of the outer-shape airfoils, in span order."""
    coords = {a["name"]: np.c_[a["coordinates"]["x"], a["coordinates"]["y"]] for a in y["airfoils"]}
    return sorted(((float(a["spanwise_position"]), a["name"], coords[a["name"]]) for a in _blade(y)["outer_shape"]["airfoils"]), key=lambda r: r[0])


def _bracket(masters, eta):
    pos = [m[0] for m in masters]
    k = int(np.clip(np.searchsorted(pos, eta, side="right") - 1, 0, len(pos) - 2))
    w = (eta - pos[k]) / (pos[k + 1] - pos[k])
    return masters[k], masters[k + 1], float(np.clip(w, 0.0, 1.0))


def _le_fraction(xy) -> float:
    r = resample_arc_fraction(xy, N_ARC)
    return float(np.argmin(r[:, 0])) / (N_ARC - 1)


def _station(y, eta: float, reverse: bool, method: str, perimeter: str) -> dict:
    ob = _blade(y)["outer_shape"]
    chord = interp(ob["chord"]["grid"], ob["chord"]["values"], eta, method)
    ma, mb, w = _bracket(_masters(y), eta)
    xa, xb = (ma[2][::-1], mb[2][::-1]) if reverse else (ma[2], mb[2])
    xy = blend_outlines(xa, xb, w) * chord
    S = polyline_length(xy)
    if perimeter == "linear":
        S = chord * ((1.0 - w) * polyline_length(xa) + w * polyline_length(xb))
    left = interior_is_left(xy)
    le_anchor = interp(*[_anchor(y, "LE")["start_nd_arc"][k] for k in ("grid", "values")], eta, method)
    caps = []
    for ly in cap_layers(y):
        an = _anchor(y, ly["name"])
        s0 = interp(an["start_nd_arc"]["grid"], an["start_nd_arc"]["values"], eta, method)
        s1 = interp(an["end_nd_arc"]["grid"], an["end_nd_arc"]["values"], eta, method)
        t = interp(ly["thickness"]["grid"], ly["thickness"]["values"], eta, method)
        a = cap_area(t, s0, s1, xy, left)
        a["width"] = (s1 - s0) * S
        a["a_flat"] = t * a["width"]
        a["a_off"] = a["a_flat"] - 0.5 * t * t * a["dtheta"]
        wy = interp(an["width"]["grid"], an["width"]["values"], eta, method)  # the yaml's own physical ply width (m)
        caps.append({"name": ly["name"], "t": t, "start": s0, "end": s1, "width_yaml": wy, **a})
    return {
        "eta": eta,
        "chord": chord,
        "S": S,
        "blend_weight": w,
        "masters": (ma[1], mb[1]),
        "le_frac": _le_fraction(xy),
        "le_anchor": le_anchor,
        "caps": caps,
        "carbonud_a_flat": sum(c["a_flat"] for c in caps),
        "carbonud_a_off": sum(c["a_off"] for c in caps),
    }


def station_caps(y, eta: float) -> dict:
    """CarbonUD cap area of the yaml at ``eta`` (A_off the primary, see the module docstring), with the sensitivities of the idealisations."""
    runs = {rev: _station(y, eta, rev, "linear", "polygon") for rev in (True, False)}
    # the orientation whose LE arc fraction is closer to the yaml's own LE anchor
    use = min(runs, key=lambda r: abs(runs[r]["le_frac"] - runs[r]["le_anchor"]))
    main = runs[use]
    out = dict(main)
    out["orientation"] = "reversed" if use else "forward"
    out["le_frac_by_orientation"] = {("reversed" if r else "forward"): runs[r]["le_frac"] for r in runs}
    out["sensitivity"] = {
        "other_orientation": runs[not use]["carbonud_a_off"],
        "linear_perimeter_blend": _station(y, eta, use, "linear", "linear")["carbonud_a_off"],
        "pchip_grids": _station(y, eta, use, "pchip", "polygon")["carbonud_a_off"],
        # literal "ply width x thickness": the anchors' own `width` field (m) in place of (end - start) x S, same turning
        "yaml_width_field": sum(c["t"] * c["width_yaml"] - 0.5 * c["t"] ** 2 * c["dtheta"] for c in main["caps"]),
    }
    return out


def main(argv=None) -> int:
    a = list(sys.argv[1:] if argv is None else argv)
    if len(a) < 2:
        print(__doc__)
        return 2
    path, out = a[0], a[1]
    etas = [float(v) for v in a[2:]] or [0.25, 0.40, 0.50, 0.60, 0.80]
    y = load_yaml(path)
    rows = [station_caps(y, e) for e in etas]
    Path(out).write_text(json.dumps(rows, indent=1, default=lambda o: list(o) if isinstance(o, tuple) else float(o)))
    for r in rows:
        print(
            f"eta {r['eta']:.2f} chord {r['chord']:.4f} S {r['S']:.4f} orient {r['orientation']} LE {r['le_frac']:.4f}/{r['le_anchor']:.4f}  "
            f"A_off {r['carbonud_a_off']:.5f}  A_flat {r['carbonud_a_flat']:.5f}  sens {{" + ", ".join(f"{k} {v:.5f}" for k, v in r["sensitivity"].items()) + "}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
