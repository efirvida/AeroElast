"""L5 T79 (logs/l5_twoway/t79/README.md sections 3 and 4): the windIO 2.0 yaml read into outline + stacks + webs for ``l5tw_t79_section``, with the geometry gates.

Everything comes from the yaml's own numbers (PyYAML + numpy + scipy; no aeroelast, no mesh):
* airfoil: (the yaml lists the airfoil from the pressure-side TE: reversed and mirrored so that nd_arc 0 = TE suction, evidence = gate G-G i) master airfoils resampled on a common non-dimensional arclength grid (fraction of the open outline from the TE on the suction side), PCHIP along ``outer_shape.airfoils[*].spanwise_position``
  (schema ``surface`` rule 1), scaled by the chord, the reference axis placed ``section_offset_y`` from the LE along the chord (rule 3); frame = chord-aligned (c LE -> TE, h suction positive);
* arcs: the tabulated ``start_nd_arc`` / ``end_nd_arc`` of the anchors (resolved through the anchor references), linear in span; ``nd_arc`` 0 = TE suction, 1 = TE pressure, arc of the open outline + the TE segment;
* layers: present where the arc lies in [start, end] and the thickness is positive, stacked from the OML inward in the yaml list order; web layers (``web`` key) form the web stack.

    scripts/aeroenv.sh python tools/l5tw_t79_yaml.py --gates       # prints the geometry gates at a few stations
"""

from __future__ import annotations

import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import yaml
from scipy.interpolate import CubicSpline, PchipInterpolator

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t79_section as S  # noqa: E402

N_GRID = 2001
ARC_WITH_TE_GAP = False  # README section 3 assumed the closed outline (TE segment included); gate G-G ii refuted it: with the gap the web end points miss their planes by 13-25 mm at the thick-TE stations, without it by <= 1 mm at the master-airfoil stations


@dataclass
class Blade:
    raw: dict
    mats: dict
    anchors: dict
    layers: list
    webs: list
    positions: np.ndarray
    X: np.ndarray  # (n_stations, N_GRID) unit-chord airfoils on the common grid
    Y: np.ndarray


def _mat(m: dict) -> S.Mat:
    if m.get("orth"):
        e, g, nu = m["E"], m["G"], m["nu"]
        return S.Mat(float(e[0]), float(e[1]), float(nu[0]), float(g[0]), float(m["rho"]), m["name"])
    e, nu = float(m["E"]), float(m["nu"])
    g = float(m["G"]) if m.get("G") else e / (2 * (1 + nu))
    return S.Mat(e, e, nu, g, float(m["rho"]), m["name"])


def load(path) -> Blade:
    raw = yaml.safe_load(Path(path).read_text())
    blade = raw["components"]["blade"]
    st = blade["structure"]
    anchors = {a["name"]: a for a in st["anchors"]}
    for w in st["webs"]:
        for a in w.get("anchors", []):
            anchors[a["name"]] = a
    for w in st["webs"]:  # a web is itself an anchor name for its own start / end (webs reference {"anchor": {"name": "web0", ...}})
        anchors.setdefault(w["name"], w)
    mats = {m["name"]: _mat(m) for m in raw["materials"]}
    af = {a["name"]: a for a in raw["airfoils"]}
    u = np.linspace(0.0, 1.0, N_GRID)
    grids = {}
    for name, a in af.items():
        xy = np.stack([a["coordinates"]["x"], a["coordinates"]["y"]], 1)
        if not (xy[0, 0] > 0.5 and xy[-1, 0] > 0.5):
            raise ValueError(f"airfoil {name}: expected a list that starts and ends at the TE")
        t = np.concatenate([[0.0], np.cumsum(np.hypot(*np.diff(xy, axis=0).T))])
        cs = CubicSpline(t / t[-1], xy, bc_type="natural")
        # The yaml's arcs run from the END of this list (LE tabulated 0.4968 = 1 - 0.5032, the list's own LE fraction; gate G-G i): the y > 0 half of the list is the PRESSURE side.
        # Reverse the list and mirror y so that the outline starts at the TE on the suction side (h > 0) and stays counter-clockwise.
        grids[name] = cs(u)[::-1] * np.array([1.0, -1.0])
    spec = blade["outer_shape"]["airfoils"]
    pos = np.array([s["spanwise_position"] for s in spec], float)
    X = np.stack([grids[s["name"]][:, 0] for s in spec])
    Y = np.stack([grids[s["name"]][:, 1] for s in spec])
    return Blade(raw, mats, anchors, st["layers"], st["webs"], pos, X, Y)


def _at(spec: dict, eta: float, kind: str = "linear") -> float:
    g, v = np.asarray(spec["grid"], float), np.asarray(spec["values"], float)
    return float(PchipInterpolator(g, v)(eta)) if kind == "pchip" else float(np.interp(eta, g, v))


def resolve(blade: Blade, spec: dict, eta: float, kind: str = "linear") -> float:
    """Value at ``eta`` of an anchor / layer arc specification (grid + values, or a reference to another anchor's handle)."""
    if "grid" in spec:
        return _at(spec, eta, kind)
    ref = spec["anchor"]
    return resolve(blade, blade.anchors[ref["name"]][ref["handle"]], eta, kind)


def unit_airfoil(blade: Blade, eta: float) -> np.ndarray:
    """(N_GRID, 2) unit-chord interpolated airfoil, TE suction -> LE -> TE pressure."""
    x = PchipInterpolator(blade.positions, blade.X, axis=0)(eta)
    y = PchipInterpolator(blade.positions, blade.Y, axis=0)(eta)
    return np.stack([x, y], 1)


@dataclass
class Station:
    eta: float
    chord: float
    offset: float
    twist_deg: float
    outline: S.Outline
    nd: np.ndarray  # nd_arc of every sample
    stacks: list
    webs: list
    web_arcs: list
    layer_arcs: dict


def station(blade: Blade, eta: float, M: int = 4000, interp: str = "linear") -> Station:
    os_ = blade.raw["components"]["blade"]["outer_shape"]
    chord = _at(os_["chord"], eta, interp)
    offset = _at(os_["section_offset_y"], eta, interp)
    twist = _at(os_["twist"], eta, interp)
    xy = unit_airfoil(blade, eta)
    cc = np.stack([chord * xy[:, 0] - offset, chord * xy[:, 1]], 1)
    gap = float(np.hypot(*(cc[-1] - cc[0]))) if ARC_WITH_TE_GAP else 0.0
    out = S.Outline.from_open_curve(cc, M, gap)
    nd = out.nd_of_s(out.s)
    stacks = [[] for _ in range(M)]
    arcs = {}
    for layer in blade.layers:
        if layer.get("web"):
            continue
        a, b = resolve(blade, layer["start_nd_arc"], eta, interp), resolve(blade, layer["end_nd_arc"], eta, interp)
        t = _at(layer["thickness"], eta, interp)
        arcs[layer["name"]] = (a, b, t)
        if t <= 1e-9 or b <= a:
            continue
        mat = blade.mats[layer["material"]]
        for i in np.nonzero((nd >= a) & (nd <= b))[0]:
            stacks[i].append((mat, t))
    webs, web_arcs = [], []
    for w in blade.webs:
        a_w, b_w = resolve(blade, w["start_nd_arc"], eta, interp), resolve(blade, w["end_nd_arc"], eta, interp)
        pa, pb = out.point_at_s(out.s_of_nd(a_w)), out.point_at_s(out.s_of_nd(b_w))
        plies = []
        for layer in blade.layers:
            if layer.get("web") == w["name"]:
                t = _at(layer["thickness"], eta, interp)
                if t > 1e-9:
                    plies.append((blade.mats[layer["material"]], t))
        # the layer list is LE skin, core, TE skin; the web runs suction -> pressure (direction -h), so its left side is the TE side
        webs.append(S.Web(a=tuple(pa), b=tuple(pb), plies=plies[::-1]))
        web_arcs.append((a_w, b_w))
    return Station(eta, chord, offset, twist, out, nd, stacks, webs, web_arcs, arcs)


def geometry_gates(blade: Blade, eta: float, M: int = 4000) -> dict:
    """README section 4, G-G: LE arc vs the tabulated LE anchor, the web planes for both twist signs, the relative thickness vs ``outer_shape.rthick``."""
    st = station(blade, eta, M)
    out = st.outline
    il = int(np.argmin(out.Pd[:, 0]))
    le_arc = float(out.nd_of_s(out.sd[il]))
    le_tab = resolve(blade, blade.anchors["LE"]["start_nd_arc"], eta)
    xy = unit_airfoil(blade, eta)
    k = int(np.argmin(xy[:, 0]))
    up, lo = xy[: k + 1][::-1], xy[k:]  # both with increasing x
    xs = np.linspace(0.0, 1.0, 4001)
    thick = float(np.max(np.interp(xs, up[:, 0], up[:, 1]) - np.interp(xs, lo[:, 0], lo[:, 1])))
    r_tab = _at(blade.raw["components"]["blade"]["outer_shape"]["rthick"], eta)
    planes = []
    for w in blade.webs:
        pi = w["start_nd_arc"]
        off = blade.anchors[w["name"]]["plane_intersection"]["offset"]
        planes.append(_at(off, eta))
    errs = {}
    for sign in (1, -1):
        th = np.radians(sign * st.twist_deg)
        e = []
        for web, plane in zip(st.webs, planes):
            for p in (web.a, web.b):
                c, h = p
                e.append(abs(h * np.sin(th) + c * np.cos(th) - plane))
        errs[sign] = e
    best = min((1, -1), key=lambda s_: max(errs[s_]))
    return {"eta": eta, "le_arc": le_arc, "le_arc_tabulated": le_tab, "le_arc_error": le_arc - le_tab, "rthick": thick, "rthick_tabulated": r_tab,
            "rthick_rel_error": thick / r_tab - 1.0, "web_plane_error_m": errs, "twist_sign": best, "web_plane_offsets": planes, "twist_deg": st.twist_deg}


if __name__ == "__main__":
    b = load(Path(__file__).resolve().parents[1] / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml")
    for e in (0.25, 0.5, 0.8):
        g = geometry_gates(b, e)
        print({k: (round(v, 5) if isinstance(v, float) else v) for k, v in g.items() if k != "web_plane_error_m"}, {k: [round(x, 4) for x in v] for k, v in g["web_plane_error_m"].items()})
