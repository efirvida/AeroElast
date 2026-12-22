"""L5 T90 arithmetic: shared helpers.  Reuses tools/l5tw_t79_{yaml,section,tables}.py (their conventions: metres, chord-aligned frame c LE -> TE and h suction positive,
origin at the reference axis, linear station interpolation, M = 4000 arc samples).  The only new logic is the numpy re-statement of SONATA c067e7a (README sections 3 and 4):
the airfoil blend (`interp_airfoil_position` + `Airfoil.interpolate_shapes` + `normalize_points`), the list-start arc order, and the `converter_WT` trailing-edge trim.
Not a reusable tool (README section 8): no tests under tools/tests; the gates of README section 4 are the checks.
"""

from __future__ import annotations

import dataclasses
import json
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline, PchipInterpolator

REPO = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t79_section as S  # noqa: E402
import l5tw_t79_tables as TB  # noqa: E402
import l5tw_t79_yaml as Y  # noqa: E402

YAML = REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"
T79 = REPO / "logs/l5_twoway/t79/clt_stations.json"
STYLE0 = REPO / "logs/sonata_style0/t2/products/sonata_style0_base_r1.json"
STYLE2 = REPO / "logs/l3v2/p7n71/sections/sonata_yaml.json"
DECK = REPO / "logs/l3v2/bd_variants/deck_table.json"
SHELL = REPO / "logs/l3v2/sections/shell.json"
AREAS0 = REPO / "logs/l5_twoway/t84/sonata_areas_style0.json"
ETAS4 = [0.25, 0.40, 0.50, 0.60]


def load_blade() -> Y.Blade:
    return Y.load(YAML)


def idx(tab: dict, eta: float) -> int:
    i = int(np.argmin(np.abs(np.asarray(tab["eta"]) - eta)))
    assert abs(tab["eta"][i] - eta) < 1e-9, (eta, tab["eta"][i])
    return i


def values(sec: S.Section) -> dict:
    red = S.reduce_bending(sec.EA, sec.S_c, sec.S_h, sec.I_cc, sec.I_hh, sec.I_ch)
    return {"EA": sec.EA, "edge": sec.I_cc, "flap": sec.I_hh, "hi": red["hi"], "lo": red["lo"], "offset_c": float(red["offset"][0]), "offset_h": float(red["offset"][1]),
            "angle_deg": red["angle_deg"], "mass": sec.mass, "mass_c": sec.M_c / sec.mass if sec.mass else 0.0, "mass_h": sec.M_h / sec.mass if sec.mass else 0.0,
            "area_by_name": dict(sec.area_by_name)}


def rho_blade(blade: Y.Blade) -> Y.Blade:
    """The same blade with every material's E1 = E2 := rho and nu12 := 0, so that `integrate` (hoop-free reduction included: Q12 = 0) returns the density-weighted moments (README 3.1)."""
    mats = {k: S.Mat(m.rho, m.rho, 0.0, m.G12, m.rho, m.name) for k, m in blade.mats.items()}
    return dataclasses.replace(blade, mats=mats)


def station_with(blade: Y.Blade, eta: float, unit=None, M: int = 4000):
    """T79 `station`, optionally with another unit-chord airfoil (patching the module function the station builder calls)."""
    if unit is None:
        return Y.station(blade, eta, M)
    saved = Y.unit_airfoil
    Y.unit_airfoil = lambda b, e: unit
    try:
        return Y.station(blade, eta, M)
    finally:
        Y.unit_airfoil = saved


def integrate(st, stacks=None, webs=None, **kw) -> S.Section:
    return S.integrate(st.outline, st.stacks if stacks is None else stacks, st.webs if webs is None else webs, **kw)


# ----------------------------------------------------------------------------------------------- SONATA airfoil blend (numpy re-statement)
def _yaml_airfoil(blade: Y.Blade, name: str) -> np.ndarray:
    """`Airfoil.read_yaml_airfoil`: coordinates in LIST order, y shifted so that the first and last y average to 0."""
    a = next(a for a in blade.raw["airfoils"] if a["name"] == name)
    xy = np.stack([a["coordinates"]["x"], a["coordinates"]["y"]], 1).astype(float)
    xy[:, 1] -= (xy[0, 1] + xy[-1, 1]) / 2.0
    return xy


def _normalize_points(shape: np.ndarray, n: int) -> np.ndarray:
    """`Airfoil.normalize_points`: index-uniform resampling."""
    t, tn = np.linspace(0, 1, len(shape)), np.linspace(0, 1, n)
    return np.stack([np.interp(tn, t, shape[:, 0]), np.interp(tn, t, shape[:, 1])], 1)


def sonata_interpolate_shapes(a1: np.ndarray, a2: np.ndarray, t: float) -> np.ndarray:
    """`Airfoil.interpolate_shapes` (flip rule, index-uniform resampling, linear blend, TE y re-centred)."""
    if np.mean(a1[int(len(a1) * 1 / 6) : int(len(a1) * 1 / 3), 1]) < 0:
        a1 = np.flip(a1, 0)
    if np.mean(a2[int(len(a2) * 1 / 6) : int(len(a2) * 1 / 3), 1]) < 0:
        a2 = np.flip(a2, 0)
    n = max(len(a1), len(a2))
    out = (1 - t) * _normalize_points(a1, n) + t * _normalize_points(a2, n)
    avg = (out[0, 1] + out[-1, 1]) / 2.0
    out[0, 1] -= avg
    out[-1, 1] -= avg
    return out


def sonata_airfoil(blade: Y.Blade, eta: float) -> np.ndarray:
    """`interp_airfoil_position`: the master airfoil itself on a master station, else the LINEAR (in span position) blend of the two neighbouring master airfoils of the yaml list."""
    spec = blade.raw["components"]["blade"]["outer_shape"]["airfoils"]
    pos = [s["spanwise_position"] for s in spec]
    names = [s["name"] for s in spec]
    if eta in pos:
        return _yaml_airfoil(blade, names[pos.index(eta)])
    mi = int(np.argmin([abs(p - eta) for p in pos]))
    iv = (mi, mi + 1) if eta > pos[mi] else (mi - 1, mi)
    k = (eta - pos[iv[0]]) / (pos[iv[1]] - pos[iv[0]])
    if names[iv[0]] == names[iv[1]]:
        return _yaml_airfoil(blade, names[iv[0]])
    return sonata_interpolate_shapes(_yaml_airfoil(blade, names[iv[0]]), _yaml_airfoil(blade, names[iv[1]]), k)


def to_unit_grid(coords: np.ndarray, t79_orientation: bool = True) -> np.ndarray:
    """A coordinate list as the (N_GRID, 2) arc-fraction grid `Y.unit_airfoil` returns.  `t79_orientation=True`: the same transform T79 applies to the yaml lists (reverse, mirror y: arcs from the list END);
    False: the list as given (arcs from the list START, what `converter_WT` does when it does not flip)."""
    t = np.concatenate([[0.0], np.cumsum(np.hypot(*np.diff(coords, axis=0).T))])
    cs = CubicSpline(t / t[-1], coords, bc_type="natural")
    g = cs(np.linspace(0.0, 1.0, Y.N_GRID))
    return g[::-1] * np.array([1.0, -1.0]) if t79_orientation else g


def thickness(xy: np.ndarray) -> float:
    k = int(np.argmin(xy[:, 0]))
    up, lo = xy[: k + 1][::-1], xy[k:]
    xs = np.linspace(0.0, 1.0, 4001)
    return float(np.max(np.abs(np.interp(xs, up[:, 0], up[:, 1]) - np.interp(xs, lo[:, 0], lo[:, 1]))))


# ----------------------------------------------------------------------------------------------- SONATA TE trim (converter_WT) on the T79 stacks
def trimmed_stacks(blade: Y.Blade, st, eta: float):
    """Stacks of the T79 station with the `converter_WT` adhesive rule: `ext = min(0.04, 0.04 / chord)`; a layer with start < ext and end < 0.5 starts at ext; elif end > 1 - ext and start > 0.5, it ends at 1 - ext.
    (eta > 0.2 only: `span_adhesive`.)  Same loop as `Y.station`, only the arcs differ; returns (stacks, ext, {layer: (a, b)})."""
    ext = min(0.04, 0.04 / st.chord) if eta > 0.2 else 0.0
    M = st.outline.M
    stacks = [[] for _ in range(M)]
    arcs = {}
    for layer in blade.layers:
        if layer.get("web"):
            continue
        a, b = Y.resolve(blade, layer["start_nd_arc"], eta), Y.resolve(blade, layer["end_nd_arc"], eta)
        t = Y._at(layer["thickness"], eta)
        if a < ext and b < 0.5:
            a = ext
        elif b > 1.0 - ext and a > 0.5:
            b = 1.0 - ext
        arcs[layer["name"]] = (a, b, t)
        if t <= 1e-9 or b <= a:
            continue
        mat = blade.mats[layer["material"]]
        for i in np.nonzero((st.nd >= a) & (st.nd <= b))[0]:
            stacks[i].append((mat, t))
    return stacks, ext, arcs


def load_json(p):
    return json.loads(Path(p).read_text())
