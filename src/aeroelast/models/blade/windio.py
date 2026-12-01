"""Normalize supported windIO 2.x (2.0.x, 2.1.x) blade fields for the existing NuMAD reader.

The source file is never rewritten. Explicit anchor arcs are authoritative; plane
intersection metadata is not used to recompute them. See windIO's turbine-model
construction guide, revision 63dcad638a9ac41d24f7a68172e24bde378c23e6.
"""

from copy import deepcopy

import numpy as np

# windIO versions whose ``blade`` / ``airfoils`` / ``materials`` schema is the 2.0.0 one.  turbine_schema.yaml diffed at tags 2.0.0,
# 2.0.1, 2.1 and 2.1.1: ``components.blade`` differs only in the wording of the ``twist`` description, ``airfoils`` and ``materials``
# are identical; the other changes are control, assembly and the floating platform, none of which this reader consumes.  A new
# version is added here only after the same diff.
WINDIO2_BLADE_VERSIONS = ("2.0", "2.0.0", "2.0.1", "2.1", "2.1.0", "2.1.1")


def is_windio2(data: dict) -> bool:
    """True when ``data`` is a windIO 2.x turbine whose blade schema this reader supports."""
    return str(data.get("windIO_version", "1.0")) in WINDIO2_BLADE_VERSIONS


class WindIOWidthError(ValueError):
    """A layer's explicit ``nd_arc`` arrays contradict its declared windIO ``width`` (metres of arc)."""


def _unit_perimeters(data: dict):
    """(spanwise positions, TE-to-TE polyline length per unit chord) of the outer-shape airfoils of a windIO 2.x turbine."""
    by_name = {a["name"]: a for a in data["airfoils"]}
    pos, length = [], []
    for profile in data["components"]["blade"]["outer_shape"]["airfoils"]:
        # float(): PyYAML reads ``8e-05`` (no dot) as a string
        xy = np.column_stack([np.asarray(by_name[profile["name"]]["coordinates"][k], float) for k in ("x", "y")])
        pos.append(profile["spanwise_position"])
        length.append(float(np.hypot(*np.diff(xy, axis=0).T).sum()))
    return np.asarray(pos, float), np.asarray(length, float)


def width_arc_ratios(data: dict, widths: dict) -> list[dict]:
    """(arc implied by the explicit arrays) / (declared ``width``) for every layer that declares a width, at its width stations.

    ``data`` is the output of ``normalize_windio`` (arrays resolved); ``widths`` maps a layer name to the ``width`` ``{grid, values}`` of
    the anchor that carries the layer's own name (a filler that merely references another anchor does not own its width).  ``width`` is metres of
    anchor arc (windIO 2.x ``turbine_schema.yaml``, ``components.blade.structure.anchors.width``) and ``nd_arc`` is a fraction of
    the section's outer perimeter, so a consistent layer has ``|end - start| * P(eta) / width`` close to 1.  P is the polyline length
    of the outer airfoil times the chord at the station (airfoil lengths blended linearly in span).  Stations with ``width <= 0``
    carry no constraint and are skipped.
    """
    blade = data["components"]["blade"]
    chord = blade["outer_shape"]["chord"]
    pos, length = _unit_perimeters(data)
    rows = []
    for layer in blade["structure"].get("layers", []):
        width = widths.get(layer["name"])
        if width is None or "start_nd_arc" not in layer or "end_nd_arc" not in layer:
            continue
        for eta, w in zip(width["grid"], width["values"], strict=True):
            if w <= 0:
                continue
            start, end = (np.interp(eta, layer[k]["grid"], layer[k]["values"]) for k in ("start_nd_arc", "end_nd_arc"))
            perimeter = float(np.interp(eta, chord["grid"], chord["values"]) * np.interp(eta, pos, length))
            arc = abs(float(end) - float(start)) * perimeter
            rows.append({"layer": layer["name"], "eta": float(eta), "start": float(start), "end": float(end),
                         "perimeter_m": perimeter, "arc_m": arc, "width_m": float(w), "ratio": arc / float(w)})
    return rows


# A layer is rejected when the median over its width stations of (arc implied by its arrays) / (declared width) is outside
# [1/WIDTH_RATIO_LIMIT, WIDTH_RATIO_LIMIT].  Measured medians of the layers that own a width (odd/tasks/l3-cross-model-multiblade.md
# T15, S12): IEA-15, IEA-22, IEA-3.4 width_m 0.87-1.04 (IEA-22's TE reinforcement is 2.3-9.8x wider than its width at eta 0.03-0.10, a
# minority of its stations, so the median stays 1.04); official IEA-3.4 TE reinforcement 16.4 (every station 10-23).  4 is the
# geometric mean of the two groups; the perimeter estimate is within 10 % of the mesher's, far inside that margin.
WIDTH_RATIO_LIMIT = 4.0


def check_width_arcs(data: dict, widths: dict) -> None:
    """Raise ``WindIOWidthError`` when a layer's explicit arrays contradict its declared ``width`` grossly (see ``WIDTH_RATIO_LIMIT``)."""
    rows = width_arc_ratios(data, widths)
    for name in dict.fromkeys(r["layer"] for r in rows):
        mine = [r for r in rows if r["layer"] == name]
        ratio = float(np.median([r["ratio"] for r in mine]))
        if 1.0 / WIDTH_RATIO_LIMIT <= ratio <= WIDTH_RATIO_LIMIT:
            continue
        r = mine[int(np.argmin([abs(x["ratio"] - ratio) for x in mine]))]
        grid = widths[name]["grid"]
        raise WindIOWidthError(
            f"windIO layer '{name}': its explicit start_nd_arc / end_nd_arc arrays contradict its declared width. "
            f"At eta {r['eta']:.3f} (median ratio over {len(mine)} width station(s) in eta {min(grid):g}..{max(grid):g}) the arrays "
            f"give start {r['start']:.4g}, end {r['end']:.4g}, i.e. {r['arc_m']:.3g} m of the {r['perimeter_m']:.3g} m outer "
            f"perimeter, but width is {r['width_m']:g} m of arc (windIO 2.x turbine_schema.yaml, structure.anchors.width): "
            f"{ratio:.3g}x the width (accepted {1 / WIDTH_RATIO_LIMIT:g}..{WIDTH_RATIO_LIMIT:g}x). Usual cause: a placeholder anchor "
            "array (a constant 0 / 1, or a YAML alias of another grid such as fiber_orientation). The mesher reads only the explicit "
            "arrays, so the layer would silently span that arc; correct the arrays so that |end - start| x perimeter = width."
        )


def normalize_windio(data: dict, check_width: bool = True) -> dict:
    """Return the legacy reader view of a windIO 2.x turbine.

    windIO 1.x files are rejected: the v1 reader branches were removed with the NuMAD mesher
    (odd/tasks/gmsh-official-mesher.md, S8/S9).

    This is not a general schema converter. Weighted airfoil blends, nonzero
    normal section offsets and unresolved geometric anchors are not supported.
    They fail explicitly rather than silently changing the physical model.  So does a layer whose explicit ``nd_arc`` arrays contradict
    its declared ``width`` (``WindIOWidthError``; ``check_width=False`` skips that check).
    """
    version = str(data.get("windIO_version", "1.0"))
    if version.startswith("1."):
        raise ValueError(
            f"windIO 1.x blade files are no longer read (windIO_version {version}); use a windIO 2.x blade yaml "
            "(e.g. tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml)"
        )
    if version not in WINDIO2_BLADE_VERSIONS:
        raise ValueError(f"Unsupported windIO version: {version}")
    result = deepcopy(data)
    blade = result["components"]["blade"]
    outer = blade["outer_shape"]
    structure = blade["structure"]
    normal_offset = outer.get("section_offset_x", {}).get("values", [0.0])
    if np.any(np.asarray(normal_offset) != 0):
        raise ValueError("windIO section_offset_x is not supported by the blade reader")
    anchors = {a["name"]: a for a in structure.get("anchors", [])}
    for web in structure.get("webs", []):
        for anchor in web.get("anchors", []):
            if anchor["name"] in anchors:
                raise ValueError(f"Duplicate windIO anchor: {anchor['name']}")
            anchors[anchor["name"]] = anchor

    def arc(value, chain=()):
        if "grid" in value and "values" in value:
            return {"grid": deepcopy(value["grid"]), "values": deepcopy(value["values"])}
        reference = value.get("anchor", {})
        name, handle = reference.get("name"), reference.get("handle")
        if name not in anchors:
            raise ValueError(f"Unknown windIO anchor: {name}")
        key = (name, handle)
        if key in chain:
            raise ValueError(f"Cyclic windIO anchor: {name}.{handle}")
        if handle not in anchors[name]:
            raise ValueError(f"Missing explicit windIO anchor arc: {name}.{handle}")
        return arc(anchors[name][handle], (*chain, key))

    own_widths = {}
    for item in [*structure.get("layers", []), *structure.get("webs", [])]:
        if "width" in anchors.get(item["name"], {}):
            own_widths[item["name"]] = anchors[item["name"]]["width"]
        reference = item.get("start_nd_arc", {}).get("anchor", {})
        anchor = anchors.get(item["name"], anchors.get(reference.get("name"), {}))
        for field in ("start_nd_arc", "end_nd_arc"):
            if field in item:
                item[field] = arc(item[field])
        # Width and side remain construction inputs to NuMAD's named regions.
        if "width" in anchor:
            item["width"] = {
                k: deepcopy(anchor["width"][k]) for k in ("grid", "values")
            }
        side = anchor.get("plane_intersection", {}).get("side")
        if side in ("suction", "pressure"):
            item["side"] = side

    chord = outer["chord"]
    offset = outer["section_offset_y"]
    grid = np.union1d(chord["grid"], offset["grid"])
    chord_values = np.interp(grid, chord["grid"], chord["values"])
    if np.any(chord_values <= 0):
        raise ValueError("windIO chord must be positive for section_offset_y conversion")
    pitch_axis = np.interp(grid, offset["grid"], offset["values"]) / chord_values
    profiles = outer["airfoils"]
    if any(p.get("weight", [1.0]) != [1.0] for p in profiles):
        raise ValueError("Weighted windIO airfoil blends are not supported by the blade reader")
    blade["outer_shape_bem"] = {
        "reference_axis": deepcopy(blade["reference_axis"]),
        "chord": deepcopy(chord),
        "twist": {
            "grid": deepcopy(outer["twist"]["grid"]),
            "values": np.deg2rad(outer["twist"]["values"]).tolist(),
        },
        "pitch_axis": {"grid": grid.tolist(), "values": pitch_axis.tolist()},
        "airfoil_position": {
            "grid": [p["spanwise_position"] for p in profiles],
            "labels": [p["name"] for p in profiles],
        },
        "rthick": deepcopy(outer["rthick"]),
    }
    blade["internal_structure_2d_fem"] = structure
    for airfoil in result["airfoils"]:
        airfoil["relative_thickness"] = airfoil["rthick"]
        polars = []
        for polar in airfoil.get("polars", []):
            for table in polar.get("re_sets", []):
                entry = {"configuration": polar["configuration"], "re": table["re"]}
                for old, new in (("c_l", "cl"), ("c_d", "cd"), ("c_m", "cm")):
                    entry[old] = {
                        "grid": np.deg2rad(table[new]["grid"]).tolist(),
                        "values": deepcopy(table[new]["values"]),
                    }
                polars.append(entry)
        airfoil["polars"] = polars
    if check_width and own_widths:
        check_width_arcs(result, own_widths)
    return result
