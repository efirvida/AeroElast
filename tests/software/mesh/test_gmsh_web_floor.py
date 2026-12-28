"""``web_min_thickness``: a floor on the web laminate at each web's free outboard end (odd/tasks/l5-two-way.md T16, S5 S6).

The windIO layup tapers the whole web laminate (faces and foam) to zero, so the last web rows are 0.3-0.5 mm thick and their rotation
is a negative mode of K + K_G + K_SP (L39 e, L41).  The option raises the CORE ply of those elements to the floor; it is OFF by default
and the default mesh must not move.

Unit tests run on a hand-built two-web laminate (no mesher).  The integration tests run the real gmsh mesher once at N6 (the cheapest
chord division the web taper survives at: last row 0.480 mm, same as N8/N20) and patch ``GmshBladeMesh._arrays`` with a copy of its
output, so the options are compared on the same raw arrays.
"""

import copy
import json
from pathlib import Path

import numpy as np
import pytest

from aeroelast.core.mesh.gmsh_blade import (
    GmshBladeMesh,
    add_tip_cap,
    check_web_min_thickness,
    element_areas,
    floor_web_thickness,
    gmsh_blade_from_config,
    inset,
    mesh_from_arrays,
)

YAML = str(Path(__file__).resolve().parents[3] / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml")

FACE, CORE = "biax", "foam"
MATERIALS = {
    FACE: {"E": [1.0e10, 1.0e10, 1.5e10], "nu": [0.3, 0.3, 0.3], "G": None, "rho": 1900.0},
    CORE: {"E": 1.0e8, "nu": 0.3, "G": None, "rho": 130.0},
    "skin_m": {"E": 3.0e10, "nu": 0.3, "G": None, "rho": 1800.0},
}
#: (face, core) thickness per web row [m]: a thin inboard start, the full laminate, a taper to a 0.3 mm free end
ROWS = [(0.1e-3, 0.2e-3), (0.5e-3, 3e-3), (0.6e-3, 20e-3), (0.6e-3, 20e-3), (0.55e-3, 12e-3), (0.4e-3, 4e-3), (0.2e-3, 1.0e-3),
        (0.1e-3, 0.5e-3), (0.05e-3, 0.3e-3), (0.002e-3, 0.296e-3)]


def synthetic(rows=ROWS, stagger=0.0):
    """Two webs (same rows) side by side, a skin strip and one tip-cap element; web row r spans eta r/n .. (r+1)/n, shifted by
    ``stagger`` * (-1)^r (the gmsh rows of a web are staggered by ~1e-5 in eta at N30: a row's lower edge can lie inboard of the
    upper edge of the row below it)."""
    layups = [[["skin_m", 0.01, 0.0]], [["skin_m", 0.02, 0.0]]]
    n = len(rows)
    nodes, elements, params, surf, lid = [], [], [], [], []
    for w in range(2):
        base = len(nodes)
        for r in range(n + 1):
            for q in (0, 1):
                nodes.append([float(w), float(q), 10.0 * r / n])
        for r, (f, c) in enumerate(rows):
            layups.append([[FACE, f, 0.0], [CORE, c, 0.0], [FACE, f, 0.0]])
            elements.append([base + 2 * r, base + 2 * r + 1, base + 2 * r + 3, base + 2 * r + 2])
            j = stagger * (-1) ** r
            params.append([[r / n + j, 0.0], [r / n + j, 1.0], [(r + 1) / n + j, 1.0], [(r + 1) / n + j, 0.0]])
            surf.append(f"web{w}")
            lid.append(len(layups) - 1)
    base = len(nodes)
    nodes += [[5.0, 0.0, 0.0], [6.0, 0.0, 0.0], [6.0, 0.0, 10.0], [5.0, 0.0, 10.0]]
    elements.append([base, base + 1, base + 2, base + 3])
    params.append([[0.0, 0.0], [0.0, 1.0], [1.0, 1.0], [1.0, 0.0]])
    surf.append("skin")
    lid.append(0)
    elements.append([base + 3, base + 2, base + 1, base])  # stands for a cap element
    params.append([[1.0, 0.0], [1.0, 1.0], [1.0, 1.0], [1.0, 0.0]])
    surf.append("tip_cap")
    lid.append(1)
    nodes, elements = np.array(nodes), np.array(elements)
    ne = len(elements)
    tables = {"layups": layups, "materials": MATERIALS, "surfaces": ["skin", "web0", "web1", "tip_cap"]}
    return {
        "nodes": nodes, "elements": elements, "surfaces": np.array(surf), "params": np.array(params), "layup_id": np.array(lid, dtype=np.int64),
        "normals": np.tile([0.0, 0.0, 1.0], (ne, 1)), "offsets": np.zeros(ne), "areas": element_areas(nodes, elements),
        "tables_json": np.frombuffer(json.dumps(tables).encode(), dtype=np.uint8),
    }


def element_layers(a):
    """Layer list of every element, by content (layup ids are renumbered when layups drop out)."""
    layups = json.loads(bytes(a["tables_json"]).decode())["layups"]
    return [layups[int(i)] for i in a["layup_id"]]


def totals(a):
    return np.array([sum(t for _, t, _ in layers) for layers in element_layers(a)])


# ---------------------------------------------------------------------------------------------------------------------------------------------
# (a) only the web taper elements change, and none of them is thinner than the floor
# ---------------------------------------------------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("stagger", [0.0, 3e-5], ids=["aligned-rows", "staggered-rows"])
@pytest.mark.parametrize("floor", [0.5e-3, 1.0e-3, 2.0e-3])
def test_floor_raises_only_the_free_end_core_ply(floor, stagger):
    a = synthetic(stagger=stagger)
    before = element_layers(a)
    out = floor_web_thickness(a, floor)
    after = element_layers(out)
    tot0 = totals(a)
    n = len(ROWS)
    last_ok_row = max(r for r in range(n) if tot0[r] >= floor)
    end_rows = [r for r in range(n) if r > last_ok_row and tot0[r] < floor]
    expected = {w * n + r for w in range(2) for r in end_rows}
    changed = {k for k in range(len(a["elements"])) if after[k] != before[k]}
    assert changed == expected and len(expected) == 2 * len(end_rows) > 0
    # nothing below the floor remains outboard of the last full row; the inboard start (row 0) is not a free end and stays
    assert (totals(out)[sorted(expected)] >= floor - 1e-12).all()
    assert tot0[0] < floor and totals(out)[0] == tot0[0]
    # the plies: faces keep their thickness, the core carries exactly the deficit, the stack stays symmetric
    for k in expected:
        (m0, f0, _), (m1, c0, _), (m2, f2, _) = before[k]
        (n0, g0, _), (n1, c1, _), (n2, g2, _) = after[k]
        assert (m0, m1, m2) == (n0, n1, n2) == (FACE, CORE, FACE) and f0 == g0 and f2 == g2
        assert c1 == pytest.approx(floor - 2 * f0, abs=1e-12) and c1 > c0
    # skin, cap, geometry and charts are untouched
    for key in ("nodes", "elements", "surfaces", "params", "normals", "offsets", "areas"):
        assert np.array_equal(out[key], a[key]), key
    # report: counts, mass = core density x area x deficit, stiffness before / after of the thinnest element
    rep = out["web_floor"]
    assert rep["n_changed"] == len(expected) and rep["min_thickness_m"] == floor
    mass = sum(130.0 * a["areas"][k] * (floor - tot0[k]) for k in expected)
    assert rep["added_mass_kg"] == pytest.approx(mass, rel=1e-9)
    for entry in rep["per_web"].values():
        (ea0, d0), (ea1, d1) = entry["thinnest_EA_D_before"], entry["thinnest_EA_D_after"]
        assert ea1 > ea0 and d1 > d0 and entry["core_material"] == CORE and entry["core_ply"] == 1


def test_floor_is_idempotent_and_drops_unused_layups():
    a = synthetic()
    once = floor_web_thickness(a, 1.0e-3)
    twice = floor_web_thickness({k: v for k, v in once.items() if k != "web_floor"}, 1.0e-3)
    assert twice["web_floor"]["n_changed"] == 0
    assert element_layers(twice) == element_layers(once)
    n_layups = len(json.loads(bytes(once["tables_json"]).decode())["layups"])
    assert {int(i) for i in once["layup_id"]} == set(range(n_layups))


def test_floor_above_the_thickest_element_and_unsupported_stacks_raise():
    with pytest.raises(ValueError, match=r"exceeds the thickest element of web0"):
        floor_web_thickness(synthetic(), 0.5)
    odd = synthetic()
    tables = json.loads(bytes(odd["tables_json"]).decode())
    thick = int(odd["layup_id"][2])  # web0 row 2 is its thickest element (first of the 21.2 mm rows): replace it by a thicker asymmetric stack
    tables["layups"][thick] = [[FACE, 0.6e-3, 0.0], [CORE, 25e-3, 0.0]]  # the thickest of the web, with two plies
    odd["tables_json"] = np.frombuffer(json.dumps(tables).encode(), dtype=np.uint8)
    with pytest.raises(ValueError, match=r"web0: web_min_thickness raises the core ply, which must be the centre ply"):
        floor_web_thickness(odd, 1.0e-3)


# ---------------------------------------------------------------------------------------------------------------------------------------------
# (c) invalid values
# ---------------------------------------------------------------------------------------------------------------------------------------------
BAD = [-1.0e-3, 0.0, float("nan"), float("inf"), float("-inf"), True, "1e-3", [1e-3]]


@pytest.mark.parametrize("bad", BAD, ids=[repr(b) for b in BAD])
def test_invalid_floor_is_rejected_everywhere(bad):
    msg = r"web_min_thickness must be (finite and > 0 metres \(None for no floor\)|a number of metres or None)"
    with pytest.raises(ValueError, match=msg):
        check_web_min_thickness(bad)
    with pytest.raises(ValueError, match=msg):
        GmshBladeMesh(YAML, chord_divisions=6, web_min_thickness=bad)
    with pytest.raises(ValueError, match=msg):
        gmsh_blade_from_config(YAML, {"chord_divisions": 6, "web_min_thickness": bad}, default_skin="mid")
    with pytest.raises(ValueError, match=msg):
        floor_web_thickness(synthetic(), bad)


def test_none_is_off_and_numbers_are_floats():
    assert check_web_min_thickness(None) is None
    assert check_web_min_thickness(1e-3) == 1e-3 and check_web_min_thickness(np.float64(2e-3)) == 2e-3
    assert GmshBladeMesh(YAML, chord_divisions=6).web_min_thickness is None
    with pytest.raises(ValueError, match="min_thickness is None"):
        floor_web_thickness(synthetic(), None)


def test_wiring_and_description():
    # a case file that wants no floor says null: since 2026-12-28 an absent key means 0.001 m there (the class default stays off)
    off = gmsh_blade_from_config(YAML, {"chord_divisions": 20, "web_min_thickness": None}, default_skin="mid")
    default = gmsh_blade_from_config(YAML, {"chord_divisions": 20}, default_skin="mid")
    assert default.web_min_thickness == 0.001
    on = gmsh_blade_from_config(YAML, {"chord_divisions": 20, "web_min_thickness": 0.00075}, default_skin="mid")
    assert off.web_min_thickness is None and on.web_min_thickness == 0.00075
    assert off.describe().endswith("tip_cap=True")  # without a floor the description is the one before the option existed
    assert on.describe().endswith("tip_cap=True web_min_thickness=0.00075")


# ---------------------------------------------------------------------------------------------------------------------------------------------
# the real mesher output (N6, once)
# ---------------------------------------------------------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def raw6():
    return GmshBladeMesh(YAML, chord_divisions=6, span_aspect=1.0)._arrays()


def build(raw, monkeypatch, **kw):
    monkeypatch.setattr(GmshBladeMesh, "_arrays", lambda self: copy.deepcopy(raw))
    gen = GmshBladeMesh(YAML, chord_divisions=6, span_aspect=1.0, **kw)
    return gen, gen.generate(renumber=None)


def mesh_facts(mesh):
    """Everything the default mesh is made of, by content: coordinates, connectivity, node / element sets by member ids, sections."""
    nodes = np.array([n.coords for n in mesh.nodes])
    pos = {n.id: i for i, n in enumerate(mesh.nodes)}  # node ids come from a global counter: compare by position in the node list
    elements = [tuple(pos[getattr(n, "id", n)] for n in e.nodes) for e in mesh.elements]
    ids = {id(e): k for k, e in enumerate(mesh.elements)}
    esets = {name: sorted(ids[id(e)] for e in es.elements) for name, es in mesh.element_sets.items() if not name.startswith("SEC")}
    nsets = {name: sorted(pos[i] for i in ns.nodes) for name, ns in mesh.node_sets.items()}  # NodeSet.nodes is {id: Node}
    sec_of = {}
    for sec in mesh.numad_mesh_data["sections"]:
        if sec["elementSet"] in mesh.element_sets:
            for e in mesh.element_sets[sec["elementSet"]].elements:
                sec_of[ids[id(e)]] = json.dumps(sec["layup"])
    return nodes, elements, esets, nsets, sec_of, mesh.numad_mesh_data["materials"]


def test_option_off_is_bit_identical_to_the_pipeline_without_it(raw6, monkeypatch):
    """``web_min_thickness=None`` (the default) must build exactly raw arrays -> tip cap -> ``mesh_from_arrays``, nothing else."""
    gen, mesh = build(raw6, monkeypatch)
    assert gen.web_min_thickness is None and gen.web_floor is None
    arrays = copy.deepcopy(raw6)
    arrays = add_tip_cap(arrays, inset(arrays))
    ref, _ = mesh_from_arrays(arrays, "mid", renumber=None)
    a, b = mesh_facts(mesh), mesh_facts(ref)
    assert np.array_equal(a[0], b[0])
    assert a[1] == b[1] and a[2] == b[2] and a[3] == b[3] and a[4] == b[4] and a[5] == b[5]
    assert mesh.numad_mesh_data["sections"] == ref.numad_mesh_data["sections"]  # section order and names, layup by layup
    _, mesh_none = build(raw6, monkeypatch, web_min_thickness=None)
    assert np.array_equal(mesh_facts(mesh_none)[0], a[0]) and mesh_facts(mesh_none)[4] == a[4]


def test_real_mesh_floor_changes_only_the_web_end_elements(raw6, monkeypatch):
    floor = 0.001
    _, off = build(raw6, monkeypatch)
    gen, on = build(raw6, monkeypatch, web_min_thickness=floor)
    n0, e0, s0, ns0, sec0, mat0 = mesh_facts(off)
    n1, e1, s1, ns1, sec1, mat1 = mesh_facts(on)
    # geometry, connectivity and every named set are identical
    assert np.array_equal(n0, n1) and e0 == e1 and ns0 == ns1 and s0 == s1 and mat0 == mat1
    thick = lambda sec: np.array([sum(t for _, t, _ in json.loads(sec[k])) for k in range(len(e0))])  # noqa: E731
    t0, t1 = thick(sec0), thick(sec1)
    web = np.zeros(len(e0), bool)
    web[s0["allWebEls"]] = True
    below = web & (t0 < floor - 1e-12)
    changed = np.array([sec0[k] != sec1[k] for k in range(len(e0))])
    assert below.sum() > 0
    assert (changed == below).all()  # the web end elements below the floor, no other element of the mesh
    assert (t1[web] >= floor - 1e-12).all() and (t1[~changed] == t0[~changed]).all()
    for k in np.nonzero(changed)[0]:  # faces unchanged, the foam carries the deficit
        l0, l1 = json.loads(sec0[k]), json.loads(sec1[k])
        assert [x[0] for x in l0] == [x[0] for x in l1] and [x[2] for x in l0] == [x[2] for x in l1]
        assert l0[0][1] == l1[0][1] and l0[2][1] == l1[2][1] and l1[1][1] > l0[1][1]
    assert gen.web_floor["n_changed"] == int(changed.sum())
    assert 0.0 < gen.web_floor["added_mass_kg"] < 1.0
    assert (off.node_count, off.elements_count) == (on.node_count, on.elements_count)
