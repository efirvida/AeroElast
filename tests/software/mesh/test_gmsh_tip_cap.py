"""``add_tip_cap`` on hand-built tapered tubes (no mesher run): topology, orientation, sets, error paths."""

import json
from collections import Counter

import numpy as np
import pytest

from aeroelast.core.mesh.gmsh_blade import add_tip_cap, drop_webs, element_areas, mesh_from_arrays

TABLES = {
    "layups": [[["m", 0.01, 0.0]], [["m", 0.02, 0.0]]],
    "materials": {"m": {"E": 3e10, "nu": 0.3, "G": 1.2e10, "rho": 1800.0}},
    "surfaces": ["skin"],
}


def _ring_angles(n_s, n_p):
    """TE at 0, ``n_s`` suction nodes, nose at pi, ``n_p`` pressure nodes (explicit so the nose is the farthest node)."""
    return np.concatenate([[0.0], np.linspace(0, np.pi, n_s + 2)[1:-1], [np.pi], np.linspace(np.pi, 2 * np.pi, n_p + 2)[1:-1]])


def tube(n_s=7, n_p=7, rows=3, shift=0.0, skip_tip_element=None):
    th = _ring_angles(n_s, n_p)
    n = len(th)
    nodes, eta_row = [], np.linspace(0.0, 1.0, rows)
    for z in np.linspace(0.0, 2.0, rows):
        c, t = 1.0 - 0.2 * z, 0.3 - 0.06 * z
        nodes += [[c * np.cos(a) + shift, t * np.sin(a), z] for a in th]
    nodes = np.array(nodes)
    elements, params, layup = [], [], []
    for r in range(rows - 1):
        for k in range(n):
            k1 = (k + 1) % n
            if r == rows - 2 and skip_tip_element == k:
                continue
            elements.append([r * n + k, r * n + k1, (r + 1) * n + k1, (r + 1) * n + k])
            nd0, nd1 = k / n, (k + 1) / n  # the seam node carries nd 1 in the last element
            params.append([[eta_row[r], nd0], [eta_row[r], nd1], [eta_row[r + 1], nd1], [eta_row[r + 1], nd0]])
            layup.append(r)
    elements = np.array(elements)
    ne = len(elements)
    return {
        "nodes": nodes, "elements": elements, "surfaces": np.array(["skin"] * ne), "params": np.array(params),
        "layup_id": np.array(layup, dtype=np.int64), "normals": np.tile([0.0, 0.0, 1.0], (ne, 1)), "offsets": np.zeros(ne),
        "areas": element_areas(nodes, elements), "tables_json": np.frombuffer(json.dumps(TABLES).encode(), dtype=np.uint8),
    }


def edge_counts(elements):
    cnt = Counter()
    for el in elements:
        ids = [int(i) for i in el if i >= 0]
        for a, b in zip(ids, ids[1:] + ids[:1], strict=True):
            cnt[frozenset((a, b))] += 1
    return cnt


def ring_nodes(a):
    eta = np.full(len(a["nodes"]), np.nan)
    for k, el in enumerate(a["elements"]):
        for j, i in enumerate(el[el >= 0]):
            eta[i] = a["params"][k, j, 0]
    return set(np.nonzero(eta == np.nanmax(eta))[0].tolist())


def normal(x, el):
    p = x[el[el >= 0]]
    return np.cross(p[2] - p[0], p[-1] - p[1]) if len(p) == 4 else np.cross(p[1] - p[0], p[2] - p[0])


@pytest.mark.parametrize("n_s,n_p", [(7, 7), (7, 9), (4, 11), (2, 12), (12, 2), (1, 9)])
def test_cap_closes_the_tip_and_points_outward(n_s, n_p):
    a = tube(n_s, n_p)
    a0 = {k: np.array(v, copy=True) for k, v in a.items()}
    c = add_tip_cap(a)
    for k in a:  # input untouched
        assert np.array_equal(a[k], a0[k])
    assert c["nodes"] is not None and len(c["nodes"]) == len(a["nodes"])
    assert np.array_equal(c["nodes"], a["nodes"])
    cap = c["surfaces"] == "tip_cap"
    assert cap.sum() > 0 and np.all(c["surfaces"][~cap] == "skin") and (~cap).sum() == len(a["elements"])
    ring = ring_nodes(a)
    cnt = edge_counts(c["elements"])
    for e, m in cnt.items():
        if e <= ring:
            assert m == 2, "tip ring edge not shared by exactly two elements"
    root = set(range(len(_ring_angles(n_s, n_p))))
    assert all(cnt[e] == 1 for e in cnt if e <= root)
    # every cap edge is shared once (ring) or twice (internal)
    cap_cnt = edge_counts(c["elements"][cap])
    ring_edges = {e for e, m in edge_counts(a["elements"]).items() if e <= ring}
    assert len(ring_edges) == len(ring)
    assert all(m == (1 if e in ring_edges else 2) for e, m in cap_cnt.items())
    below = {int(i) for el in a["elements"][-len(ring):] for i in el} - ring
    outward = c["nodes"][sorted(ring)].mean(0) - c["nodes"][sorted(below)].mean(0)
    for el, nrm in zip(c["elements"][cap], c["normals"][cap], strict=True):
        assert normal(c["nodes"], el) @ outward > 0
        assert nrm @ outward > 0 and np.linalg.norm(nrm) == pytest.approx(1.0)
    assert set(c["layup_id"][cap].tolist()) <= set(a["layup_id"][-len(ring):].tolist())
    assert np.all(c["offsets"][cap] == 0.0)
    assert np.allclose(c["areas"][cap], element_areas(c["nodes"], c["elements"][cap]))
    assert np.allclose(c["params"][cap][:, :, 0][~np.isnan(c["params"][cap][:, :, 0])], 1.0)
    assert "tip_cap" in json.loads(bytes(c["tables_json"]).decode())["surfaces"]
    tris = (c["elements"][cap][:, 3] < 0).sum()
    assert tris >= 2
    if n_s != n_p:
        assert tris > 2, "unequal sides need triangles mid-chain"


def test_symmetric_sides_give_quads_between_two_end_triangles():
    c = add_tip_cap(tube(7, 7))
    el = c["elements"][c["surfaces"] == "tip_cap"]
    assert (el[:, 3] < 0).sum() == 2 and len(el) == 8


def test_mesh_sets_and_drop_webs():
    a = tube(7, 9)
    c = add_tip_cap(a)
    mesh, _ = mesh_from_arrays(c, "mid", renumber=None, enforce_gate=False)  # the coarse tube has AR > 10; the sets are the subject
    n_cap = int((c["surfaces"] == "tip_cap").sum())
    assert len(mesh.element_sets["TipCapEls"].elements) == n_cap
    assert len(mesh.element_sets["allOuterShellEls"].elements) == len(a["elements"])
    assert "allWebEls" not in mesh.element_sets and "allWebNods" not in mesh.node_sets
    assert len(mesh.node_sets["TipNodes"].nodes) == len(ring_nodes(a))
    kept = drop_webs(c)
    assert int((kept["surfaces"] == "tip_cap").sum()) == n_cap and len(kept["elements"]) == len(c["elements"])
    assert "tip_cap" in json.loads(bytes(kept["tables_json"]).decode())["surfaces"]


def test_web_at_the_tip_is_rejected():
    a = tube()
    n = len(_ring_angles(7, 7))
    web = np.array([[2 * n, 2 * n + 1, n + 1, n]])
    wp = np.array([[[1.0, 0.0], [1.0, 0.0], [0.5, 1.0], [0.5, 1.0]]])
    a["elements"] = np.vstack([a["elements"], web])
    a["surfaces"] = np.concatenate([a["surfaces"], ["web0"]])
    a["params"] = np.concatenate([a["params"], wp])
    a["layup_id"] = np.append(a["layup_id"], 0)
    a["normals"] = np.vstack([a["normals"], [0, 1, 0]])
    a["offsets"] = np.append(a["offsets"], 0.0)
    a["areas"] = element_areas(a["nodes"], a["elements"])
    with pytest.raises(ValueError, match="web reaches the tip ring"):
        add_tip_cap(a)


def test_open_ring_is_rejected():
    with pytest.raises(ValueError, match="tip cap"):
        add_tip_cap(tube(skip_tip_element=3))


def test_two_loops_are_rejected():
    a, b = tube(), tube(shift=5.0)
    n = len(a["nodes"])
    two = {k: np.concatenate([a[k], b[k] + (n if k == "elements" else 0)]) for k in a if k not in ("tables_json", "surfaces")}
    two["surfaces"] = np.concatenate([a["surfaces"], b["surfaces"]])
    two["tables_json"] = a["tables_json"]
    with pytest.raises(ValueError, match="tip cap"):
        add_tip_cap(two)


def _crossed_at_te(a, n):
    """Final coordinates where the first suction / pressure pair next to the TE has crossed (what the mid-surface move does
    at a trailing edge thinner than the laminate)."""
    x = a["nodes"].copy()
    tip = len(x) - n
    x[tip + 1, 1], x[tip + n - 1, 1] = x[tip + n - 1, 1], x[tip + 1, 1]
    return x


def test_cap_is_not_trimmed_when_every_element_passes():
    c = add_tip_cap(tube(7, 7))
    assert c["tip_cap_trim"].tolist() == [0, 0]


def test_cap_is_trimmed_where_the_final_ring_crosses_itself():
    a = tube(7, 7)
    n = 16
    full = add_tip_cap(a)
    c = add_tip_cap(a, _crossed_at_te(a, n))
    n_te, n_nose = c["tip_cap_trim"].tolist()
    cap = c["surfaces"] == "tip_cap"
    assert n_te >= 1 and n_nose == 0
    assert int(cap.sum()) == int((full["surfaces"] == "tip_cap").sum()) - n_te
    # the kept elements are the tail of the untrimmed zip, in order
    assert np.array_equal(np.sort(c["elements"][cap], axis=1), np.sort(full["elements"][full["surfaces"] == "tip_cap"][n_te:], axis=1))
    # exactly one open edge (the trim boundary); every other non-ring edge is shared by two cap elements
    ring = set(map(int, ring_nodes(a)))
    cnt = edge_counts(c["elements"][cap])
    open_edges = [e for e, m in cnt.items() if m == 1 and not _is_ring_edge(a, e)]
    assert len(open_edges) == 1 and set(open_edges[0]) <= ring
    assert max(cnt.values()) == 2


def _is_ring_edge(a, edge):
    ring_edges = set()
    n = 16
    tip = len(a["nodes"]) - n
    for k in range(n):
        ring_edges.add(frozenset((tip + k, tip + (k + 1) % n)))
    return edge in ring_edges


def test_trimmed_cap_passes_the_final_gate_and_the_untrimmed_one_does_not():
    from aeroelast.core.mesh.gmsh_blade import final_quality_gate

    a = tube(7, 7)
    x = _crossed_at_te(a, 16)
    trimmed = final_quality_gate(add_tip_cap(a, x), x, raise_on_fail=False)
    assert not any(trimmed["per_surface"]["tip_cap"].values())
    untrimmed = final_quality_gate(add_tip_cap(a), x, raise_on_fail=False)  # cap built on the array nodes, as before
    assert any(untrimmed["per_surface"]["tip_cap"].values())


def test_no_cap_element_inside_the_limits_is_an_error():
    with pytest.raises(ValueError, match="no cap element passes"):
        add_tip_cap(tube(7, 7), limits={"max_ar": 1.0})


def test_x_must_match_the_nodes():
    a = tube(7, 7)
    with pytest.raises(ValueError, match="shape"):
        add_tip_cap(a, a["nodes"][:-1])
