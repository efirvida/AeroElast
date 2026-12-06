"""``inset`` moves a web's interior nodes with the skin displacement of its two attachment lines (hand-built box + web)."""

import json

import numpy as np

from aeroelast.core.mesh.gmsh_blade import element_areas, inset

H = 0.5  # half height of the box
RING = [(-1.0, -H), (0.0, -H), (1.0, -H), (1.0, H), (0.0, H), (-1.0, H)]
ZS = [0.0, 1.0, 2.0]
OFFS = [-0.02, -0.06]  # per spanwise row of elements
QS = [0.0, 0.25, 0.5, 0.75, 1.0]


def build(with_web=True):
    n = len(RING)
    nodes = [[x, y, z] for z in ZS for x, y in RING]
    elements, params, surfaces, normals, offsets = [], [], [], [], []
    for r in range(len(ZS) - 1):
        for k in range(n):
            k1 = (k + 1) % n
            el = [r * n + k, r * n + k1, (r + 1) * n + k1, (r + 1) * n + k]
            mid = np.mean([nodes[i] for i in el], axis=0)
            edge = np.array(nodes[el[1]]) - np.array(nodes[el[0]])
            nrm = np.cross(edge, [0.0, 0.0, 1.0])
            nrm /= np.linalg.norm(nrm)
            if nrm[:2] @ mid[:2] < 0:
                nrm = -nrm
            elements.append(el)
            params.append([[ZS[r] / 2, k / n], [ZS[r] / 2, k1 / n], [ZS[r + 1] / 2, k1 / n], [ZS[r + 1] / 2, k / n]])
            surfaces.append("skin")
            normals.append(nrm)
            offsets.append(OFFS[r])
    if with_web:
        base = len(nodes)  # web node (row z, q index m) -> base + z*5 + m; q=0 / 1 reuse the skin nodes (0,-H) / (0,H)
        def wid(r, m):
            if m == 0:
                return r * n + 1
            if m == len(QS) - 1:
                return r * n + 4
            return base + r * (len(QS) - 2) + (m - 1)
        for z in ZS:
            for q in QS[1:-1]:
                nodes.append([0.0, -H + q * 2 * H, z])
        for r in range(len(ZS) - 1):
            for m in range(len(QS) - 1):
                elements.append([wid(r, m), wid(r, m + 1), wid(r + 1, m + 1), wid(r + 1, m)])
                e0, e1 = ZS[r] / 2, ZS[r + 1] / 2
                params.append([[e0, QS[m]], [e0, QS[m + 1]], [e1, QS[m + 1]], [e1, QS[m]]])
                surfaces.append("web0")
                normals.append([1.0, 0.0, 0.0])
                offsets.append(0.0)
    nodes = np.array(nodes)
    elements = np.array(elements)
    tables = {"layups": [], "materials": {}, "surfaces": ["skin", "web0"]}
    return {
        "nodes": nodes, "elements": elements, "surfaces": np.array(surfaces), "params": np.array(params),
        "layup_id": np.zeros(len(elements), dtype=np.int64), "normals": np.array(normals), "offsets": np.array(offsets),
        "areas": element_areas(nodes, elements), "tables_json": np.frombuffer(json.dumps(tables).encode(), dtype=np.uint8),
    }


def expected_skin(a):
    x = a["nodes"].copy()
    nsum, osum, wsum = np.zeros_like(x), np.zeros(len(x)), np.zeros(len(x))
    for k, el in enumerate(a["elements"]):
        if a["surfaces"][k] != "skin":
            continue
        for i in el:
            nsum[i] += a["areas"][k] * a["normals"][k]
            osum[i] += a["areas"][k] * a["offsets"][k]
            wsum[i] += a["areas"][k]
    skin = wsum > 0
    for i in np.nonzero(skin)[0]:
        x[i] += osum[i] / wsum[i] * nsum[i] / np.linalg.norm(nsum[i])
    return x, skin


def test_skin_nodes_follow_the_definition_with_and_without_web():
    for with_web in (True, False):
        a = build(with_web)
        x, skin = expected_skin(a)
        got = inset(a)
        assert np.allclose(got[skin], x[skin], rtol=1e-12, atol=1e-14)
        if not with_web:
            assert skin.all()


def test_web_rows_stay_equally_spaced_between_the_moved_edge_nodes():
    a = build(True)
    got = inset(a)
    n = len(RING)
    base = n * len(ZS)
    assert not np.allclose(got[1], a["nodes"][1])  # the attachment nodes did move
    for r in range(len(ZS)):
        bottom, top = got[r * n + 1], got[r * n + 4]
        interior = got[base + r * 3: base + r * 3 + 3]
        for m, q in enumerate(QS[1:-1]):
            expect = (1 - q) * bottom + q * top
            assert np.allclose(interior[m], expect, rtol=1e-12, atol=1e-14)
        pts = np.vstack([bottom, interior, top])
        steps = np.linalg.norm(np.diff(pts, axis=0), axis=1)
        assert steps.max() / steps.min() - 1 < 1e-12
        # collinear
        d = (top - bottom) / np.linalg.norm(top - bottom)
        assert np.abs(np.cross(pts - bottom, d)).max() < 1e-14
        assert np.linalg.norm(top - bottom) < 2 * H  # the web got shorter
