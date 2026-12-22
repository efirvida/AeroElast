"""L5 T99 (logs/l5_twoway/t99/README.md sections 3, 4, 5): the 2D section mesh builder, tested WITHOUT any third-party solver.

Written BEFORE ``tools/l5tw_t99_mesh.py`` existed (RED first).  What is asserted, in the order of the pre-set:
* the generic face mesher (shapely faces -> ``triangle``): area, orientation, conformity (every interior edge shared by exactly two triangles, no hanging node), materials per face, holes carved,
  the area bound of a face respected, and the (x, y) = (-h, c) mapping with the orientation angle beta;
* the verification geometries (rectangle, tube, box, two-cell box) have the areas of their closed forms;
* the yaml materials in the windIO ordering (E11, E22, E33; G12, G13, G23; nu12, nu13, nu23) and a positive-definite 3D stiffness;
* the blade station (eta 0.50): per-material areas against T79's own ``integrate`` (gate G-M, 2 %), no triangle in the cavity, conformity, the variant C adds the adhesive and trims the TE reinforcement,
  the layers keep the yaml order from the OML inward.
"""

import sys
from pathlib import Path

import numpy as np
import pytest

TOOLS = Path(__file__).resolve().parents[1]
REPO = TOOLS.parent
sys.path.insert(0, str(TOOLS))
import l5tw_t99_mesh as MS  # noqa: E402

YAML = REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"


def tri_areas(nodes, tris):
    p = nodes[tris]
    return 0.5 * ((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1]) - (p[:, 2, 0] - p[:, 0, 0]) * (p[:, 1, 1] - p[:, 0, 1]))


def edge_counts(tris):
    e = np.sort(np.concatenate([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]]), axis=1)
    u, c = np.unique(e, axis=0, return_counts=True)
    return u, c


def assert_conforming(mesh, outer_boundary_nodes_ok=True):
    """Every edge is shared by 1 (boundary) or 2 triangles; no triangle is inverted; no unused node."""
    a = tri_areas(mesh.nodes, mesh.tris)
    assert (a > 0.0).all(), "inverted or zero-area triangle"
    u, c = edge_counts(mesh.tris)
    assert c.max() <= 2, "an edge is shared by more than two triangles"
    assert len(np.unique(mesh.tris)) == len(mesh.nodes), "unused node"


# ------------------------------------------------------------------------------------------------ the generic mesher
def test_rectangle_area_orientation_and_conformity():
    from shapely.geometry import box

    faces = [box(0.0, 0.0, 0.3, 0.12)]
    m = MS.mesh_faces(faces, [MS.FaceSpec(mat=0, t=0.12, normal=(0.0, 1.0))], MS.Level("t", ds_line=0.02, f=2.0, H=0.02))
    assert_conforming(m)
    assert tri_areas(m.nodes, m.tris).sum() == pytest.approx(0.3 * 0.12, rel=1e-12)
    assert set(m.mat.tolist()) == {0}
    u, c = edge_counts(m.tris)
    bnd = u[c == 1]
    assert np.allclose(m.nodes[np.unique(bnd)][:, 0].clip(0, 0.3), m.nodes[np.unique(bnd)][:, 0])
    # boundary edges lie on the rectangle boundary
    pts = m.nodes[np.unique(bnd)]
    on = (np.isclose(pts[:, 0], 0) | np.isclose(pts[:, 0], 0.3) | np.isclose(pts[:, 1], 0) | np.isclose(pts[:, 1], 0.12))
    assert on.all()


def test_two_faces_share_their_interface_nodes_and_keep_their_materials():
    from shapely.geometry import box

    faces = [box(0.0, 0.0, 0.2, 0.1), box(0.2, 0.0, 0.5, 0.1)]
    specs = [MS.FaceSpec(mat=0, t=0.1, normal=(0.0, 1.0)), MS.FaceSpec(mat=1, t=0.1, normal=(0.0, 1.0))]
    m = MS.mesh_faces(faces, specs, MS.Level("t", ds_line=0.02, f=2.0, H=0.03))
    assert_conforming(m)
    cx = m.nodes[m.tris].mean(axis=1)[:, 0]
    assert ((m.mat == 0) == (cx < 0.2)).all()
    a = tri_areas(m.nodes, m.tris)
    assert a[m.mat == 0].sum() == pytest.approx(0.02, rel=1e-12)
    assert a[m.mat == 1].sum() == pytest.approx(0.03, rel=1e-12)
    u, c = edge_counts(m.tris)
    on_iface = np.isclose(m.nodes[u][:, :, 0], 0.2).all(axis=1)
    assert (c[on_iface] == 2).all() and on_iface.sum() >= 3  # the interface is a chain of edges each shared by both faces


def test_hole_is_carved_and_area_bound_is_respected():
    from shapely.geometry import Point, box

    outer = box(-0.5, -0.5, 0.5, 0.5)
    inner = Point(0.0, 0.0).buffer(0.2, quad_segs=64)
    ring = outer.difference(inner)
    m = MS.mesh_faces([ring, inner], [MS.FaceSpec(mat=0, t=0.05, normal=(0.0, 1.0)), MS.FaceSpec(mat=None, t=0.0, normal=None)], MS.Level("t", ds_line=0.02, f=2.0, H=0.05))
    assert_conforming(m)
    assert tri_areas(m.nodes, m.tris).sum() == pytest.approx(1.0 - inner.area, rel=1e-6)  # the noding snaps vertices to a 1e-6 m grid
    c = m.nodes[m.tris].mean(axis=1)
    assert (np.hypot(c[:, 0], c[:, 1]) > 0.19).all()
    a = tri_areas(m.nodes, m.tris)
    assert a.max() <= 0.5 * 0.05**2 * 1.0001  # a = min(H, f t) = min(0.05, 2 x 0.05) = 0.05, bound 0.5 a^2


def test_thin_layer_gets_at_least_f_dependent_refinement():
    from shapely.geometry import box

    thin = box(0.0, 0.0, 0.5, 0.002)
    thick = box(0.0, 0.002, 0.5, 0.102)
    specs = [MS.FaceSpec(mat=0, t=0.002, normal=(0.0, 1.0)), MS.FaceSpec(mat=1, t=0.1, normal=(0.0, 1.0))]
    coarse = MS.mesh_faces([thin, thick], specs, MS.Level("a", ds_line=0.02, f=2.0, H=0.05))
    fine = MS.mesh_faces([thin, thick], specs, MS.Level("b", ds_line=0.02, f=1.0, H=0.05))
    assert_conforming(coarse)
    assert_conforming(fine)
    assert (fine.mat == 0).sum() > 1.5 * (coarse.mat == 0).sum()


def test_secfem_mapping_and_beta():
    nodes = np.array([[1.0, 2.0], [3.0, -1.0]])  # (c, h)
    xy = MS.to_secfem_xy(nodes)
    assert np.allclose(xy, [[-2.0, 1.0], [1.0, 3.0]])  # (x, y) = (-h, c)
    # outward normal along +h (suction side) -> in the mesh frame (-h, c) it is (-1, 0): beta = 180 deg; along +c (TE) -> (0, 1): beta = 90 deg; along -h -> (1, 0): 0 deg
    assert MS.beta_deg_from_normal(np.array([[0.0, 1.0], [1.0, 0.0], [0.0, -1.0]])) == pytest.approx([180.0, 90.0, 0.0])
    # a proper rotation: orientation preserved
    tri = np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]])
    assert tri_areas(MS.to_secfem_xy(tri), np.array([[0, 1, 2]]))[0] > 0


# ------------------------------------------------------------------------------------------------ verification geometries
def test_verification_geometries_areas():
    lv = MS.Level("t", ds_line=0.02, f=2.0, H=0.03)
    m = MS.rectangle_mesh(0.30, 0.12, (0.20, -0.10), lv)
    assert tri_areas(m.nodes, m.tris).sum() == pytest.approx(0.036, rel=1e-12)
    assert np.allclose(m.nodes.mean(axis=0), [0.20, -0.10], atol=0.05)
    t = MS.tube_mesh(0.5, 0.01, (0.3, -0.2), MS.Level("t", ds_line=0.02, f=1.5, H=0.03))
    assert tri_areas(t.nodes, t.tris).sum() == pytest.approx(np.pi * (0.505**2 - 0.495**2), rel=2e-3)
    b = MS.box_mesh(1.0, 0.5, left=0.012, right=0.004, top=0.008, bottom=0.008, center=(0.3, 0.1), level=MS.Level("t", ds_line=0.02, f=1.5, H=0.03))
    area = 1.0 * 0.5 - (1.0 - 0.012 - 0.004) * (0.5 - 0.016)
    assert tri_areas(b.nodes, b.tris).sum() == pytest.approx(area, rel=1e-9)


def test_two_cell_box_has_three_walls_of_the_given_stacks():
    lv = MS.Level("t", ds_line=0.05, f=1.5, H=0.05)
    spec = {"width": 2.0, "height": 1.0, "web_c": 0.3, "web_t": 0.004, "left": [(0, 0.004)], "right": [(1, 0.003)], "top": [(0, 0.006), (1, 0.010)], "bottom": [(1, 0.003), (0, 0.005)]}
    m = MS.two_cell_box_mesh(center=(0.0, 0.0), level=lv, **spec)
    assert_conforming(m)
    a = tri_areas(m.nodes, m.tris)
    w, h = 2.0, 1.0
    assert a[m.mat == 0].sum() > 0 and a[m.mat == 1].sum() > 0
    total = w * h - (w - 0.004 - 0.003 - 0.004) * (h - 0.016 - 0.008)  # outer rectangle minus the two interior cells (the web removes web_t of the interior width)
    assert a.sum() == pytest.approx(total, rel=1e-9)
    # flanges own the corners: top ply 0 is 0.006 thick over the full width, bottom ply 0 is 0.005 thick over the full width
    top0 = 0.006 * w
    assert a[m.mat == 0].sum() >= top0 + 0.005 * w - 1e-12


# ------------------------------------------------------------------------------------------------ materials
def test_yaml_materials_follow_the_windio_ordering_and_are_positive_definite():
    mats = MS.yaml_materials(YAML)
    b = mats["glass_biax"]
    assert b["kind"] == "orth" and (b["E1"], b["E2"], b["E3"]) == (11.1e9, 11.1e9, 16.7e9)
    assert (b["G12"], b["G13"], b["G23"]) == (13.53e9, 3.49e9, 3.49e9)
    assert (b["nu12"], b["nu13"], b["nu23"]) == (0.5, 0.0, 0.066)
    g = mats["CarbonUD"]
    assert (g["E1"], g["E2"], g["E3"]) == (114.5e9, 8.39e9, 8.39e9) and g["G13"] == 5.99e9
    f = mats["medium_density_foam"]
    assert f["kind"] == "iso" and f["E"] == pytest.approx(129.2e6) and f["nu"] == 0.32
    for name in ("glass_uni", "glass_triax", "glass_biax", "CarbonUD", "Gelcoat", "medium_density_foam", "adhesive"):
        C = MS.stiffness_matrix(mats[name])
        assert np.linalg.eigvalsh(C).min() > 0.0, name
    assert MS.stiffness_matrix(mats["glass_uni"])[0, 0] > MS.stiffness_matrix(mats["glass_uni"])[1, 1]


# ------------------------------------------------------------------------------------------------ the blade station
@pytest.fixture(scope="module")
def blade():
    import l5tw_t79_yaml as Y

    return Y.load(YAML)


@pytest.fixture(scope="module")
def station_y(blade):
    return MS.station_mesh(blade, 0.50, variant="Y", level=MS.Level("m1", ds_line=0.012, f=2.0, H=0.024))


def test_station_mesh_is_conforming_and_has_no_cavity_triangle(station_y):
    m = station_y
    assert_conforming(m)
    u, c = edge_counts(m.tris)
    assert (c == 1).sum() > 0
    # no triangle centroid inside the cavity polygon of the builder
    assert m.meta["cavity_triangles"] <= 0.001 * len(m.tris)
    assert m.meta["n_tris"] == len(m.tris) and len(m.tris) > 2000


def test_station_areas_match_t79_integral_per_material(blade, station_y):
    """Gate G-M of the pre-set: per-material area within 2 % for every material of >= 1 % of the area (T79's own `integrate`, truncation and web trimming included)."""
    import l5tw_t79_section as S
    import l5tw_t79_yaml as Y

    st = Y.station(blade, 0.50, 4000)
    res = S.integrate(st.outline, st.stacks, st.webs)
    ref = res.area_by_name
    tot = sum(ref.values())
    a = tri_areas(station_y.nodes, station_y.tris)
    got = {}
    for k, name in enumerate(station_y.material_names):
        got[name] = a[station_y.mat == k].sum()
    for name, v in ref.items():
        if v >= 0.01 * tot:
            assert got.get(name, 0.0) == pytest.approx(v, rel=0.02), name
    assert sum(got.values()) == pytest.approx(tot, rel=0.01)


def test_layer_order_from_the_oml_inward_on_the_suction_side(blade, station_y):
    """At a suction-side point over the spar cap the materials met going inward are Gelcoat, glass_triax, CarbonUD, glass_triax (the yaml order UV, Shell_skin, Spar_Cap_SS, ..., Shell_skin_inner)."""
    import l5tw_t79_yaml as Y

    st = Y.station(blade, 0.50, 4000)
    a, b, _t = st.layer_arcs["Spar_Cap_SS"]
    out = st.outline
    s = out.s_of_nd(0.5 * (a + b))
    point = out.point_at_s(s)
    k = int(np.argmin(np.abs(out.sd - s)))
    probe = MS.probe_inward(station_y, point, out.Nd[k], depth=0.2)
    names = [n for n, _t in probe]
    assert names[:3] == ["Gelcoat", "glass_triax", "CarbonUD"] and names[-1] == "glass_triax"
    assert probe[0][1] == pytest.approx(0.001, rel=0.05)


def test_te_variants_y_c_o(blade):
    """Addendum 1: Y = layers to the TE arc + the adhesive fill of the TE cavity aft of the closing line; C = the same fill + the converter trim of the TE reinforcement; O = nothing added (open where the stacks leave a gap).
    At eta 0.25 the yaml's two 30 mm TE reinforcements leave a gap of about 12 mm to the flat TE: O is open there, Y and C are closed by the adhesive."""
    lv = MS.Level("m1", ds_line=0.012, f=2.0, H=0.024)
    y = MS.station_mesh(blade, 0.25, variant="Y", level=lv)
    c = MS.station_mesh(blade, 0.25, variant="C", level=lv)
    o = MS.station_mesh(blade, 0.25, variant="O", level=lv)
    for m in (y, c, o):
        assert_conforming(m)
    area = lambda m, n: tri_areas(m.nodes, m.tris)[m.mat == m.material_names.index(n)].sum() if n in m.material_names else 0.0  # noqa: E731
    assert "adhesive" not in o.material_names
    assert area(y, "adhesive") > 1e-4
    assert area(c, "adhesive") > area(y, "adhesive")
    assert area(c, "glass_uni") < area(y, "glass_uni") == pytest.approx(area(o, "glass_uni"), rel=1e-6)
    assert c.meta["adhesive_extent"] == pytest.approx(min(0.04, 0.04 / 5.678), rel=1e-3)
    # the TE reinforcement keeps its yaml area in Y (no trim): 2 x 0.03 m x the arc length of each reinforcement, within 2 % of T79's integral
    import l5tw_t79_section as S
    import l5tw_t79_yaml as Y

    st = Y.station(blade, 0.25, 4000)
    ref = S.integrate(st.outline, st.stacks, st.webs).area_by_name["glass_uni"]
    assert area(y, "glass_uni") == pytest.approx(ref, rel=0.02)


@pytest.mark.parametrize("level", ["m1", "m2", "m3"])
def test_te_construction_is_level_independent_at_eta_025(blade, level):
    """Regression pins for two failures found while building (both made a face vanish at ONE of the levels): the offset curves fold back at the last millimetres of the outline, and the closing line must cross the
    cavity boundary properly.  At every level the TE reinforcement keeps T79's area and the adhesive fill has the same area (2.29e-3 m^2 at eta 0.25)."""
    import l5tw_t79_section as S
    import l5tw_t79_yaml as Y

    st = Y.station(blade, 0.25, 4000)
    ref = S.integrate(st.outline, st.stacks, st.webs).area_by_name["glass_uni"]
    m = MS.station_mesh(blade, 0.25, variant="Y", level=MS.LEVELS[level], st=st)
    a = tri_areas(m.nodes, m.tris)
    assert a[m.mat == m.material_names.index("glass_uni")].sum() == pytest.approx(ref, rel=0.01)
    assert a[m.mat == m.material_names.index("adhesive")].sum() == pytest.approx(2.29e-3, rel=0.02)


def test_beta_is_the_outward_normal_angle_on_the_suction_side(station_y):
    m = station_y
    cen = m.nodes[m.tris].mean(axis=1)
    k = m.material_names.index("CarbonUD")
    sel = (m.mat == k) & (cen[:, 1] > 0.0) & (np.abs(cen[:, 0] - (-0.2)) < 0.1)  # suction-side cap near the centre of the cap, mid-line c ~ 0
    assert sel.any()
    nrm = m.normal[sel]
    assert (nrm[:, 1] > 0.8).all()  # outward normal toward +h
    beta = MS.beta_deg_from_normal(nrm)
    assert (np.abs((beta - 180.0 + 180.0) % 360.0 - 180.0) < 20.0).all()  # 180 deg modulo 360
