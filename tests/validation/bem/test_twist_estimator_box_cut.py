"""``bem.twist_estimator: box_cut``: the section rotation of the box between the shear webs, continued to the tip.

Definition, limits and the criteria C1 - C7 quoted here: ``odd/tasks/box-twist-read.md`` (written before any measurement).

The synthetic blade is tapered, pretwisted and prebent, with node rows that are not perpendicular to the span.  Its two webs start
from one line near the root and end before the tip, as on the IEA 15 MW blade.  The taper is linear and the pretwist is constant
outboard of the web end, so the window at the capped tip falls on mesh lines and exact results can be asked for.
"""

from __future__ import annotations

import logging
import types

import numpy as np
import pytest

pytest.importorskip("ccblade", reason="ccblade not installed (pip install -e '.[bem]')")
pytest.importorskip("_aeroelast", reason="Rust backend not available")

from aeroelast.core.config import BEMConfig  # noqa: E402
from aeroelast.core.mesh.entities import ElementSet, ElementType, MeshElement, Node  # noqa: E402
from aeroelast.core.mesh.model import MeshModel  # noqa: E402
from aeroelast.solvers.bem import fsi_participant as fp  # noqa: E402
from aeroelast.solvers.bem.box_cut import BoxCut  # noqa: E402

LENGTH, N_ROWS = 20.0, 41  # node rows every 0.5 m
WEB_START_ROW, WEB_FULL_ROW, WEB_END_ROW = 2, 5, 32  # webs from z 1.0 m, apart from z 2.5 m, end at z 16 m
X_HALF = [-1.5, -1.1, -0.7, -0.35, 0.0, 0.35, 0.6]  # interior columns of one surface, between the trailing (-2) and leading edge (+0.8)
AFT, FORE = 4, 6  # columns of the web junctions (x0 = -0.35, +0.35) in ``[-2, *X_HALF, 0.8]``
N_RING = 2 * len(X_HALF) + 2
EXACT = 1e-12  # rad (C1, C3)
SMOOTH = np.radians(0.01)  # C4a
CENTRES = np.array([0.0, 0.8, 1.7, 3.3, 6.1, 9.4, 12.2, 14.9, 15.6, 16.3, 17.0, 17.7, 18.4, 19.1, 19.7])
OUTBOARD = CENTRES > 16.0
SPAN, NORMAL = np.array([0.0, 0.0, 1.0]), np.array([0.0, 1.0, 0.0])


def _scale(z):
    return 1.0 - 0.7 * z / LENGTH


def _pretwist(z):
    return np.radians(12.0) * np.clip(1.0 - z / 14.0, 0.0, None) ** 2


def _prebend(z):
    return -1.5 * (z / LENGTH) ** 2


def _place(x0, y0, z):
    c, s = np.cos(_pretwist(z)), np.sin(_pretwist(z))
    return np.array([_scale(z) * (c * x0 - s * y0), _scale(z) * (s * x0 + c * y0) + _prebend(z), z])


def _thickness(x0):
    return 0.35 * np.sqrt(max((x0 + 2.0) * (0.8 - x0), 0.0)) / 1.4


def _blade(webs: bool = True, tip_cap: bool = True):
    """``(full mesh, coupling mesh)``; ring node ``j`` of row ``k`` is coupling node ``k * N_RING + j`` (trailing edge, upper, leading edge, lower)."""
    columns = [-2.0, *X_HALF, 0.8, *reversed(X_HALF)]
    rows, webs_in = [], {}
    for k in range(N_ROWS):
        ring = []
        for j, x0 in enumerate(columns):
            wobble = 0.0 if k in (0, N_ROWS - 1) else 0.08 * np.sin(2.0 * np.pi * j / N_RING + 0.7 * k)
            z = LENGTH * k / (N_ROWS - 1) + wobble
            x = x0
            if k < WEB_FULL_ROW and x0 in (-0.35, 0.35):  # the junction columns leave one line, as the web roots do
                x = x0 * max(k - WEB_START_ROW + 0.2, 0.2) / (WEB_FULL_ROW - WEB_START_ROW + 0.2)
            ring.append(Node(list(_place(x, _thickness(x) * (1.0 if j <= len(X_HALF) else -1.0), z))))
        rows.append(ring)
        if WEB_START_ROW <= k <= WEB_END_ROW:
            webs_in[k] = [Node(list(0.5 * (np.asarray(ring[c].coords) + np.asarray(ring[N_RING - c].coords)))) for c in (AFT, FORE)]
    skin, web = [], []
    for k in range(N_ROWS - 1):
        lo, hi = rows[k], rows[k + 1]
        for j in range(N_RING):
            m = (j + 1) % N_RING
            if (j + k) % 5 == 0:
                skin += [MeshElement([lo[j], lo[m], hi[m]], ElementType.triangle), MeshElement([lo[j], hi[m], hi[j]], ElementType.triangle)]
            else:
                skin.append(MeshElement([lo[j], lo[m], hi[m], hi[j]], ElementType.quad))
        if webs and k in webs_in and k + 1 in webs_in:
            for c, a, b in zip((AFT, FORE), webs_in[k], webs_in[k + 1], strict=True):
                web.append(MeshElement([lo[c], a, b, hi[c]], ElementType.quad))
                web.append(MeshElement([a, lo[N_RING - c], hi[N_RING - c], b], ElementType.quad))
    tip = rows[-1]
    cap = [MeshElement([tip[j], tip[j + 1], tip[N_RING - j - 1], tip[N_RING - j]], ElementType.quad) for j in range(1, len(X_HALF))]
    nodes = [n for ring in rows for n in ring] + ([n for pair in webs_in.values() for n in pair] if webs else [])
    full = MeshModel(nodes=nodes, elements=skin + web + (cap if tip_cap else []))
    full.add_element_set(ElementSet(name="shell", elements=set(skin)))
    if tip_cap:
        full.add_element_set(ElementSet(name="TipCapEls", elements=set(cap)))
    if webs:
        full.add_element_set(ElementSet(name="allWebEls", elements=set(web)))
    return full, full.subset_to_nodes([n.id for ring in rows for n in ring])


def _participant(cfg, webs: bool = True, tip_cap: bool = True):
    """What the twist reads need of a participant: one strip per entry of ``CENTRES``, its read ring the nearest node row."""
    full, coupling = _blade(webs, tip_cap)
    p = object.__new__(fp.BEMFSIParticipant)
    p._bem_cfg = dict(cfg)
    p._mesh, p._viz_mesh = coupling, full
    p._ref_coords = coupling.coords_array.copy()
    p._span_dir, p._normal_dir = SPAN, NORMAL
    p._mesh_span = p._ref_coords @ SPAN
    row = np.rint(CENTRES / LENGTH * (N_ROWS - 1)).astype(int)
    p._strip_node_indices = p._strip_ring_indices = [np.arange(N_RING * k, N_RING * (k + 1)) for k in row]
    p._projector = types.SimpleNamespace(_strip_ring_groups=[[np.arange(N_RING)] for _ in row])
    p._strip_centres = CENTRES.copy()
    p._ref_r, p._ref_twist = CENTRES + 3.0, np.linspace(0.2, 0.01, len(CENTRES))
    p._twist_mesh_to_bem = -1.0
    p._strip_span = np.array([p._mesh_span[i].mean() for i in p._strip_node_indices])
    p._root_span = -1.0
    p._skin_edges = fp.skin_wall_edges(coupling)
    p._ring_weight_cache = {}
    p._init_twist_estimator()
    return p


def _reads(p, u):
    table = p._section_kinematics_table(u)
    return np.array([p._strip_rotation(u, k, table) for k in range(len(CENTRES))])


def _section_rotation_field(p, theta):
    """Every section turns as a rigid body by ``theta(z)`` about the span, around its own point of the prebent axis."""
    x, y, z = p._ref_coords.T
    return np.column_stack([-theta(z) * (y - _prebend(z)), theta(z) * x, np.zeros_like(z)])


def _panel_field(p, phi=0.05):
    """The trailing panel (aft of the rear web junctions) turned by ``phi`` about the junction line of its surface; the rest at rest."""
    u = np.zeros_like(p._ref_coords)
    for k in range(N_ROWS):
        for sign in (1, -1):
            hinge = k * N_RING + (sign * AFT) % N_RING
            for j in range(AFT):
                i = k * N_RING + (sign * j) % N_RING
                d = p._ref_coords[i] - p._ref_coords[hinge]
                share = 0.5 if j == 0 else 1.0  # the trailing edge belongs to both surfaces
                u[i] += share * phi * np.array([-d[1], d[0], 0.0])
    return u


@pytest.fixture(scope="module")
def box():
    return _participant({"twist_estimator": "box_cut"})


# -- C2: what every strip reads -------------------------------------------------------------------------------------
def test_every_strip_but_the_root_reads_the_box(box):
    assert box.box_cut_fallback_strips == (0,)
    assert (box.twist_estimator_effective, box.twist_estimator_reason) == ("box_cut", fp.TWIST_ESTIMATOR_REASON_KEY)
    assert box._strip_box_indices is None and box.flat_cut_fallback_strips == ()


# -- C1: rigid motions ----------------------------------------------------------------------------------------------
def test_rigid_motion_is_recovered_at_every_strip(box):
    theta = np.array([0.011, -0.023, 0.017])
    u = np.cross(theta, box._ref_coords - np.array([0.3, -0.2, 4.0])) + np.array([0.5, -0.1, 0.2])
    assert np.abs(_reads(box, u)[1:] - theta[2]).max() < EXACT
    about_span = np.cross(0.03 * SPAN, box._ref_coords)
    _, twist = box._compute_deformed_geometry(about_span)
    assert np.abs(twist - (box._ref_twist - 0.03)).max() < EXACT  # root strip included: the ring is exact for a rotation about the span


def test_each_section_turned_about_its_own_prebent_axis(box):
    """Not one rigid motion: the axis is curved and the element edges are straight, so this is held to C4a, not to round-off."""
    assert np.abs(_reads(box, _section_rotation_field(box, lambda z: 0.03 + 0.0 * z)) - 0.03).max() < SMOOTH


def test_box_strain_is_not_read_as_rotation(box):
    rng = np.random.default_rng(3)
    a = 1e-2 * rng.standard_normal((3, 3))
    assert np.abs(_reads(box, box._ref_coords @ (a + a.T))[1:]).max() < EXACT  # stretch and lozenge shear


# -- C3: trailing panel ---------------------------------------------------------------------------------------------
def test_trailing_panel_is_not_read(box):
    u = _panel_field(box)
    full = (box._strip_centres > 2.6)  # inboard the webs start from one line: the window there is a continuation
    assert np.abs(_reads(box, u)[full]).max() < EXACT
    whole_skin = _participant({"twist_estimator": "flat_cut"})
    assert np.abs(_reads(whole_skin, u)[full]).min() > 0.05 * 0.05  # the same field is read by the whole-skin fit


# -- C4: continuity -------------------------------------------------------------------------------------------------
def test_smooth_twist_has_no_step_where_the_webs_end(box):
    tip = np.radians(5.0)
    theta = lambda z: tip * (z / LENGTH) ** 2  # noqa: E731
    u = _section_rotation_field(box, theta) + _panel_field(box)
    reads = _reads(box, u)
    outer = CENTRES > 2.6
    box_end = _cut_of(box).box_end
    # up to box_end the imposed twist itself; beyond it the straight line between the two sections.  This blade leaves 27 % of its span to that line, the
    # IEA blade 6 %: there the line is within 0.01 deg of the same imposed twist (tools/boxread_eval.py, C4a on the real meshes)
    line = np.interp(CENTRES, [box_end, LENGTH], theta(np.array([box_end, LENGTH])))
    expected = np.where(CENTRES <= box_end, theta(CENTRES), line)
    assert np.abs(reads - expected)[outer].max() < SMOOTH
    assert np.abs(np.diff(reads) - np.diff(expected))[outer[1:] & outer[:-1]].max() < 2.0 * SMOOTH
    # box_skin on the same field: the strips without webs read the whole ring, a step the imposed twist does not have
    skin = _participant({"twist_estimator": "box_skin"})
    k = int(np.flatnonzero(OUTBOARD)[-1])
    assert k in skin.box_skin_fallback_strips
    assert abs(_reads(skin, u)[k] - theta(skin._strip_span[k])) > 10.0 * SMOOTH


def _cut_of(p):
    return BoxCut(p._ref_coords, fp.skin_corner_rows(p._mesh), fp.web_junction_edges(p._mesh, p._viz_mesh), SPAN, np.cross(NORMAL, SPAN), LENGTH)


def test_distortion_outboard_of_the_last_box_section_is_not_read(box):
    """C8: where the webs have ended the caps bend locally; only the two sections that hold their shape are read there."""
    cut = _cut_of(box)
    x, y, z = box._ref_coords.T
    bump = np.sin(np.pi * np.clip((z - cut.box_end - 0.6) / (LENGTH - 0.6 - cut.box_end - 0.6), 0.0, 1.0)) ** 2  # zero at both sections
    tilt = np.column_stack([np.zeros_like(z), 0.2 * bump * x, np.zeros_like(z)])  # the caps slope, the webless section does not turn as a body
    twist = lambda h: 0.01 + 0.002 * h  # noqa: E731
    u = _section_rotation_field(box, twist)
    assert np.abs(_reads(box, u + tilt) - _reads(box, u)).max() < EXACT
    middle = 0.5 * (cut.box_end + LENGTH)
    nodes, gains = cut._read(middle)
    assert abs(np.sum(gains * tilt[nodes])) > 0.05  # a cut there would read it


def test_read_is_continuous_in_height_at_every_change_of_rule(box):
    cut = _cut_of(box)
    x, y, z = box._ref_coords.T
    u = 1e-2 * np.column_stack([np.sin(3.0 * y + z), np.cos(2.0 * x + 0.5 * z), x * y])  # smooth, not affine: every wall reads something else
    value = lambda h: float(np.sum((op := cut.operator(h))[1] * u[op[0]]))  # noqa: E731
    first, last = cut.full_heights[0], cut.box_end
    row = z[N_RING * 20 + 3]  # a node height: an element enters the cut
    for h in (first, last, row, 17.3, LENGTH - 1e-6):
        assert abs(value(h + 1e-9) - value(h - 1e-9)) < 1e-8
    assert abs(value(last + 0.5) - value(last)) > 1e-5  # the field is not constant


def test_window_and_the_two_sections_of_the_outer_part(box):
    cut = _cut_of(box)
    np.testing.assert_allclose(cut.window(9.0)[:, 0], [_place(-0.35, s * _thickness(-0.35), 9.0)[0] for s in (-1, 1)], atol=2e-3)
    np.testing.assert_allclose(cut.window(LENGTH), _scale(LENGTH) * np.array([[-0.35, 0.35]] * 2), atol=1e-9)  # the capped tip: held chord fractions
    assert cut.full_heights[0] > 0.9 * LENGTH * (WEB_FULL_ROW - 1) / (N_ROWS - 1)  # the part where the webs diverge is not a box
    web_end = cut.full_heights[-1]
    assert abs(web_end - LENGTH * WEB_END_ROW / (N_ROWS - 1)) < LENGTH / (N_ROWS - 1)  # within one node row
    assert abs(web_end - cut.box_end - 2.8 * _scale(web_end)) < 1e-6  # one local chord
    assert cut.window(LENGTH + 5.0) is None and cut.operator(LENGTH + 5.0) is None


# -- C5 and the key -------------------------------------------------------------------------------------------------
def test_default_and_key():
    assert BEMConfig.__dataclass_fields__["twist_estimator"].default == "box_cut"
    assert fp.twist_estimator_mode({}) == fp.TWIST_ESTIMATOR_DEFAULT == "box_cut"
    assert fp.twist_estimator_mode({"twist_estimator": "box_cut"}) == "box_cut"
    with pytest.raises(ValueError, match="deformed_twist"):
        fp.twist_estimator_mode({"twist_estimator": "box_cut", "deformed_twist": False})


@pytest.mark.parametrize("cfg", [{"twist_estimator": "flat_cut"}, {"twist_estimator": "ring"}, {"twist_estimator": "box_skin"}])
def test_other_estimators_build_no_box_cut(cfg, monkeypatch):
    monkeypatch.setattr(fp.BEMFSIParticipant, "_init_box_cut", lambda self: pytest.fail("box_cut built without its key"))
    assert _participant(cfg).box_cut_fallback_strips == ()


def test_absent_key_is_the_explicit_box_cut_bit_for_bit():
    absent, explicit = _participant({}), _participant({"twist_estimator": "box_cut"})
    assert (absent.twist_estimator_effective, absent.twist_estimator_reason) == ("box_cut", fp.TWIST_ESTIMATOR_REASON_DEFAULT)
    assert absent.box_cut_fallback_strips == explicit.box_cut_fallback_strips
    for a, b in zip(absent._strip_cut_operators, explicit._strip_cut_operators, strict=True):
        assert (a is None) == (b is None)
        if a is not None:
            np.testing.assert_array_equal(a[0], b[0])
            np.testing.assert_array_equal(a[1], b[1])


@pytest.mark.parametrize(("missing", "word"), [({"webs": False}, "shear webs"), ({"tip_cap": False}, "TipCapEls")])
def test_absent_key_without_a_box_reads_the_flat_cut_by_name(missing, word, caplog):
    with caplog.at_level("WARNING"):
        absent = _participant({}, **missing)
    flat = _participant({"twist_estimator": "flat_cut"}, **missing)
    assert (absent.twist_estimator_effective, absent.twist_estimator_reason) == ("flat_cut", fp.TWIST_ESTIMATOR_REASON_NO_BOX)
    assert any("flat_cut is read instead" in r.getMessage() and word in r.getMessage() for r in caplog.records)
    assert absent.flat_cut_fallback_strips == flat.flat_cut_fallback_strips
    for a, b in zip(absent._strip_cut_operators, flat._strip_cut_operators, strict=True):
        assert (a is None) == (b is None)
        if a is not None:
            np.testing.assert_array_equal(a[1], b[1])


def test_blade_without_webs_is_refused():
    with pytest.raises(ValueError, match="shear webs"):
        _participant({"twist_estimator": "box_cut"}, webs=False)


def test_blade_without_a_tip_cap_is_refused():
    with pytest.raises(ValueError, match="TipCapEls"):
        _participant({"twist_estimator": "box_cut"}, tip_cap=False)


def test_one_web_is_not_a_box(box):
    edges = fp.web_junction_edges(box._mesh, box._viz_mesh)
    one = edges[np.isin(edges[:, 0] % N_RING, (AFT, N_RING - AFT))]
    with pytest.raises(ValueError, match="two shear webs"):
        BoxCut(box._ref_coords, fp.skin_corner_rows(box._mesh), one, SPAN, np.cross(NORMAL, SPAN), LENGTH)


def test_provenance_record_names_the_fallback_strip(box, tmp_path, caplog):
    import json

    box._output_folder = tmp_path
    box._write_twist_estimator_record()
    record = json.loads((tmp_path / "bem_twist_estimator.json").read_text())
    assert (record["effective"], record["fallback_strips"]) == ("box_cut", [0])
    with caplog.at_level(logging.WARNING):
        box._init_twist_estimator()
    assert sum("box_cut" in r.getMessage() and "[0]" in r.getMessage() for r in caplog.records) == 1
