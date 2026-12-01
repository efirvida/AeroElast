"""``l3xm_t3_common.deck_prefix`` opts in to the plane-stress through-thickness law of ``write_ccx_mesh`` (odd/tasks/l3-cross-model-multiblade.md,
S14, T18a, user L37: the writer keyword defaults to "3d", only the cross-model campaign asks for "plane_stress").  A recording fake writer for the
keyword plumbing, then the real writer on a 2x2 plate for the cards.  No solver, no CalculiX.
Run with ``scripts/aeroenv.sh python -m pytest tools/tests/test_l3xm_t18a_deck_prefix.py``."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

TOOLS = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(TOOLS))

import l3xm_t3_common as C  # noqa: E402  (puts the repository root on sys.path)

FAKE_DECK = "*MATERIAL, NAME=M\n*ELASTIC, TYPE=ENGINEERING CONSTANTS\n1, 1, 1, 0.3, 0.3, 0.3, 1, 1\n1\n**\n*BOUNDARY\nX, 1, 6, 0.0\n"


@pytest.fixture
def recorded(monkeypatch):
    """Replace ``write_ccx_mesh`` by a recorder that writes ``FAKE_DECK``; returns the list of keyword dicts it saw."""
    from aeroelast.core.mesh.io import writers

    calls = []

    def fake(mesh, filename, **kw):
        calls.append(kw)
        Path(filename).write_text(FAKE_DECK)

    monkeypatch.setattr(writers, "write_ccx_mesh", fake)
    return calls


def test_deck_prefix_asks_for_plane_stress_by_default(tmp_path, recorded):
    text = C.deck_prefix(object(), {}, tmp_path / "d.inp")
    assert [c["through_thickness"] for c in recorded] == ["plane_stress"]
    assert recorded[0]["quadratic"] is True and recorded[0]["boundary_nodeset"] == "RootNodes"  # the rest of the call is unchanged
    assert text == "*MATERIAL, NAME=M\n*ELASTIC, TYPE=ENGINEERING CONSTANTS\n1, 1, 1, 0.3, 0.3, 0.3, 1, 1\n1\n"  # cut before the comment lines that precede *BOUNDARY


def test_deck_prefix_override_reproduces_the_3d_law(tmp_path, recorded):
    C.deck_prefix(object(), {}, tmp_path / "d.inp", through_thickness="3d")
    assert [c["through_thickness"] for c in recorded] == ["3d"]


def test_deck_prefix_lets_the_writer_reject_an_unknown_law(tmp_path):
    pytest.importorskip("_aeroelast")
    with pytest.raises(ValueError, match="through_thickness"):
        C.deck_prefix(object(), {}, tmp_path / "d.inp", through_thickness="2d")


def test_deck_prefix_real_writer_default_is_the_plane_stress_cards_of_the_3d_deck(tmp_path):
    pytest.importorskip("_aeroelast")
    import contextlib
    import io

    from tests.software import test_ccx_writer_through_thickness as W

    mesh = W._mesh()
    mesh.add_node_set(type(mesh.get_node_set("clamped"))("RootNodes", set(mesh.get_node_set("clamped").nodes.values())))
    with contextlib.redirect_stdout(io.StringIO()):
        ps = C.deck_prefix(mesh, W._rust_props(), tmp_path / "a.inp")
        d3 = C.deck_prefix(mesh, W._rust_props(), tmp_path / "b.inp", through_thickness="3d")
    cps, c3 = W._cards(ps), W._cards(d3)
    assert len(cps) == len(c3) > 0
    for a, b in zip(c3, cps, strict=True):
        assert b[2] == pytest.approx(a[2] * 1.0e-3, rel=1e-5)
        assert b[:2] == a[:2] and b[3:] == a[3:]
