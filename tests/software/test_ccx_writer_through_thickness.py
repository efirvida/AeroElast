"""``write_ccx_mesh(..., through_thickness=...)``: the through-thickness constitutive law of the CalculiX deck
(odd/tasks/l3-cross-model-multiblade.md, S14, T18a; user decision L37).

The shell elements of AeroElast are plane stress; CalculiX expands S8R to 3D solids, so the E3 / nu13 / nu23 of an orthotropic card add in-plane
stiffness.  ``through_thickness="3d"`` (default) writes the decks exactly as before this keyword existed; ``"plane_stress"`` scales E3 of every
engineering-constants card by ``PLANE_STRESS_E3_SCALE`` and nothing else.  This module pins

* default and explicit ``"3d"`` are byte-identical to the decks written before the keyword (SHA-256 of the .inp / .msh / .nam, captured from
  the base revision, five material branches: rust ply + rust equivalent laminate, python ply + python equivalent laminate, isotropic);
* ``"plane_stress"`` changes only the E3 field of the engineering-constants cards (all four branches), is the identity for isotropic cards,
  and leaves the .msh / .nam alone;
* anything else raises ``ValueError`` naming the allowed values, before any file is written.

It validates the writer, not a physical quantity; the physical evidence for the scale is the one cited in the writer docstring.
"""

from __future__ import annotations

import contextlib
import hashlib
import io
import re
from pathlib import Path

import numpy as np
import pytest

_ae = pytest.importorskip("_aeroelast", reason="Rust backend not available")

from aeroelast.core.laminate import Laminate, Ply  # noqa: E402
from aeroelast.core.material import IsotropicMaterial, OrthotropicMaterial  # noqa: E402
from aeroelast.core.mesh.entities import ElementSet, ElementType, MeshElement, Node, NodeSet  # noqa: E402
from aeroelast.core.mesh.io import writers  # noqa: E402
from aeroelast.core.mesh.io.writers import write_ccx_mesh  # noqa: E402
from aeroelast.core.mesh.model import MeshModel  # noqa: E402
from aeroelast.core.properties import CompositeShellProperty, ShellProperty  # noqa: E402

HEADER = "*ELASTIC, TYPE=ENGINEERING CONSTANTS"


def _mesh() -> MeshModel:
    """A 2x2 quad plate with a clamped edge and one element set."""
    Node._id_counter = 0
    MeshElement._id_counter = 0
    mesh = MeshModel()
    grid = {}
    for j in range(3):
        for i in range(3):
            node = Node([float(i), float(j), 0.0], geometric_node=False)
            mesh.add_node(node)
            grid[(i, j)] = node
    elements = []
    for j in range(2):
        for i in range(2):
            el = MeshElement(
                nodes=[grid[(i, j)], grid[(i + 1, j)], grid[(i + 1, j + 1)], grid[(i, j + 1)]],
                element_type=ElementType.quad,
            )
            mesh.add_element(el)
            elements.append(el)
    mesh.add_node_set(NodeSet("clamped", {n for n in mesh.nodes if np.isclose(n.y, 0.0)}))
    mesh.add_element_set(ElementSet("plate", set(elements)))
    return mesh


def _rust_props() -> dict:
    ud = _ae.OrthotropicMaterial(4.2e10, 1.23e10, 1.23e10, 3.47e9, 3.47e9, 3.47e9, 0.31, 0.31, 0.0908, 1920.0)
    core = _ae.OrthotropicMaterial(5.0e7, 5.0e7, 5.0e7, 1.677852e7, 1.677852e7, 1.677852e7, 0.49, 0.49, 0.49, 100.0)
    return {"plate": _ae.Laminate([_ae.Ply(ud, 0.004, 0.0), _ae.Ply(core, 0.010, 0.0), _ae.Ply(ud, 0.004, 45.0)], 5.0 / 6.0)}


def _py_props() -> dict:
    ud = OrthotropicMaterial("UD", (4.2e10, 1.23e10, 1.23e10), (3.47e9, 3.47e9, 3.47e9), (0.31, 0.31, 0.0908), 1920.0)
    core = OrthotropicMaterial("CORE", (5.0e7, 5.0e7, 5.0e7), (1.677852e7,) * 3, (0.49,) * 3, 100.0)
    return {"plate": CompositeShellProperty(laminate=Laminate([Ply(ud, 0.004, 0.0), Ply(core, 0.010, 0.0), Ply(ud, 0.004, 45.0)]))}


def _iso_props() -> dict:
    return {"plate": ShellProperty(material=IsotropicMaterial(name="STEEL", E=2.1e11, nu=0.3, rho=7800.0), thickness=0.01)}


#: case -> (properties factory, quadratic)
CASES = {
    "rust_quad": (_rust_props, True),
    "rust_linear": (_rust_props, False),
    "py_quad": (_py_props, True),
    "py_linear": (_py_props, False),
    "iso": (_iso_props, False),
}

#: SHA-256 of the (.inp, .msh, .nam) bytes written by the revision BEFORE ``through_thickness`` existed (same mesh, properties and arguments as ``_write``).
GOLDEN_SHA256 = {
    "rust_quad": ("c1b8c5540deaadcbc8a12886b5f72ea28ec72c6348ae45df5105d30cc1f83714", "e40ed2df57ae0657bd02790ad6f15e1b7e26c94889b7875da30197908c94d0aa", "5ee2ab7413eac406de04a6121f1059072e0125df7514423fc8908f09d3dc56b2"),
    "rust_linear": ("0612e633ce4fb8afb27d1e16faf0bacfcadb6434229b9e0544e574386f9bc959", "da9a81f712ea0e1a49353ad0417aaf7cd33029d139820614cc1b988ad557ade0", "2336f2b7064c220a595b2cd731c33a53d2417d9edfcd6380cb91117a9c675bb0"),
    "py_quad": ("c8818cbd0738418744b55334baed3546793ac6eb1df47cacd35178e9e260de0b", "e40ed2df57ae0657bd02790ad6f15e1b7e26c94889b7875da30197908c94d0aa", "5ee2ab7413eac406de04a6121f1059072e0125df7514423fc8908f09d3dc56b2"),
    "py_linear": ("c60cdcbb5ab1a1502debafb1231d203349461f234d374dc5c3c7d7169ff15e32", "da9a81f712ea0e1a49353ad0417aaf7cd33029d139820614cc1b988ad557ade0", "2336f2b7064c220a595b2cd731c33a53d2417d9edfcd6380cb91117a9c675bb0"),
    "iso": ("b784a547aa42f1723bb3f371bdb9e64af857b8ef61df32dfdb54c2ed1292051f", "da9a81f712ea0e1a49353ad0417aaf7cd33029d139820614cc1b988ad557ade0", "af7fc134e00cf103b704bebcc6b0ea72ee5de6c0fef7a0815663a26e3143f42d"),
}


def _write(case: str, tmp_path: Path, **kwargs) -> Path:
    factory, quadratic = CASES[case]
    inp = tmp_path / "d.inp"
    with contextlib.redirect_stdout(io.StringIO()):
        write_ccx_mesh(
            _mesh(), str(inp), properties=factory(), boundary_nodeset="clamped", solver_type="Modal",
            num_modes=3, quadratic=quadratic, span_direction=(0.0, 1.0, 0.0), **kwargs,
        )
    return inp


def _digests(inp: Path) -> tuple[str, str, str]:
    return tuple(hashlib.sha256(inp.with_suffix(s).read_bytes()).hexdigest() for s in (".inp", ".msh", ".nam"))


def _cards(text: str) -> list[list[float]]:
    """The nine constants of every engineering-constants card, in file order."""
    lines = text.split("\n")
    out = []
    for i, ln in enumerate(lines):
        if ln.strip() == HEADER:
            out.append([float(x) for x in (lines[i + 1] + "," + lines[i + 2]).split(",") if x.strip()])
    return out


@pytest.mark.parametrize("case", sorted(CASES))
def test_default_is_byte_identical_to_the_pre_keyword_deck(case, tmp_path):
    assert _digests(_write(case, tmp_path)) == GOLDEN_SHA256[case]


@pytest.mark.parametrize("case", sorted(CASES))
def test_explicit_3d_is_byte_identical_to_the_pre_keyword_deck(case, tmp_path):
    assert _digests(_write(case, tmp_path, through_thickness="3d")) == GOLDEN_SHA256[case]


def test_plane_stress_scale_is_the_documented_one():
    assert writers.PLANE_STRESS_E3_SCALE == 1.0e-3
    assert writers.THROUGH_THICKNESS_LAWS == ("3d", "plane_stress")


@pytest.mark.parametrize("case", ["rust_quad", "rust_linear", "py_quad", "py_linear"])
def test_plane_stress_scales_only_e3_of_every_engineering_constants_card(case, tmp_path):
    base_dir, ps_dir = tmp_path / "b", tmp_path / "p"
    base_dir.mkdir()
    ps_dir.mkdir()
    base = _write(case, base_dir, through_thickness="3d").read_text()
    ps = _write(case, ps_dir, through_thickness="plane_stress").read_text()
    c3, cp = _cards(base), _cards(ps)
    assert len(c3) == len(cp) >= 3  # ply cards (python: one per distinct material) and the equivalent-laminate card
    for a, b in zip(c3, cp, strict=True):
        assert b[2] == pytest.approx(a[2] * 1.0e-3, rel=1e-5)  # E3 -> plane-stress limit
        assert b[:2] == a[:2] and b[3:] == a[3:]  # E1, E2, nu12, nu13, nu23, G12, G13, G23 as the 3D law wrote them
    # every other byte of the deck is the same: replace the E3 field and the texts agree
    pat = re.compile(r"^([^,\n]+, [^,\n]+, )([^,\n]+)(, .*)$")
    restored = []
    for ln, ref in zip(ps.split("\n"), base.split("\n"), strict=True):
        m, r = pat.match(ln), pat.match(ref)
        restored.append(m.group(1) + r.group(2) + m.group(3) if m and r and m.group(1) == r.group(1) else ln)
    assert "\n".join(restored) == base


@pytest.mark.parametrize("case", ["rust_quad", "py_quad"])
def test_plane_stress_changes_neither_the_mesh_nor_the_sets(case, tmp_path):
    ps = _digests(_write(case, tmp_path, through_thickness="plane_stress"))
    assert ps[1:] == GOLDEN_SHA256[case][1:]
    assert ps[0] != GOLDEN_SHA256[case][0]


def test_isotropic_cards_are_unchanged_by_plane_stress(tmp_path):
    assert _digests(_write("iso", tmp_path, through_thickness="plane_stress")) == GOLDEN_SHA256["iso"]


@pytest.mark.parametrize("bad", ["", "3D", "plane-stress", "planestress", None, 3])
def test_unknown_law_raises_naming_the_allowed_values_and_writes_nothing(bad, tmp_path):
    with pytest.raises(ValueError, match=r"through_thickness .*'3d'.*'plane_stress'"):
        _write("rust_quad", tmp_path, through_thickness=bad)
    assert list(tmp_path.iterdir()) == []
