"""S-4 (windIO v2 counterpart) — IEA 15 MW blade rotating modal vs OpenFAST BeamDyn p20.

First flap / first edge / second flap at 0 rpm and 7.56 rpm, ``REL_TOL = 0.05`` (the L3 ceiling).  The
K + K_G + K_SP formulation and the beam-projection mode classifier live in ``tools/run_s4_rotating_modal.py``; the
arbiter choice and every configuration decision are recorded in ``odd/tasks/validation-l3-b3-audit.md``
(the v1 test this file used to point at, ``tests/test_iea15mw_s4_rotating_modal.py``, no longer exists).

**References, stated as what they are** (``odd/tasks/l3-v2-closure.md`` S12, Log L22, L26, L42): both OpenFAST
references are *models*, not measurements -- the IEA 15 MW was never built -- so neither is "the truth" and this test
checks **consistency**, not physical validity.

* **Asserted: BeamDyn p20** (geometrically exact beam on the official v1.1 6x6 section matrices), the reference at the
  modelling level of this shell.  The shell also agrees with CalculiX S8R on the same mesh to 0.005-0.12 % (bracket A).
* **Printed: ElastoDyn MBC3**, with its gap to BeamDyn.  The two references disagree with *each other* by 6.5-8.7 % on
  1F / 1E / 2F, ElastoDyn always above: it is a Rayleigh-Ritz reduction on a polynomial mode basis, whose frequencies
  are upper bounds that rise with mode order.  A model that reproduces BeamDyn cannot sit within 5 % of ElastoDyn on 2F.
  Asserting both (as the B3 audit's C3 rule read, and as one revision of this file did) made the test fail for a
  property of a reference, so ElastoDyn is reported, not asserted.
* **The rated BeamDyn 1E target is printed, never asserted**: the same audit (:999) calls the rated BeamDyn in-plane
  frequency an in-plane artefact and excludes it.
* **Recorded configuration mismatch against the MBC3 reference**: the shell runs with ``rotation_center=0`` (blade root
  on the rotation axis, no hub radius) and no precone, while the MBC3 reference carries HubRad 3.97 m and
  PreCone -4 deg.  Measured size of that mismatch (K10.4, ``validation-l3-b3-audit.md:1357-1362``): hub 3.97 m vs
  hub 0 moves 1F +0.214 %, 1E +0.121 %, 2F +0.077 % -- known, quantified, and smaller than the residuals it would
  explain.  It is recorded, not silently fixed.
* The mode classifier's thresholds were calibrated on the element-size 0.25 mesh, so a change of mesh re-opens the
  classification, not only the frequencies.  The mesh actually built is printed by ``mesh_identity`` (rule 9).

What differs from v1 (odd/tasks/v2-validation-store.md, T6): the mesh and properties come from
``tests.support.v2_blade.build_v2_blade(0.25, skin_reference="mid")`` (windIO v2 mesher, official v2 YAML) instead of
``BladeMesh(...).generate(renumber="rcm")`` + ``build_rust_properties``. The v2 mesh provides ``RootNodes`` (the clamp),
``coords_array`` and ``mesh.nodes``, which is all ``assemble_rotating`` / ``classify_modes`` read, so the v1 tool
helpers are reused unchanged.

Marks: slow (blade eigen-solves, 24-32 min per run in v1). Not run as part of T6 (framework validation postponed);
the cheap ``test_v2_s4_assembly_smoke`` exercises builder + assembly + K only.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

petsc4py = pytest.importorskip("petsc4py", reason="PETSc not available")

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "tools"))
sys.path.insert(0, str(REPO_ROOT))

from tests.support.assertions import assert_relative_error  # noqa: E402

from run_s4_rotating_modal import (  # noqa: E402
    assemble_rotating,
    classify_modes,
    omega_from_rpm,
)

RPM_RATED = 7.56
ELEMENT_SIZE = 0.25

# Arbiter 1: OpenFAST v5.0.0 BeamDyn single member p20, official v1.1 deck, MBC3 collective; rated 1E from the
# BeamDyn driver (K10) -- printed only, the audit calls it an in-plane artefact (validation-l3-b3-audit.md:999).
_BD_TARGETS = {
    "parked": {"1st flap": 0.507082680, "1st edge": 0.693376286, "2nd flap": 1.480900161},
    "rotating": {"1st flap": 0.532003414, "1st edge": 0.699413448, "2nd flap": 1.508057474},
}

# Printed with its gap to BeamDyn (S12, L42): OpenFAST v5.0.0 ElastoDyn MBC3 (collective members), an assumed-modes reduction.
_ED_TARGETS = {
    "parked": {"1st flap": 0.544, "1st edge": 0.739, "2nd flap": 1.610},
    "rotating": {"1st flap": 0.5666, "1st edge": 0.7461, "2nd flap": 1.6372},
}

#: (family, arbiter) pairs that are printed instead of asserted, with the reason (S12).
_PRINTED_ONLY = {("rotating", "1st edge", "BeamDyn"): "in-plane artefact of the BeamDyn driver (audit :999)"}

REL_TOL = 0.05  # the L3 ceiling


def _build_assembly(element_size=ELEMENT_SIZE):
    from aeroelast.core.assembler import MeshAssembler
    from aeroelast.elements import ElementFamily
    from tests.support.v2_blade import build_v2_blade, mesh_identity

    mesh, props = build_v2_blade(element_size, skin_reference="mid")
    print(mesh_identity(mesh), flush=True)  # S8: trace every number to its mesh
    model = {
        "elements": {
            "element_family": ElementFamily.SHELL,
            "span_direction": (0.0, 0.0, 1.0),
            "properties": props,
        }
    }
    return MeshAssembler(mesh, model), mesh


def _family_frequency(freqs, modes, free, mesh, direction, order):
    """Return the n-th lowest mode frequency whose beam-projected motion is `direction`."""
    labels = classify_modes(mesh, modes, free)
    candidates = sorted(f for f, lab in zip(freqs, labels, strict=False) if lab == direction)
    if len(candidates) < order:
        raise AssertionError(f"only {len(candidates)} {direction} mode(s) found; need {order}")
    return float(candidates[order - 1])


def test_v2_s4_assembly_smoke():
    """Cheap fixture check (no eigen-solve): v2 builder + MeshAssembler + K, clamp set and mesh orientation."""
    import numpy as np

    asm, mesh = _build_assembly()
    assert asm.dofs_per_node == 6
    root = mesh.get_node_set("RootNodes").nodes
    assert len(root) > 0
    z = mesh.coords_array[:, 2]
    # the root ring sits at z ~ -0.017 m (mid-surface inset of the v2 skin), tip at ~ +117 m
    assert z.min() == pytest.approx(0.0, abs=0.05), "span must run along +z from the root"
    assert z.max() == pytest.approx(117.0, abs=1.0)
    rows, cols, vals = asm._rust.assemble_k()
    assert len(vals) > 0 and np.all(np.isfinite(np.asarray(vals)))
    assert omega_from_rpm(RPM_RATED) == pytest.approx(RPM_RATED * 2 * np.pi / 60)


def _measure_families(rpm):
    """Shell 1F/1E/2F [Hz] at `rpm`; every family and its comparison numbers are printed before any assertion,
    so a red family does not hide the ones after it (v1 kept the same order of evidence)."""
    key = "parked" if rpm == 0.0 else "rotating"
    asm, mesh = _build_assembly()
    freqs, modes, free = assemble_rotating(asm, mesh, omega_from_rpm(rpm), n_modes=12)
    out = {}
    for family, direction, order in [
        ("1st flap", "flap", 1),
        ("1st edge", "edge", 1),
        ("2nd flap", "flap", 2),
    ]:
        f_shell = _family_frequency(freqs, modes, free, mesh, direction, order)
        f_ed = _ED_TARGETS[key][family]
        f_bd = _BD_TARGETS[key][family]
        bd_note = _PRINTED_ONLY.get((key, family, "BeamDyn"))
        print(
            f"S-4 v2 {key} {family} [Hz]: shell {f_shell:.6f} | BeamDyn p20 {f_bd:.6f} ({f_shell / f_bd - 1:+.4%}, "
            f"{'printed only: ' + bd_note if bd_note else f'asserted, bound {REL_TOL:.0%}'}) | ElastoDyn MBC3 {f_ed:.6g} "
            f"({f_shell / f_ed - 1:+.4%}, printed; ElastoDyn vs BeamDyn {f_ed / f_bd - 1:+.4%})",
            flush=True,
        )
        out[family] = f_shell
    return out


def _assert_against_arbiters(key: str, family: str, f_shell: float, what: str) -> None:
    """BeamDyn asserted unless printed-only (the rated 1E); ElastoDyn printed by ``_measure_families`` (S12, L42)."""
    if (key, family, "BeamDyn") in _PRINTED_ONLY:
        return
    speed = "parked" if key == "parked" else "rated at 7.56 rpm"
    assert_relative_error(
        f_shell, _BD_TARGETS[key][family], tol=REL_TOL, kind="code",
        reference_name=f"OpenFAST v5.0.0 BeamDyn p20 (official v1.1 deck) {speed} {family}, Hz",
        what=f"{what} vs BeamDyn",
    )


@pytest.mark.slow
def test_v2_s4_parked_modal_vs_openfast():
    """Parked (0 rpm) 1F/1E/2F against BeamDyn p20; ElastoDyn printed with its gap to BeamDyn (S12)."""
    f = _measure_families(0.0)
    for family in ("1st flap", "1st edge", "2nd flap"):
        _assert_against_arbiters("parked", family, f[family], f"S-4 v2 parked {family}")


@pytest.mark.slow
def test_v2_s4_rated_modal_vs_openfast():
    """Rated (7.56 rpm) 1F/2F against BeamDyn p20; the rated BeamDyn 1E and every ElastoDyn value printed (S12)."""
    f = _measure_families(RPM_RATED)
    for family in ("1st flap", "1st edge", "2nd flap"):
        _assert_against_arbiters("rotating", family, f[family], f"S-4 v2 rated {family}")


@pytest.mark.slow
def test_v2_s4_centrifugal_stiffening_increases_first_flap():
    """The 1st flap frequency must rise from parked to rated rotor speed."""
    asm, mesh = _build_assembly()
    f_parked, modes_p, free_p = assemble_rotating(asm, mesh, 0.0, n_modes=8)
    f_rot, modes_r, free_r = assemble_rotating(asm, mesh, omega_from_rpm(RPM_RATED), n_modes=8)
    flap_p = _family_frequency(f_parked, modes_p, free_p, mesh, "flap", 1)
    flap_r = _family_frequency(f_rot, modes_r, free_r, mesh, "flap", 1)
    assert flap_r > flap_p, (
        f"centrifugal stiffening missing: 1st flap {flap_p:.4f} Hz (parked) -> {flap_r:.4f} Hz (7.56 rpm)"
    )
