"""V-02 (windIO v2 mesher) — IEA 15 MW RWT: blade natural frequencies (modal validation).

v2 counterpart of tests/validation/blade/test_iea15mw_v02_natural_frequencies.py: same references, metric and
tolerances; only the mesh source differs (tests.support.v2_blade.build_v2_blade, es 0.25, mid-surface).

Validates that the assembled FEM model (MITC shell elements, full IEA 15 MW
blade geometry) reproduces the reference natural frequencies from the NREL
report and ElastoDyn input file.

Reference:
  [R1] NREL/TP-5000-75698, Table 5-2
  [R4] IEA-15-240-RWT_ElastoDyn_blade.dat, section "BLADE MODE SHAPES"

Approach:
  1. Assemble K and M from the blade mesh (parked, clamped root, no rotation).
  2. Solve the generalised eigenvalue problem K·φ = λ·M·φ.
  3. Identify 1F / 1E / 2F **by mode shape** and compare them against the reference.

Tolerance: ±5 % on each natural frequency, the L3 ceiling.

**Reference limitation and mode identification** (``odd/tasks/l3-v2-closure.md`` S12, Log L4 and L15):

* **This reference cannot arbitrate this blade.** NREL/TP-5000-75698 Table 5-2 describes the IEA-15 **v1.0** blade,
  while the yaml and every OpenFAST deck used here are **v1.1**.  The group was dropped from L3 by the maintainer on
  2026-10-26 and its rows are kept on no level (``docs/validation/levels.yaml:97-100``).  The substitute evidence for
  the same quantity against the v1.1 deck is S-4 parked (group 40): 1F 2.24 %, 1E 1.25 %, 2F 0.04 %.  It stays dropped;
  no mesh and no estimator can repair a reference that describes another blade.
* **Modes are identified by shape**, with the same ``classify_modes`` beam projection S-4 uses, instead of "the
  frequency nearest the reference value".  The old ``_closest`` over 10 modes could silently return a local panel mode
  as a beam mode, and a classification failure now raises instead of passing quietly.
* **2F is no longer hidden behind an ``xfail``**: its residual is printed and asserted against the L3 ceiling.  The old
  "converged ~6 % shell-vs-beam validity limit" (10.39 / 6.86 / 6.33 % at element sizes 1.0 / 0.5 / 0.25) was **a
  different mode**: ``_closest`` and ``tools/v02_modal_convergence.py`` picked the frequency nearest 1.659 Hz.  Identified
  by shape, the shell 2F is 1.4807 Hz on N20, which matches the official v1.1 BeamDyn deck's parked 2F (1.4809 Hz) to
  0.02 % (L26).  The 2F residual against this report (~10.7 %) is therefore the v1.0-vs-v1.1 reference difference, not a
  shell-vs-beam limit.

Marks:
  - ``slow``: assembling + solving the full blade modal problem takes ~30 s
  - Requires PETSc/SLEPc and the Rust extension.
"""

from __future__ import annotations

import pytest

from tests.support.assertions import assert_relative_error

petsc4py = pytest.importorskip("petsc4py", reason="PETSc not available")
slepc4py = pytest.importorskip("slepc4py", reason="SLEPc not available")

# ---------------------------------------------------------------------------
# Reference natural frequencies
# Source: [R1] NREL/TP-5000-75698 Table 5-2; [R4] ElastoDyn_blade.dat
# ---------------------------------------------------------------------------
_REF_F1_FLAP = 0.5585  # Hz — 1st flapwise  [R1][R4]
_REF_F2_FLAP = 1.659  # Hz — 2nd flapwise  [R1][R4]
_REF_F1_EDGE = 0.6406  # Hz — 1st edgewise  [R1][R4]
_REF_F2_EDGE = 2.167  # Hz — 2nd edgewise  [R1]
_FREQ_TOL = 0.05  # ±5 % relative tolerance (flap modes)
#: modes solved before classification; the beam families must be inside this window (S12)
_N_MODES = 14
_FREQ_TOL_EDGE = 0.05  # ±5 % — L3 ceiling; the former 10 % (ADJ-1032) is withdrawn, see ADJ-1034

# Expected structural damping (for reference, not directly tested here)
# Source: [R4] BldFlDmp1 = BldFlDmp2 = BldEdDmp1 = 0.48 %
_DAMP_RATIO = 0.0048


def _rel_err(computed, reference):
    return abs(computed - reference) / reference


@pytest.mark.slow
class TestV2BladeNaturalFrequencies:
    """V-02 — blade-alone modal analysis against IEA 15 MW reference [R1][R4].

    The blade is clamped at the root (all 6 DOFs fixed) and free at the tip.
    No rotation, no aerodynamic loads.
    """

    @pytest.fixture(scope="class")
    def families_hz(self):
        """1F / 1E / 2F [Hz] of the parked blade, identified by mode shape (S12)."""
        import sys

        from aeroelast.core.assembler import MeshAssembler
        from aeroelast.elements import ElementFamily

        from tests.support.paths import REPO_ROOT
        from tests.support.v2_blade import build_v2_blade, mesh_identity

        sys.path.insert(0, str(REPO_ROOT / "tools"))
        from run_s4_rotating_modal import assemble_rotating, classify_modes

        mesh, properties = build_v2_blade(element_size=0.25, skin_reference="mid")
        print(mesh_identity(mesh), flush=True)  # S8: trace every number to its mesh
        model = {"elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0),
                              "properties": properties}}
        # omega = 0: K_G and K_SP vanish, so this is the parked problem the reference describes, solved by the same
        # machinery as S-4 so the two anchors identify modes identically.
        freqs, modes, free = assemble_rotating(MeshAssembler(mesh, model), mesh, 0.0, n_modes=_N_MODES)
        labels = classify_modes(mesh, modes, free)
        out = {}
        for family, direction, order in (("1st flap", "flap", 1), ("1st edge", "edge", 1), ("2nd flap", "flap", 2)):
            candidates = sorted(f for f, lab in zip(freqs, labels, strict=False) if lab == direction)
            if len(candidates) < order:
                raise AssertionError(
                    f"only {len(candidates)} {direction} mode(s) classified among {_N_MODES} modes; need {order}. "
                    f"Labels: {list(labels)}"
                )
            out[family] = float(candidates[order - 1])
        print("V-02 v2 parked families [Hz]: "
              + ", ".join(f"{k} {v:.6f}" for k, v in out.items())
              + f" | {len(freqs)} modes solved, labels {list(labels)}", flush=True)
        return out

    # ------------------------------------------------------------------
    # Tests
    # ------------------------------------------------------------------

    def test_1st_flapwise_frequency(self, families_hz):
        """1st flapwise vs 0.5585 Hz [R1][R4], identified by shape; the reference is the v1.0 blade (see module doc)."""
        f = families_hz["1st flap"]
        print(f"V-02 v2 1st flap {f:.6f} Hz vs [R1] {_REF_F1_FLAP:.4f} Hz ({_rel_err(f, _REF_F1_FLAP):.4%}, "
              f"bound {_FREQ_TOL:.0%}); reference describes the v1.0 blade, group dropped from L3", flush=True)
        assert_relative_error(
            f,
            _REF_F1_FLAP,
            tol=_FREQ_TOL,
            kind="paper",
            reference_name="NREL/TP-5000-75698 Table 5-2, 1st flapwise [R1]",
            what="1st flapwise natural frequency [Hz]",
        )

    def test_1st_edgewise_frequency(self, families_hz):
        """1st edgewise vs 0.6406 Hz [R1][R4], identified by shape.

        The bound is the L3 ceiling (maintainer rule 2026-10-16). It was 10 %, justified by the spread between six
        blade models in Zhou et al. 2025 Table 3 (ADJ-1032); that spread is not an uncertainty on this reference value
        and was cited after the number was known, so the 10 % is withdrawn (ADJ-1034,
        docs/validation/adjudications/32-blade_v02_natural_frequencies.yaml) and the test is red by design. The
        reference itself describes the v1.0 blade while the decks are v1.1, so it cannot arbitrate this blade either
        way; S-4 parked against the v1.1 deck is the substitute evidence (1E 1.25 %).
        """
        f = families_hz["1st edge"]
        print(f"V-02 v2 1st edge {f:.6f} Hz vs [R1] {_REF_F1_EDGE:.4f} Hz ({_rel_err(f, _REF_F1_EDGE):.4%}, "
              f"bound {_FREQ_TOL_EDGE:.0%}); red by design, see the docstring", flush=True)
        assert_relative_error(
            f,
            _REF_F1_EDGE,
            tol=_FREQ_TOL_EDGE,
            kind="paper",
            reference_name="NREL/TP-5000-75698 Table 5-2, 1st edgewise [R1]",
            what="1st edgewise natural frequency [Hz]",
        )

    def test_2nd_flapwise_frequency(self, families_hz):
        """2nd flapwise vs the 1.659 Hz reference [R1], identified by shape, asserted, not xfailed (S12).

        The shell 2F identified by shape matches the official v1.1 BeamDyn deck's parked 2F to 0.02 % (L26 of
        odd/tasks/l3-v2-closure.md); the residual against this table is the v1.0-vs-v1.1 reference difference.  The
        "converged 6.33 % shell-vs-beam validity limit" this docstring used to quote was a different mode, picked by
        nearest frequency.
        """
        f = families_hz["2nd flap"]
        err = _rel_err(f, _REF_F2_FLAP)
        print(f"V-02 v2 2nd flap {f:.6f} Hz vs [R1] {_REF_F2_FLAP:.4f} Hz ({err:.4%}, bound {_FREQ_TOL:.0%}); "
              f"reference describes the v1.0 blade; the shape-identified 2F matches the v1.1 BeamDyn deck (L26)", flush=True)
        assert err < _FREQ_TOL, (
            f"2nd flap: {f:.4f} Hz vs ref {_REF_F2_FLAP:.4f} Hz (err={err:.1%}, tol={_FREQ_TOL:.0%}); "
            "the v1.0 reference describes another blade revision; against the v1.1 BeamDyn deck this 2F is 0.02 % (L26)"
        )
