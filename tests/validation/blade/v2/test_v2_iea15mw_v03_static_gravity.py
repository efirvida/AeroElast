"""V-03 on the windIO v2 blade: integrated mass and parked gravity response (v2 counterpart of group 41).

Same references, metrics and tolerances as ``tests/test_iea15mw_v03_static_gravity.py``:

**Configuration, stated because rule 9 of AGENTS.md requires it** (``odd/tasks/l3-v2-closure.md`` S8, S11, Log L16):

* **mass is validated against one reference**, the official **v1.1 BeamDyn deck** M11 integral over the reference-axis
  arc length (~66,997 kg), the same reference V-05 uses and the same blade revision as every other reference in L3.
  Until the L3 v2 closure this test asserted against the IEA tabular xlsx figure (67,921 kg) while V-05 asserted
  against the deck: two references 1.4 % apart for the same quantity, so a shell mass could pass one and fail the
  other.  The xlsx figure is now a printed cross-check; its blade revision is not established in this repository and
  NREL/TP-5000-75698 is known to describe the v1.0 blade (Log L4), so it must not arbitrate.
* **the root-reaction check is an equilibrium self-check, not a validation**: both sides come from the same assembled
  M, so it can only catch an assembly or BC error.  It is named and printed as such.
* **the tip edgewise deflection is a printed consistency check** against the OpenFAST BeamDyn LC1 gravity value that
  S-2 asserts (-2.2314828 m).  The real gravity comparison against an external reference is S-2 LC1; repeating it here
  with a second band would duplicate it, and the old [1.2, 4.0] m band had no stated origin.
* the mesh is whatever ``build_v2_blade`` resolves, including the ``V2_BLADE_*`` overrides, printed by
  ``mesh_identity``.
See docs/validation/_pending/66-v2_blade_total_mass/NOTES.md.
"""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

pytest.importorskip("petsc4py", reason="PETSc not available")

from tests.support.assertions import assert_relative_error  # noqa: E402
from tests.support.paths import REPO_ROOT  # noqa: E402
from tests.support.v2_blade import build_v2_blade, mesh_identity  # noqa: E402

#: printed cross-check only (S11): IEA-15-240-RWT_tabular.xlsx, Overview; blade revision not established here.
_BLADE_MASS_XLSX_KG = 67_921.0
#: OpenFAST BeamDyn p60 LC1 gravity tip uy [m], the value S-2 asserts (``_BD_STATIC_UY["LC1_gravity"]``).
_BD_LC1_TIP_UY_M = -2.2314828
_G = 9.81
_REACTION_TOL = 0.02
_MASS_TOL = 0.05  # L3 ceiling, identical to v1
ELEMENT_SIZE = 0.25
SKIN_REFERENCE = "mid"


def _model(properties):
    from aeroelast.elements import ElementFamily

    return {
        "elements": {
            "element_family": ElementFamily.SHELL,
            "span_direction": (0.0, 0.0, 1.0),
            "properties": properties,
        },
    }


@pytest.mark.slow
class TestStaticGravityDeflectionV2:
    """V-03a on the v2 blade: clamped root, horizontal, gravity -Y."""

    @pytest.fixture(scope="class")
    def static_result(self):
        from scipy.sparse import coo_matrix

        from aeroelast.core.bc import BodyForce, DirichletCondition
        from aeroelast.elements import ElementFamily
        from aeroelast.solvers.elasticity.static_linear import StaticLinearSolver

        mesh, properties = build_v2_blade(ELEMENT_SIZE, skin_reference=SKIN_REFERENCE)
        print(mesh_identity(mesh), flush=True)  # S8: trace every number to its mesh
        cfg = {
            "solver": {},
            "elements": {
                "element_family": ElementFamily.SHELL,
                "span_direction": (0.0, 0.0, 1.0),
                "properties": properties,
            },
        }
        solver = StaticLinearSolver(mesh, cfg)
        dpn = solver.domain.dofs_per_node
        root_ids = sorted(mesh.get_node_set("RootNodes").nodes.keys())
        idx = mesh.node_id_to_index
        root_dofs = sorted([idx[n] * dpn + d for n in root_ids for d in range(dpn)])
        solver.add_dirichlet_conditions([DirichletCondition(root_dofs, 0.0)])
        solver.add_body_forces([BodyForce([0.0, -_G, 0.0])])
        u = solver.solve()

        coords = mesh.coords_array
        tip = int(np.argmax(coords[:, 2]))
        tip_disp = u[tip * dpn : tip * dpn + dpn]

        m_rows, _, m_vals = solver.domain._rust.assemble_m()
        mass = float(np.asarray(m_vals)[np.asarray(m_rows) % dpn == 0].sum())

        k_rows, k_cols, k_vals = solver.domain._rust.assemble_k()
        n_dof = solver.domain.dofs_count
        K = coo_matrix((k_vals, (k_rows, k_cols)), shape=(n_dof, n_dof)).tocsr()
        react = (K @ u - solver._build_f_ext())[root_dofs]
        return SimpleNamespace(
            tip_displacement=tip_disp,
            root_reaction_y=float(react[1::dpn].sum()),
            assembled_weight_n=mass * _G,
        )

    def test_tip_edgewise_deflection_consistent_with_s2_lc1(self, static_result):
        """Printed consistency check against the BeamDyn LC1 tip value (S11); S-2 LC1 owns the asserted comparison.

        This test has no external reference of its own: the single ``argmax z`` tip node of a twisted ring is not the
        BeamDyn reference-axis point (S-2 asserts the arc-weighted ring mean instead), so the number is reported, with
        the sign asserted separately below.
        """
        u_edge = float(static_result.tip_displacement[1])
        print(f"V-03 v2 tip edgewise (argmax-z node) uy {u_edge:.6f} m vs OpenFAST BeamDyn p60 LC1 "
              f"{_BD_LC1_TIP_UY_M:.6f} m (signed {u_edge / _BD_LC1_TIP_UY_M - 1:+.4%}, printed only: the asserted "
              f"gravity comparison is S-2 LC1 on the tip-ring mean)", flush=True)

    def test_root_reaction_equilibrium_self_check(self, static_result):
        """Equilibrium self-check, **not** a validation: both sides come from the same assembled M (S11).

        It catches an assembly or boundary-condition error, nothing about the blade's real mass.
        """
        r_y = abs(static_result.root_reaction_y)
        w = static_result.assembled_weight_n
        rel_err = abs(r_y - w) / w
        print(f"V-03 v2 equilibrium self-check: root reaction {r_y:.0f} N vs assembled weight {w:.0f} N "
              f"({rel_err:.3%}, tol {_REACTION_TOL:.0%}); same M on both sides, so this is not a reference", flush=True)
        assert rel_err < _REACTION_TOL, (
            f"Root reaction {r_y:.0f} N vs assembled weight {w:.0f} N (err={rel_err:.2%}, tol={_REACTION_TOL:.0%})"
        )

    def test_deflection_direction_downward(self, static_result):
        u_edge = float(static_result.tip_displacement[1])
        assert u_edge < 0, f"Expected negative (downward) edgewise deflection, got {u_edge:.3f} m"


def _deck_reference_mass_kg() -> float:
    """The one mass reference of L3 (S11): the official v1.1 BeamDyn deck M11 integral over the reference axis."""
    import re
    import sys

    sys.path.insert(0, str(REPO_ROOT / "tools"))
    from beam_reference import beamdyn_deck_mass, load_beamdyn_blade, reference_axis_length

    # the published key points live in the vendored upstream deck, as V-05 reads them (its ``_BD_GEOMETRY``)
    geometry = (REPO_ROOT / "tests/IEA15MW/validation papers/github-IEA-15-240-RWT/OpenFAST/IEA-15-240-RWT"
                / "IEA-15-240-RWT_BeamDyn.dat")
    lines = geometry.read_text().splitlines()
    first = next(k for k, line in enumerate(lines) if "kp_xr" in line) + 2
    n_kp = int(re.search(r"(\d+)\s+kp_total", "\n".join(lines)).group(1))
    kp = np.array([[float(v) for v in lines[first + k].split()[:3]] for k in range(n_kp)])
    deck = load_beamdyn_blade(REPO_ROOT / "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat",
                              blade_length=1.0)  # z = eta
    return float(beamdyn_deck_mass(deck.z, deck.mass_dens, reference_axis_length(kp)))


class TestBladeMassIntegrationV2:
    """V-03b on the v2 blade: assembled mass vs the official v1.1 BeamDyn deck integral (S11, no static solve)."""

    @pytest.fixture(scope="class")
    def assembled_mass_kg(self):
        from aeroelast.core.assembler import MeshAssembler

        mesh, properties = build_v2_blade(ELEMENT_SIZE, skin_reference=SKIN_REFERENCE)
        print(mesh_identity(mesh), flush=True)  # S8: trace every number to its mesh
        assembler = MeshAssembler(mesh, _model(properties))
        assembler.assemble_mass_matrix().destroy()
        m_rows, _, m_vals = assembler._rust.assemble_m()
        return float(np.asarray(m_vals)[np.asarray(m_rows) % 6 == 0].sum())

    def test_total_blade_mass_within_5pct(self, assembled_mass_kg):
        """Assembled mass within +-5 % of the official v1.1 BeamDyn deck integral (S11, the L3 ceiling)."""
        ref = _deck_reference_mass_kg()
        print(f"V-03 v2 blade mass {assembled_mass_kg:.1f} kg vs the official v1.1 BeamDyn deck integral {ref:.1f} kg "
              f"({assembled_mass_kg / ref - 1:+.4%}, bound {_MASS_TOL:.0%}); cross-check only, IEA tabular xlsx "
              f"{_BLADE_MASS_XLSX_KG:.0f} kg ({assembled_mass_kg / _BLADE_MASS_XLSX_KG - 1:+.4%}, blade revision not "
              f"established in this repository, see Log L4)", flush=True)
        assert_relative_error(
            assembled_mass_kg,
            ref,
            tol=_MASS_TOL,
            kind="code",
            reference_name=(
                "BeamDyn blade deck of the official IEA 15 MW reference turbine v1.1 "
                "(IEA-15-240-RWT_BeamDyn_blade.dat, M11 integrated over the reference-axis arc length)"
            ),
            what="V-03 v2 assembled total blade mass [kg]",
        )
