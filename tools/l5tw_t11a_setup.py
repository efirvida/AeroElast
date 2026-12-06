"""L5 two-way T11a (S8 S2): set-up shared by the drivers (needs ``aeroelast``; the pure logic is in ``tools/l5tw_t11a_core.py``).

* ``install_proxy`` replaces ``l7a_run.build_structure`` so that every ``Setup`` of ``tools/l5tw_t9_run.py`` (T8/T9 chain: clamp, production K, K_SP,
  centrifugal load, min-norm load, strip read) is built on the T10 PROXY structure: the same gmsh mesh object, every element set mapped to ONE uniform
  isotropic layer (thickness 0.05 m, E from the T10 json ``proxy.E_Pa``, nu 0.3, rho 1900).  It returns the real ``(mesh, props)`` untouched as well, so the
  CalculiX writer still sees the composite property map it replaces.
  ``kind``: ``lam`` = a one-ply ``Laminate`` (the production composite element route, type codes 44 / 33, shear correction 5/6 as the production
  laminates carry) or ``iso`` = ``{"type": "isotropic", ...}`` (type codes 4 / 3, plain shear G h).
* ``load_context`` is the T10 set-up (``l5tw_t10_run.main`` first 60 lines) without any structural matrix: mesh, real props, the min-norm load and its
  channel a, the production strip read, for the CalculiX driver.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

PROXY = {"thickness": 0.05, "nu": 0.3, "rho": 1900.0, "shear_correction": 5.0 / 6.0}


def uniform_properties(props: dict, kind: str, young: float, nu: float = PROXY["nu"], rho: float = PROXY["rho"],
                       thickness: float = PROXY["thickness"], shear: float = PROXY["shear_correction"]) -> dict:
    """``{set name: one shared property}`` with the keys of ``props``; ``kind`` ``lam`` (Rust ``Laminate`` of one isotropic ply) or ``iso`` (dict)."""
    if kind == "lam":
        from _aeroelast import Laminate, OrthotropicMaterial, Ply  # noqa: PLC0415

        g = young / (2.0 * (1.0 + nu))
        mat = OrthotropicMaterial(young, young, young, g, g, g, nu, nu, nu, rho)
        shared = Laminate([Ply(mat, thickness, 0.0)], shear)
    elif kind == "iso":
        shared = {"type": "isotropic", "e": young, "nu": nu, "rho": rho, "thickness": thickness, "shear_correction": shear, "drilling_scale": 1.0}
    else:
        raise ValueError(f"unknown proxy kind {kind!r}")
    return dict.fromkeys(props, shared)


def install_proxy(A, kind: str, young: float):
    """Patch ``A.build_structure`` (``l7a_run`` module) to return ``(mesh, real props, proxy assembler)``; returns the original function."""
    orig = A.build_structure

    def build(variant):
        from aeroelast.core.assembler import MeshAssembler  # noqa: PLC0415
        from aeroelast.elements import ElementFamily  # noqa: PLC0415

        mesh, props, _asm_real = orig(variant)
        model = {"elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": uniform_properties(props, kind, young)}}
        return mesh, props, MeshAssembler(mesh, model)

    A.build_structure = build
    return orig


def import_chain(N: str):
    """``l7r_run`` with the chord division popped from ``sys.argv`` (the T8/T9 idiom); returns the ``l7a_run`` module ``A`` (``c``, ``tp``, ``build_structure``)."""
    sys.argv = [sys.argv[0], str(N)]
    import l7r_run as R  # noqa: PLC0415

    return R.R


def load_context(A) -> dict:
    """T10 set-up: real ``(mesh, props)``, min-norm channel-a load as (n, 3), strip read objects."""
    c, tp = A.c, A.tp
    bp = c.bp
    import l5tw_t2c_core as K  # noqa: PLC0415

    mesh, props, _asm = A.build_structure("base")
    cfg, cmesh, viz, _ep = c.load_coupling()
    n_node = mesh.node_count
    X = np.asarray(mesh.coords_array, float)
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    tip = np.array([mesh.node_id_to_index[i] for i in mesh.get_node_set("TipNodes").node_ids])
    r0_of_z = lambda z: bp.ref_axis_mesh(kp_bd, np.array([z]))[0]  # noqa: E731
    prod = c.make_participant(cfg, cmesh, viz, None)  # min-norm production default (L12)
    idx = c.coupling_index(prod, mesh)
    f_cpl, _ = c.mean_load(prod)
    f3 = c.to_full(f_cpl, idx, n_node)
    support = np.zeros(n_node, bool)
    support[idx] = True
    fa, _fb, _fc, _info = K.split_loads(X, f3, support, r0_of_z)
    return {"mesh": mesh, "props": props, "c": c, "bp": bp, "hub": tp.HUB_RADIUS, "omega": bp.OMEGA, "n_node": n_node, "X": X, "tip": tip, "prod": prod,
            "idx": idx, "f3": f3, "fa": fa, "F_total": f_cpl.sum(0), "Fa_total": fa.sum(0), "strips_r": np.asarray(prod._ref_r, float)}
