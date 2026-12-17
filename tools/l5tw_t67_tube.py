"""L5 T67 (S5, S11): the sense of the torque the production projector applies to the closed tube.

Read-only diagnosis.  It rebuilds the case of ``tests/validation/parity/test_thin_walled_tube_projection.py``
(rectangular clamped-free tube, station load ``Np = f`` and ``Mp = e f`` per unit length, projected
through ``ForceProjector.project()``) WITHOUT importing that test module (another worker is editing
the BEM tests; the adapter below transcribes its three small builders), and measures, on the
``aeroelast`` found first on ``PYTHONPATH`` (a frozen copy of ``src`` at any commit, or the working tree):

(a) the nodal forces the projector emits, reduced to a moment about the tube axis by an own sum
    ``M = sum_i r_i x F_i`` (``numpy.cross`` on the full 3-vectors, axis ``x = y = 0``), not the test's ruler;
(b) the test's ruler ``tube._realised_torque`` (``sum(x F_y - y F_x)``);
(c) the sign of the shell's tip rotation about ``z``, from DOF 5 (``tube._theta_z``) AND from the in-plane
    displacement field of the tip ring (``omega = sum(x u_y - y u_x) / sum(x^2 + y^2)``, independent of the rotation DOF);
(h) the hand value.  ``Mp`` is the polars' pitching moment, positive nose-up: it turns the section so that the
    leading edge goes toward the suction side.  With the section frame the projector DECLARES for the strip
    (leading / trailing edge nodes from its own ``_section_ends``, suction normal ``_strip_normal_dirs``) the
    nose-up moment vector is ``n_hat x c_le_to_te`` (AeroDyn: ``z_a = x_a x y_a``, ``x_a`` toward the suction
    side, ``y_a`` toward the trailing edge).  Equivalent eccentric force: a lift force ``f n_hat`` acting ``e``
    ahead of the centre (toward the LE) has ``r x F = e f (n_hat x c_le_to_te)``, the same vector.  The
    tool computes both from measured node positions; only the sign of their ``z`` component is compared.

Usage::

    PYTHONPATH=<src dir> scripts/aeroenv.sh python tools/l5tw_t67_tube.py --label head --out x.json
    scripts/aeroenv.sh python tools/l5tw_t67_tube.py --selftest
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FORCE_PER_LENGTH = 1.0e5  # [N/m], the test's value
OFFSET = 0.2  # [m], the test's value


# ----------------------------------------------------------------------------------------------
# Pure helpers (no aeroelast import; checked by ``--selftest``)
# ----------------------------------------------------------------------------------------------
def moment_about_origin(coords: np.ndarray, forces: np.ndarray) -> np.ndarray:
    """``sum_i r_i x F_i`` over all nodes, full 3-vectors (the own sum; not the test's ruler)."""
    return np.cross(np.asarray(coords, dtype=float), np.asarray(forces, dtype=float)).sum(axis=0)


def nose_up_axis(normal_suction: np.ndarray, le_to_te: np.ndarray) -> np.ndarray:
    """Unit vector of a positive (nose-up) pitching moment: ``n_hat x c_le_to_te`` (AeroDyn ``z_a = x_a x y_a``)."""
    v = np.cross(np.asarray(normal_suction, dtype=float), np.asarray(le_to_te, dtype=float))
    return v / np.linalg.norm(v)


def eccentric_force_torque(normal_suction: np.ndarray, le_to_te: np.ndarray, e: float, f: float) -> np.ndarray:
    """``r x F`` of a lift force ``f n_hat`` acting ``e`` ahead of the centre (toward the LE, ``-c_le_to_te``)."""
    c = np.asarray(le_to_te, dtype=float)
    c = c / np.linalg.norm(c)
    n = np.asarray(normal_suction, dtype=float)
    n = n / np.linalg.norm(n)
    return np.cross(-e * c, f * n)


def selftest() -> None:
    """Hand-checkable cases: LE at +x, suction +y (the deck's mesh frame) gives +z."""
    x, y, z = np.eye(3)
    assert np.allclose(nose_up_axis(y, -x), z), "LE at +x (c_le_to_te = -x), suction +y: nose-up is +z"
    assert np.allclose(nose_up_axis(y, +x), -z), "LE at -x, suction +y: nose-up is -z"
    assert np.allclose(eccentric_force_torque(y, -x, 0.2, 1e5), [0, 0, 2e4]), "lift +y ahead of the centre at +x: +e f about +z"
    assert np.allclose(eccentric_force_torque(y, +x, 0.2, 1e5), [0, 0, -2e4])
    # F = (0, 1, 0) N at (0.5, 0, 3): M_z = x F_y - y F_x = +0.5; the z lever only gives M_x = -3
    m = moment_about_origin(np.array([[0.5, 0.0, 3.0]]), np.array([[0.0, 1.0, 0.0]]))
    assert np.allclose(m, [-3.0, 0.0, 0.5]), m
    forces = np.array([[1.0, 2.0, 0.0], [-3.0, 0.5, 0.0]])
    coords = np.array([[0.2, -0.1, 1.0], [0.4, 0.3, 2.0]])
    ruler = float(np.sum(coords[:, 0] * forces[:, 1] - coords[:, 1] * forces[:, 0]))
    assert abs(moment_about_origin(coords, forces)[2] - ruler) < 1e-12
    print("selftest ok")


# ----------------------------------------------------------------------------------------------
# The case (the test's adapter, transcribed; tube helpers from the torsion reference module)
# ----------------------------------------------------------------------------------------------
def _imports():
    if REPO not in sys.path:
        sys.path.append(REPO)  # appended: a PYTHONPATH snapshot of src must win for ``aeroelast``
    import aeroelast.solvers.bem.force_projection as fp
    from aeroelast.core.mesh.entities import ElementSet, ElementType, MeshElement, Node
    from aeroelast.core.mesh.model import MeshModel
    from aeroelast.models.blade.aerodynamics import AeroStation, AirfoilAero, BladeAero
    from aeroelast.solvers.bem.engine import BEMResult

    import tests.validation.parity.test_thin_walled_tube_torsion as tube

    return fp, ElementSet, ElementType, MeshElement, Node, MeshModel, AeroStation, AirfoilAero, BladeAero, BEMResult, tube


def measure(thickness: float, solve: bool = True) -> dict:
    fp, ElementSet, ElementType, MeshElement, Node, MeshModel, AeroStation, AirfoilAero, BladeAero, BEMResult, tube = _imports()
    coords, conn, rings, _ = tube._tube_mesh()
    nodes = [Node(c) for c in coords]
    elems = [MeshElement([nodes[int(i)] for i in row], ElementType.quad) for row in conn]
    mesh = MeshModel(nodes=nodes, elements=elems)
    mesh.add_element_set(ElementSet(name="shell", elements=set(elems)))
    airfoil = AirfoilAero(
        name="tube-section",
        coordinates=np.array([[0.0, 0.0], [tube.B, 0.0]]),
        relative_thickness=tube.H / tube.B,
        aerodynamic_center=0.5,
        polars=[],
    )
    z = np.asarray([coords[r[0], 2] for r in rings])
    stations = [
        AeroStation(span_fraction=float(zi / z[-1]), r=float(zi), chord=float(tube.B), twist=0.0, pitch_axis=0.5, airfoil=airfoil)
        for zi in z
    ]
    blade_aero = BladeAero(
        airfoils=[airfoil], stations=stations, blade_length=float(z[-1]), hub_radius=0.0, rotor_radius=float(z[-1]), n_blades=1
    )
    projector = fp.ForceProjector(mesh, blade_aero, hub_radius=0.0, element_properties={"shell": tube._iso_prop(thickness)})
    n = len(rings)
    zeros = np.zeros(n)
    bem = BEMResult(
        r=z,
        Np=np.full(n, FORCE_PER_LENGTH),
        Tp=zeros.copy(),
        alpha=zeros.copy(),
        cl=zeros.copy(),
        cd=zeros.copy(),
        a=zeros.copy(),
        ap=zeros.copy(),
        thrust=0.0,
        torque=0.0,
        power=0.0,
        Mp=np.full(n, OFFSET * FORCE_PER_LENGTH),
    )
    forces = np.asarray(projector.project(bem), dtype=float)
    f = np.zeros(6 * len(coords))
    f[0::6], f[1::6], f[2::6] = forces[:, 0], forces[:, 1], forces[:, 2]

    out: dict = {"import": fp.__file__, "thickness": thickness, "n_nodes": len(coords)}
    m = moment_about_origin(coords, forces)
    net = forces.sum(axis=0)
    out["a_sum_r_x_F"] = {"Mx": m[0], "My": m[1], "Mz": m[2], "net_force": net.tolist()}
    out["ring_centroid_xy"] = [float(np.mean(coords[:, 0])), float(np.mean(coords[:, 1]))]
    out["b_ruler"] = tube._realised_torque(coords, f)

    # The frame the projector declares for the middle strip (private attributes, read only).
    k = n // 2
    span = np.asarray(projector._span_dir)
    chord_hat = np.asarray(projector._strip_chord_dirs[k])
    normal_hat = np.asarray(projector._strip_normal_dirs[k])
    decl: dict = {"strip": k, "span_dir": span.tolist(), "chord_hat": chord_hat.tolist(), "normal_hat": normal_hat.tolist()}
    for name in ("_normal_dir", "_tangential_dir"):
        decl[name.lstrip("_")] = np.asarray(getattr(projector, name)).tolist()
    if hasattr(projector, "_strip_moment_axis_sign"):
        decl["moment_axis_sign"] = float(projector._strip_moment_axis_sign[k])
    ring_pts = projector._station_ring_points(k, projector._strips[k], span)
    le_i, te_i = projector._section_ends(ring_pts, chord_hat, span)
    le_to_te = ring_pts[te_i] - ring_pts[le_i]
    decl["le_node_xy"] = ring_pts[le_i][:2].tolist()
    decl["te_node_xy"] = ring_pts[te_i][:2].tolist()
    # sum_k L_k from the load itself: the net force along the suction normal is f sum_k L_k
    sum_L = float(net @ normal_hat) / FORCE_PER_LENGTH
    decl["sum_L_from_net_force"] = sum_L
    ax = nose_up_axis(normal_hat, le_to_te)
    hand = OFFSET * FORCE_PER_LENGTH * sum_L * ax
    ecc = eccentric_force_torque(normal_hat, le_to_te, OFFSET, FORCE_PER_LENGTH) * sum_L
    decl["nose_up_axis"] = ax.tolist()
    decl["hand_moment_vec"] = hand.tolist()
    decl["hand_eccentric_force_vec"] = ecc.tolist()
    decl["hand_Mz"] = float(hand[2])
    out["declared_frame"] = decl

    if solve:
        _, K = tube._assemble(coords, conn, 4, tube._iso_prop(thickness))
        clamped = tube._clamped_dofs(rings)
        u = tube._solve_clamped(K, f, clamped)
        tip = np.asarray(rings[-1])
        xs, ys = coords[tip, 0], coords[tip, 1]
        ux, uy = u[6 * tip], u[6 * tip + 1]
        gj, _ = tube._bredt_isotropic(thickness)
        out["c_theta_z_dof5"] = tube._theta_z(u, rings[-1])
        out["c_omega_tip_ring_field"] = float(np.sum(xs * uy - ys * ux) / np.sum(xs * xs + ys * ys))
        out["gj"] = float(gj)
        out["theta_closed_mag"] = OFFSET * FORCE_PER_LENGTH * tube.L**2 / (2.0 * gj)
        out["u_dot_f"] = float(u @ f)  # twice the strain energy: > 0 for any admissible load
    return out


def _sign(v: float) -> str:
    return "+" if v > 0 else ("-" if v < 0 else "0")


def signs(rec: dict) -> dict:
    d = {
        "hand_declared_frame": _sign(rec["declared_frame"]["hand_Mz"]),
        "a_own_sum": _sign(rec["a_sum_r_x_F"]["Mz"]),
        "b_ruler": _sign(rec["b_ruler"]),
    }
    if "c_theta_z_dof5" in rec:
        d["c_theta_z_dof5"] = _sign(rec["c_theta_z_dof5"])
        d["c_omega_ring_field"] = _sign(rec["c_omega_tip_ring_field"])
    return d


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--label", default="run")
    ap.add_argument("--out", default=None)
    ap.add_argument("--thickness", type=float, nargs="*", default=None, help="wall thicknesses [m]; default 0.01 and 0.0005")
    ap.add_argument("--no-solve", action="store_true")
    ap.add_argument("--selftest", action="store_true")
    args = ap.parse_args()
    if args.selftest:
        selftest()
        return 0
    res = {"label": args.label, "cases": []}
    for t in args.thickness or [0.01, 0.0005]:
        rec = measure(t, solve=not args.no_solve)
        rec["signs"] = signs(rec)
        res["cases"].append(rec)
        d = rec["declared_frame"]
        a = rec["a_sum_r_x_F"]
        print(f"[{args.label}] import={rec['import']}")
        print(
            f"  t={t * 1e3:.1f} mm  declared LE xy={np.round(d['le_node_xy'], 3).tolist()} TE xy={np.round(d['te_node_xy'], 3).tolist()} "
            f"chord_hat={np.round(d['chord_hat'], 3).tolist()} normal_hat={np.round(d['normal_hat'], 3).tolist()} "
            f"moment_axis_sign={d.get('moment_axis_sign')}"
        )
        print(f"  (h) hand Mz = {d['hand_Mz']:+.6e}  [eccentric-force form {d['hand_eccentric_force_vec'][2]:+.6e}]  sum L_k = {d['sum_L_from_net_force']:.4f}")
        print(f"  (a) own sum r x F: Mx={a['Mx']:+.3e} My={a['My']:+.3e} Mz={a['Mz']:+.6e}  net F={np.round(a['net_force'], 3).tolist()}")
        print(f"  (b) test ruler = {rec['b_ruler']:+.6e}")
        if not args.no_solve:
            print(
                f"  (c) theta_z(DOF5) = {rec['c_theta_z_dof5']:+.6e} rad  omega(ring field) = {rec['c_omega_tip_ring_field']:+.6e} rad  "
                f"|theta|/closed = {abs(rec['c_theta_z_dof5']) / rec['theta_closed_mag']:.4f}  u.f = {rec['u_dot_f']:+.3e}"
            )
        print(f"  signs {rec['signs']}")
    if args.out:
        with open(args.out, "w") as fh:
            json.dump(res, fh, indent=1, default=float)
    return 0


if __name__ == "__main__":
    sys.exit(main())
