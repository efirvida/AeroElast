"""How much nonlinear twist should each model have, given its own deflection? (validation report, chapter 8)

A load acts on the deflected blade: the edgewise load on the flapwise deflection, and the flapwise load on the edgewise one. Both twist it. Here this moment is computed from the
LINEAR deflection of each model under the same load and divided by the same torsional stiffness, that of the beam sections. No value is fitted. A ratio below 1 means
that the shell must twist less than the beam because its deflected shape is different.
The angle is the span component of the rotation vector, as in BeamDyn: twist about the axis plus half the turn that two bendings make together.

The same is done for a small change of the edgewise load on top of the mean load (only the product of the two counts there).

Usage: second_order_twist.py <20|30>    needs the first state of `shear_mechanism_check.py <20|30> nobuckle heldskin` and of `beam_arbiter.py`; writes logs/shell_shear_sign/second_order_n<20|30>.json
"""
import json
import os
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import UnivariateSpline
from scipy.spatial import cKDTree

os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "tools")]
import l5tw_t5d_core as frame  # noqa: E402
import l5tw_t133_split as split  # noqa: E402
from corotational_shell import CorotationalShell  # noqa: E402
from l7l_rings import mesh_rings, skin_wall_edges  # noqa: E402
from shear_mechanism_check import HeldSections  # noqa: E402
from shear_sign_shell import HUB, Factor, Pattern, R  # noqa: E402
from te_states_shell import SIZING  # noqa: E402
from twist_p1 import parse_blade  # noqa: E402

from aeroelast.core.assembler import MeshAssembler  # noqa: E402
from aeroelast.elements import ElementFamily  # noqa: E402
from tests.support import v2_blade  # noqa: E402

LOGS, STATIONS, FIRST = REPO / "logs/shell_shear_sign", (0.25, 0.4, 0.6, 0.7, 0.8, 0.9), 0.0625


def measured(n, beam):
    """Nonlinear change of each model at the lowest load, per squared load: what the estimate should give."""
    d = json.loads((LOGS / f"mechanism_heldskin_n{n}.json").read_text())
    first, load = d["states"][0], f"{FIRST:g}"
    at = lambda r, v: [float(np.interp(x, r, v)) for x in STATIONS]  # noqa: E731
    tangent = np.array(first["E"]) - np.array(d["linear"]["with layer"]["E"])
    return {"beam": at(beam["r_R"], np.array(beam["loads"][load]["mean_change"]) / FIRST**2), "shell": at(d["r_R"], np.array(first["change"]) / FIRST**2),
            "edge_beam": at(beam["r_R"], np.array(beam["loads"][load]["edge_change"]) / FIRST / 0.245), "edge_shell": at(d["r_R"], tangent / FIRST)}


def main(n):
    eta, K, _ = parse_blade(split.BLADE_0R.resolve())
    d = np.load(split._p(f"n{n}")["loads"])
    at = frame.to_blade_frame_points(d["X"], split.PRECONE, (0, 0, -HUB))[:, 2]
    at0 = at.min()
    at, force = at - at0, frame.to_blade_frame_vectors(d["total"], split.PRECONE)
    z = np.linspace(0, 117, 1171)
    K = np.stack([[np.interp(z / 117, eta, K[:, a, b]) for b in range(6)] for a in range(6)]).transpose(2, 0, 1)  # linear between stations, as in BeamDyn
    gj = 1 / np.linalg.inv(0.5 * (K + K.transpose(0, 2, 1)))[:, 5, 5]

    edge_force = frame.to_blade_frame_vectors(d["E"], split.PRECONE)

    def twist(height, x, y, force=force):
        x, y = (UnivariateSpline(height, u, k=4, s=len(height) * 1e-8 * np.abs(u).max() ** 2) for u in (x, y))
        dx, dy = x.derivative(), y.derivative()
        moment = np.zeros(len(z))
        for i, s in enumerate(z):
            o = at > s
            moment[i] = np.sum((x(at[o]) - x(s) - dx(s) * (at[o] - s)) * force[o, 1] - (y(at[o]) - y(s) - dy(s) * (at[o] - s)) * force[o, 0])
        rate = moment / gj + 0.5 * (dx(z) * y.derivative(2)(z) - dy(z) * x.derivative(2)(z))
        angle = np.degrees(np.r_[0, np.cumsum(0.5 * (rate[1:] + rate[:-1]) * (z[1] - z[0]))])
        return [float(np.interp(r * R - HUB, z, angle)) for r in STATIONS]

    mesh, props = v2_blade.build_v2_blade(0.25, skin_reference="mid", chord_divisions=n, **SIZING)
    X = np.asarray(mesh.coords_array, float)
    u = (np.load(Path(os.environ["SCRATCH"]) / f"shear_sign_shell/n{n}_layer_heldskin_{FIRST:.4f}.npz")["x"] - X) / FIRST
    rings = mesh_rings(mesh)
    height, first = np.unique(np.array([X[r, 2].mean() for r in rings]).round(3) - X[:, 2].min().round(3), return_index=True)
    shell = np.array([u[r].mean(0) for r in rings])[first]
    beam = json.loads((LOGS / "beam_arbiter.json").read_text())["profile"]  # flap first, in the axes of BeamDyn, which are turned by 90 deg and may differ in sign
    flap, edge = np.array(beam["mean_shift"]).T
    signs = np.sign(edge[-1] * shell[-1, 0]), np.sign(flap[-1] * shell[-1, 1])
    edge, flap = edge * signs[0], flap * signs[1]

    # the response of the shell with held sections to the edgewise load alone
    asm = MeshAssembler(mesh, {"elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}})
    nodes = cKDTree(X).query(frame.to_blade_frame_points(d["X"], split.PRECONE, (0, 0, -HUB)) + [0, 0, X[:, 2].min() - at0])[1]
    load = np.zeros(asm.dofs_count)
    for i in range(3):
        load[6 * nodes + i] = edge_force[:, i]
    skin = np.unique(skin_wall_edges(mesh))
    held = HeldSections(CorotationalShell(asm, X), [r for r in rings if np.isin(r, skin).sum() >= 8])
    root = np.array([mesh.node_id_to_index[i] for i in mesh.get_node_set("RootNodes").node_ids])
    free = np.setdiff1d(np.arange(asm.dofs_count), (root[:, None] * 6 + np.arange(6)).ravel())
    K = held.evaluate(held.rest(), tangent=True)[1]
    v = Factor(asm, free, K, Pattern(asm, free, K)).solve(load)
    v = np.array([[v[6 * r + i].mean() for i in range(2)] for r in rings])[first]
    bf, be = np.array(beam["edge_shift"]).T * np.array(signs[::-1])[:, None]

    def product(height, x, y, ex, ey):
        plus, minus = twist(height, x + ex, y + ey, force + edge_force), twist(height, x - ex, y - ey, force - edge_force)
        return [(p - m) / 2 for p, m in zip(plus, minus, strict=True)]

    out = {"edge_beam": product(np.array(beam["z"]), edge, flap, be, bf), "edge_shell": product(height, shell[:, 0], shell[:, 1], v[:, 0], v[:, 1]), "stations": STATIONS, "beam": twist(np.array(beam["z"]), edge, flap), "shell": twist(height, shell[:, 0], shell[:, 1]), "small_load": measured(n, beam), "tip_beam": [edge[-1], flap[-1]], "tip_shell": shell[-1, :2].tolist()}
    (LOGS / f"second_order_n{n}.json").write_text(json.dumps(out) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main(int(sys.argv[1]))
