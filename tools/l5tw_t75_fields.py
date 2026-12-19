"""L5 T75 (README logs/l5_twoway/t75/README.md 0.1): the load cases of the diagnosis as nodal fields of the N20 mesh (login node, no aeroelast import).

    scripts/aeroenv.sh python tools/l5tw_t75_fields.py make --out-dir $SCRATCH/l5_twoway/t75/fields --json logs/l5_twoway/t75/fields.json

Cases (each ``<name>.npz`` has ``X`` (the coned rotor-frame positions of ``means.npz``) and ``F`` (the nodal force field in the rotor frame, the node order of ``means.npz``)):
``prod`` = the mean field of run 11790528; ``gx`` / ``gy`` / ``gz`` = its BeamDyn-axis components (flap, edge, span; they add up to ``prod`` exactly); ``uflap`` / ``uedge`` / ``utors`` = the unit tip loads (force 1e5 N along BD x / BD y at
the reference-axis point of the last 0.5 m slab, moment 1e6 N m about BD z) as the minimum-norm nodal distribution of that wrench on the slab's nodes.  Gates G-I1 are written to the json.  Tested in ``tools/tests/test_l5tw_t75_fields.py``.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t5d_core as C5D  # noqa: E402
import l5tw_t68_span as SP  # noqa: E402
import l5tw_t75_core as K  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
FORCE_N, MOMENT_NM = 1.0e5, 1.0e6
KINDS = ("flap", "edge", "tors")
IDENTITY_LIMIT = 1e-9
MEANS = REPO / "logs/l5_twoway/t64/long/means.npz"
OF_SETS = REPO / "logs/l5_twoway/t68/of_sets.json"


def ref_axis_mesh_xy(kp, z) -> np.ndarray:
    """Mesh ``(x, y)`` of the BeamDyn reference axis at span ``z`` (``l5tw_t5d_defs.ref_axis_mesh_xy`` re-stated, so that this login-node step imports nothing heavy): BD ``(x flap, y edge)`` -> mesh ``(-y, x)``."""
    kp = np.asarray(kp, float)
    z = np.atleast_1d(np.asarray(z, float))
    bx, by = np.interp(z, kp[:, 2], kp[:, 0]), np.interp(z, kp[:, 2], kp[:, 1])
    return np.column_stack([-by, bx])


def tip_slab(z, width: float = 0.5, min_nodes: int = 24) -> np.ndarray:
    """Indices of the last slab of ``width`` m (``l5tw_t5d_core.slab_groups``, the 0.5 m BeamDyn point-load strips)."""
    return C5D.slab_groups(z, width, min_nodes)[-1][1]


def unit_wrench(kind: str) -> tuple[np.ndarray, np.ndarray]:
    """``(force, moment)`` of a unit tip load in the straight-blade mesh frame: ``flap`` = +BD x, ``edge`` = +BD y, ``tors`` = +BD z moment."""
    if kind == "flap":
        return K.bd_to_mesh_vectors([FORCE_N, 0.0, 0.0])[0], np.zeros(3)
    if kind == "edge":
        return K.bd_to_mesh_vectors([0.0, FORCE_N, 0.0])[0], np.zeros(3)
    if kind == "tors":
        return np.zeros(3), K.bd_to_mesh_vectors([0.0, 0.0, MOMENT_NM])[0]
    raise ValueError(f"kind {kind!r}: expected one of {KINDS}")


def unit_tip_field(x, idx, r0, kind: str) -> np.ndarray:
    """The nodal field (all nodes, zero outside ``idx``) carrying the unit wrench of ``kind`` about ``r0`` on the nodes ``idx`` (minimum-norm)."""
    x = np.asarray(x, float)
    force, moment = unit_wrench(kind)
    f = np.zeros_like(x)
    f[np.asarray(idx)] = K.wrench_forces(x[np.asarray(idx)], r0, force, moment)
    return f


def identity_gate(f, x, r0, force, moment, limit: float = IDENTITY_LIMIT) -> dict:
    """G-I1: the field's resultant force and its moment about ``r0`` equal the wrench, each error relative to the larger of the wrench's own scale and the other component divided / multiplied by the RMS lever of the loaded nodes."""
    f, x = np.asarray(f, float), np.asarray(x, float)
    loaded = np.any(f != 0.0, axis=1)
    lever = float(np.sqrt(np.mean(np.sum((x[loaded] - r0) ** 2, axis=1))))
    f_sum, m_sum = f.sum(0), np.cross(x - np.asarray(r0, float), f).sum(0)
    f_scale = max(float(np.linalg.norm(force)), float(np.linalg.norm(moment)) / lever)
    m_scale = max(float(np.linalg.norm(moment)), float(np.linalg.norm(force)) * lever)
    fr, mr = float(np.linalg.norm(f_sum - force) / f_scale), float(np.linalg.norm(m_sum - moment) / m_scale)
    return {"force_rel": fr, "moment_rel": mr, "limit": limit, "lever_m": lever, "pass": bool(fr <= limit and mr <= limit)}


def cmd_make(a) -> int:
    mz = np.load(a.means)
    of = json.load(open(a.of))
    kp = np.asarray(of["sets"]["stored"]["flex"]["kp"])
    X, F = mz["X"], mz["F"]
    center = (0.0, 0.0, -SP.R_HUB)
    xb = C5D.to_blade_frame_points(X, SP.PRECONE_DEG, center)
    fb = C5D.to_blade_frame_vectors(F, SP.PRECONE_DEG)
    back = K.blade_to_rotor_vectors(fb, SP.PRECONE_DEG)
    fields = {"prod": fb}
    comps = K.component_fields(fb)
    fields.update(comps)
    idx = tip_slab(xb[:, 2])
    zc = float(xb[idx, 2].mean())
    r0 = np.array([*ref_axis_mesh_xy(kp, zc)[0], zc])
    gates = {"G-I1 components add up to the production field": {"max_abs": float(np.abs(comps["gx"] + comps["gy"] + comps["gz"] - fb).max()), "limit": 0.0, "pass": bool(np.array_equal(comps["gx"] + comps["gy"] + comps["gz"], fb))},
             "frame round trip rotor -> blade -> rotor": {"max_abs": float(np.abs(back - F).max()), "limit": 1e-6 * float(np.abs(F).max()), "pass": bool(np.abs(back - F).max() <= 1e-6 * np.abs(F).max())}}
    for kind in KINDS:
        fields[f"u{kind}"] = unit_tip_field(xb, idx, r0, kind)
        force, moment = unit_wrench(kind)
        gates[f"G-I1 unit tip load {kind}"] = identity_gate(fields[f"u{kind}"], xb, r0, force, moment)
    a.out_dir.mkdir(parents=True, exist_ok=True)
    for name, f_blade in fields.items():
        np.savez(a.out_dir / f"{name}.npz", X=X, F=K.blade_to_rotor_vectors(f_blade, SP.PRECONE_DEG))
    doc = {"means": str(a.means), "n_nodes": int(len(X)), "tip_slab": {"n_nodes": int(len(idx)), "z_mean_m": zc, "reference_point_mesh": r0.tolist(), "z_min_m": float(xb[idx, 2].min()), "z_max_m": float(xb[idx, 2].max())},
           "force_N": FORCE_N, "moment_Nm": MOMENT_NM, "gates": gates, "gates_ok": bool(all(g["pass"] for g in gates.values())),
           "resultants_blade_frame_BD": {k: {"force_N": C5D.mesh_to_bd(f.sum(0)[None, :])[0].tolist(), "moment_about_root_Nm": C5D.mesh_to_bd(np.cross(xb - np.array([*ref_axis_mesh_xy(kp, 0.0)[0], 0.0]), f).sum(0)[None, :])[0].tolist()} for k, f in fields.items()},
           "files": sorted(f"{k}.npz" for k in fields)}
    a.json.parent.mkdir(parents=True, exist_ok=True)
    a.json.write_text(json.dumps(doc, indent=1) + "\n")
    print(json.dumps({"gates": {k: g["pass"] for k, g in gates.items()}, "tip_slab": doc["tip_slab"], "files": doc["files"]}, indent=1))
    return 0 if doc["gates_ok"] else 3


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("make", help="write the load-case fields (login node)")
    m.add_argument("--means", type=Path, default=MEANS)
    m.add_argument("--of", type=Path, default=OF_SETS)
    m.add_argument("--out-dir", type=Path, required=True)
    m.add_argument("--json", type=Path, required=True)
    a = ap.parse_args(argv)
    return cmd_make(a)


if __name__ == "__main__":
    raise SystemExit(main())
