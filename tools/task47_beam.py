"""BeamDyn, linear and nonlinear, under the aerodynamic nodal loads of our finished Task 47 run: how much of the twist gap is the missing geometric nonlinearity.

    scripts/aeroenv.sh python tools/task47_beam.py RUN WORK OUT.json      (IEA15_DECK_DIR = the official deck)

The nonlinear solution is the full load, the linear one is the response to 1 % of it divided by 0.01 (0.1 % as the check); both about the rotating unloaded blade at 5.33 rpm. Sections: SONATA 0R.
"""
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO), str(REPO / "tools")]


def main(run: Path, work: Path, out: Path) -> None:
    import meshio

    import l5_oneway_bd_parity as P
    import l5tw_t2_run as T2
    import twist_p1 as tp

    blade = REPO / "logs/l5_twoway/t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat"
    field = meshio.read(run / "results/60/fields.vtu")
    X = np.asarray(field.points) - np.asarray(field.point_data["U"])  # the file stores the deformed positions
    F = np.asarray(field.point_data["F_AERO"])
    kp = tp.read_keypoints((P.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    rows, Fr, M, z = P.bin_rows(X, F, kp)
    root = P.ref_axis_mesh(kp, np.array([0.0]))[0]
    a, b = np.cross(X - root, F).sum(0), (np.cross(P.ref_axis_mesh(kp, z) - root, Fr) + M).sum(0)
    assert np.allclose(F.sum(0), Fr.sum(0), rtol=1e-9) and np.linalg.norm(a - b) < 1e-3 * np.linalg.norm(a), (a, b)
    bd, hashes = T2.run_beamdyn_sonata(P, work / "runs", rows, 3.97, [1.0, 0.01, 0.001], 5.33 * 2 * np.pi / 60, blade.read_text())
    rec = {"run": str(run), "blade": str(blade), "hashes": hashes, "z_m": bd["z"].tolist()}
    for s, name in ((1.0, "nonlinear"), (0.01, "linear"), (0.001, "linear_check")):
        rec[name] = {"twist_deg": np.degrees(bd[s]["twist"]).tolist(), "flap_m": bd[s]["u"][:, 1].tolist(), "edge_m": bd[s]["u"][:, 0].tolist()}
    out.write_text(json.dumps(rec, indent=1, default=str))
    print("done", out)


if __name__ == "__main__":
    main(*(Path(v) for v in sys.argv[1:4]))
