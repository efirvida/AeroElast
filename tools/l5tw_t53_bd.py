"""L5 two-way T53 (H-W3a reference F2 under the field's own loads; H-W3b the nl - lin term): BeamDyn static twist under the mean nodal loads of a coupled run, in two twist definitions.

Criteria: ``logs/l5_twoway/t53/README.md`` Part A.3 / A.4 (written before this tool produced a number).  The recipe is the one of ``tools/l5tw_t5f_cross.py`` / ``l5tw_t5d_cross.py`` (``bd_run`` of the SONATA blade, rotating 7.56 rpm,
root coned up = +4, rows = ``l5_oneway_bd_parity.bin_rows`` of the coned mesh in the blade frame with the nodal force field rotated into it) with one change: the Wiener-Milenkovic parameters of every node are KEPT, so the same state is read as
``RDzr`` (rotation about the reference axis, ``4 atan(c_z / 4)``) and as the twist about the deformed tangent (``twist_p1.swing_twist``).  Totals at full load of a run at load scale ``s`` are
``base + (loaded - base) / s`` on the ANGLES (``bd_total`` of the cross tool): ``s`` = 1 is the nonlinear F3, ``s`` = 0.01 the linear F2.

Runs (``--cases``): ``main`` = nl and lin under each field's loads, ``sweep`` = nl at load scales 0.75 / 0.5 / 0.25 (M2), ``groups`` = nl and lin for the flap / edge / rest force groups (M3), ``components`` = nl and lin for each of the six load components alone and in pairs (POST HOC, README Part B) -- the last
three on the field named by ``--detail`` only.  Needs ``IEA15_DECK_DIR`` (the repository deck) in the environment, as the cross tool.

    scripts/aeroenv.sh env IEA15_DECK_DIR=<deck> python -u tools/l5tw_t53_bd.py --work $SCRATCH/l5_twoway/t53/bd --out logs/l5_twoway/t53/bd.json
"""

from __future__ import annotations

import argparse
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t53_core as C  # noqa: E402

PRECONE = -4.0
UP = 4.0  # BeamDyn root cone (the up4 cases of the T24 cross)
OMEGA = 7.56 * 2.0 * np.pi / 60.0
R_ROTOR, HUB = 120.97, 3.97  # l5tw_t5_core.R_ROTOR / R_HUB (checked at start)
STATIONS = (0.6, 0.8, 0.95)
SONATA = REPO / "logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat"
MEANS = {
    "t51": REPO / "logs/l5_twoway/t51/means.npz",
    "o20": REPO / "logs/l5_twoway/t24/tight60_false_means.npz",
    "o30": REPO / "logs/l5_twoway/t28/means.npz",
}
LIN_SCALE = 0.01
SWEEP = (0.75, 0.5, 0.25)


def bd_run_full(h: dict, work: Path, name: str, rows) -> dict:
    """``l5tw_t5d_cross.bd_run`` with the rotation parameters and the deck tangents kept: node fields of one BeamDyn run (QuasiStaticInit, first row) in the BD frame, root coned by ``UP``."""
    bp, tp, L7C, T2 = h["bp"], h["tp"], h["L7C"], h["T2"]
    import diagnose_radii_beamdyn as dmr

    L7C.CFG["up"] = UP
    old = tp.write_driver
    tp.write_driver = L7C._coned_write_driver
    try:
        tp.HUB_RADIUS = HUB
        ctx = {
            "work": Path(work),
            "deck_dir": bp.DECK_DIR,
            "beamdyn": bp.BEAMDYN,
            "dmr": T2._SonataDeck(dmr, h["sonata_text"]),
            "hashes": {},
        }
        deck, names, data = tp.run_case(ctx, name, dynamic=True, omega=OMEGA, rows=rows)
    finally:
        tp.write_driver = old
    td, rd = tp.node_fields(names, tp.pick_row(data, True), len(deck.eta))
    return {
        "z": deck.qp[:, 2].copy(),
        "td": td,
        "rd": rd,
        "tangent": np.asarray(deck.tangent, float).copy(),
    }


def angles(run: dict) -> dict:
    """The two definitions of the section angle at every quadrature point [deg] plus the flap / edge translations [m]."""
    return {
        "rdzr": C.rdzr_deg(run["rd"]),
        "tangent": C.tangent_twist_deg(run["rd"], run["tangent"]),
        "flap": run["td"][:, 0],
        "edge": run["td"][:, 1],
    }


def total(base: dict, loaded: dict, scale: float) -> dict:
    """Total state at full load of a run at load ``scale`` (angles and translations rescaled as ``l5tw_t5d_cross.bd_total``)."""
    return {k: C.rescaled_total(base[k], loaded[k], scale) for k in base}


def stations(z, state: dict) -> dict:
    """Station values (r/R 0.6 / 0.8 / 0.95, ``z = x R - hub``) of every quantity of ``state``."""
    import l5tw_t5d_core as C5D

    return {
        str(x): {k: float(C5D.interp_profile(z, v, x * R_ROTOR - HUB)[0]) for k, v in state.items()}
        for x in STATIONS
    }


def load_rows(h: dict, field: str) -> np.ndarray:
    """BeamDyn rows (blade frame) of the mean nodal Force field of ``field``, as ``tools/l5tw_t5f_cross.py`` (the cross that produced the stored F2 / F3 of the coned run):
    ``bin_rows`` of the blade-frame points ``Xb`` of the coned mesh and the blade-frame forces ``R^T f`` (``l5tw_t5d_core.to_blade_frame_*`` about the hub, precone -4)."""
    import l5tw_t5d_core as C5D

    mz = np.load(MEANS[field])
    Xb = C5D.to_blade_frame_points(mz["X"], PRECONE, (0.0, 0.0, -HUB))
    return h["bp"].bin_rows(Xb, C5D.to_blade_frame_vectors(mz["F"], PRECONE), h["kp_bd"])[0]


def scaled(rows: np.ndarray, s: float) -> np.ndarray:
    r = rows.copy()
    r[:, 1:] *= s
    return r


def harness() -> dict:
    """The imports of the cross tool (BeamDyn recipe of T24) and the checks of the constants."""
    import l5_oneway_bd_parity as bp
    import l5tw_t2_run as T2
    import l5tw_t5_core as C5
    import l7c_cone_beamdyn as L7C
    import twist_p1 as tp

    if (C5.R_ROTOR, C5.R_HUB) != (R_ROTOR, HUB):
        raise RuntimeError("R_ROTOR / R_HUB of l5tw_t5_core changed")
    kp_bd = tp.read_keypoints((bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text())[:, :3]
    return {
        "bp": bp,
        "T2": T2,
        "L7C": L7C,
        "tp": tp,
        "kp_bd": kp_bd,
        "sonata_text": SONATA.read_text(),
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument(
        "--work", type=Path, required=True, help="BeamDyn case directory (outside the repository)"
    )
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--fields", nargs="+", default=["o20", "t51", "o30"], choices=sorted(MEANS))
    ap.add_argument(
        "--detail",
        default="t51",
        choices=sorted(MEANS),
        help="the field that also gets the load-scale sweep and the load groups",
    )
    ap.add_argument(
        "--cases",
        nargs="+",
        default=["main", "sweep", "groups", "components"],
        choices=["main", "sweep", "groups", "components"],
    )
    a = ap.parse_args(argv)
    t0 = time.time()
    h = harness()
    a.work.mkdir(parents=True, exist_ok=True)
    doc: dict = {
        "config": {
            "deck_dir": str(h["bp"].DECK_DIR),
            "beamdyn": h["bp"].BEAMDYN,
            "sonata": str(SONATA),
            "up_deg": UP,
            "omega_rad_s": OMEGA,
            "means": {k: str(v) for k, v in MEANS.items()},
            "lin_scale": LIN_SCALE,
            "sweep_scales": list(SWEEP),
        },
        "cases": {},
    }

    def save():
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(doc, indent=1) + "\n")

    def log(msg):
        print(f"[{time.time() - t0:6.0f}s] {msg}", flush=True)

    base_run = bd_run_full(h, a.work, "up4_noload", None)
    base = angles(base_run)
    z = base_run["z"]
    doc["z"] = z.tolist()
    doc["base"] = stations(z, base)
    log(
        f"base 0.95 R rdzr {doc['base']['0.95']['rdzr']:+.6f} tangent {doc['base']['0.95']['tangent']:+.6f}"
    )

    def case(label: str, field: str, group, scale: float, keep_profile: bool = False) -> dict:
        rows = load_rows(h, field) if field not in a._rows else a._rows[field]
        a._rows[field] = rows
        if isinstance(group, str):
            rows = C.group_rows(rows, group)
        elif group is not None:
            rows = C.component_rows(rows, group)
        run = bd_run_full(h, a.work, f"up4_{label}", scaled(rows, scale))
        if not np.array_equal(run["z"], z):
            raise RuntimeError("quadrature points differ between runs")
        tot = total(base, angles(run), scale)
        rec = {"field": field, "group": group, "scale": scale, "stations": stations(z, tot)}
        if keep_profile:
            rec["profile"] = {k: v.tolist() for k, v in tot.items()}
        doc["cases"][label] = rec
        log(
            f"{label}: 0.95 R rdzr {rec['stations']['0.95']['rdzr']:+.6f} tangent {rec['stations']['0.95']['tangent']:+.6f}"
        )
        save()
        return rec

    a._rows = {}
    if "main" in a.cases:
        for f in a.fields:
            for kind, s in (("nl", 1.0), ("lin", LIN_SCALE)):
                case(f"{f}_all_{kind}", f, None, s, keep_profile=(f == a.detail))
    if a.detail in a.fields:
        if "sweep" in a.cases:
            for s in SWEEP:
                case(f"{a.detail}_all_nl_s{s:g}", a.detail, None, s)
        if "groups" in a.cases:
            for g in C.GROUPS:
                for kind, s in (("nl", 1.0), ("lin", LIN_SCALE)):
                    case(f"{a.detail}_{g}_{kind}", a.detail, g, s)
        if (
            "components" in a.cases
        ):  # POST HOC (README Part B): the load components alone and in pairs, nl and lin, for the interaction matrix
            for i in C.COMPONENT_NAMES:
                for kind, s in (("nl", 1.0), ("lin", LIN_SCALE)):
                    case(f"{a.detail}_c{i}_{kind}", a.detail, (i,), s)
            for i, j in itertools.combinations(C.COMPONENT_NAMES, 2):
                for kind, s in (("nl", 1.0), ("lin", LIN_SCALE)):
                    case(f"{a.detail}_c{i}{j}_{kind}", a.detail, (i, j), s)
    doc["elapsed_s"] = time.time() - t0
    save()
    log(f"written {a.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
