"""L5 two-way T106 A: BeamDyn standalone on the canonical T105 box (static, no rotation, no gravity), built with the T92 / T102 machinery by import.

``CanonDeck`` is the ``diagnose_radii_beamdyn`` stand-in of ``l5tw_t2_run._SonataDeck`` for a straight 20 m beam: it lets ``twist_p1.run_case`` convert the IEA deck as usual, then installs
51 stations of the box 6x6 (``l5tw_t106_core.box_station``) and 50 key points (the z axis, or the shear-centre locus for A3).  Variants: ``A1`` (the table as a prismatic section analysis gives
it), ``A2`` (A1 + the tilt correction of README section 2), ``A3`` (reference line on the shear-centre locus, K_P = S^T K S).  Loads (T105 axes mapped to BeamDyn's x = -h, y = c): a tip force
F_h along +h at x_T = p (F_x = -F_h, M_z = (p - y_ref) F_h about the tip reference point), the pure tip moment -M y_BD, as eta = 1 point-load rows.  Output: the rotation about z of every
quadrature node and its z, per load case and scale; ``l5tw_t105_core`` estimators give the window quantities.

    IEA15_DECK_DIR=<deck> scripts/aeroenv.sh python tools/l5tw_t106_bd.py canon --variant A2 --case taper --scales 0.1 1.0 --work <dir> --out <json>
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import l5tw_t105_core as C5  # noqa: E402
import l5tw_t106_core as C  # noqa: E402

N_STATIONS = 51
VARIANTS = ("A1", "A2", "A3")


def canon_tables(variant: str, tapered: bool):
    """``(eta, Ks, Ms, kp)``: station tables and the 50 key points ``(x, y, z, twist)`` of the variant."""
    eta = np.linspace(0.0, 1.0, N_STATIONS)
    z_kp = np.linspace(0.0, C5.LENGTH, 50)
    sp = C5.dscale(tapered)
    kp = np.column_stack([np.zeros(50), np.zeros(50), z_kp, np.zeros(50)])
    Ks, Ms = [], []
    sec = C5.section_theory()
    if variant == "A3":
        kp[:, 1] = sec["c_sc0"] * (C5.scale(z_kp, tapered) - 1.0)  # the reference line on the shear-centre locus, translated by -c_sc(0): BeamDyn requires kp_yr = 0 at the root (the loads use the physical offsets)
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp[:, :3], axis=0), axis=1))])
    for e in eta:
        z = float(np.interp(e, arc / arc[-1], kp[:, 2]))
        st = C.box_station(float(C5.scale(z, tapered)))
        K, M = st["K"], st["M"]
        if variant == "A2":
            K = K + C.tilt_correction(K, 0.0, sec["c_sc0"] * sp)  # y_sc' = c_sc0 s'
        elif variant == "A3":
            K, M = C.shift_reference(K, M, 0.0, st["c_sc"])
        Ks.append(K)
        Ms.append(M)
    return eta, Ks, Ms, kp


class CanonDeck:
    """Stand-in for ``diagnose_radii_beamdyn`` (``write_deck``) installing the canonical box."""

    def __init__(self, dmr, variant: str, tapered: bool):
        self._dmr, self.variant, self.tapered = dmr, variant, tapered

    def write_deck(self, deck, work):
        self._dmr.write_deck(deck, work)
        eta, Ks, Ms, kp = canon_tables(self.variant, self.tapered)
        prim = Path(work) / "bd_primary.dat"
        prim.write_text(C.set_keypoints(prim.read_text(), kp))
        blade = Path(work) / "IEA-15-240-RWT_BeamDyn_blade.dat"
        lines = blade.read_text().splitlines()
        k0 = next(i for i, ln in enumerate(lines) if "DISTRIBUTED PROPERTIES" in ln)
        head = [f" {len(eta)}   station_total    - Number of blade input stations (-)" if "station_total" in ln else ln for ln in lines[: k0 + 1]]
        blade.write_text(C.blade_text(head, eta, Ks, Ms))
        return kp[:, :3]

    def __getattr__(self, name):
        return getattr(self._dmr, name)


def load_rows(case: str, p: float, y_ref: float, force: float, moment: float, scale: float) -> np.ndarray:
    """One eta = 1 row ``(eta, Fx, Fy, Fz, Mx, My, Mz)`` of the T105 load case in BeamDyn axes about the tip reference point (0, y_ref)."""
    if case == "F":
        F = force * scale
        return np.array([[1.0, -F, 0.0, 0.0, 0.0, 0.0, (p - y_ref) * F]])
    if case == "M":
        return np.array([[1.0, 0.0, 0.0, 0.0, 0.0, -moment * scale, 0.0]])
    raise ValueError(case)


def run_canon(variant: str, tapered: bool, scales, work: Path) -> dict:
    import diagnose_radii_beamdyn as dmr
    import l5_oneway_bd_parity as bp
    import twist_p1 as tp

    sec = C5.section_theory()
    y_ref = float(sec["c_sc0"] * C5.scale(C5.LENGTH, tapered)) if variant == "A3" else 0.0
    ctx = {"work": Path(work), "deck_dir": bp.DECK_DIR, "beamdyn": bp.BEAMDYN, "dmr": CanonDeck(dmr, variant, tapered), "hashes": {}}
    Path(work).mkdir(parents=True, exist_ok=True)
    tp.HUB_RADIUS = 0.0

    def run(name, rows):
        deck, names, data = tp.run_case(ctx, name, dynamic=False, omega=0.0, rows=rows)
        row = tp.pick_row(data, False)
        _td, rd = tp.node_fields(names, row, len(deck.eta))
        phi, tang = tp.section_angles(deck, rd)  # rotation about the global z axis (the planar read of the shell / solid) and the swing-twist about the tangent
        return deck.qp[:, 2].copy(), phi, tang

    out: dict = {"variant": variant, "tapered": tapered, "y_ref_tip": y_ref, "cases": {}}
    z0, w0, t0 = run("base", None)
    out["z"] = z0.tolist()
    out["base"] = w0.tolist()
    out["cases_tan"] = {}
    for s in scales:
        for p in C5.P_POS:
            _z, w, t = run(f"F{p:+.2f}_s{s:g}", load_rows("F", p, y_ref, C5.FORCE, C5.MOMENT, s))
            out["cases"][f"F{p:+.2f}|s{s:g}"] = ((w - w0) / s).tolist()
            out["cases_tan"][f"F{p:+.2f}|s{s:g}"] = ((t - t0) / s).tolist()
        _z, w, t = run(f"M_s{s:g}", load_rows("M", 0.0, y_ref, C5.FORCE, C5.MOMENT, s))
        out["cases"][f"M|s{s:g}"] = ((w - w0) / s).tolist()
        out["cases_tan"][f"M|s{s:g}"] = ((t - t0) / s).tolist()
    return out


def window_table(doc: dict, scale: str = "0.1", read: str = "cases") -> dict:
    """Window quantities of a ``run_canon`` document at one scale (per N and per N m, as the T105 report); ``read`` = ``cases`` (rotation about z) or ``cases_tan`` (swing-twist about the tangent)."""
    z = np.asarray(doc["z"])
    cases = doc[read]
    out = {}
    for k, (lo, hi) in C5.WINDOWS.items():
        d = [C5.window_rotation(z, np.asarray(cases[f"F{p:+.2f}|s{scale}"]), lo * C5.LENGTH, hi * C5.LENGTH) / C5.FORCE for p in C5.P_POS]
        f = C5.fit_p0(C5.P_POS, d)
        out[k] = {"p0": f["p0"], "slope": f["slope"], "dphiM": C5.window_rotation(z, np.asarray(cases[f"M|s{scale}"]), lo * C5.LENGTH, hi * C5.LENGTH) / C5.MOMENT}
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("canon")
    c.add_argument("--variant", choices=VARIANTS, required=True)
    c.add_argument("--case", choices=("taper", "twin"), required=True)
    c.add_argument("--scales", type=float, nargs="+", default=[0.1])
    c.add_argument("--work", type=Path, required=True)
    c.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    t0 = time.time()
    doc = run_canon(a.variant, a.case == "taper", a.scales, a.work)
    doc["elapsed_s"] = time.time() - t0
    Path(a.out).write_text(json.dumps(doc) + "\n")
    print(f"canon {a.variant} {a.case}: {len(doc['cases'])} cases, {doc['elapsed_s']:.0f} s", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
