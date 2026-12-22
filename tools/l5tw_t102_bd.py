"""L5 two-way T102 stage 2 (pre-set ``logs/l5_twoway/t102/README.md`` section 3 and ``README_addendum1.md``): BeamDyn standalone, the 0R blade, with and without rotation, with the
geometry of the reference line changed.  Existing tools are IMPORTED and never edited:

* ``tips``: the T14 tip-load stage (``tools/l5tw_t14_run.py``: unit ``Fx`` / ``Fy`` 2e4 N and ``Mz`` 3e4 N m at one span station, BeamDyn run by ``l5tw_t5d_cross.bd_run``, total
  ``base + (loaded - base) / scale``) for several span stations ``z_L``, several load scales, with and without K16 / K26 (``zero_shear_twist``), with ``l5tw_t5d_cross.OMEGA`` set by import
  to the rotor speed or to 0 (no root velocity: no centrifugal preload), and with the reference line changed by rewriting the key points of ``bd_primary.dat`` AFTER ``twist_p1.tune_deck``
  (``straight``: prebend and sweep off, ``untwist``: initial twist off, ``both``; ``nocone``: root orientation 0 instead of 4 deg);
* ``states``: ``tools/l5tw_t14_run.main`` unchanged (``--bd-only --no-tip``) with ``l5tw_t5d_cross.OMEGA`` set by import (T96's stage).

Pure helpers (tested in ``tools/tests/test_l5tw_t102_bd.py``): ``modify_keypoints``, ``eta_of_z``, ``p0_from_units``, ``own_shift``.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))

OMEGA_RATED = 7.56 * 2.0 * np.pi / 60.0
FRACS = (0.4, 0.5, 0.6, 0.7, 0.8, 0.95)
Z_LOADS = (72.0, 78.0, 85.0, 100.0)
UNIT_LOADS = ("Fx", "Fy", "Mz")
GEOMETRIES = {"real": (False, False, 4.0), "straight": (True, False, 4.0), "untwisted": (False, True, 4.0), "both": (True, True, 4.0), "nocone": (False, False, 0.0)}


# ---------------------------------------------------------------------------------------------------------------- pure helpers
def modify_keypoints(text: str, *, straight: bool, untwist: bool) -> str:
    """The primary file with the key-point block's prebend / sweep (``straight``: ``kp_xr = kp_yr = 0``) and / or initial twist (``untwist``) set to zero; every other character is kept."""
    lines = text.splitlines()
    ih = next((i for i, ln in enumerate(lines) if "kp_xr" in ln), None)
    if ih is None:
        raise ValueError("no 'kp_xr' header in the primary file")
    it = next((i for i, ln in enumerate(lines) if "kp_total" in ln), None)
    n = int(lines[it].split()[0]) if it is not None else 50
    i0 = ih + 2
    for i in range(i0, i0 + n):
        f = lines[i].split()
        if len(f) < 4:
            raise ValueError(f"key-point row {i - i0} has {len(f)} fields")
        if straight:
            f[0] = f[1] = "0.00000e+00"
        if untwist:
            f[3] = "0.00000e+00"
        lines[i] = "\t " + " \t ".join(f[:4]) + " "
    return "\n".join(lines) + ("\n" if text.endswith("\n") else "")


def eta_of_z(kp, z: float) -> float:
    """Arc-length fraction of the span position ``z`` on the key-point curve ``kp`` (rows ``x, y, z``): the BeamDyn driver's point-load coordinate."""
    kp = np.asarray(kp, float)
    arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(kp, axis=0), axis=1))])
    return float(np.interp(z, kp[:, 2], arc) / arc[-1])


def p0_from_units(unit_a: dict, unit_b: dict, force: float, c_hat, h_hat, positions) -> dict:
    """Zero-twist-rate position of a force ``force`` along ``h_hat`` swept at ``p c_hat`` between two readings ``a`` and ``b`` (T100's ``bd_line`` and ``segment_zero``)."""
    import l5tw_t100_core as C

    c_hat, h_hat, pos = np.asarray(c_hat, float), np.asarray(h_hat, float), np.asarray(positions, float)
    th_a = [C.bd_line(unit_a, force * h_hat, p * c_hat) for p in pos]
    th_b = [C.bd_line(unit_b, force * h_hat, p * c_hat) for p in pos]
    return C.segment_zero(pos, th_a, th_b)


def own_shift(a: dict, b: dict) -> float:
    """Move of the zero between two operators of the same blade: ``p0(a) - p0(b)``."""
    return float(a["p0"] - b["p0"])


# ---------------------------------------------------------------------------------------------------------------- BeamDyn drivers
def _imports():
    import l5_oneway_bd_parity as bp
    import l5tw_t2_run as T2
    import l5tw_t5d_cross as X5
    import l5tw_t14_core as K14
    import l5tw_t14_run as R14
    import l7c_cone_beamdyn as L7C
    import twist_p1 as tp

    return bp, T2, X5, K14, R14, L7C, tp


def cmd_tips(a) -> int:
    bp, T2, X5, K14, R14, L7C, tp = _imports()
    straight, untwist, up = GEOMETRIES[a.config]
    omega = OMEGA_RATED if a.omega_rpm > 0 else 0.0
    X5.OMEGA = omega
    t0 = time.time()
    sonata_text = Path(a.blade).read_text()
    deck_text = (bp.DECK_DIR / "IEA-15-240-RWT_BeamDyn.dat").read_text()
    kp_mod = tp.read_keypoints(modify_keypoints(deck_text, straight=straight, untwist=untwist))[:, :3]
    MB = tp.MESH_TO_BD
    orig_tune = tp.tune_deck

    def tune(work, *args, **kw):
        orig_tune(work, *args, **kw)
        p = Path(work) / "bd_primary.dat"
        p.write_text(modify_keypoints(p.read_text(), straight=straight, untwist=untwist))

    texts = {"full": sonata_text, "noK": K14.modify_blade(sonata_text, K14.zero_shear_twist)}
    doc = {"config": {"geometry": a.config, "straight": straight, "untwist": untwist, "up_deg": up, "omega_rad_s": omega, "scales": list(a.scales), "z_loads": list(a.z_loads), "fracs": list(FRACS),
                      "blade": str(a.blade), "unit_loads": {k: [R14.TIP_LOADS[k][0].tolist(), R14.TIP_LOADS[k][1].tolist()] for k in UNIT_LOADS}}, "tip": {}}
    work = Path(a.work)
    work.mkdir(parents=True, exist_ok=True)
    tp.tune_deck = tune
    try:
        for var, text in texts.items():
            base = X5.bd_run(bp, tp, L7C, T2, work, f"{a.config}_{var}_noload", up, None, text)
            doc["tip"][var] = {"base": K14.at_fracs(base["z"], base["twist_deg"], FRACS), "z": {}}
            for zl in a.z_loads:
                eta = eta_of_z(kp_mod, zl)
                rec = {"eta_load": eta}
                for s in a.scales:
                    per = {}
                    for name in UNIT_LOADS:
                        Fv, Mv = R14.TIP_LOADS[name]
                        r = np.array([[eta, *(Fv @ MB.T), *(Mv @ MB.T)]])
                        r[:, 1:] *= s
                        res = X5.bd_run(bp, tp, L7C, T2, work, f"{a.config}_{var}_z{int(zl)}_{name}_s{s:g}", up, L7C.rows_to_driver(r, up), text)
                        tot = X5.bd_total(base, res, s)
                        per[name] = {"inc": K14.at_fracs(tot["z"], tot["twist_deg"] - base["twist_deg"], FRACS)}
                    rec[f"s{s:g}"] = per
                doc["tip"][var]["z"][f"zL{int(zl)}"] = rec
            print(f"[{time.time() - t0:6.0f}s] {a.config} omega {omega:.4f} {var} done", flush=True)
    finally:
        tp.tune_deck = orig_tune
    doc["elapsed_s"] = time.time() - t0
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(json.dumps(doc) + "\n")
    return 0


def cmd_states(a) -> int:
    """T14's BeamDyn stage, unchanged, with the root velocity set by import (``--omega-rpm 0`` = no rotation)."""
    _bp, _T2, X5, _K14, R14, _L7C, _tp = _imports()
    omega = OMEGA_RATED if a.omega_rpm > 0 else 0.0
    X5.OMEGA = omega
    rc = R14.main(["--bd-only", "--no-tip", "--means", str(a.means), "--sonata", str(a.blade), "--work", str(a.work), "--out", str(a.out)])
    side = Path(a.out).with_suffix(".omega.json")
    side.write_text(json.dumps({"omega_rad_s": omega, "means": str(a.means), "blade": str(a.blade)}) + "\n")
    return rc


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("tips")
    t.add_argument("--config", choices=tuple(GEOMETRIES), required=True)
    t.add_argument("--omega-rpm", type=float, required=True, help="7.56 = rated, 0 = no rotation")
    t.add_argument("--scales", type=float, nargs="+", default=[1.0])
    t.add_argument("--z-loads", type=float, nargs="+", default=list(Z_LOADS))
    t.add_argument("--blade", type=Path, required=True)
    t.add_argument("--work", type=Path, required=True)
    t.add_argument("--out", type=Path, required=True)
    s = sub.add_parser("states")
    s.add_argument("--omega-rpm", type=float, required=True)
    s.add_argument("--means", type=Path, required=True)
    s.add_argument("--blade", type=Path, required=True)
    s.add_argument("--work", type=Path, required=True)
    s.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    os.environ.setdefault("V2_BLADE_MESHER", "gmsh")
    return {"tips": cmd_tips, "states": cmd_states}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
