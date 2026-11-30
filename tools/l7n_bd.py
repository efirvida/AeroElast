"""T71 / S48 (1): the T70 BeamDyn harness (``tools/l7l_bd.py`` + ``tools/l7c_cone_beamdyn.py`` helpers, order 32 / trapezoid refine 32, blade-frame rows, GlbRotBladeT0 True)
fed with the SONATA full 6x6 of the repo yaml and term-swapped variants of the deck 6x6.  No new BeamDyn driver: only the blade-file properties change.

Property sources (S14 frame and DOF order of the deck, 26 stations): ``deck`` (official file), ``son`` (``tools/l7n_sonata.py``: SONATA 2026 + ANBA4 on the yaml, mesh 400,
the pipeline that wrote the deck).  Variants (K from ..., M from ...):
  deck       K deck, M deck                                   son_full   K son, M son
  son_K      K son, M deck                                    son_diag   deck K scaled S K S to son EA / EI_edge / EI_flap / GJ (k44-type diagonals), couplings, shear, M deck
  deck_sonSC deck K with the shear-centre terms k16, k26 of son   son_noSC   K son with k16, k26 = 0 (M deck)
  deck_noSC  deck K with k16, k26 = 0 (M deck)                son_deckSC K son with k16, k26 of the deck (M deck)

    scripts/aeroenv.sh env PYTHONPATH=<snapshot>/src:$PWD python tools/l7n_bd.py main|comp --work <dir> --out <json> [--ntasks N] [--variants ...] [--ups 0 -4]
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5_oneway_bd_parity as p  # noqa: E402
import l7c_cone_beamdyn as C  # noqa: E402
import l7k_bd as B  # noqa: E402
import l7l_bd as L  # noqa: E402
import twist_p1 as tp  # noqa: E402

SONATA_DIR = REPO / "logs/l3v2/p7n71/sonata"
NOADH_DIR = REPO / "logs/l3v2/p7n71/sonata_noadh"  # SONATA with its own TE adhesive cells deleted (the yaml as written)
SC = ((0, 5), (1, 5))
VARIANTS = ("deck", "son_full", "son_K", "son_diag", "deck_sonSC", "son_noSC", "deck_noSC", "son_deckSC", "noadh_full", "noadh_K")


def _station_files(root=None):
    """``{eta: file}`` of every SONATA station that ran (``sonata/`` the deck grid, ``sonata_extra/`` probes near the failing station)."""
    out = {}
    for d in ((root,) if root is not None else (SONATA_DIR, SONATA_DIR.parent / "sonata_extra")):
        for f in sorted(d.glob("eta_*/IEA-15-240-RWT_BeamDyn_Blade.dat")):
            out[float(f.parent.name[4:])] = f
    return out


def load_sonata(deck_eta, root=None):
    """``(K, M)`` (n, 6, 6) of SONATA on the deck grid.  A deck station SONATA could not build (eta 0.55: ``Geom2d_BSplineCurve::InsertKnots`` for 0.545-0.551, web topology) is
    the LINEAR interpolation between the nearest SONATA stations below and above (0.50 and 0.555); every other station is SONATA's own."""
    files = _station_files(root)
    have = np.array(sorted(files))
    cache = {}

    def get(e):
        if e not in cache:
            st, k, m = tp.parse_blade(files[e])
            assert abs(st[0] - e) < 1e-6, (st, e)
            cache[e] = (k[0], m[0])
        return cache[e]

    K, M = [], []
    for e in deck_eta:
        hit = have[np.abs(have - e) < 1e-9]
        if len(hit):
            k, m = get(float(hit[0]))
        else:
            lo, hi = float(have[have < e].max()), float(have[have > e].min())
            w = (e - lo) / (hi - lo)
            (k0, m0), (k1, m1) = get(lo), get(hi)
            k, m = (1 - w) * k0 + w * k1, (1 - w) * m0 + w * m1
        K.append(k)
        M.append(m)
    return np.array(K), np.array(M)


def with_sc(K, src):
    K = K.copy()
    for i, j in SC:
        K[:, i, j] = src[:, i, j]
        K[:, j, i] = src[:, j, i]
    return K


def variant_km(name, Kd, Md, Ks, Ms):
    if name == "deck":
        return Kd, Md
    if name == "son_full":
        return Ks, Ms
    if name in ("son_K", "noadh_K"):
        return Ks, Md
    if name == "noadh_full":
        return Ks, Ms
    if name == "son_diag":
        s = np.ones((len(Kd), 6))
        for idx in B.IDX.values():
            s[:, idx] = np.sqrt(Ks[:, idx, idx] / Kd[:, idx, idx])
        return Kd * (s[:, :, None] * s[:, None, :]), Md
    if name == "deck_sonSC":
        return with_sc(Kd, Ks), Md
    if name == "son_noSC":
        return with_sc(Ks, np.zeros_like(Ks)), Md
    if name == "deck_noSC":
        return with_sc(Kd, np.zeros_like(Kd)), Md
    if name == "son_deckSC":
        return with_sc(Ks, Kd), Md
    raise KeyError(name)


def write_blade(path, st, K, M):
    lines = Path(path).read_text().splitlines()
    k0 = next(i for i, ln in enumerate(lines) if "DISTRIBUTED PROPERTIES" in ln) + 1
    fmt = lambda A: ["\t " + " \t ".join(f"{v:.16e}" for v in r) for r in A]  # noqa: E731
    out = lines[:k0]
    for e, k, m in zip(st, K, M, strict=True):
        out += [f"\t {e:.6f}", *fmt(k), "", *fmt(m), ""]
    Path(path).write_text("\n".join(out) + "\n")


def write_case(work, name, up, rows_global, omega, disc, variant):
    """``l7l_bd.write_case`` with the blade properties of ``variant_km`` (identical deck, discretisation, driver and root orientation)."""
    import diagnose_radii_beamdyn as dmr

    case = Path(work) / name
    case.mkdir(parents=True, exist_ok=True)
    kp = dmr.write_deck(p.DECK_DIR, case)
    tp.tune_deck(case)
    f = case / "bd_primary.dat"
    text = f.read_text()
    for key, val in disc.items():
        text, n = re.subn(rf"^(\s*)\S+(\s+{key}\b)", rf"\g<1>{val}\g<2>", text, count=1, flags=re.M)
        if n != 1:
            raise RuntimeError(f"{key} not found in {f}")
    f.write_text(text)
    if variant != "deck":
        blade = case / "IEA-15-240-RWT_BeamDyn_blade.dat"
        st, Kd, Md = tp.parse_blade(blade)
        Ks, Ms = load_sonata(st, NOADH_DIR if variant.startswith("noadh") else None)
        K, M = variant_km(variant, Kd, Md, Ks, Ms)
        write_blade(blade, st, K, M)
    C._ORIG_WRITE_DRIVER(case, kp, True, omega, rows_global, 0.01, 0.01)
    C.set_root_orientation(case / "bd_driver.inp", up)
    return case


L.write_case = write_case  # run_batch resolves write_case in the l7l_bd namespace


def mode_main(a):
    rows = L.production_rows()
    d = {"quadrature": a.quadrature, "order_elem": a.order, "refine": a.refine}
    out = {"loads": str(L.LOADS_T66), "disc": d, "variants": list(a.variants), "cases": {}, "sonata_dir": str(SONATA_DIR)}
    specs, keys = [], []
    for up in dict.fromkeys([0.0, *a.ups]):
        ck = f"up{up:+g}"
        for vn in a.variants:
            if up != 0.0 and vn not in a.cone_variants:
                continue
            for kind in ("noload", "rot", "stat") + (("x1",) if vn in a.x1_variants else ()):
                omega = 0.0 if kind == "stat" else C.OMEGA
                rg = None if kind == "noload" else L.scaled_rows(rows, 1.0 if kind == "x1" else 0.01, up, "blade")
                specs.append((f"main_{L.disc_label(d)}_{ck}_{vn}_{kind}", up, rg, omega, d, vn))
                keys.append((ck, vn, kind))
    for (ck, vn, kind), r in zip(keys, L.run_batch(a.work, specs, a.ntasks), strict=True):
        out["cases"].setdefault(ck, {}).setdefault(vn, {})[kind] = r
    L.write(out, a.out)


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("mode", choices=("main", "comp"))
    ap.add_argument("--work", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--ntasks", type=int, default=4)
    ap.add_argument("--ups", type=float, nargs="+", default=[0.0])
    ap.add_argument("--variants", nargs="+", default=list(VARIANTS), choices=VARIANTS)
    ap.add_argument("--cone-variants", nargs="+", default=["deck", "son_full", "son_diag"])
    ap.add_argument("--x1-variants", nargs="+", default=["deck", "son_full"])
    ap.add_argument("--quadrature", type=int, default=2)
    ap.add_argument("--order", type=int, default=32)
    ap.add_argument("--refine", type=int, default=32)
    ap.add_argument("--stations", type=float, nargs="+", default=[117.0])
    a = ap.parse_args()
    import aeroelast

    print("aeroelast.__file__ =", aeroelast.__file__, flush=True)
    {"main": mode_main, "comp": L.mode_comp}[a.mode](a)


if __name__ == "__main__":
    main()
