"""L5 T84 step 2: the pure gates of the regenerated SONATA reference (area part and mass part of gate G-A), the material-area reader, the diagonal ratios and the table builder.

Numpy + PyYAML only at import (``l7n_bd`` is imported inside ``build_table``), so the module also loads in the ``sonata`` conda env.  Pre-set values: logs/l5_twoway/t84/README.md section 2.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import yaml as _yaml

REPO = Path(__file__).resolve().parents[1]
AREA_TOL = 0.01  # gate G-A, area part: CarbonUD within 1 % of the yaml
MASS_BAND = 0.05  # L3 S-1 / V-05 mass rule: mean |rel| and every station within 5 %
MASS_LO, MASS_HI = 0.20, 0.85
BLADE_LENGTH = 117.0
DECK = REPO / "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat"


def material_areas(mat, area, names) -> dict:
    """Sum of cell areas per material name; ``names`` are the ``"<MatID>:<name>"`` strings of the SONATA run."""
    by_id = {int(n.split(":", 1)[0]): n.split(":", 1)[1] for n in names}
    out: dict = {}
    for m, a in zip(np.asarray(mat).astype(int), np.asarray(area, float), strict=True):
        out[by_id[int(m)]] = out.get(by_id[int(m)], 0.0) + float(a)
    return out


def area_gate(a_model: float, a_yaml: float, tol: float = AREA_TOL) -> dict:
    rel = a_model / a_yaml - 1.0
    return {"model": a_model, "yaml": a_yaml, "rel": rel, "tol": tol, "ok": bool(abs(rel) <= tol * (1.0 + 1e-9))}


def mass_gate(etas, m11, ref, lo: float = MASS_LO, hi: float = MASS_HI, band: float = MASS_BAND) -> dict:
    """Mean |relative error| over the stations in ``[lo, hi]`` and the worst station, both against ``band``."""
    e = np.asarray(etas, float)
    sel = (e >= lo - 1e-9) & (e <= hi + 1e-9)
    rel = np.asarray(m11, float)[sel] / np.asarray(ref, float)[sel] - 1.0
    return {
        "n": int(sel.sum()),
        "etas": e[sel].tolist(),
        "rel": rel.tolist(),
        "mean_abs_rel": float(np.mean(np.abs(rel))),
        "max_abs_rel": float(np.max(np.abs(rel))),
        "band": band,
        "ok": bool(np.mean(np.abs(rel)) <= band and np.max(np.abs(rel)) <= band),
    }


def load_yaml(path) -> dict:
    return _yaml.safe_load(Path(path).read_text())


def yaml_mass(y: dict, etas) -> np.ndarray:
    """Mass per length (kg/m) of the yaml's own ``elastic_properties.inertia_matrix`` at ``etas`` (linear in the grid, as T79's G-M)."""
    ine = y["components"]["blade"]["structure"]["elastic_properties"]["inertia_matrix"]
    return np.interp(np.asarray(etas, float), ine["grid"], ine["mass"])


def diagonal_ratios(K_new, K_old) -> dict:
    """Station-wise ratios new / old of the 6x6 diagonals in the deck order [Fx Fy EA | Mx My Mz]: EA = K22, EI_edge = K33, EI_flap = K44, GJ = K55 (S14 / T79 definition 1)."""
    a, b = np.asarray(K_new, float), np.asarray(K_old, float)
    idx = {"EA": 2, "EI_edge": 3, "EI_flap": 4, "GJ": 5}
    return {k: (a[:, i, i] / b[:, i, i]).tolist() for k, i in idx.items()}


def build_table(root, out, label: str = "", deck: Path = DECK) -> dict:
    """The S14-style table (deck frame, 26 deck stations) of the SONATA station files under ``root`` (None = the stored T71 directories), the loader of T3 / T71 unchanged
    (a deck station SONATA could not build is the linear interpolation of its neighbours, flagged in the notes)."""
    sys.path.insert(0, str(REPO / "tools"))
    import l7n_bd as NB  # noqa: E402
    import twist_p1 as tp  # noqa: E402

    eta, _kd, _md = tp.parse_blade(deck)
    Ks, Ms = NB.load_sonata(eta, root)
    have = NB._station_files(root)
    interp = [float(e) for e in eta if not any(abs(e - h) < 1e-9 for h in have)]
    notes = [
        f"SONATA 2026 (c067e7a) + ANBA4 (9204862) on tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml, mesh 400, SONATA's own TE adhesive, pipeline of tools/l7n_sonata.py {label}".strip(),
        f"deck stations SONATA could not build and filled by linear interpolation of the neighbouring SONATA stations: {interp}",
    ]
    z = np.interp(eta, [0, 1], [0, BLADE_LENGTH])
    d = {"source": label or "sonata", "provenance": notes[0], "eta": eta.tolist(), "z_m": z.tolist(), "K": Ks.tolist(), "M": Ms.tolist(), "notes": notes}
    Path(out).write_text(json.dumps(d))
    return d


def _band_mean(etas, ratios: dict, lo: float, hi: float) -> dict:
    e = np.asarray(etas, float)
    sel = (e >= lo - 1e-9) & (e <= hi + 1e-9)
    return {k: float(np.mean(np.asarray(v, float)[sel])) for k, v in ratios.items()}


def report(new: dict, old: dict, deck: dict, clt: dict, y: dict) -> dict:
    """Printed beside gate G-A (no band): the diagonal ratios of the regenerated table against the old SONATA table, the deck table (all 26 stations) and the T79 thin-wall integral
    (its 14 stations, variant a, diagonal entries about the reference axis), band means over eta 0.20-0.85 and 0.25-0.65, and the mass gate of both tables."""
    eta = np.asarray(new["eta"], float)
    Kn, Ko, Kd = (np.asarray(t["K"], float) for t in (new, old, deck))
    out = {"vs_old": {}, "vs_deck": {}, "vs_clt": {"stations": {}}}
    for name, K in (("vs_old", Ko), ("vs_deck", Kd)):
        r = diagonal_ratios(Kn, K)
        out[name]["stations"] = {f"{e:.3f}": {q: r[q][i] for q in r} for i, e in enumerate(eta)}
        out[name]["band_mean_0.20_0.85"] = _band_mean(eta, r, 0.20, 0.85)
        out[name]["band_mean_0.25_0.65"] = _band_mean(eta, r, 0.25, 0.65)
    ce = np.asarray(clt["etas"], float)
    idx = [int(np.argmin(np.abs(eta - e))) for e in ce]
    keys = {"EA": ("EA", 2), "EI_edge": ("edge", 3), "EI_flap": ("flap", 4), "GJ": ("gj", 5)}
    rat = {q: [] for q in keys}
    for i, c in zip(idx, clt["clt"], strict=True):
        for q, (ck, d) in keys.items():
            rat[q].append(float(Kn[i, d, d] / c["a"][ck]))
    for j, e in enumerate(ce):
        out["vs_clt"]["stations"][f"{e:.2f}"] = {q: rat[q][j] for q in rat}
    out["vs_clt"]["band_mean_0.20_0.85"] = _band_mean(ce, rat, 0.20, 0.85)
    out["vs_clt"]["band_mean_0.25_0.65"] = _band_mean(ce, rat, 0.25, 0.65)
    ref = yaml_mass(y, eta)
    out["mass_gate"] = mass_gate(eta, [m[0][0] for m in new["M"]], ref)
    out["mass_gate_old"] = mass_gate(eta, [m[0][0] for m in old["M"]], ref)
    return out


def main(argv=None) -> int:
    """``build <station_dir> <table.json>`` then ``report <table.json> <report.json>`` (login node, aeroenv)."""
    a = list(sys.argv[1:] if argv is None else argv)
    if a[:1] == ["build"] and len(a) == 3:
        d = build_table(Path(a[1]), a[2], label="cutoff_style 0 (T84)")
        print(d["notes"][1])
        return 0
    if a[:1] == ["report"] and len(a) == 3:
        rd = lambda p: json.loads((REPO / p).read_text())  # noqa: E731
        new = json.loads(Path(a[1]).read_text())
        r = report(new, rd("logs/l3v2/p7n71/sections/sonata_yaml.json"), rd("logs/l3v2/bd_variants/deck_table.json"), rd("logs/l5_twoway/t79/clt_stations.json"),
                   load_yaml(REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"))
        Path(a[2]).write_text(json.dumps(r, indent=1) + "\n")
        for k in ("vs_old", "vs_deck", "vs_clt"):
            print(k, {b: {q: round(v, 4) for q, v in r[k][b].items()} for b in r[k] if b.startswith("band")})
        for k in ("mass_gate", "mass_gate_old"):
            m = r[k]
            print(k, "n", m["n"], "mean|rel| %.4f" % m["mean_abs_rel"], "max|rel| %.4f" % m["max_abs_rel"], "ok", m["ok"])
        return 0
    print(main.__doc__)
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
