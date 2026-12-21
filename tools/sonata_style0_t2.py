"""sonata-style0-adoption T2: helper for the regeneration of the SONATA-derived artefacts with ``cutoff_style`` 0 (no SONATA here: it reads the station directories of ``tools/l7n_sonata.py``).

Pre-set rules: ``logs/sonata_style0/t2/README.md`` (written before any job).  Login node, ``scripts/aeroenv.sh python tools/sonata_style0_t2.py <command>``; every output goes to
``logs/sonata_style0/t2/`` and the stored style-2 products are only read.

    manifest <out.json> [paths...] sha256 of every stored product the unit reads, plus any extra paths (run before and after; never overwrites)
    compare-manifest <a> <b>       identical / added / removed / changed, exit 1 unless identical
    bound                          the arithmetic behind the 1e-3 bound, on the stored T84 numbers (``bound.json``)
    readback                       gate: every station directory records ``cutoff_style`` 0, the variant, the mesh and the yaml, every station ok (``readback.json``, exit 1 on a problem)
    spread                         per-station replicate spread (K and M) and its class (``spread.json``, ``spread.md``)
    diag-spread                    per-diagonal relative spread and the normalised bound expressed per diagonal (``diag_spread.json``, ``diag_spread.md``)
    products                       tables, shear / tension-centre tables and the BeamDyn blade file of replicate 1 (``products/``)
    vs-t84                         replicate 1 against T84's stored style-0 table, station files and blade file, same two-class rule (``vs_t84.json``, ``vs_t84.md``)
    convergence                    diagonal stiffnesses and mass per SONATA mesh at the convergence stations (``convergence.json``, ``convergence.md``)
    decks                          the four flexible q0-ladder decks with ONLY the blade file replaced (``decks/``), nothing is run

Two-class rule (README section 2): a spread / difference ``x = max(K, M)`` is ``reproducible`` at ``x <= 1e-9``, ``scattered-accepted`` at ``1e-9 < x <= 1e-3`` and ``finding`` above.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import os
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5tw_t84_gate as G  # noqa: E402
import l5tw_t84_of as OF  # noqa: E402
import twist_p1 as tp  # noqa: E402

T2 = REPO / "logs/sonata_style0/t2"
T84 = REPO / "logs/l5_twoway/t84"
SCRATCH = Path(os.environ.get("SCRATCH", "/scratch/leahk/eduardo.donestevez"))
YAML = REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"
DAT = "IEA-15-240-RWT_BeamDyn_Blade.dat"
BLADE_NAME = "IEA-15-240-RWT_BeamDyn_blade_sonata_style0_t2.dat"

TOL_REPRODUCIBLE = 1e-9  # README section 2
BOUND_SCATTERED = 1e-3
REPLICATES = 3
STYLE = 0
MESH = 400
T1_LARGEST_SPREAD = 8.1e-5  # logs/sonata_style0/t1/RESULT.md section 7.3: a2 vs c at eta 0.1, K
BASE_ETAS = (0.0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.075, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.555, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0)  # T84: 26 deck stations + 0.555
NOADH_ETAS = tuple(e for e in BASE_ETAS if e != 0.555)  # the 26 deck stations (style 2 `noadh` built 0.55 directly)
CONV_ETAS = (0.1, 0.25, 0.5, 0.55, 0.8, 0.95)
CONV_MESHES = (200, 400, 800)
DIAG = ("K11", "K22", "K33", "K44", "K55", "K66")
QUANTITIES = (*DIAG, "M11")


def key(eta: float) -> str:
    return f"{eta:.6f}"


# ------------------------------------------------------------------------------------------------------------
# metric and two-class rule
# ------------------------------------------------------------------------------------------------------------
def rel(a, ref) -> float:
    """``max|a - ref| / max|ref|`` (the metric of T1: the reference carries the scale)."""
    a, ref = np.asarray(a, float), np.asarray(ref, float)
    return float(np.abs(a - ref).max() / np.abs(ref).max())


def classify(x: float) -> str:
    if x <= TOL_REPRODUCIBLE:
        return "reproducible"
    if x <= BOUND_SCATTERED:
        return "scattered-accepted"
    return "finding"  # also NaN


def load_station_dir(root, etas) -> dict:
    """``{eta: (K, M)}`` of the single-station BeamDyn files ``<root>/eta_*/IEA-15-240-RWT_BeamDyn_Blade.dat`` (deck frame, 6x6)."""
    root = Path(root)
    files = {e: root / f"eta_{key(e)}" / DAT for e in etas}
    missing = [key(e) for e, f in files.items() if not f.exists()]
    if missing:
        raise FileNotFoundError(f"{root}: no station file for eta {', '.join(missing)}")
    out = {}
    for e, f in files.items():
        st, k, m = tp.parse_blade(f)
        if len(st) != 1 or abs(st[0] - e) > 1e-6:
            raise ValueError(f"{f}: expected one station at eta {key(e)}, found {st.tolist()}")
        out[e] = (k[0], m[0])
    return out


# ------------------------------------------------------------------------------------------------------------
# replicate spread
# ------------------------------------------------------------------------------------------------------------
def _pair(a, b) -> float:
    return max(rel(a, b), rel(b, a))  # symmetric: neither replicate is the reference


def replicate_spread(reps: dict, etas) -> dict:
    """Per station: the largest pairwise difference over the replicates, for K and for M (both orderings of every pair), the pair that gives it and the class of ``max(K, M)``."""
    if len(reps) < 2:
        raise ValueError("the spread needs at least two replicates")
    out = {}
    for e in etas:
        k = key(e)
        for j, r in reps.items():
            if e not in r:
                raise KeyError(f"replicate {j} lacks station {k}")
        row = {"n_replicates": len(reps)}
        for name, idx in (("K", 0), ("M", 1)):
            pairs = [(_pair(reps[i][e][idx], reps[j][e][idx]), [i, j]) for i, j in itertools.combinations(sorted(reps), 2)]
            val, who = max(pairs, key=lambda t: t[0])
            row[name], row[f"worst_pair_{name}"] = val, who
        row["class"] = classify(max(row["K"], row["M"]))
        out[k] = row
    return out


def diag_spread(reps: dict, etas, bound: float = BOUND_SCATTERED) -> dict:
    """Per station and per quantity (the six diagonals of K and M11): the largest pairwise RELATIVE difference of that diagonal over the replicates, ``|a - b| / min(|a|, |b|)`` (both
    orderings), and ``bound_as_relative``: what the matrix-normalised ``bound`` (``max|dX| / max|X|``, the metric of ``replicate_spread``) amounts to in that diagonal, ``bound * max|X| / |X_ii|``
    (means over the replicates).  Added after the verification of T2 (the bound was justified against per-component effects but bounds a matrix-normalised spread); the bound itself is unchanged."""
    if len(reps) < 2:
        raise ValueError("the spread needs at least two replicates")
    out = {}
    for e in etas:
        for j, r in reps.items():
            if e not in r:
                raise KeyError(f"replicate {j} lacks station {key(e)}")
        diag = {j: [reps[j][e][0][i, i] for i in range(6)] + [reps[j][e][1][0, 0]] for j in reps}
        row = {}
        for qi, q in enumerate(QUANTITIES):
            spread = max(abs(diag[i][qi] - diag[j][qi]) / min(abs(diag[i][qi]), abs(diag[j][qi])) for i, j in itertools.combinations(sorted(reps), 2))
            xmax = float(np.mean([np.abs(reps[j][e][0 if qi < 6 else 1]).max() for j in reps]))
            xii = float(np.mean([abs(diag[j][qi]) for j in reps]))
            row[q] = {"spread": float(spread), "bound_as_relative": bound * xmax / xii}
        out[key(e)] = row
    return out


# ------------------------------------------------------------------------------------------------------------
# mass probe: the exact region of a layer between its two boundaries, and the per-layer row
# ------------------------------------------------------------------------------------------------------------
def _shoelace(p) -> float:
    x, y = p[:, 0], p[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def _length(p) -> float:
    return float(np.hypot(*np.diff(p, axis=0).T).sum())


def _project(b, pt):
    """``(segment index, parameter in [0, 1], projected point)`` of ``pt`` on the polyline ``b`` (nearest point of the nearest segment)."""
    d = b[1:] - b[:-1]
    ll = np.einsum("ij,ij->i", d, d)
    t = np.clip(np.einsum("ij,ij->i", pt - b[:-1], d) / np.where(ll > 0, ll, 1.0), 0.0, 1.0)
    q = b[:-1] + t[:, None] * d
    i = int(np.argmin(np.hypot(*(q - pt).T)))
    return i, float(t[i]), q[i]


def _path(b, s0, t0, p0, s1, t1, p1, closed):
    """The points of ``b`` from the projection ``p0`` forward to ``p1`` (wrapping once when ``b`` is closed)."""
    if (s0, t0) <= (s1, t1):
        return np.vstack([p0, b[s0 + 1:s1 + 1], p1])
    if not closed:
        raise ValueError("the end projection precedes the start on an open boundary")
    return np.vstack([p0, b[s0 + 1:], b[1:s1 + 1], p1])


def region_area(a_pts, b_pts) -> dict:
    """Area of the region a SONATA layer occupies between its ``a`` boundary (the offset curve with the cut-off connectors, ``Layer.a_BSplineLst``) and its ``b`` boundary
    (``Layer.b_BSplineLst``), from the discretised boundaries.  A closed ``a`` (a whole-contour layer) gives the area between the two nested closed curves.  An open ``a``
    is closed by the part of ``b`` between the projections of its two end points (when ``b`` is closed, the way round whose length is nearer to that of ``a``).
    Returns ``{"area", "L_a", "L_b", "closed"}`` with ``L_b`` the length of the part of ``b`` used."""
    a, b = np.asarray(a_pts, float), np.asarray(b_pts, float)
    scale = max(_length(a), 1e-12)
    closed_a = bool(np.hypot(*(a[0] - a[-1])) < 1e-9 * scale)
    closed_b = bool(np.hypot(*(b[0] - b[-1])) < 1e-9 * scale)
    if closed_a:
        bb = b if closed_b else np.vstack([b, b[:1]])
        return {"area": abs(abs(_shoelace(bb[:-1])) - abs(_shoelace(a[:-1]))), "L_a": _length(a), "L_b": _length(bb), "closed": True}
    s0, t0, p0 = _project(b, a[0])
    s1, t1, p1 = _project(b, a[-1])
    cands = []  # (closing path from the projection of a's last point back to the projection of its first point, its length)
    for q, flip in (((s0, t0, p0, s1, t1, p1), True), ((s1, t1, p1, s0, t0, p0), False)):
        try:
            pth = _path(b, *q, closed_b)
        except ValueError:
            continue
        cands.append((pth[::-1] if flip else pth, _length(pth)))
    closing, lb = min(cands, key=lambda c: abs(c[1] - _length(a)))
    return {"area": abs(_shoelace(np.vstack([a, closing]))), "L_a": _length(a), "L_b": lb, "closed": False}


def layer_row(rec: dict, minlen: float, rho: float) -> dict:
    """One layer of the mass probe: ``rec`` carries the SONATA cell area of the layer (``cells_area``), its cell count and the exact region area between its boundaries (``region_area``, ``None``
    when it could not be computed).  ``ratio`` = cells / region, ``excess_cell_equivalents`` = excess area / (thickness x ``minlen``): the excess in units of one cell of the layer's own
    size, the scale at which an end or corner defect acts (one cell per defect at most; README of the probe, section 2)."""
    row = dict(rec)
    reg = rec.get("region_area")
    if reg is None or reg <= 0:
        row.update({"ratio": None, "excess_area": None, "excess_cell_equivalents": None, "excess_mass": None})
        return row
    ex = rec["cells_area"] - reg
    row.update({"ratio": rec["cells_area"] / reg, "excess_area": ex, "excess_cell_equivalents": ex / (rec["thickness"] * minlen), "excess_mass": ex * rho})
    return row


# ------------------------------------------------------------------------------------------------------------
# read-back gate
# ------------------------------------------------------------------------------------------------------------
def _json(path):
    try:
        return json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return None


def readback(root, *, style, variant, mesh, yaml_sha, etas) -> dict:
    """The gate of T1's read-back, read from the products: ``status.json`` and the stamp of every station record ``style`` (an int, not a bool), ``variant``, ``mesh`` and the yaml sha256, every
    expected station is ``ok`` (or ``cached`` under its own stamp) and has its file."""
    root, problems = Path(root), []
    want = {"cutoff_style": style, "mesh_resolution": mesh, "variant": variant}

    def check(what, rec, extra):
        for k, v in {**want, **extra}.items():
            got = rec.get(k)
            if got != v or (k in ("cutoff_style", "mesh_resolution") and type(got) is not int):
                problems.append(f"{what}: {k} is {got!r}, expected {v!r}")

    st = _json(root / "status.json")
    if not isinstance(st, dict):
        problems.append(f"{root}: status.json missing or unreadable")
    else:
        check("status.json", st, {"sha256": yaml_sha})
        status = st.get("status", {})
        for e in etas:
            s = status.get(key(e))
            if s is None:
                problems.append(f"status.json: no entry for eta {key(e)}")
            elif not (s.startswith("ok") or s.startswith("cached")):
                problems.append(f"status.json: eta {key(e)} is {s!r}")
        extra = sorted(set(status) - {key(e) for e in etas})
        if extra:
            problems.append(f"status.json: stations not expected: {extra}")
    for e in etas:
        d = root / f"eta_{key(e)}"
        stamp = _json(d / "cache_stamp.json")
        if not isinstance(stamp, dict):
            problems.append(f"eta_{key(e)}: cache_stamp.json missing or unreadable")
        else:
            check(f"eta_{key(e)}/cache_stamp.json", stamp, {"yaml_sha256": yaml_sha})
        if not (d / DAT).exists():
            problems.append(f"eta_{key(e)}: no {DAT}")
    return {"root": str(root), "ok": not problems, "problems": problems}


# ------------------------------------------------------------------------------------------------------------
# checksum manifest
# ------------------------------------------------------------------------------------------------------------
def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def manifest(paths) -> dict:
    """``{absolute path: sha256}`` of every file under ``paths`` (files or directories, recursively)."""
    out = {}
    for p in map(Path, paths):
        if not p.exists():
            raise FileNotFoundError(str(p))
        for f in sorted(p.rglob("*")) if p.is_dir() else [p]:
            if f.is_file():
                out[str(f.absolute())] = _sha256(f)
    return out


def compare_manifests(a: dict, b: dict) -> dict:
    added, removed = sorted(set(b) - set(a)), sorted(set(a) - set(b))
    changed = sorted(k for k in set(a) & set(b) if a[k] != b[k])
    return {"added": added, "removed": removed, "changed": changed, "identical": not (added or removed or changed)}


def stored_paths() -> list[Path]:
    """What the unit reads and must leave byte-identical: the style-2 products (A01-A06, A09), T84's style-0 references, T1's products, the q0 deck inputs it copies, the yaml and the tools it
    calls or must not change."""
    p = [REPO / s for s in (
        "logs/l3v2/p7n71/sonata", "logs/l3v2/p7n71/sonata_extra", "logs/l3v2/p7n71/sonata_noadh", "logs/l3v2/p7n71/sections",
        "logs/l5_twoway/t3/IEA-15-240-RWT_BeamDyn_blade_sonata.dat",
        "logs/l5_twoway/t84/sonata_style0", "logs/l5_twoway/t84/sonata_style0_table.json", "logs/l5_twoway/t84/IEA-15-240-RWT_BeamDyn_blade_sonata_style0.dat", "logs/l5_twoway/t84/step2_report.json",
        "logs/sonata_style0/t1",
        "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml", "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat",
        "tools/l7n_sonata.py", "tools/l3xm_t9_sonata.py", "tools/l3_w1_sonata_export.py", "tools/l3_w1_sonata_variants.py", "tools/l3_w2_sonata_cap.py",
        "tools/l7n_tables.py", "tools/l7n_bd.py", "tools/l5tw_t3_blade.py", "tools/l5tw_t84_gate.py", "tools/l5tw_t84_of.py", "tools/twist_p1.py",
    )]
    p += [SCRATCH / "l5_twoway/t44" / n / "flex" / f for n in OF.DT_DIRS.values() for f in OF.INPUTS]
    return p


# ------------------------------------------------------------------------------------------------------------
# comparisons under the same two-class rule
# ------------------------------------------------------------------------------------------------------------
def compare_tables(new: dict, ref: dict) -> dict:
    """Per station of two S14-style tables (``eta``, ``K``, ``M``): ``rel`` of K and of M against ``ref`` and the class of the larger."""
    if list(new["eta"]) != list(ref["eta"]):
        raise ValueError(f"the eta lists differ: {new['eta']} vs {ref['eta']}")
    out = {}
    for i, e in enumerate(new["eta"]):
        k, m = rel(new["K"][i], ref["K"][i]), rel(new["M"][i], ref["M"][i])
        out[key(e)] = {"K": k, "M": m, "class": classify(max(k, m))}
    return out


def _as_table(stations: dict) -> dict:
    etas = sorted(stations)
    return {"eta": etas, "K": [stations[e][0] for e in etas], "M": [stations[e][1] for e in etas]}


def compare_dirs(new_root, ref_root, etas) -> dict:
    return compare_tables(_as_table(load_station_dir(new_root, etas)), _as_table(load_station_dir(ref_root, etas)))


def compare_blades(a, b) -> dict:
    return compare_tables(*(dict(zip(("eta", "K", "M"), tp.parse_blade(p), strict=True)) for p in (a, b)))


# ------------------------------------------------------------------------------------------------------------
# products of replicate 1
# ------------------------------------------------------------------------------------------------------------
def _new(path: Path) -> Path:
    if path.exists():
        raise FileExistsError(f"{path} exists; products are never overwritten")
    return path


def build_products(base_dir, noadh_dir, out_dir, *, replicate: int = 1, deck: Path = G.DECK) -> dict:
    """Tables (base, ``noadh``), shear / tension-centre tables and the BeamDyn blade file from the station directories of ONE replicate, by the functions that built the style-2 products
    (``l5tw_t84_gate.build_table`` = the loader of T3 / T71, ``l7n_tables.table``, ``l5tw_t3_blade.write_blade``); refuses to overwrite and writes nothing unless every deck station is present."""
    import l5tw_t3_blade as T3B
    import l7n_tables as NT

    out = Path(out_dir)
    names = {"base_table": "sonata_style0_base_r1.json", "noadh_table": "sonata_style0_noadh_r1.json", "centres_base": "centres_deck_sonata_style0.json",
             "centres_noadh": "centres_deck_noadh_style0.json", "blade": BLADE_NAME}
    paths = {k: out / v for k, v in names.items()}
    for p in paths.values():
        _new(p)
    eta_deck, Kd, _ = tp.parse_blade(deck)
    for d in (base_dir, noadh_dir):
        load_station_dir(d, eta_deck.tolist())  # FileNotFoundError before anything is written (build_table would interpolate a missing station)
    out.mkdir(parents=True, exist_ok=True)
    adh = {"base": "SONATA's own TE adhesive", "noadh": "SONATA's TE adhesive cells deleted (the yaml as written)"}
    tables = {}
    for variant, root, path in (("base", base_dir, paths["base_table"]), ("noadh", noadh_dir, paths["noadh_table"])):
        d = G.build_table(Path(root), path, label=f"sonata_style0_{variant}_r{replicate}")
        d["notes"][0] = (f"SONATA 2026 (c067e7a) + ANBA4 (9204862) on tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml, mesh {MESH}, variant {variant}, {adh[variant]}, "
                         f"cutoff_style {STYLE}, replicate {replicate} (sonata-style0-adoption T2, tools/l7n_sonata.py)")
        d["provenance"], d["cutoff_style"], d["replicate"] = d["notes"][0], STYLE, replicate
        Path(path).write_text(json.dumps(d))
        tables[variant] = d
    for variant, centres in (("base", paths["centres_base"]), ("noadh", paths["centres_noadh"])):
        Ks = np.array(tables[variant]["K"])
        td, ts = NT.table("deck", eta_deck, Kd), NT.table("sonata", eta_deck, Ks)
        centres.write_text(json.dumps({"eta": eta_deck.tolist(), "deck": {k: v.tolist() for k, v in td.items() if k != "name"}, "sonata": {k: v.tolist() for k, v in ts.items() if k != "name"},
                                       "provenance": tables[variant]["provenance"], "cutoff_style": STYLE, "replicate": replicate}) + "\n")
    eta, K, M, _ = T3B.load_sonata(paths["base_table"])
    T3B.write_blade(paths["blade"], eta, K, M)
    return paths


# ------------------------------------------------------------------------------------------------------------
# convergence of the section discretisation
# ------------------------------------------------------------------------------------------------------------
def convergence(roots: dict, etas) -> dict:
    """Per station and SONATA mesh: the six diagonal stiffnesses, ``M11`` (mass per length) and the relative step ``value(hi) / value(lo) - 1`` between consecutive meshes.  A (station, mesh)
    SONATA did not build (no station file) is ``None`` and so are the steps that need it: it is reported as not measured, nothing is filled in."""
    meshes = sorted(roots)
    out = {}
    for e in etas:
        row = {}
        for m in meshes:
            try:
                k, mm = load_station_dir(roots[m], [e])[e]
                row[str(m)] = {"K_diag": np.diag(k).tolist(), "M11": float(mm[0, 0])}
            except FileNotFoundError:
                row[str(m)] = None
        for lo, hi in zip(meshes[:-1], meshes[1:], strict=True):
            a, b = row[str(lo)], row[str(hi)]
            row[f"step_{lo}_{hi}"] = None if a is None or b is None else {"K_diag": [y / x - 1.0 for x, y in zip(a["K_diag"], b["K_diag"], strict=True)], "M11": b["M11"] / a["M11"] - 1.0}
        out[key(e)] = row
    return out


# ------------------------------------------------------------------------------------------------------------
# decks
# ------------------------------------------------------------------------------------------------------------
def build_decks(blade, out_root, q0_root, dt_dirs=None) -> dict:
    """Copies of the q0 flexible decks (the five input files, ``l5tw_t84_of.copy_deck``) with ONLY the blade file replaced, ``common`` linked to q0's; nothing is run.  An existing deck is refused."""
    dt_dirs = OF.DT_DIRS if dt_dirs is None else dt_dirs
    out_root, q0_root, blade = Path(out_root), Path(q0_root), Path(blade)
    differing = {}
    for name in dt_dirs.values():
        src, dst = q0_root / name / "flex", out_root / name / "flex"
        OF.copy_deck(src, dst, blade)
        link = out_root / name / "common"
        if not link.exists():
            link.symlink_to((q0_root / name / "common").resolve())
        differing[name] = OF.file_diff(src, dst)
    blade_ok = all(_sha256(out_root / n / "flex" / OF.BLADE) == _sha256(blade) for n in dt_dirs.values())
    return {"differing": differing, "blade_is_the_given_file": blade_ok, "ok": blade_ok and all(v == [OF.BLADE] for v in differing.values())}


# ------------------------------------------------------------------------------------------------------------
# the arithmetic behind the 1e-3 bound
# ------------------------------------------------------------------------------------------------------------
def bound_arithmetic(step2_report, t1_largest: float = T1_LARGEST_SPREAD, bound: float = BOUND_SCATTERED) -> dict:
    """README section 2: ``bound`` against the largest spread measured in T1 and against the style effect |style 0 / style 2 - 1| of T84's ``step2_report.json`` (``vs_old``: band means and stations)."""
    vs = json.loads(Path(step2_report).read_text())["vs_old"]
    quantities = ("EA", "EI_edge", "EI_flap", "GJ")
    bands = {b: {q: abs(vs[f"band_mean_{b}"][q] - 1.0) for q in quantities} for b in ("0.25_0.65", "0.20_0.85")}

    def smallest(lo, hi):
        res = {}
        for q in quantities:
            rows = [(abs(v[q] - 1.0), float(e)) for e, v in vs["stations"].items() if lo - 1e-9 <= float(e) <= hi + 1e-9]
            eff, eta = min(rows)
            res[q] = {"effect": eff, "eta": eta}
        return res

    in_band, everywhere = smallest(0.20, 0.85), smallest(0.0, 1.0)
    least_band_mean = min(min(b.values()) for b in bands.values())
    return {
        "bound": bound, "t1_largest_spread": t1_largest, "one_order_above_t1": 10 * t1_largest, "bound_over_t1": bound / t1_largest, "bound_covers_t1_by_an_order": bool(bound >= 10 * t1_largest),
        "band_mean_effect_0.25_0.65": bands["0.25_0.65"], "band_mean_effect_0.20_0.85": bands["0.20_0.85"],
        "smallest_band_mean_effect": least_band_mean, "band_mean_over_bound_min": least_band_mean / bound, "bound_an_order_below_band_means": bool(least_band_mean >= 10 * bound),
        "smallest_station_effect_in_0.20_0.85": in_band, "station_effect_in_band_an_order_above_bound": bool(min(v["effect"] for v in in_band.values()) >= 10 * bound),
        "smallest_station_effect_all": everywhere,
    }


# ------------------------------------------------------------------------------------------------------------
# command line
# ------------------------------------------------------------------------------------------------------------
def _write(path: Path, text: str, *, new: bool = False) -> None:
    path = Path(path)
    if new:
        _new(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def _sha_yaml() -> str:
    return _sha256(YAML)


def _dirs():
    """(label, directory, variant, mesh, etas) of every station directory the jobs write."""
    out = [(f"base/r{j}", T2 / "base" / f"r{j}", "base", MESH, BASE_ETAS) for j in range(1, REPLICATES + 1)]
    out += [(f"noadh/r{j}", T2 / "noadh" / f"r{j}", "noadh", MESH, NOADH_ETAS) for j in range(1, REPLICATES + 1)]
    out += [(f"conv/m{m}", T2 / "conv" / f"m{m}", "base", m, CONV_ETAS) for m in CONV_MESHES]
    return out


def _fmt(x: float) -> str:
    return f"{x:.2e}"


def cmd_readback(a) -> int:
    res = {label: readback(d, style=STYLE, variant=v, mesh=m, yaml_sha=_sha_yaml(), etas=etas) for label, d, v, m, etas in _dirs()}
    _write(T2 / "readback.json", json.dumps(res, indent=1) + "\n")
    for label, r in res.items():
        print(f"{label}: {'ok' if r['ok'] else 'PROBLEMS'}", *r["problems"][:3])
    return 0 if all(r["ok"] for r in res.values()) else 1


def cmd_spread(a) -> int:
    res, lines = {}, []
    for variant, etas in (("base", BASE_ETAS), ("noadh", NOADH_ETAS)):
        reps = {j: load_station_dir(T2 / variant / f"r{j}", etas) for j in range(1, REPLICATES + 1)}
        res[variant] = replicate_spread(reps, etas)
        lines += [f"### {variant}: per-station replicate spread (max pairwise `max|dX|/max|X_ref|`, both orderings, R = {REPLICATES}, mesh {MESH}, cutoff_style {STYLE})", "",
                  "| eta | K | M | class | worst pair K | worst pair M |", "|---|---|---|---|---|---|"]
        lines += [f"| {k} | {_fmt(r['K'])} | {_fmt(r['M'])} | {r['class']} | {r['worst_pair_K']} | {r['worst_pair_M']} |" for k, r in res[variant].items()]
        counts = {c: sum(r["class"] == c for r in res[variant].values()) for c in ("reproducible", "scattered-accepted", "finding")}
        lines += ["", f"counts: {counts}", ""]
        print(variant, counts)
    _write(T2 / "spread.json", json.dumps(res, indent=1) + "\n")
    _write(T2 / "spread.md", "\n".join(lines) + "\n")
    return 0


def cmd_diag_spread(a) -> int:
    res, lines = {}, []
    for variant, etas in (("base", BASE_ETAS), ("noadh", NOADH_ETAS)):
        reps = {j: load_station_dir(T2 / variant / f"r{j}", etas) for j in range(1, REPLICATES + 1)}
        res[variant] = diag_spread(reps, etas)
        lines += [f"### {variant}: per-diagonal relative spread (max pairwise `|a-b|/min(|a|,|b|)` over R = {REPLICATES}) and the 1e-3 normalised bound expressed in each diagonal", "",
                  "| eta | largest spread (quantity) | K66 = GJ spread | 1e-3 normalised = X of GJ | 1e-3 normalised = X of EA (K33) |", "|---|---|---|---|---|"]
        for k, r in res[variant].items():
            q = max(QUANTITIES, key=lambda n: r[n]["spread"])
            lines.append(f"| {k} | {r[q]['spread']:.2e} ({q}) | {r['K66']['spread']:.2e} | {r['K66']['bound_as_relative']:.1%} | {r['K33']['bound_as_relative']:.2%} |")
        lines.append("")
        worst = max(((r[q]["spread"], k, q) for k, r in res[variant].items() for q in QUANTITIES))
        print(variant, "largest per-diagonal spread %.3e at eta %s in %s" % worst)
    _write(T2 / "diag_spread.json", json.dumps(res, indent=1) + "\n")
    _write(T2 / "diag_spread.md", "\n".join(lines) + "\n")
    return 0


def cmd_products(a) -> int:
    for label, d, v, m, etas in _dirs()[:1] + _dirs()[REPLICATES:REPLICATES + 1]:
        r = readback(d, style=STYLE, variant=v, mesh=m, yaml_sha=_sha_yaml(), etas=etas)
        if not r["ok"]:
            print("read-back failed, nothing written:", label, r["problems"][:3])
            return 1
    paths = build_products(T2 / "base/r1", T2 / "noadh/r1", T2 / "products")
    for k, p in paths.items():
        print(k, p.relative_to(REPO), _sha256(p))
    return 0


def cmd_vs_t84(a) -> int:
    new = json.loads((T2 / "products/sonata_style0_base_r1.json").read_text())
    ref = json.loads((T84 / "sonata_style0_table.json").read_text())
    res = {"table_26": compare_tables(new, ref), "station_files_27": compare_dirs(T2 / "base/r1", T84 / "sonata_style0", BASE_ETAS), "blade_26": compare_blades(T2 / "products" / BLADE_NAME, T84 / "IEA-15-240-RWT_BeamDyn_blade_sonata_style0.dat")}
    res["blade_sha256"] = {"t2": _sha256(T2 / "products" / BLADE_NAME), "t84": _sha256(T84 / "IEA-15-240-RWT_BeamDyn_blade_sonata_style0.dat")}
    _write(T2 / "vs_t84.json", json.dumps(res, indent=1) + "\n")
    lines = ["| eta | table K | table M | class | station file K | station file M | class | blade K | blade M | class |", "|---|---|---|---|---|---|---|---|---|---|"]
    for k in res["station_files_27"]:
        t, s, b = res["table_26"].get(k), res["station_files_27"][k], res["blade_26"].get(k)
        cell = lambda r: [_fmt(r["K"]), _fmt(r["M"]), r["class"]] if r else ["-", "-", "-"]  # noqa: E731
        lines.append("| " + " | ".join([k, *cell(t), *cell(s), *cell(b)]) + " |")
    _write(T2 / "vs_t84.md", "\n".join(lines) + "\n")
    for part in ("table_26", "station_files_27", "blade_26"):
        print(part, {c: sum(r["class"] == c for r in res[part].values()) for c in ("reproducible", "scattered-accepted", "finding")})
    return 0


def cmd_convergence(a) -> int:
    res = convergence({m: T2 / "conv" / f"m{m}" for m in CONV_MESHES}, CONV_ETAS)
    _write(T2 / "convergence.json", json.dumps(res, indent=1) + "\n")
    lines = ["| eta | quantity | mesh 200 | mesh 400 | mesh 800 | step 200->400 | step 400->800 |", "|---|---|---|---|---|---|---|"]

    def cell(rec, i, fmt):
        return "not measured" if rec is None else fmt(rec["K_diag"][i] if i < 6 else rec["M11"])

    for k, r in res.items():
        for i, name in enumerate((*DIAG, "M11")):
            vals = [cell(r[str(m)], i, lambda v: f"{v:.6e}") for m in CONV_MESHES]
            steps = [cell(r[s], i, lambda v: f"{v * 100:+.3f} %") for s in ("step_200_400", "step_400_800")]
            lines.append(f"| {k} | {name} | " + " | ".join([*vals, *steps]) + " |")
    _write(T2 / "convergence.md", "\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


def cmd_decks(a) -> int:
    rep = build_decks(T2 / "products" / BLADE_NAME, T2 / "decks", SCRATCH / "l5_twoway/t44")
    _write(T2 / "decks.json", json.dumps(rep, indent=1) + "\n")
    print(rep)
    return 0 if rep["ok"] else 1


def cmd_manifest(a) -> int:
    m = manifest([*stored_paths(), *map(Path, a.extra)])
    _write(Path(a.out), json.dumps(m, indent=0, sort_keys=True) + "\n", new=True)
    print(len(m), "files;", "sha256 of the manifest file:", _sha256(Path(a.out)))
    return 0


def cmd_compare_manifest(a) -> int:
    c = compare_manifests(json.loads(Path(a.a).read_text()), json.loads(Path(a.b).read_text()))
    print({k: (v if k == "identical" else len(v)) for k, v in c.items()})
    for k in ("added", "removed", "changed"):
        print(k, c[k][:10])
    return 0 if c["identical"] else 1


def cmd_bound(a) -> int:
    b = bound_arithmetic(T84 / "step2_report.json")
    _write(T2 / "bound.json", json.dumps(b, indent=1) + "\n")
    print(json.dumps(b, indent=1))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for n in ("readback", "spread", "diag-spread", "products", "vs-t84", "convergence", "decks", "bound"):
        sub.add_parser(n)
    mp = sub.add_parser("manifest")
    mp.add_argument("out")
    mp.add_argument("extra", nargs="*", help="further files or directories to record (e.g. the committed T2 products)")
    c = sub.add_parser("compare-manifest")
    c.add_argument("a")
    c.add_argument("b")
    a = ap.parse_args(argv)
    return {"readback": cmd_readback, "spread": cmd_spread, "diag-spread": cmd_diag_spread, "products": cmd_products, "vs-t84": cmd_vs_t84, "convergence": cmd_convergence, "decks": cmd_decks, "manifest": cmd_manifest,
            "compare-manifest": cmd_compare_manifest, "bound": cmd_bound}[a.cmd](a)


if __name__ == "__main__":
    raise SystemExit(main())
