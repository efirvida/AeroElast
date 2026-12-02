"""T24 (odd/tasks/l3-cross-model-multiblade.md, S19): LC2 (tip flap load) review on IEA-22 and IEA-3.4 against references built the way the shell case is.

    scripts/aeroenv.sh python tools/l3xm_t24_lc2.py selftest
    scripts/aeroenv.sh python tools/l3xm_t24_lc2.py shell   --blade iea22|iea34      # SLURM: shell FE variants + CLT of the mesh (N20); logs/l3xm/t24/<blade>/shell/
    scripts/aeroenv.sh python tools/l3xm_t24_lc2.py bd      --blade iea22|iea34      # SLURM: BeamDyn LC2 on every beam variant, p60 and the order check; logs/l3xm/t24/<blade>/bd/
    scripts/aeroenv.sh python tools/l3xm_t24_lc2.py report  --blade iea22|iea34      # login node: tables, chains; logs/l3xm/t24/<blade>/report/

What is measured (all LC2, the T7 scaled load, linear; the tip is the flap component; N20 chord-scaled gmsh mesh of the blade, the cache of the S-2 / T13 / T19 runs):

* BeamDyn (OpenFAST v5 BD driver, p60, load scale 1e-4, as ``l3xm_t2_run.static`` / ``l3xm_t19_bd``) on the own-adhesive SONATA 6x6 at nested station sets (``l3xm_t24_stations.py``): the
  as-written set (L0), then refinements.  The tip and the translations of nine FE nodes between 0.5 L and the tip are read (``bd_static_reference --nodes`` convention).
* BeamDyn variants on the finest set S*: ``trunc`` (the SONATA beyond the last shell S-1 station replaced by that station's 6x6, held to the tip), ``shellgrid`` (S* sampled at the shell S-1
  stations, held to the tip), ``shellEI`` (``shellgrid`` with the principal EI scaled to the shell S-1 EI, as T19 ``son_shellz_ei``), ``clt`` (S* with the principal EI scaled to the plane-cut
  CLT EI of the mesh, as T19 ``son40_clt``).
* The shell FE on the same mesh: the as-written load (arc-weighted ring, resultant at the arc centroid, control), ``axis`` (the same ring, weights corrected so that the resultant acts through the
  reference axis with no couple about it: the BeamDyn load) and ``axisu`` (same with uniform ring weights).  Readings: the as-written ring mean, and the rigid-fit translation of the tip ring at the
  reference axis (the BeamDyn tip node).  Deflection profiles at the reference axis at every extractor station.
* CLT EI of the mesh at every SONATA station of the finest set (extraction-independent section response).

Nothing runs at import.  Run through ``scripts/aeroenv.sh``.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l3xm_blade as B  # noqa: E402

OUT = REPO / "logs/l3xm/t24"
SETS = OUT / "sonata/sets.json"
SCALE = 1.0e-4
ORDER = 60
LC_FLAP, LC_EDGE = 4, 3  # 0-based rows of the 6x6 whose load-case stiffness is the flap / edge EI (l3xm_t19_bd)
TARGET_ETA = (0.5, 0.7, 0.8, 0.85, 0.9, 0.95, 0.98, 0.995, 1.0)  #: nodes read (nearest GLL node, nine at most)
CHUNKS = {"iea22": ("mid", "quarter_a", "quarter_b", "tip_a", "tip_b"), "iea34": ("uni_a", "uni_b", "tip")}
SONATA_BASE = {"iea22": ("logs/l3xm/iea22/sonata/base",), "iea34": ("logs/l3xm/iea34/sonata/base", "logs/l3xm/iea34/t16/sonata/base")}
SON_RECORDED = {"iea22": REPO / "logs/l3xm/iea22/bd/iea22/N20/report_bd/results.json", "iea34": REPO / "logs/l3xm/iea34/bd/iea34/N20/report_bd/results.json"}


def r6(x):
    return round(float(x), 6)


# ------------------------------------------------------------------------------------------------ pure functions
def level_etas(blade_key: str, sets: dict) -> list[tuple[str, list[float]]]:
    """Nested station sets ``[(name, sorted etas)]`` of the blade, coarse to fine (the first is the set the recorded BeamDyn run was built on)."""
    s = sets[blade_key]
    if blade_key == "iea22":
        l0 = sorted({r6(k / 29) for k in range(30)})
        l1 = sorted({*l0, *s["mid"]})
        l2 = sorted({*l1, *s["quarter"], *(e for e in s["deck"] if e not in l0)})
        l3 = sorted({*l2, *s["tip"]}) if "tip" in s else None
        return [("L0", l0), ("L1", l1), ("L2", l2)] + ([("L3", l3)] if l3 else [])
    l0 = sorted(s["deck"])
    l1 = sorted({*l0, *s["t16"]})
    l2 = sorted({*l1, *s["uni"]})
    l3 = sorted({*l2, *s["tip"]})
    return [("L0", l0), ("L1", l1), ("L2", l2), ("L3", l3)]


def gll_etas(order: int) -> np.ndarray:
    """Gauss-Lobatto-Legendre nodes of a ``order``-th order element mapped to eta in [0, 1] (BeamDyn FE nodes with Gauss quadrature, node 1 = root, order + 1 = tip)."""
    from numpy.polynomial import legendre as lg

    c = np.zeros(order + 1)
    c[order] = 1.0
    x = np.concatenate([[-1.0], np.sort(lg.legroots(lg.legder(c))), [1.0]])
    return 0.5 * (x + 1.0)


def pick_nodes(order: int, targets=TARGET_ETA) -> tuple[int, ...]:
    """1-based FE node numbers nearest to each target eta (unique, ascending, at most nine)."""
    e = gll_etas(order)
    nodes = sorted({int(np.argmin(np.abs(e - t))) + 1 for t in targets})
    return tuple(nodes[-9:])


def balanced_weights(x, w, a_x):
    """Ring weights ``w`` (any positive weights) corrected so that they sum to 1 and ``sum(w_i (x_i - a_x)) = 0``: a unit force in the direction normal to ``x`` acts through the line ``x = a_x``
    with no couple about it.  ``w_i = w0_i (1 + kappa (x_i - xbar))``, ``kappa = -(xbar - a_x) / var`` (``xbar``, ``var`` the ``w0``-weighted mean and variance of ``x``)."""
    x = np.asarray(x, float)
    w0 = np.asarray(w, float) / np.sum(w)
    xbar = float(np.sum(w0 * x))
    var = float(np.sum(w0 * (x - xbar) ** 2))
    kappa = -(xbar - a_x) / var
    return w0 * (1.0 + kappa * (x - xbar)), {"xbar": xbar, "var": var, "kappa": float(kappa), "offset": xbar - a_x}


def rigid_axis_reading(xyz, u, a):
    """``(u_a, u0, theta)``: rigid-body fit ``u_k = u0 + theta x (x_k - c)`` of the node set (``c`` its centroid, as ``postprocess.sectional.rigid_rotation_fit``) and the translation it gives at the
    point ``a`` (``u0 + theta x (a - c)``); the fit is centred, so ``u0`` is the mean translation."""
    xyz, u = np.asarray(xyz, float), np.asarray(u, float)
    c = xyz.mean(axis=0)
    d = xyz - c
    n = len(d)
    A = np.zeros((3 * n, 6))
    A[:, :3] = np.tile(np.eye(3), (n, 1))
    A[0::3, 4], A[0::3, 5] = d[:, 2], -d[:, 1]
    A[1::3, 3], A[1::3, 5] = -d[:, 2], d[:, 0]
    A[2::3, 3], A[2::3, 4] = d[:, 1], -d[:, 0]
    sol = np.linalg.lstsq(A, u.ravel(), rcond=None)[0]
    u0, th = sol[:3], sol[3:]
    return u0 + np.cross(th, np.asarray(a, float) - c), u0, th


def chain(values: list[tuple[str, float]]) -> dict:
    """Multiplicative chain: ``values`` = ``[(label, tip), ...]``; step i is ``values[i] / values[i + 1]`` (how far the quantity above sits over the next one) and the product of the steps is
    ``values[0] / values[-1]`` exactly (each factor is a ratio of two measured values)."""
    f = [values[i][1] / values[i + 1][1] for i in range(len(values) - 1)]
    prod = float(np.prod(f))
    return {"steps": [{"from": values[i][0], "to": values[i + 1][0], "factor": f[i], "pct": 100.0 * (f[i] - 1.0)} for i in range(len(f))],
            "total_factor": values[0][1] / values[-1][1], "product": prod, "total_pct": 100.0 * (prod - 1.0), "closure_rel": prod / (values[0][1] / values[-1][1]) - 1.0}


def convergence(levels: list[tuple[str, float]]) -> list[dict]:
    """Signed % change of the tip between consecutive levels."""
    return [{"from": levels[i][0], "to": levels[i + 1][0], "pct": 100.0 * (levels[i + 1][1] / levels[i][1] - 1.0)} for i in range(len(levels) - 1)]


# ------------------------------------------------------------------------------------------------ station data
def sonata_dirs(blade_key: str) -> list[Path]:
    return [REPO / d for d in SONATA_BASE[blade_key]] + [OUT / "sonata" / blade_key / c for c in CHUNKS[blade_key]]


def check_dirs(blade, dirs):
    """Every station directory that has a status.json must carry this blade's yaml sha256 (a result of another yaml is not this blade's)."""
    import hashlib

    sha = hashlib.sha256(Path(blade.yaml).read_bytes()).hexdigest()
    seen = {}
    for d in dirs:
        st = d / "status.json"
        if st.is_file():
            got = json.loads(st.read_text()).get("sha256")
            if got != sha:
                raise SystemExit(f"{st}: yaml sha256 {got} differs from {blade.yaml} ({sha})")
            seen[str(d.relative_to(REPO))] = json.loads(st.read_text())["status"]
    return sha, seen


def load_stations(blade):
    from l3xm_t19_sections import load_6x6_stations

    return load_6x6_stations(sonata_dirs(blade.key), blade.blade_length_m)


def shell_s1(blade_key):
    d = json.loads((OUT.parent / blade_key / "N20/ei_sonata/result.json").read_text())
    return {"z": np.asarray(d["z_m"], float), "flap": np.asarray(d["ei"]["shell"]["flap"], float), "edge": np.asarray(d["ei"]["shell"]["edge"], float)}


def pick_level(eta, K, M, etas):
    """The stations of ``eta`` that belong to ``etas`` (6-decimal match); returns ``(eta, K, M, missing)``."""
    want = {r6(e) for e in etas}
    m = np.array([r6(e) in want for e in eta])
    have = {r6(e) for e in eta[m]}
    return eta[m], K[m], M[m], sorted(want - have)


def build_variants(blade, shell_ei, clt) -> tuple[dict, dict]:
    """``({name: (eta, K, M)}, info)``: the level sets and the S* variants (see the module docstring).  ``clt`` = ``{eta6: (ei_flap, ei_edge)}`` of the mesh at the SONATA stations (or ``None``)."""
    from l3xm_t19_bd import LC_EDGE as _E
    from l3xm_t19_bd import LC_FLAP as _F
    from l3xm_t19_bd import load_case, scale_principal_ei
    from l3xm_t19_sections import interp_6x6, props_6x6

    assert (_F, _E) == (LC_FLAP, LC_EDGE)
    length = blade.blade_length_m
    sets = json.loads(SETS.read_text())
    eta_a, K_a, M_a = load_stations(blade)
    out, info = {}, {"levels": {}}
    for name, etas in level_etas(blade.key, sets):
        e, k, m, missing = pick_level(eta_a, K_a, M_a, etas)
        out[name] = (e, k, m)
        info["levels"][name] = {"stations": int(len(e)), "missing": missing}
    if blade.key == "iea22":  # the recorded as-written blade file (T8a): deck station 0.034483 failed in SONATA and is interpolated between the nearest T8a stations (0.03 and 0.036), l3xm_t2_run.sonata_tables
        e_d, k_d, m_d, _ = pick_level(eta_a, K_a, M_a, sets["iea22"]["deck"])
        e0 = r6(1 / 29)
        assert e0 not in {r6(x) for x in e_d}
        lo, hi = float(e_d[e_d < e0].max()), float(e_d[e_d > e0].min())
        k_i, m_i = interp_6x6(e_d, k_d, m_d, np.array([e0]))
        e_w, k_w, m_w, _ = pick_level(eta_a, K_a, M_a, level_etas(blade.key, sets)[0][1])
        order = np.argsort(np.concatenate([e_w, [e0]]))
        out["L0w"] = (np.concatenate([e_w, [e0]])[order], np.concatenate([k_w, k_i])[order], np.concatenate([m_w, m_i])[order])
        info["L0w_interpolated"] = {"eta": e0, "between": [lo, hi]}
    top = [n for n in out if n != "L0w"][-1]
    e_t, K_t, M_t = out[top]
    ez = shell_ei["z"] / length
    # trunc: SONATA kept up to the last shell station, its 6x6 there held to the tip
    k_last, m_last = interp_6x6(e_t, K_t, M_t, ez[-1:])
    keep = e_t < ez[-1]
    out["trunc"] = (np.concatenate([e_t[keep], [ez[-1], 1.0]]), np.concatenate([K_t[keep], k_last, k_last]), np.concatenate([M_t[keep], m_last, m_last]))
    # shellgrid: S* sampled at the shell stations (root: SONATA's own value), tip held from the last shell station
    src = np.concatenate([[0.0], ez, [ez[-1]]])
    k_g, m_g = interp_6x6(e_t, K_t, M_t, src)
    eta_g = np.concatenate([[0.0], ez, [1.0]])
    out["shellgrid"] = (eta_g, k_g, m_g)
    k_tip, m_tip = interp_6x6(e_t, K_t, M_t, np.concatenate([[0.0], ez, [1.0]]))  # T19 son_shellz: the same grid, SONATA's own tip station (not held) at eta = 1
    out["shellgrid_tipK"] = (eta_g, k_tip, m_tip)
    for lv in [n for n in out if n.startswith("L") and n not in ("L0", "L0w", top) and len(n) == 2]:  # the same on the coarser sets: T19 R2 (L1 of IEA-34 = its son40 -> son_shellz)
        k_l, m_l = interp_6x6(*out[lv], np.concatenate([[0.0], ez, [1.0]]))
        out[f"shellgrid_tipK_{lv}"] = (eta_g, k_l, m_l)
    # shellEI: the principal EI of shellgrid scaled to the shell S-1 EI (load-case ratio, as T19 son_shellz_ei), the first / last factor held to the ends
    kz, _ = interp_6x6(e_t, K_t, M_t, ez)
    sf = shell_ei["flap"] / load_case(kz, LC_FLAP)
    se = shell_ei["edge"] / load_case(kz, LC_EDGE)
    sf_g, se_g = np.concatenate([[sf[0]], sf, [sf[-1]]]), np.concatenate([[se[0]], se, [se[-1]]])
    out["shellEI"] = (eta_g, np.array([scale_principal_ei(k, a, b) for k, a, b in zip(k_g, sf_g, se_g, strict=True)]), m_g)
    for b, (lo, hi) in enumerate(((0.0, 0.2), (0.2, 0.85), (0.85, 1.0))):  # the shell EI only where eta is in the band (the factor 1 elsewhere), as T19 son_shellz_ei_b0 / b1 / b2
        inside = (eta_g >= lo) & ((eta_g < hi) | (b == 2))
        out[f"shellEI_b{b}"] = (eta_g, np.array([scale_principal_ei(k, a, c) for k, a, c in zip(k_g, np.where(inside, sf_g, 1.0), np.where(inside, se_g, 1.0), strict=True)]), m_g)
    info["shellEI_factor_flap"] = {"min": float(sf.min()), "max": float(sf.max()), "last": float(sf[-1])}
    if clt is not None:
        rows, miss = [], []
        for e, k, m in zip(e_t, K_t, M_t, strict=True):
            c = clt.get(r6(e))
            if c is None:
                miss.append(float(e))
                rows.append(k)
                continue
            p = props_6x6(k, m)
            rows.append(scale_principal_ei(k, c[0] / p["ei_flap"], c[1] / p["ei_edge"]))
        out["clt"] = (e_t, np.array(rows), M_t)
        info["clt_missing"] = miss
    info["top"] = top
    return out, info


def write_bd_blade(blade, dst: Path, eta, K, M):
    """The deck blade file with its properties replaced by ``(eta, K, M)``; ``station_total`` follows the new station count (``l3xm_t19_bd.prep``)."""
    from l3xm_t2_run import write_blade

    dst.parent.mkdir(parents=True, exist_ok=True)
    write_blade(blade.bd_blade, dst, eta, K, M)
    text, hit = re.subn(r"^([ \t]*)\d+([ \t]+station_total)", lambda m: f"{m[1]}{len(eta)}{m[2]}", dst.read_text(), count=1, flags=re.M)
    assert hit == 1, "station_total line not found"
    dst.write_text(text)


# ------------------------------------------------------------------------------------------------ BeamDyn
def bd_lc2(blade, tag: str, blade_file: Path, order: int, bd_dir: str = "bd"):
    """One BeamDyn LC2 static run (v5 driver, ``scale``) with the tip and nine node outputs; returns the record (S-2 scaled tips, node profile) and writes ``bd/<tag>/result.json``."""
    import bd_static_reference as bs
    from l3xm_t2_run import sha

    root = OUT / blade.key / bd_dir / tag
    root.mkdir(parents=True, exist_ok=True)
    nodes = pick_nodes(order)
    bs.GEOMETRY, bs.INPUTS, bs.LOGS, bs.PROPERTIES = blade.bd_primary_path(), root / "inputs", root / "out", blade_file
    name = bs.build("LC2", order, SCALE, nodes)
    out = bs.LOGS / name
    out.mkdir(parents=True, exist_ok=False)
    drv = out / "driver.dvr"
    drv.write_text((bs.INPUTS / name / "driver.dvr").read_text())
    t0 = time.time()
    with (out / "driver.log").open("w") as log:
        subprocess.run([str(bs.BINARY), str(drv)], cwd=out, stdout=log, stderr=subprocess.STDOUT, check=True, env={**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"})
    if "terminated normally" not in (out / "driver.log").read_text():
        raise RuntimeError(f"{tag}: driver did not terminate normally")
    text = (out / "driver.out").read_text()
    tip = bs.parse_output(text)
    vals = bs.parse_output(text, bs.node_channels(nodes))
    pts = bs.reference_points(out / "driver.BD_BldMotion_Reference.vtp")
    if len(pts) != order + 1:
        raise RuntimeError(f"{tag}: {len(pts)} reference nodes, expected {order + 1}")
    f = blade.require("s2_factors")["LC2"]
    prof = [{"node": n, "eta_gll": float(gll_etas(order)[n - 1]), "z_init": pts[n - 1][2], "x_init_bd": pts[n - 1][0], "uy_scaled_m": f * vals[f"N{k}TDxr"] / SCALE} for k, n in enumerate(nodes, start=1)]
    last = prof[-1]
    if nodes[-1] == order + 1 and abs(last["uy_scaled_m"] - f * tip["TipTDxr"] / SCALE) > 1e-9 * abs(last["uy_scaled_m"]):
        raise RuntimeError(f"{tag}: the last output node does not reproduce TipTDxr")
    rec = {"blade": blade.key, "tag": tag, "order": order, "scale": SCALE, "blade_file": str(blade_file.relative_to(REPO)), "blade_sha256": sha(blade_file), "wall_s": time.time() - t0,
           "s2_factor_lc2": f, "tip_scaled_m": f * tip["TipTDxr"] / SCALE, "tip_edge_comp_scaled_m": -f * tip["TipTDyr"] / SCALE, "nodes": prof, "jobid": os.environ.get("SLURM_JOB_ID")}
    (root / "result.json").write_text(json.dumps(rec, indent=1) + "\n")
    return rec


def cmd_bd(a):
    blade = B.get_blade(a.blade)
    _sha, status = check_dirs(blade, sonata_dirs(blade.key))
    clt_path = OUT / blade.key / "shell/clt.json"
    clt = None
    if clt_path.is_file():
        clt = {r6(k): tuple(v) for k, v in json.loads(clt_path.read_text())["ei"].items()}
    variants, info = build_variants(blade, shell_s1(blade.key), clt)
    names = list(variants)
    if a.only:
        names = [n for n in names if n in a.only]
    bdir = OUT / blade.key / ("blades" if a.bd_dir == "bd" else f"blades_{a.bd_dir}")
    (OUT / blade.key).mkdir(parents=True, exist_ok=True)
    prov = {"blade": blade.key, "info": info, "sonata_status": status, "variants": {}}
    for n in names:
        eta, K, M = variants[n]
        f = bdir / f"{n}.dat"
        write_bd_blade(blade, f, eta, K, M)
        prov["variants"][n] = {"file": str(f.relative_to(REPO)), "stations": int(len(eta))}
    if names:  # an order-only run must not overwrite the provenance of the run that built the blade files
        (OUT / blade.key / f"{a.bd_dir}_provenance.json").write_text(json.dumps(prov, indent=1, default=float) + "\n")
    runs = [(n, ORDER) for n in names]
    runs += [(info["top"], o) for o in a.order_check]
    for n, order in runs:
        tag = n if order == ORDER else f"{n}_p{order}"
        t0 = time.time()
        rec = bd_lc2(blade, tag, bdir / f"{n}.dat", order, a.bd_dir)
        print(f"{tag}: tip {rec['tip_scaled_m']:.6f} m ({time.time() - t0:.0f} s)", flush=True)


# ------------------------------------------------------------------------------------------------ shell
def compute_clt(mesh, blade, ident, out: Path):
    """CLT EI (plane cut of the mesh, ``l3xm_t19_sections.clt_section``) at every SONATA station of the finest level; written to ``<out>/clt.json`` (extraction independent section response)."""
    from l3xm_t19_sections import clt_section, mesh_arrays

    length = blade.blade_length_m
    sets = json.loads(SETS.read_text())
    etas = sorted({e for _n, es in level_etas(blade.key, sets) for e in es})
    polys, a11, rho = mesh_arrays(mesh)
    z_end = 0.9995 * length
    clt, t1 = {}, time.time()
    for e in etas:
        c = clt_section(polys, a11, rho, float(np.clip(e * length, 1e-3, z_end)))
        clt[f"{e:.6f}"] = [float(c["ei_flap"]), float(c["ei_edge"])]
    print(f"CLT at {len(etas)} stations: {time.time() - t1:.0f} s", flush=True)
    (out / "clt.json").write_text(json.dumps({"mesh": ident, "blade": blade.key, "z_clip_m": [1e-3, z_end], "ei": clt}, indent=1) + "\n")
    return ident


def cmd_shell(a):
    import l3xm_t3_common as C
    import run_s2_static_cases as s2c
    from l3xm_t12_lc2_profile import station_profile
    from l3xm_t19_sections import yaml_axes

    blade = B.get_blade(a.blade)
    run = B.Run(blade, a.chord_divisions)
    t0 = time.time()
    out = OUT / blade.key / ("shell" if a.chord_divisions == 20 else f"shell_N{a.chord_divisions}")
    out.mkdir(parents=True, exist_ok=True)
    mesh, props, ident = C.build_mesh(run)
    print(ident, flush=True)
    if a.clt_only and a.chord_divisions != 20:
        raise SystemExit("--clt-only is for the N20 mesh")
    if a.clt_only:  # the station set grew after the shell job (IEA-22 tip level): only the CLT is recomputed
        compute_clt(mesh, blade, ident, out)
        return
    xyz = np.asarray(mesh.coords_array, float)
    length = blade.blade_length_m
    loads = blade.s2_load_specs()
    force = float(loads["LC2"]["value"][1])
    tip = C.tip_indices(mesh)
    ring, w = s2c.ring_arc_weights(mesh, tip)
    f0 = C.nodal_forces(mesh, "LC2", loads)
    _tw, xref, yref, _zref = yaml_axes(blade.yaml)
    a_tip = np.array([float(yref(1.0)), float(xref(1.0)), float(xyz[ring, 2].mean())])  # mesh (x, y) of the reference axis: mesh x = yaml y (sweep), mesh y = yaml x (prebend), T19
    geom = {"ring_nodes": int(len(ring)), "ring_z": [float(xyz[ring, 2].min()), float(xyz[ring, 2].max())], "ring_x": [float(xyz[ring, 0].min()), float(xyz[ring, 0].max())],
            "ring_y": [float(xyz[ring, 1].min()), float(xyz[ring, 1].max())], "axis_tip_mesh": a_tip.tolist(), "ring_centroid": xyz[ring].mean(axis=0).tolist()}
    if not (geom["ring_y"][0] - 1e-6 <= a_tip[1] <= geom["ring_y"][1] + 1e-6):
        raise SystemExit(f"reference-axis point {a_tip} is outside the tip ring y range {geom['ring_y']}: frame problem")
    wb, wi = balanced_weights(xyz[ring, 0], w, a_tip[0])
    wbu, wiu = balanced_weights(xyz[ring, 0], np.ones(len(ring)), a_tip[0])
    cases = {"asw": f0}
    for name, ww in (("axis", wb), ("axisu", wbu)):
        f = np.zeros_like(f0)
        f[ring, 1] = ww * force
        cases[name] = f
    load_audit = {}
    for name, f in cases.items():
        r = xyz - a_tip
        load_audit[name] = {"force_sum": f.sum(axis=0).tolist(), "couple_about_axis_z": float(np.sum(r[:, 0] * f[:, 1] - r[:, 1] * f[:, 0])), "min_weight": float(f[ring, 1].min() / force),
                            "max_weight": float(f[ring, 1].max() / force)}
    geom["balance"] = {"arc": wi, "uniform": wiu}
    npz = run.big() / "shell_static_fields.npz"
    fields = {"stored_asw": np.asarray(np.load(npz)["LC2"], float)} if npz.is_file() else {}
    stored_ring = json.loads((run.dir("s2_shell") / "result.json").read_text())["cases"]["LC2"]["test"]["ring"][1]
    cases = {k: v for k, v in cases.items() if k in a.cases}
    from aeroelast.core.bc import DirichletCondition, NodalLoad
    from aeroelast.elements import ElementFamily
    from aeroelast.solvers.elasticity.static_linear import StaticLinearSolver

    def solve(f3):
        cfg = {"solver": {}, "elements": {"element_family": ElementFamily.SHELL, "span_direction": (0.0, 0.0, 1.0), "properties": props}}
        solver = StaticLinearSolver(mesh, cfg)
        dpn = solver.domain.dofs_per_node
        idx = mesh.node_id_to_index
        root = sorted(idx[nid] * dpn + d for nid in mesh.get_node_set("RootNodes").nodes for d in range(dpn))
        solver.add_dirichlet_conditions([DirichletCondition(root, 0.0)])
        dofs, vals = [], []
        for i in np.nonzero(np.any(f3 != 0.0, axis=1))[0]:
            for d in range(3):
                if f3[i, d] != 0.0:
                    dofs.append(int(i) * dpn + d)
                    vals.append(float(f3[i, d]))
        solver.add_nodal_loads([NodalLoad(dofs, vals)])
        return np.asarray(solver.solve()).reshape(-1, 6)[:, :3]

    for name, f in cases.items():
        t1 = time.time()
        fields[name] = solve(f)
        print(f"solve {name}: {time.time() - t1:.0f} s, ring-mean uy {C.tip_readings(mesh, fields[name])['ring'][1]:.6f}", flush=True)
    run.big(create=True)
    np.savez(run.big() / "t24_fields.npz", **fields)

    from tests.support.v2_sectional import V2SectionalExtractor, ring_ids_for_v2_mesh

    ext = V2SectionalExtractor(mesh, props, ring_ids=ring_ids_for_v2_mesh(mesh)) if a.chord_divisions == 20 else None
    readings, profiles = {}, {}
    for name, u in fields.items():
        tr = C.tip_readings(mesh, u)
        ua, u0, th = rigid_axis_reading(xyz[ring], u[ring], a_tip)
        readings[name] = {"ring_arc_uy": tr["ring"][1], "node_argmax_z_uy": tr["node"][1], "ring_plain_uy": tr["ring_plain"][1], "axis_uy": float(ua[1]), "axis_ux": float(ua[0]), "ring_mean_uy_unweighted": float(u0[1]),
                          "theta_tip_ring": th.tolist(), "ring_uy_min": float(u[ring, 1].min()), "ring_uy_max": float(u[ring, 1].max())}
        if a.chord_divisions == 20:
            z, mean_u, rot, counts, cen, _ = station_profile(ext, u, blade.yaml, True)
            ax = np.array([[float(yref(zz / length)), float(xref(zz / length)), c[2]] for zz, c in zip(z, cen, strict=True)])
            u_axis = mean_u + np.cross(rot, ax - cen)
            profiles[name] = {"z": z.tolist(), "uy_centroid": mean_u[:, 1].tolist(), "uy_axis": u_axis[:, 1].tolist(), "rot_z": rot[:, 2].tolist(), "n_nodes": counts}
    if a.chord_divisions == 20:
        compute_clt(mesh, blade, ident, out)
    ctrl = abs(readings["asw"]["ring_arc_uy"] / stored_ring - 1.0)
    doc = {"blade": blade.key, "chord_divisions": a.chord_divisions, "mesh": ident, "jobid": os.environ.get("SLURM_JOB_ID"), "blade_length_m": length, "load_lc2_N": force, "geometry": geom, "load_audit": load_audit, "readings": readings,
           "profiles": profiles, "control_asw_vs_stored_rel": ctrl, "elapsed_s": time.time() - t0}
    (out / "result.json").write_text(json.dumps(doc, indent=1) + "\n")
    print(f"control: own as-written solve vs stored S-2 ring tip: {ctrl:.2e}", flush=True)
    for name, r in readings.items():
        print(f"{name}: ring {r['ring_arc_uy']:.5f} axis {r['axis_uy']:.5f} (ring uy {r['ring_uy_min']:.3f}..{r['ring_uy_max']:.3f})", flush=True)
    if ctrl > 1e-8:
        raise SystemExit(f"own as-written solve differs from the stored S-2 field by {ctrl:.2e}")


# ------------------------------------------------------------------------------------------------ report
def selftest():
    # balanced weights: sum 1, no couple, positive for a small offset
    rng = np.random.default_rng(0)
    x = rng.uniform(-0.4, 0.6, 40)
    w0 = rng.uniform(0.5, 1.5, 40)
    wb, info = balanced_weights(x, w0, 0.05)
    assert abs(wb.sum() - 1.0) < 1e-14 and abs(np.sum(wb * (x - 0.05))) < 1e-14 and wb.min() > 0, info
    # rigid fit: exact rigid motion recovered, translation at an arbitrary point
    p = rng.normal(size=(30, 3))
    th, u0 = np.array([0.1, -0.2, 0.3]), np.array([1.0, 2.0, -3.0])
    c = p.mean(axis=0)
    u = u0 + np.cross(th, p - c)
    pt = np.array([0.5, 0.2, -0.1])
    ua, uu, tt = rigid_axis_reading(p, u, pt)
    assert np.allclose(tt, th) and np.allclose(uu, u0) and np.allclose(ua, u0 + np.cross(th, pt - c))
    # chain closes exactly
    ch = chain([("a", 2.0), ("b", 3.0), ("c", 2.5), ("d", 7.0)])
    assert abs(ch["closure_rel"]) < 1e-15 and abs(ch["total_factor"] - 2.0 / 7.0) < 1e-15
    # GLL nodes: ends 0 and 1, symmetric, 61 for order 60; node picking
    e = gll_etas(60)
    assert len(e) == 61 and e[0] == 0.0 and e[-1] == 1.0 and np.allclose(e + e[::-1], 1.0)
    assert pick_nodes(60)[-1] == 61 and len(pick_nodes(60)) <= 9
    # nested levels
    sets = json.loads(SETS.read_text())
    for k in ("iea22", "iea34"):
        lv = level_etas(k, sets)
        for (_, a_), (_, b_) in zip(lv[:-1], lv[1:], strict=True):
            assert set(a_) < set(b_)
    print("selftest ok")


BD_DIRS = ("bd_L3", "bd_bands", "bd")  #: searched in this order by ``report`` (the refined run of IEA-22 supersedes the first for the tags it holds)


def _tip_of(blade_key, tag):
    for d in BD_DIRS:
        p = OUT / blade_key / d / tag / "result.json"
        if p.is_file():
            return json.loads(p.read_text())
    return None


def eb_block(blade, top_etas, force):
    """Clamped Euler-Bernoulli LC2 tips [m] (``l3xm_t7_s2_attrib.eb_tip``, the T12 / T13 construction, EI held beyond the stations): the shell S-1 flap EI at its stations, SONATA's principal flap EI
    (elastic-centre Schur block, ``props_6x6``) at the shell stations (same stations, same extent) and at every station of the finest set."""
    from l3xm_t7_s2_attrib import eb_tip
    from l3xm_t19_sections import props_6x6

    length = blade.blade_length_m
    eta, K, M = load_stations(blade)
    e, k, m, _ = pick_level(eta, K, M, top_etas)
    ei_s = np.array([props_6x6(kk, mm)["ei_flap"] for kk, mm in zip(k, m, strict=True)])
    z = e * length
    s1 = shell_s1(blade.key)
    zero = np.zeros_like(s1["z"])
    return {"eb_shell_s1": float(eb_tip(s1["z"], s1["flap"], zero, length, "LC2", force)),
            "eb_sonata_at_shell_stations_held": float(eb_tip(s1["z"], np.interp(s1["z"], z, ei_s), zero, length, "LC2", force)),
            "eb_sonata_finest": float(eb_tip(z, ei_s, np.zeros_like(z), length, "LC2", force))}


def section_bands(blade, top_etas):
    """Band geometric means (fractions of the blade length: 0-0.1, 0.1-0.2, 0.2-0.5, 0.5-0.85, 0.85-1) of the flap EI ratios at the finest SONATA set: mesh CLT / SONATA at the SONATA stations (``shell/clt.json``)
    and shell S-1 (tangent frame, load case, ``ei_sonata/result.json``) / SONATA principal flap EI interpolated linearly to the shell stations."""
    from l3xm_t19_sections import BANDS, band_stats, interp_6x6, props_6x6

    length = blade.blade_length_m
    eta, K, M = load_stations(blade)
    e, k, m, _ = pick_level(eta, K, M, top_etas)
    clt = json.loads((OUT / blade.key / "shell/clt.json").read_text())["ei"]
    ok = np.array([f"{x:.6f}" in clt for x in e])
    son = np.array([props_6x6(kk, mm)["ei_flap"] for kk, mm in zip(k, m, strict=True)])
    r_clt = np.array([clt[f"{x:.6f}"][0] for x in e[ok]]) / son[ok]
    s1 = shell_s1(blade.key)
    ks, ms = interp_6x6(e, k, m, s1["z"] / length)
    r_s1 = s1["flap"] / np.array([props_6x6(kk, mm)["ei_flap"] for kk, mm in zip(ks, ms, strict=True)])
    g = lambda fr, r, key="geomean": [None if b is None else b[key] for b in band_stats(fr, r, BANDS)]  # noqa: E731
    return {"bands": [list(b) for b in BANDS], "clt_over_sonata_flap": g(e[ok], r_clt), "shell_s1_over_sonata_flap": g(s1["z"] / length, r_s1), "shell_s1_over_sonata_flap_arith": g(s1["z"] / length, r_s1, "mean"),
            "n_sonata": int(len(e))}


def cmd_report(a):
    blade = B.get_blade(a.blade)
    L = blade.blade_length_m
    rec = json.loads(SON_RECORDED[blade.key].read_text())["s2_tip_at_scaled_load_m"]
    sh = json.loads((OUT / blade.key / "shell/result.json").read_text())
    fe = {k: sh["readings"][k] for k in ("asw", "axis", "axisu")}
    bd = {t: _tip_of(blade.key, t) for t in ("L0", "L0w", "L1", "L2", "L3", "trunc", "shellgrid", "shellgrid_tipK", "shellgrid_tipK_L1", "shellgrid_tipK_L2", "shellEI", "shellEI_b0", "shellEI_b1", "shellEI_b2", "clt")}
    lev = [t for t in ("L0", "L1", "L2", "L3") if bd[t] is not None]
    top = lev[-1]
    res = {"blade": blade.key, "mesh": sh["mesh"], "s2_lc2_recorded_son_a_m": abs(rec["adh"]["LC2"]), "s2_lc2_recorded_son_w_m": abs(rec["noadh"]["LC2"]), "levels": {t: abs(bd[t]["tip_scaled_m"]) for t in lev},
           "fe": {k: {"ring": abs(v["ring_arc_uy"]), "axis": abs(v["axis_uy"]), "ring_min": abs(v["ring_uy_min"]), "ring_max": abs(v["ring_uy_max"]), "theta": v["theta_tip_ring"]} for k, v in fe.items()},
           "load_audit": sh["load_audit"], "geometry": sh["geometry"]}
    res["convergence"] = convergence([(t, res["levels"][t]) for t in lev])
    res["order_sweep"] = {}
    for lv in lev:
        row = {60: abs(bd[lv]["tip_scaled_m"])}
        for o in (40, 80, 100, 120, 150):
            r = _tip_of(blade.key, f"{lv}_p{o}")
            if r is not None:
                row[o] = abs(r["tip_scaled_m"])
        if len(row) > 1:
            res["order_sweep"][lv] = {str(o): v for o, v in sorted(row.items())}
    f_asw, f_ax = res["fe"]["asw"], res["fe"]["axis"]
    bdt = {t: abs(bd[t]["tip_scaled_m"]) for t in bd if bd[t] is not None}
    rec0 = res["s2_lc2_recorded_son_a_m"]
    ctl = "L0w" if "L0w" in bdt else "L0"
    res["control_as_written"] = {"tag": ctl, "rerun": bdt.get(ctl), "recorded": rec0, "rel": None if ctl not in bdt else bdt[ctl] / rec0 - 1.0}
    res["bd_tips"] = bdt
    steps = [("FE as written (ring mean)", f_asw["ring"]), ("FE as written read at the axis", f_asw["axis"]), ("FE load at the axis, read at the axis", f_ax["axis"])]
    res["chain_shell_side"] = chain(steps)
    c_main = [("shell FE as written (ring mean)", f_asw["ring"]), ("shell FE, axis load + axis reading", f_ax["axis"])]
    if "clt" in bdt:
        c_main += [("BD S* with the mesh CLT EI", bdt["clt"]), ("BD S* (SONATA, converged stations)", bdt[top]), ("BD SON-a as written (L0)", rec0)]
        res["chain_C"] = chain(c_main)
    if "shellEI" in bdt:
        b_main = [("shell FE as written (ring mean)", f_asw["ring"]), ("shell FE, axis load + axis reading", f_ax["axis"]), ("BD S* + shell S-1 EI on the shell grid, tip held", bdt["shellEI"]),
                  ("BD S* on the shell grid, tip held", bdt["shellgrid"]), ("BD S* truncated at the last shell station, tip held", bdt["trunc"]), ("BD S* (SONATA, converged stations)", bdt[top]),
                  ("BD SON-a as written (recorded)", rec0)]
        res["chain_B"] = chain(b_main)
    eb = eb_block(blade, dict(level_etas(blade.key, json.loads(SETS.read_text())))[top], float(blade.s2_load_specs()["LC2"]["value"][1]))
    res["eb"] = eb
    lvs = dict(level_etas(blade.key, json.loads(SETS.read_text())))
    res["section_bands"] = section_bands(blade, lvs[top])
    res["outer_band_by_set"] = {lv: {"n_sonata": sb_["n_sonata"], "shell_s1_over_sonata_arith": sb_["shell_s1_over_sonata_flap_arith"][4], "shell_s1_over_sonata_geo": sb_["shell_s1_over_sonata_flap"][4],
                                     "clt_over_sonata_geo": sb_["clt_over_sonata_flap"][4]} for lv in lev for sb_ in [section_bands(blade, lvs[lv])]}
    res["chain_A"] = chain([("shell FE, axis load + axis reading", f_ax["axis"]), ("EB with the shell S-1 EI", eb["eb_shell_s1"]), ("EB with SONATA on the shell stations, tip held", eb["eb_sonata_at_shell_stations_held"]),
                            ("EB with SONATA, finest stations", eb["eb_sonata_finest"]), ("BD S* (SONATA, converged stations)", bdt[top])])
    if "shellgrid_tipK" in bdt:
        res["tip_station"] = {"shellgrid_held": bdt["shellgrid"], "shellgrid_sonata_tip_station": bdt["shellgrid_tipK"], "pct": 100.0 * (bdt["shellgrid_tipK"] / bdt["shellgrid"] - 1.0),
                              "vs_S_star_pct": 100.0 * (bdt["shellgrid_tipK"] / bdt[top] - 1.0)}
    gs = {}
    for lv in lev:
        key = "shellgrid_tipK" if lv == top else f"shellgrid_tipK_{lv}"
        if key in bdt and lv in res["levels"]:
            gs[lv] = {"set_tip": res["levels"][lv], "on_shell_grid": bdt[key], "pct": 100.0 * (bdt[key] / res["levels"][lv] - 1.0)}
    if gs:
        res["grid_sampling"] = gs
    if all(k in bdt for k in ("shellgrid", "shellEI_b0", "shellEI_b1", "shellEI_b2")):
        res["bands_shell_ei"] = {k: {"tip": bdt[k], "pct_vs_shellgrid": 100.0 * (bdt[k] / bdt["shellgrid"] - 1.0)} for k in ("shellEI_b0", "shellEI_b1", "shellEI_b2", "shellEI")}
    # profile comparison: shell axis profile against BD nodes (z interpolation of the shell stations)
    prof = {}
    zs = np.asarray(sh["profiles"]["asw"]["z"], float)
    for tag in ("L0", top, "clt", "shellEI", "shellgrid"):
        r = bd.get(tag)
        if r is None:
            continue
        rows = []
        for n in r["nodes"]:
            z = n["z_init"]
            if z > zs[-1]:
                continue
            row = {"eta": z / L, "z": z, "bd": abs(n["uy_scaled_m"])}
            for k in ("asw", "axis"):
                row[f"fe_{k}_axis"] = float(abs(np.interp(z, zs, sh["profiles"][k]["uy_axis"])))
            rows.append(row)
        prof[tag] = rows
    res["profile"] = prof
    p30 = OUT / blade.key / "shell_N30/result.json"
    if p30.is_file():
        d30 = json.loads(p30.read_text())
        res["mesh_n30"] = {"mesh": d30["mesh"], "rows": {f"{k} {r}": {"N20": abs(sh["readings"][k][f]), "N30": abs(d30["readings"][k][f]), "pct": 100.0 * (abs(d30["readings"][k][f]) / abs(sh["readings"][k][f]) - 1.0)}
                                                         for k in d30["readings"] for r, f in (("ring mean", "ring_arc_uy"), ("at axis", "axis_uy"))}}
    d = OUT / blade.key / "report"
    d.mkdir(parents=True, exist_ok=True)
    (d / "result.json").write_text(json.dumps(res, indent=1, default=float) + "\n")
    (d / "table.md").write_text(render(res))
    print((d / "table.md").read_text())


def render(res):
    p = lambda x: f"{x:+.2f}"  # noqa: E731
    L = [f"# T24 LC2 review, {res['blade']} (mesh `{res['mesh']}`)", "", "## BeamDyn station-density study (SON-a, LC2 tip at the scaled load, p60)", "", "| level | tip [m] |", "|---|---|"]
    L += [f"| {t} | {v:.4f} |" for t, v in res["levels"].items()]
    c = res.get("control_as_written")
    if c and c["rerun"] is not None:
        L += ["", f"control: the as-written blade file re-built and re-run here (`{c['tag']}`) {c['rerun']:.6f} m vs recorded {c['recorded']:.6f} m ({c['rel']:+.2e})"]
    L += ["", "| step | change % |", "|---|---|"] + [f"| {c['from']} -> {c['to']} | {p(c['pct'])} |" for c in res["convergence"]]
    if res.get("order_sweep"):
        L += ["", "BeamDyn element order (LC2 tip [m]; the station set is held)", "", "| set | " + " | ".join(f"p{o}" for o in (40, 60, 80, 100, 120, 150)) + " |", "|---|---|---|---|---|---|---|"]
        for lv, row in res["order_sweep"].items():
            L.append(f"| {lv} | " + " | ".join(f"{row[str(o)]:.4f}" if str(o) in row else "" for o in (40, 60, 80, 100, 120, 150)) + " |")
    L += ["", "## shell FE readings (m)", "", "| load | ring mean (as written reading) | at the reference axis | ring uy min .. max | tip-ring rotation |", "|---|---|---|---|---|"]
    for k, v in res["fe"].items():
        L.append(f"| {k} | {v['ring']:.4f} | {v['axis']:.4f} | {v['ring_min']:.3f} .. {v['ring_max']:.3f} | {np.round(v['theta'], 4).tolist()} |")
    for name in ("chain_shell_side", "chain_C", "chain_B", "chain_A"):
        if name in res:
            c = res[name]
            L += ["", f"## {name}", "", "| step | factor | % |", "|---|---|---|"] + [f"| {s['from']} -> {s['to']} | {s['factor']:.5f} | {p(s['pct'])} |" for s in c["steps"]]
            L.append(f"| TOTAL | {c['total_factor']:.5f} | {p(c['total_pct'])} (product {c['product']:.5f}, closure {c['closure_rel']:.1e}) |")
    ts = res.get("tip_station")
    if ts:
        L += ["", f"tip station of the shell-grid beam: 6x6 held from the last shell station {ts['shellgrid_held']:.4f} m, SONATA's own tip station {ts['shellgrid_sonata_tip_station']:.4f} m ({p(ts['pct'])} %; {p(ts['vs_S_star_pct'])} % vs S*)"]
    m30 = res.get("mesh_n30")
    if m30:
        L += ["", f"## mesh convergence of the new readings (N20 -> N30, `{m30['mesh'][-60:]}`)", "", "| reading | N20 [m] | N30 [m] | % |", "|---|---|---|---|"]
        L += [f"| {k} | {v['N20']:.4f} | {v['N30']:.4f} | {p(v['pct'])} |" for k, v in m30["rows"].items()]
    gs = res.get("grid_sampling")
    if gs:
        L += ["", "SONATA set sampled at the shell S-1 stations (+ eta 0 and 1, SONATA's own tip station), LC2 tip [m] against the set itself (T19 R2 is this on the 40-station set)", "", "| set | tip of the set | on the shell grid | % |", "|---|---|---|---|"]
        L += [f"| {lv} | {v['set_tip']:.4f} | {v['on_shell_grid']:.4f} | {p(v['pct'])} |" for lv, v in gs.items()]
    ob = res.get("outer_band_by_set")
    if ob:
        L += ["", "outer band 0.85-1 L, flap EI ratios against the SONATA set (arithmetic / geometric mean of shell S-1 / SONATA; geometric mean of CLT / SONATA)", "", "| set | SONATA stations | shell S-1 / SONATA arith | geo | CLT / SONATA geo |", "|---|---|---|---|---|"]
        L += [f"| {lv} | {v['n_sonata']} | {v['shell_s1_over_sonata_arith']:.3f} | {v['shell_s1_over_sonata_geo']:.3f} | {v['clt_over_sonata_geo']:.3f} |" for lv, v in ob.items()]
    sb = res.get("section_bands")
    if sb:
        L += ["", f"## flap EI ratios at the finest SONATA set ({sb['n_sonata']} stations), band geometric means", "", "| band (z/L) | " + " | ".join(f"{lo:g}-{hi:g}" for lo, hi in sb["bands"]) + " |", "|---|---|---|---|---|---|"]
        for k, lab in (("clt_over_sonata_flap", "mesh CLT / SONATA"), ("shell_s1_over_sonata_flap", "shell S-1 / SONATA")):
            L.append(f"| {lab} | " + " | ".join("" if x is None else f"{x:.3f}" for x in sb[k]) + " |")
    if "bands_shell_ei" in res:
        L += ["", "## shell S-1 EI substituted band by band on the shell-grid beam (tip [m], % over `shellgrid`)", "", "| substitution | tip | % |", "|---|---|---|"]
        L += [f"| {k} | {v['tip']:.4f} | {p(v['pct_vs_shellgrid'])} |" for k, v in res["bands_shell_ei"].items()]
    for tag, rows in res.get("profile", {}).items():
        L += ["", f"## profile vs BD `{tag}` (m, magnitudes; the shell at the reference axis, interpolated at the BD node z)", "", "| eta | z | BD | FE as written | FE axis load | FE as written / BD % | FE axis / BD % |", "|---|---|---|---|---|---|---|"]
        L += [f"| {r['eta']:.4f} | {r['z']:.2f} | {r['bd']:.3f} | {r['fe_asw_axis']:.3f} | {r['fe_axis_axis']:.3f} | {p(100 * (r['fe_asw_axis'] / r['bd'] - 1))} | {p(100 * (r['fe_axis_axis'] / r['bd'] - 1))} |" for r in rows]
    return "\n".join(L) + "\n"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="action", required=True)
    sub.add_parser("selftest")
    for n in ("shell", "bd", "report"):
        s = sub.add_parser(n)
        s.add_argument("--blade", choices=("iea22", "iea34"), required=True)
        if n == "shell":
            s.add_argument("--chord-divisions", type=int, default=20, help="chord-scaled gmsh N of the shell mesh (20 = the study; 30 only the readings, for the mesh convergence of the new readings)")
            s.add_argument("--cases", nargs="+", default=["asw", "axis", "axisu"], choices=("asw", "axis", "axisu"))
            s.add_argument("--clt-only", action="store_true", help="only recompute logs/l3xm/t24/<blade>/shell/clt.json (no FE solve)")
        if n == "bd":
            s.add_argument("--only", nargs="+", default=None)
            s.add_argument("--bd-dir", default="bd", help="output directory name under logs/l3xm/t24/<blade>/ (a second run with refined sets goes to another one)")
            s.add_argument("--order-check", type=int, nargs="*", default=[40], help="also run the finest set at these BeamDyn orders")
    a = ap.parse_args(argv)
    if a.action == "selftest":
        selftest()
    elif a.action == "shell":
        cmd_shell(a)
    elif a.action == "bd":
        cmd_bd(a)
    else:
        cmd_report(a)


if __name__ == "__main__":
    main()
