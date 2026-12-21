"""sonata-style0-adoption T6 (S1, S3): the cross-model C3 verdicts of IEA-15 / IEA-22 / IEA-3.4 under SONATA ``cutoff_style`` 0 beside the stored style-2 ones, and the spar-cap area deficit.

Reads, calls and re-uses; edits nothing (``tools/l3xm_t9_sonata.py``, ``tools/l3xm_t2_run.py``, ``tools/l5tw_t84_cap.py``, ``tools/sonata_style0_t2.py`` and the T2 per-layer reader are called as they are).
Every product goes to a NEW path under ``logs/sonata_style0/t6/`` (a command refuses an existing output).  Run through ``scripts/aeroenv.sh`` unless noted.

    reads                       login: the stored style-2 C3 verdicts reproduced from the stored files (the control of the reader) and the derived D27 arithmetic, labelled derived
    yaml-caps                   login: the CarbonUD / spar-cap area of each yaml by arithmetic (``tools/l5tw_t84_cap.py``, layer names per blade)
    areas  (``sonata`` env)     mesh only: per-layer and per-material cell area of SONATA's mesh at stations, one style (``tools/sonata_style0_t6.py areas <yaml> <out.json> <style> <etas> [mesh]``)
    deficit                     login: SONATA cap area (style 2, style 0) against the yaml area, per blade; the T84 IEA-15 control first
    gates                       login: the read-back of the station directories a BeamDyn job is about to read (style, mesh, variant, yaml sha256, every station ok or listed failed)
    n03                         login: style-2 control builds against the stored IEA-22 / IEA-3.4 station files (N03: is the stored set this SONATA?)
    c3                          login, after the BeamDyn jobs: shell (stored N20) against BeamDyn + SONATA style 0 and style 2, controls first, verdicts beside each other
    manifest / compare-manifest checksums of what the unit reads (the T2 functions)

The C3 rule is the feature document's own (``odd/tasks/l3-cross-model-multiblade.md`` L9 with the parent reading): shell within 5 % of at least one SONATA variant, on mass, the parked 1F / 1E / 2F / 2E, LC2 and LC3;
LC1 and LC4 are sign-reported.  The band is ``C3_BAND`` and is never an argument.
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import importlib.util
import json
import math
import os
import re
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import sonata_style0_t2 as S2  # noqa: E402

T6 = REPO / "logs/sonata_style0/t6"
L3XM = REPO / "logs/l3xm"
C3_BAND = 5.0  # odd/tasks/l3-cross-model-multiblade.md L9: "dentro de 5 %"; never widened
MODES = ("1F", "1E", "2F", "2E")
LCS = ("LC1", "LC2", "LC3", "LC4")
CRITERION = ("mass", *MODES, "LC2", "LC3")
SIGN_REPORTED = ("LC1", "LC4")
PASS_TOL, CLOSE_TOL = 1e-6, 1e-3  # control classes (T5 README section 4): PASS <= 1e-6, CLOSE <= 1e-3, FAIL beyond
CAP_ETAS = (0.25, 0.40, 0.50, 0.60, 0.80)  # the five stations of T84's area measurement
CAP_TOL = 0.02  # a layer is "the cap" when its thickness is within 2 % of the yaml cap thickness at the station
MESH = 400
T13_TOL = 1e-12  # README_t13.md section 3: the stored T13 chain is deterministic, so the control is exact
T13_IGNORE = ("jobid", "elapsed_s", "shell_source", "fe_source", "bd_source")  # where / when the stored run read its inputs
T13_LCS = ("LC2", "LC3")
S0_ROOT = T6 / "bd/s0"
N03_ETAS = {"iea22": (0.2068965517241379, 0.5172413793103449, 0.896551724137931), "iea34": (0.25, 0.5, 0.8)}  # as in the stored etas files (full precision)
SONATA_STORED = {"iea15": ("logs/l3v2/p7n71/sonata", "logs/l3v2/p7n71/sonata_extra"), "iea22": ("logs/l3xm/iea22/sonata/base",), "iea34": ("logs/l3xm/iea34/sonata/base",)}

#: per blade: the yaml, the station-file name SONATA writes, the layer names of the two caps and the cap material, the stored style-2 and the new style-0 station directories
BLADES = {
    "iea15": {"yaml": "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml", "dat": "IEA-15-240-RWT_BeamDyn_Blade.dat", "caps": ("Spar_Cap_SS", "Spar_Cap_PS"), "cap_material": "CarbonUD",
              "s2": {"adh": ["logs/l3v2/p7n71/sonata", "logs/l3v2/p7n71/sonata_extra"], "noadh": ["logs/l3v2/p7n71/sonata_noadh"]},
              "s0": {"adh": ["logs/sonata_style0/t2/base/r1"], "noadh": ["logs/sonata_style0/t2/noadh/r1"]},
              "etas": {"adh": S2.BASE_ETAS, "noadh": S2.NOADH_ETAS}, "bd_stored": "logs/l3xm/iea15/N20/report_bd/results.json"},
    "iea22": {"yaml": "tests/IEA22MW/reference/upstream/IEA-22-280-RWT.yaml", "dat": "IEA-22-280-RWT_BeamDyn_Blade.dat", "caps": ("spar_cap_ss", "spar_cap_ps"), "cap_material": "carbon_uniax",
              "s2": {"adh": ["logs/l3xm/iea22/sonata/base"], "noadh": ["logs/l3xm/iea22/sonata/noadh"]},
              "s0": {"adh": ["logs/sonata_style0/t6/sonata/iea22/base"], "noadh": ["logs/sonata_style0/t6/sonata/iea22/noadh"]},
              "etas_file": "logs/l3xm/iea22/sonata/etas_all.txt", "bd_stored": "logs/l3xm/iea22/bd/iea22/N20/report_bd/results.json"},
    "iea34": {"yaml": "tests/IEA34/reference/derived/IEA-3.4-130-RWT_tewidth_m.yaml", "dat": "IEA-3.4-130-RWT_tewidth_m_BeamDyn_Blade.dat", "caps": ("Spar_Cap_SS", "Spar_Cap_PS"), "cap_material": "ud",
              "s2": {"adh": ["logs/l3xm/iea34/sonata/base"], "noadh": ["logs/l3xm/iea34/sonata/noadh"]},
              "s0": {"adh": ["logs/sonata_style0/t6/sonata/iea34/base"], "noadh": ["logs/sonata_style0/t6/sonata/iea34/noadh"]},
              "etas_file": "logs/l3xm/iea34/sonata/etas.txt", "bd_stored": "logs/l3xm/iea34/bd/iea34/N20/report_bd/results.json"},
}


def etas_of(blade: str, variant: str) -> tuple[float, ...]:
    """The stations a set of ``blade`` / ``variant`` is built at (the stored style-2 list; IEA-15: T2's sets)."""
    cfg = BLADES[blade]
    if "etas" in cfg:
        return tuple(cfg["etas"][variant])
    return tuple(float(v) for v in (REPO / cfg["etas_file"]).read_text().strip().split(","))


# ------------------------------------------------------------------------------------------------------------
# small pure helpers
# ------------------------------------------------------------------------------------------------------------
def pct(a: float, b: float) -> float:
    """``100 (a / b - 1)``."""
    return 100.0 * (a / b - 1.0)


def rel_diff(a: float, ref: float) -> float:
    return abs(a - ref) / abs(ref)


def control_class(x: float) -> str:
    if x is None or math.isnan(x):
        return "FAIL"
    return "PASS" if x <= PASS_TOL else ("CLOSE" if x <= CLOSE_TOL else "FAIL")


def deficit(area_model: float, area_yaml: float) -> float:
    """Model area over yaml area minus one (negative = the model has less material than the yaml)."""
    return area_model / area_yaml - 1.0


def transfer(pct_old: float, r: float) -> float:
    """Derived (arithmetic, not a measurement): shell / BD in % when the BD tip scales by ``r`` = BD(new table) / BD(old table) at the same load and the shell tip does not move."""
    return 100.0 * ((1.0 + pct_old / 100.0) / r - 1.0)


# ------------------------------------------------------------------------------------------------------------
# C3: shell (stored, N20) against BeamDyn + SONATA
# ------------------------------------------------------------------------------------------------------------
def _json(p):
    return json.loads(Path(p).read_text())


def shell_stored(blade: str, root: Path | None = None) -> dict:
    """The stored N20 shell numbers of ``blade``: mass, parked 1F / 1E / 2F / 2E, and the tip of each S-2 case at the blade's scaled load (``cases[lc].test.ring[comp]``)."""
    base = (Path(root) if root else L3XM) / blade / "N20"
    modal, s2 = _json(base / "modal_shell/result.json"), _json(base / "s2_shell/result.json")
    return {"mass_kg": modal["mass_kg"], "modes": {k: modal["cases"]["parked"]["families"][k] for k in MODES},
            "tips": {lc: s2["cases"][lc]["test"]["ring"][s2["cases"][lc]["comp"]] for lc in LCS}, "factors": dict(s2["s2_factors"]), "mesh": s2.get("mesh")}


def bd_stored(blade: str) -> dict:
    """``{variant: {mass_kg, modes, tips}}`` of the stored style-2 BeamDyn + SONATA runs (``report_bd/results.json``), tips = the blade's S-2 factor x the response per nominal load."""
    r = _json(REPO / BLADES[blade]["bd_stored"])
    fac = shell_stored(blade)["factors"]
    rows = {x["quantity"]: x["values"] for x in r["table"]}
    out = {}
    for v in ("adh", "noadh"):
        resp = {lc: next(vals[v] for q, vals in rows.items() if q.startswith(f"S-2 {lc} ")) for lc in LCS}
        out[v] = {"mass_kg": r["mass"][v]["mass_kg"], "modes": dict(zip(MODES, r["modal"][v]["modes_hz"][:4], strict=True)), "tips": {lc: fac[lc] * resp[lc] for lc in LCS}}
    return out


def bd_from_root(root, blade: str, variant: str, factors: dict, scale: str = "0.0001") -> dict:
    """The same numbers from the raw result files of ``tools/l3xm_t2_run.py`` under ``root/<blade>/N20`` (``bd_prep/mass.json``, ``bd_<v>/modal/<v>_0/result.json``, ``bd_<v>/static/result.json``)."""
    base = Path(root) / blade / "N20"
    modal = _json(base / f"bd_{variant}/modal/{variant}_0/result.json")
    static = _json(base / f"bd_{variant}/static/result.json")
    return {"mass_kg": _json(base / "bd_prep/mass.json")[variant]["mass_kg"], "modes": dict(zip(MODES, modal["modes_hz"][:4], strict=True)),
            "tips": {lc: factors[lc] * static["cases"][lc][scale]["value_m"] for lc in LCS}}


def c3_rows(shell: dict, bd: dict) -> list[dict]:
    """One row per C3 quantity: the shell value, the two BeamDyn + SONATA values (``adh`` = SON-a own adhesive, ``noadh`` = SON-w as written), the signed % shell / beam, and the 5 % reading."""
    quantities = {"mass": (shell["mass_kg"], {v: bd[v]["mass_kg"] for v in bd}), **{m: (shell["modes"][m], {v: bd[v]["modes"][m] for v in bd}) for m in MODES},
                  **{lc: (shell["tips"][lc], {v: bd[v]["tips"][lc] for v in bd}) for lc in LCS}}
    rows = []
    for q in (*CRITERION, *SIGN_REPORTED):
        s, beams = quantities[q]
        p = {v: pct(s, b) for v, b in beams.items()}
        row = {"quantity": q, "kind": "sign" if q in SIGN_REPORTED else "criterion", "shell": s, "bd": beams, "pct": p,
               "inside": {v: round(abs(x), 9) <= C3_BAND for v, x in p.items()}}
        if q in SIGN_REPORTED:
            row["reading"] = {v: ("shell stiffer" if x < 0 else "shell softer") for v, x in p.items()}
        rows.append(row)
    return rows


def c3_verdict(rows: list[dict]) -> dict:
    """C3 as the feature document reads it (L9, parent reading): a criterion quantity passes when the shell is inside 5 % of at least one variant; LC1 / LC4 are only sign-reported.
    ``both_variants_failed`` is the stricter reading the document's own note (L40) names, information only."""
    crit = [r for r in rows if r["kind"] == "criterion"]
    failed = [r["quantity"] for r in crit if not any(r["inside"].values())]
    return {"band_pct": C3_BAND, "pass": not failed, "failed": failed, "both_variants_failed": [r["quantity"] for r in crit if not all(r["inside"].values())],
            "sign_reported": sorted(r["quantity"] for r in rows if r["kind"] == "sign")}


# ------------------------------------------------------------------------------------------------------------
# station directories
# ------------------------------------------------------------------------------------------------------------
def load_dir(root, etas, dat: str) -> dict:
    """``{eta: (K, M)}`` of ``<root>/eta_<eta>/<dat>`` (deck frame, 6x6); a missing file raises."""
    root = Path(root)
    out = {}
    for e in etas:
        f = root / f"eta_{S2.key(e)}" / dat
        if not f.exists():
            raise FileNotFoundError(f"{f}")
        st, k, m = S2.tp.parse_blade(f)
        if len(st) != 1 or abs(st[0] - e) > 1e-6:
            raise ValueError(f"{f}: expected one station at eta {S2.key(e)}, found {st.tolist()}")
        out[e] = (k[0], m[0])
    return out


def compare_station(new, ref) -> dict:
    """The T1 / T2 metric ``max|dX| / max|X_ref|`` on K and M and the two-class rule of T2 (reproducible <= 1e-9, scattered-accepted <= 1e-3, finding beyond)."""
    k, m = S2.rel(new[0], ref[0]), S2.rel(new[1], ref[1])
    return {"K": k, "M": m, "max": max(k, m), "class": S2.classify(max(k, m))}


def readback(root, *, style, variant, mesh, yaml_sha, etas, dat, allow_failed: bool = False) -> dict:
    """The T1 read-back gate for a set built by ``tools/l3xm_t9_sonata.py``: ``status.json`` and every station's stamp record ``style`` (an int), ``mesh``, ``variant`` and the yaml sha256; every station is
    ok / cached and has its file.  With ``allow_failed`` a station that SONATA failed on is listed in ``failed`` (the BeamDyn harness interpolates it) instead of being a problem."""
    root, problems, failed = Path(root), [], []
    want = {"cutoff_style": style, "mesh_resolution": mesh, "variant": variant}

    def check(what, rec, extra):
        for k, v in {**want, **extra}.items():
            got = rec.get(k)
            if got != v or (k in ("cutoff_style", "mesh_resolution") and type(got) is not int):
                problems.append(f"{what}: {k} is {got!r}, expected {v!r}")

    st = S2._json(root / "status.json")
    if not isinstance(st, dict):
        problems.append(f"{root}: status.json missing or unreadable")
        return {"root": str(root), "ok": False, "problems": problems, "failed": failed}
    check("status.json", st, {"sha256": yaml_sha})
    status = st.get("status", {})
    for e in etas:
        tag = S2.key(e)
        s = status.get(tag)
        if s is None:
            problems.append(f"status.json: no entry for eta {tag}")
        elif s.startswith("FAILED") and allow_failed:
            failed.append(tag)
            continue
        elif not (s.startswith("ok") or s.startswith("cached")):
            problems.append(f"status.json: eta {tag} is {s!r}")
        d = root / f"eta_{tag}"
        stamp = S2._json(d / "cache_stamp.json")
        if not isinstance(stamp, dict):
            problems.append(f"eta_{tag}: cache_stamp.json missing or unreadable (stamp)")
        else:
            check(f"eta_{tag}/cache_stamp.json", stamp, {"yaml_sha256": yaml_sha})
        if not (d / dat).exists():
            problems.append(f"eta_{tag}: no {dat}")
    return {"root": str(root), "ok": not problems, "problems": problems, "failed": failed}


# ------------------------------------------------------------------------------------------------------------
# spar-cap area
# ------------------------------------------------------------------------------------------------------------
def yaml_caps(yaml_path, caps, etas) -> dict:
    """The yaml's cap area per station by ``tools/l5tw_t84_cap.py`` (A_off primary; its sensitivities kept), with the layer names of THIS blade (the module constant is set for the call and restored)."""
    import l5tw_t84_cap as C

    keep = C.CAPS
    C.CAPS = tuple(caps)
    try:
        y = C.load_yaml(yaml_path)
        out = {}
        for e in etas:
            r = C.station_caps(y, e)
            out[S2.key(e)] = {"a_off": r["carbonud_a_off"], "a_flat": r["carbonud_a_flat"], "t": r["caps"][0]["t"], "orientation": r["orientation"], "sensitivity": r["sensitivity"],
                              "caps": [{k: c[k] for k in ("name", "t", "start", "end", "width", "a_off")} for c in r["caps"]]}
        return out
    finally:
        C.CAPS = keep


def identify_caps(layers: list[dict], material: str, t_yaml: float, tol: float = CAP_TOL, segment: int = 0):
    """Indices (into ``layers``) of the two cap layers: outer segment, the cap material, thickness within ``tol`` of the yaml cap thickness.  Not exactly two -> ``None`` (never guessed)."""
    hit = [i for i, ly in enumerate(layers) if ly["segment"] == segment and ly["material"] == material and abs(ly["thickness"] / t_yaml - 1.0) <= tol]
    return hit if len(hit) == 2 else None


def _load_layer_reader():
    p = REPO / "logs/sonata_style0/t2/massprobe/layer_read.py"
    spec = importlib.util.spec_from_file_location("s0t2_layer_read", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod, hashlib.sha256(p.read_bytes()).hexdigest()


# ------------------------------------------------------------------------------------------------------------
# commands
# ------------------------------------------------------------------------------------------------------------
def _out(name: str) -> Path:
    return S2._new(T6 / name)


def _fmt(x, nd=2):
    return "n/a" if x is None else f"{x:+.{nd}f}"


def c3_table(rows_by_label: dict) -> str:
    """Markdown: one block per label (e.g. 'style 2 (stored)'), quantity x {shell, BD a, BD w, % a, % w, inside}."""
    lines = []
    for label, (rows, verdict) in rows_by_label.items():
        lines += [f"### {label}", "", "| quantity | kind | shell | BD SON-a | BD SON-w | shell vs SON-a % | shell vs SON-w % | inside 5 % (a / w) |", "|---|---|---|---|---|---|---|---|"]
        for r in rows:
            ins = "/".join("yes" if r["inside"][v] else "no" for v in ("adh", "noadh")) if r["kind"] == "criterion" else r["reading"]["adh"] + " / " + r["reading"]["noadh"]
            lines.append(f"| {r['quantity']} | {r['kind']} | {r['shell']:.6g} | {r['bd']['adh']:.6g} | {r['bd']['noadh']:.6g} | {_fmt(r['pct']['adh'])} | {_fmt(r['pct']['noadh'])} | {ins} |")
        lines += ["", f"C3 (5 %, one variant suffices): **{'pass' if verdict['pass'] else 'fail on ' + ', '.join(verdict['failed'])}**; stricter both-variant reading fails on: {', '.join(verdict['both_variants_failed']) or 'none'}; sign-reported: {', '.join(verdict['sign_reported'])}", ""]
    return "\n".join(lines)


def cmd_reads(a) -> int:
    out = {}
    blocks = {}
    for b in BLADES:
        sh, bd = shell_stored(b), bd_stored(b)
        rows = c3_rows(sh, bd)
        out[b] = {"shell_mesh": sh["mesh"], "rows": rows, "verdict": c3_verdict(rows)}
        blocks[f"{b}: style 2 (stored SONATA sets, shell N20 stored)"] = (rows, out[b]["verdict"])
    d = {}
    for lc, old in (("LC1", -5.93), ("LC3", -4.82), ("LC4", -9.11)):
        d[lc] = {"stored_pct_iea15_son_a": old, "derived_for_r": {"0.9476": transfer(old, 0.9476), "1/1.0661": transfer(old, 1 / 1.0661), "1/1.0537": transfer(old, 1 / 1.0537)}}
    out["derived_d27_iea15"] = {"label": "D (derived arithmetic, order of magnitude only; replaced by the measurement when it exists)", "rows": d}
    S2._write(_out("style2_c3.json"), json.dumps(out, indent=1) + "\n")
    S2._write(_out("style2_c3.md"), "# style-2 C3 (stored), reproduced from the stored files\n\n" + c3_table(blocks))
    for b in BLADES:
        print(b, out[b]["verdict"])
    return 0


def cmd_yaml_caps(a) -> int:
    out = {}
    for b, cfg in BLADES.items():
        out[b] = {"yaml": cfg["yaml"], "yaml_sha256": S2._sha256(REPO / cfg["yaml"]), "caps": cfg["caps"], "stations": yaml_caps(REPO / cfg["yaml"], cfg["caps"], CAP_ETAS)}
        for tag, r in out[b]["stations"].items():
            print(f"{b} eta {tag} A_off {r['a_off']:.5f} A_flat {r['a_flat']:.5f} t {r['t']:.5f} {r['orientation']} sens {max(abs(v / r['a_off'] - 1) for v in r['sensitivity'].values()):.4f}")
    S2._write(_out("yaml_caps.json"), json.dumps(out, indent=1) + "\n")
    return 0


def cmd_areas(a) -> int:
    """``areas <yaml> <out.json> <style> <eta,eta,...> [mesh]``: SONATA mesh only (no ANBA4), the per-layer and per-material cell area of the built section (the T2 per-layer reader, sibling triangles included)."""
    import time
    import traceback

    yaml_path, out, style, etas = os.path.abspath(a.yaml), Path(a.out), int(a.style), [float(v) for v in a.etas.split(",")]
    S2._new(out)
    reader, reader_sha = _load_layer_reader()
    import l7n_sonata as L7
    from l3xm_t9_sonata import load_sonata

    Blade, _bse, _np = load_sonata()  # patches windIO.validate to restrictive=False (the IEA-22 / IEA-3.4 yamls carry keys outside the schema; the blade is read as is)
    reader.install_split_recorder()
    sha = hashlib.sha256(Path(yaml_path).read_bytes()).hexdigest()
    flags = {"flag_wt_ontology": True, "flag_ref_axes_wt": True, "attribute_str": "MatID", "flag_plotDisplacement": False, "flag_plotTheta11": False, "flag_wf": False, "flag_lft": False,
             "flag_topo": True, "mesh_resolution": a.mesh, "flag_recovery": False, "c2_axis": False}
    rows = {}
    for eta in etas:
        t0 = time.time()
        reader.SPLIT_PAIRS.clear()
        try:
            job = Blade(name=Path(yaml_path).stem, filename=yaml_path, flags=flags, stations=[eta], cutoff_style=style)
            job.blade_gen_section(topo_flag=True, mesh_flag=True)
            L7.verify_cutoff_style(job, style, eta)
            rec = reader.read_section(job, a.mesh)
            rec["status"] = f"ok {time.time() - t0:.0f}s"
            rows[S2.key(eta)] = rec
        except Exception as e:  # noqa: BLE001
            traceback.print_exc()
            rows[S2.key(eta)] = {"status": f"FAILED {type(e).__name__}: {str(e)[:160]}"}
        print(f"eta {S2.key(eta)} style {style}: {rows[S2.key(eta)]['status']}", flush=True)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({"yaml": yaml_path, "yaml_sha256": sha, "cutoff_style": style, "mesh_resolution": a.mesh, "layer_reader_sha256": reader_sha, "stations": rows}, indent=1) + "\n")
    print("done", flush=True)
    return 0


def deficit_table(blade: str, yaml_caps_rec: dict, areas_by_style: dict) -> dict:
    """Per station: the yaml cap area, and for each style the cap area of SONATA's mesh two ways (the two identified cap layers' cells; the cells of the cap MATERIAL over the whole section) with the deficit."""
    cfg = BLADES[blade]
    out = {}
    for tag, yr in yaml_caps_rec["stations"].items():
        row = {"yaml_a_off": yr["a_off"], "t_yaml": yr["t"]}
        for style, areas in areas_by_style.items():
            st = areas["stations"].get(tag)
            if not st or "layers" not in st:
                row[f"style{style}"] = {"status": (st or {}).get("status", "missing")}
                continue
            idx = identify_caps(st["layers"], cfg["cap_material"], yr["t"])
            mat = st["total_area_by_material"].get(cfg["cap_material"])
            rec = {"status": st["status"], "cap_layers_found": idx is not None, "material_total": mat, "material_deficit": None if mat is None else deficit(mat, yr["a_off"])}
            if idx is not None:
                cells = sum(st["layers"][i]["cells_area"] for i in idx)
                rec.update({"layers_cells": cells, "layers_deficit": deficit(cells, yr["a_off"]), "layers_region": sum(st["layers"][i].get("region_area") or 0.0 for i in idx), "layer_ids": [st["layers"][i]["id"] for i in idx]})
            used = rec.get("layers_cells", mat)
            rec["lost_over_t2"] = None if used is None else (yr["a_off"] - used) / yr["t"] ** 2  # L19 / T84: the lost area per cap end scales with t^2; two caps = four ends: / 4 is left to the reader
            row[f"style{style}"] = rec
        out[tag] = row
    return out


def area_control(areas: dict, t84: dict, material: str = "CarbonUD") -> dict:
    """The IEA-15 control of the area reading: the cell area of ``material`` per station against T84's stored ``sonata_areas_style<S>.json`` (same material sum, same style), class by ``control_class``."""
    out = {}
    for tag, st in areas["stations"].items():
        ref = t84["stations"].get(tag, {}).get("areas", {}).get(material)
        got = st.get("total_area_by_material", {}).get(material)
        out[tag] = None if ref is None or got is None else {"new": got, "t84": ref, "rel": rel_diff(got, ref), "class": control_class(rel_diff(got, ref))}
    return out


def cmd_deficit(a) -> int:
    yc = _json(T6 / "yaml_caps.json")
    res, lines = {}, ["| blade | eta | yaml A_off m2 | style 2 cells m2 | style 2 deficit | style 0 cells m2 | style 0 deficit | reading |", "|---|---|---|---|---|---|---|---|"]
    for b in BLADES:
        areas = {s: _json(T6 / f"areas/{b}_style{s}.json") for s in (2, 0) if (T6 / f"areas/{b}_style{s}.json").exists()}
        res[b] = deficit_table(b, yc[b], areas)
        if b == "iea15":
            res["iea15_control_vs_t84"] = {f"style{s_}": area_control(areas[s_], _json(REPO / f"logs/l5_twoway/t84/sonata_areas_style{s_}.json")) for s_ in areas}
        for tag, r in res[b].items():
            def cell(s):
                x = r.get(f"style{s}", {})
                return (x.get("layers_cells") if x.get("cap_layers_found") else x.get("material_total")), (x.get("layers_deficit") if x.get("cap_layers_found") else x.get("material_deficit"))
            (c2, d2), (c0, d0) = cell(2), cell(0)
            lines.append(f"| {b} | {tag} | {r['yaml_a_off']:.5f} | {'n/a' if c2 is None else f'{c2:.5f}'} | {'n/a' if d2 is None else f'{100 * d2:+.2f} %'} | {'n/a' if c0 is None else f'{c0:.5f}'} | {'n/a' if d0 is None else f'{100 * d0:+.2f} %'} | |")
    S2._write(_out("deficit.json"), json.dumps(res, indent=1) + "\n")
    S2._write(_out("deficit.md"), "\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


def gate_style0(blade: str) -> dict:
    """The read-back of the style-0 station directories of both variants (style 0, mesh 400, variant, yaml sha256, every station ok or listed failed)."""
    cfg = BLADES[blade]
    sha = S2._sha256(REPO / cfg["yaml"])
    return {v: [readback(REPO / d, style=0, variant="base" if v == "adh" else "noadh", mesh=MESH, yaml_sha=sha, etas=etas_of(blade, v), dat=cfg["dat"], allow_failed=True) for d in cfg["s0"][v]] for v in ("adh", "noadh")}


def cmd_gates(a) -> int:
    """The read-back of the style-0 station directories a BeamDyn job reads (the stored style-2 sets predate the stamp: their identity is the byte comparison of the prepared blade files, ``c3``)."""
    res = gate_style0(a.blade)
    print(json.dumps(res, indent=1))
    S2._write(Path(a.out), json.dumps(res, indent=1) + "\n", new=True)
    return 0 if all(r["ok"] for v in res.values() for r in v) else 1


def cmd_n03(a) -> int:
    cfg = BLADES[a.blade]
    res = {}
    for e in N03_ETAS[a.blade]:
        new = load_dir(a.new, [e], cfg["dat"])[e]
        ref = load_dir(REPO / cfg["s2"]["adh"][0], [e], cfg["dat"])[e]
        res[S2.key(e)] = compare_station(new, ref)
        print(a.blade, S2.key(e), res[S2.key(e)])
    S2._write(Path(a.out), json.dumps(res, indent=1) + "\n", new=True)
    return 0 if all(r["class"] != "finding" for r in res.values()) else 1


def cmd_c3(a) -> int:
    sh = shell_stored(a.blade)
    stored = bd_stored(a.blade)
    s0 = {v: bd_from_root(a.s0_root, a.blade, v, sh["factors"]) for v in ("adh", "noadh")}
    s2 = {v: bd_from_root(a.s2_root, a.blade, v, sh["factors"]) for v in ("adh", "noadh")}
    ctrl = {}
    for v in ("adh", "noadh"):
        diffs = {"mass": rel_diff(s2[v]["mass_kg"], stored[v]["mass_kg"]), **{m: rel_diff(s2[v]["modes"][m], stored[v]["modes"][m]) for m in MODES}, **{lc: rel_diff(s2[v]["tips"][lc], stored[v]["tips"][lc]) for lc in LCS}}
        ctrl[v] = {"max_rel": max(diffs.values()), "class": control_class(max(diffs.values())), "by_quantity": diffs}
    rows = {"style 2 (stored)": c3_rows(sh, stored), "style 2 (control, this unit)": c3_rows(sh, s2), "style 0 (this unit)": c3_rows(sh, s0)}
    res = {"blade": a.blade, "shell_mesh": sh["mesh"], "control": ctrl, "verdicts": {k: c3_verdict(r) for k, r in rows.items()}, "rows": rows}
    S2._write(Path(a.out), json.dumps(res, indent=1) + "\n", new=True)
    md = Path(a.out).with_suffix(".md")
    S2._write(md, f"# C3, {a.blade}\n\ncontrol (style-2 sets through this unit's BeamDyn jobs vs the stored report): " + "; ".join(f"{v} {c['class']} (max rel {c['max_rel']:.2e})" for v, c in ctrl.items()) + "\n\n"
              + c3_table({k: (rows[k], res["verdicts"][k]) for k in rows}), new=True)
    print({k: v["failed"] for k, v in res["verdicts"].items()}, {v: c["class"] for v, c in ctrl.items()})
    return 0 if all(c["class"] != "FAIL" for c in ctrl.values()) else 1


# ------------------------------------------------------------------------------------------------------------
# T13 chain at style 0 (README_t13.md): the unmodified driver ``tools/l3xm_t13_ei_sonata.py`` called with its two dictionaries set at run time
# ------------------------------------------------------------------------------------------------------------
def compare_result(new, ref, ignore=T13_IGNORE, tol: float = T13_TOL) -> dict:
    """Exact comparison of two T13 ``result.json`` documents: same keys, shapes and strings, every number equal to relative ``tol``; the ``ignore`` keys of the top level (provenance) are skipped."""
    diffs, worst = [], [0.0]

    def walk(a, b, path):
        if isinstance(b, dict):
            if not isinstance(a, dict) or set(a) != set(b):
                diffs.append(path or "<root>")
                return
            for k in b:
                if not (path == "" and k in ignore):
                    walk(a[k], b[k], f"{path}.{k}" if path else k)
        elif isinstance(b, list):
            if not isinstance(a, list) or len(a) != len(b):
                diffs.append(path)
                return
            for i, (x, y) in enumerate(zip(a, b, strict=True)):
                walk(x, y, f"{path}[{i}]")
        elif isinstance(b, bool) or b is None or isinstance(b, str) or isinstance(a, (str, bool)) or a is None:
            if a != b:
                diffs.append(path)
        else:
            r = abs(a - b) / abs(b) if b != 0 else abs(a - b)
            worst[0] = max(worst[0], r) if r == r else float("inf")
            if not r <= tol:
                diffs.append(path)

    walk(new, ref, "")
    return {"ok": not diffs, "max_rel": worst[0], "differences": diffs}


@contextlib.contextmanager
def patched_t13(mod, blade: str, sonata_blades: dict, bd_results: str):
    """Set ``mod.SONATA_BLADES[blade]`` and ``mod.BD_RESULTS[blade]`` for the duration of the block and restore the original objects afterwards (also on error)."""
    keep = (mod.SONATA_BLADES, mod.BD_RESULTS)
    mod.SONATA_BLADES = {**keep[0], blade: dict(sonata_blades)}
    mod.BD_RESULTS = {**keep[1], blade: bd_results}
    try:
        yield
    finally:
        mod.SONATA_BLADES, mod.BD_RESULTS = keep


def copy_shell_inputs(blade: str, out_root) -> dict:
    """COPY the two stored, style-independent shell files the driver reads in ``--reuse-shell`` mode into ``out_root/<blade>/N20/`` (new files only) and record their sha256."""
    rec = {}
    for name in ("ei_sonata", "s2_shell"):
        src = L3XM / blade / "N20" / name / "result.json"
        dst = Path(out_root) / blade / "N20" / name / "result.json"
        S2._new(dst)
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, dst)
        rec[name] = {"src": str(src.relative_to(REPO)), "sha256": S2._sha256(src)}
    return rec


def gate_style0_inputs(blade: str, root=S0_ROOT, check_stations: bool = True) -> dict:
    """README_t13 section 2 gates (a)-(c): read-back of the style-0 station directories; every ``station_source`` of the prepared tables lies under the declared style-0 directories; the blade files are the ones
    recorded (sha256 in ``provenance.json`` and in the modal result of ``report_bd/results.json``)."""
    base, cfg, problems = Path(root) / blade / "N20", BLADES[blade], []
    if check_stations:
        for v, recs in gate_style0(blade).items():
            problems += [f"{v}: {p}" for r in recs for p in r["problems"]]
    prov = _json(base / "bd_prep/provenance.json")
    rep = _json(base / "report_bd/results.json") if (base / "report_bd/results.json").exists() else None
    for v in ("adh", "noadh"):
        allowed = tuple(d.rstrip("/") + "/" for d in cfg["s0"][v])
        for tag, src in prov["variants"][v]["station_source"].items():
            for path in re.findall(r"\S+_BeamDyn_Blade\.dat", src):
                rel = os.path.relpath(path, REPO) if os.path.isabs(path) else path
                if not rel.startswith(allowed):
                    problems.append(f"{v} eta {tag}: station file {rel} is outside the declared style-0 directories (style-2 or unknown)")
        bf = Path(prov["variants"][v]["blade_file"])
        got = S2._sha256(bf) if bf.exists() else None
        if got != prov["variants"][v]["sha256"]:
            problems.append(f"{v}: blade file {bf} sha256 {got} differs from provenance {prov['variants'][v]['sha256']}")
        if rep is None:
            problems.append("report_bd/results.json missing")
        elif rep["modal"][v]["blade_sha256"] != prov["variants"][v]["sha256"]:
            problems.append(f"{v}: modal blade_sha256 differs from provenance")
    return {"ok": not problems, "problems": problems}


def gate_g_s(new: dict, ref: dict) -> dict:
    """G-S: ``shell_only_excess`` (FE / EB_shell; no SONATA enters) of every chain equals the reference run's to ``T13_TOL``."""
    d = {f"{lc}.{v}": rel_diff(new["eb"][lc]["chain"][v]["shell_only_excess"], ref["eb"][lc]["chain"][v]["shell_only_excess"]) for lc in T13_LCS for v in ("adh", "noadh", "deck")}
    return {"ok": all(x <= T13_TOL for x in d.values()), "max_rel": max(d.values()), "by_chain": d}


def gate_g_c3(res: dict, c3: dict, tol: float = 1e-9) -> dict:
    """G-C3: the chain's ``measured`` (FE / BD, magnitudes) equals 1 + pct / 100 of the same quantity in ``c3_<blade>.json`` (style 0) to ``tol``."""
    rows = {r["quantity"]: r for r in c3["rows"]["style 0 (this unit)"]}
    d = {f"{lc}.{v}": rel_diff(res["eb"][lc]["chain"][v]["measured"], 1.0 + rows[lc]["pct"][v] / 100.0) for lc in T13_LCS for v in ("adh", "noadh")}
    return {"ok": all(x <= tol for x in d.values()), "max_rel": max(d.values()), "by_chain": d}


def chain_rows(res: dict) -> list[dict]:
    """The three factors and their product, in %, per LC and SONATA variant."""
    out = []
    for lc in T13_LCS:
        for v in ("adh", "noadh"):
            c = res["eb"][lc]["chain"][v]
            out.append({"lc": lc, "variant": v, "shell_only_excess_pct": pct(c["shell_only_excess"], 1.0), "ei_side_pct": pct(c["ei_side"], 1.0),
                        "beam_model_residual_pct": pct(c["beam_model_residual"], 1.0), "product_pct": pct(c["product"], 1.0)})
    return out


def _call_t13(blade: str, out_root) -> dict:
    import l3xm_t13_ei_sonata as T13

    T13.main(["--blade", blade, "--chord-divisions", "20", "--out-root", str(Path(out_root).resolve()), "--reuse-shell"])
    return _json(Path(out_root) / blade / "N20/ei_sonata/result.json")


def run_t13(blade: str, out_root, *, style: int, control_file=None) -> dict:
    """``style`` 2: the control (the driver on its own stored inputs, shell files copied) against the stored result; ``style`` 0: the same call with the style-0 blade files and BeamDyn results, refused unless the
    blade's control is recorded PASS and the style-0 inputs pass their gates."""
    stored = _json(L3XM / blade / "N20/ei_sonata/result.json")
    if style == 2:
        copied = copy_shell_inputs(blade, out_root)
        res = _call_t13(blade, out_root)
        return {"blade": blade, "style": 2, "copied": copied, "control": compare_result(res, stored)}
    ctrl = _json(control_file) if control_file is not None and Path(control_file).exists() else None
    if not (ctrl and ctrl.get("control", {}).get("ok")):
        raise SystemExit(f"{blade}: the style-2 control is not recorded PASS ({control_file}): the style-0 run is not made")
    gates = gate_style0_inputs(blade)
    if not gates["ok"]:
        raise SystemExit(f"{blade}: style-0 input gates failed: {gates['problems'][:3]}")
    base = S0_ROOT / blade / "N20"
    sonata = {v: str(base / f"bd_prep/blades/blade_{v}.dat") for v in ("adh", "noadh")}
    import l3xm_t13_ei_sonata as T13

    copied = copy_shell_inputs(blade, out_root)
    with patched_t13(T13, blade, sonata, str(base / "report_bd/results.json")):
        res = _call_t13(blade, out_root)
    c3 = _json(T6 / f"c3_{blade}.json")
    return {"blade": blade, "style": 0, "copied": copied, "gates": gates, "g_s": gate_g_s(res, stored), "g_c3": gate_g_c3(res, c3), "chain": chain_rows(res), "stored_chain": chain_rows(stored),
            "bands": {k: {kk: [res["bands"][k][kk][i]["mean"] for i in (2, 3, 4)] for kk in ("flap", "edge")} for k in ("shell_over_adh", "shell_over_noadh")},
            "stored_bands": {k: {kk: [stored["bands"][k][kk][i]["mean"] for i in (2, 3, 4)] for kk in ("flap", "edge")} for k in ("shell_over_adh", "shell_over_noadh")},
            "eb_tips_m": {lc: res["eb"][lc]["tips_m"] for lc in T13_LCS}, "stored_eb_tips_m": {lc: stored["eb"][lc]["tips_m"] for lc in T13_LCS},
            "bd_files": res["bd_files"], "mesh": res["mesh"]}


def cmd_t13(a) -> int:
    root = T6 / "t13" / f"s{a.style}"
    ctrl = T6 / f"t13_control_{a.blade}.json"
    out = run_t13(a.blade, root, style=a.style, control_file=ctrl)
    path = ctrl if a.style == 2 else T6 / f"t13_s0_{a.blade}.json"
    S2._write(path, json.dumps(out, indent=1) + "\n", new=True)
    if a.style == 2:
        print(a.blade, "control", "PASS" if out["control"]["ok"] else "FAIL", out["control"]["max_rel"], out["control"]["differences"][:5])
        return 0 if out["control"]["ok"] else 1
    print(a.blade, "gates", out["gates"]["ok"], "G-S", out["g_s"]["ok"], out["g_s"]["max_rel"], "G-C3", out["g_c3"]["ok"], out["g_c3"]["max_rel"])
    return 0 if out["g_s"]["ok"] and out["g_c3"]["ok"] else 1


def cmd_manifest(a) -> int:
    m = S2.manifest([*map(Path, a.paths)])
    S2._write(Path(a.out), json.dumps(m, indent=0, sort_keys=True) + "\n", new=True)
    print(len(m), "files;", "sha256 of the manifest file:", S2._sha256(Path(a.out)))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    for n in ("reads", "yaml-caps", "deficit"):
        sub.add_parser(n)
    p = sub.add_parser("areas")
    p.add_argument("yaml")
    p.add_argument("out")
    p.add_argument("style", type=int)
    p.add_argument("etas")
    p.add_argument("mesh", type=int, nargs="?", default=MESH)
    p = sub.add_parser("gates")
    p.add_argument("--blade", choices=tuple(BLADES), required=True)
    p.add_argument("--out", required=True)
    p = sub.add_parser("n03")
    p.add_argument("--blade", choices=("iea22", "iea34"), required=True)
    p.add_argument("--new", required=True, help="the style-2 control build directory")
    p.add_argument("--out", required=True)
    p = sub.add_parser("c3")
    p.add_argument("--blade", choices=tuple(BLADES), required=True)
    p.add_argument("--s0-root", required=True)
    p.add_argument("--s2-root", required=True)
    p.add_argument("--out", required=True)
    p = sub.add_parser("t13")
    p.add_argument("--blade", choices=tuple(BLADES), required=True)
    p.add_argument("--style", type=int, choices=(0, 2), required=True)
    p = sub.add_parser("manifest")
    p.add_argument("out")
    p.add_argument("paths", nargs="+")
    p = sub.add_parser("compare-manifest")
    p.add_argument("a")
    p.add_argument("b")
    a = ap.parse_args(argv)
    if a.cmd == "compare-manifest":
        return S2.cmd_compare_manifest(a)
    return {"reads": cmd_reads, "yaml-caps": cmd_yaml_caps, "areas": cmd_areas, "deficit": cmd_deficit, "gates": cmd_gates, "n03": cmd_n03, "c3": cmd_c3, "t13": cmd_t13, "manifest": cmd_manifest}[a.cmd](a)


if __name__ == "__main__":
    raise SystemExit(main())
