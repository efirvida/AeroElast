"""L3 cross-model T2 / S1 b: BeamDyn deck and BeamDyn with SONATA 6x6 (windIO v2 yaml) for any configured blade.

Variants (ONLY the blade sectional properties change; every other BeamDyn / OpenFAST input is the deck harness):
  deck   the official BeamDyn blade file of the blade (``Blade.bd_blade``; the control)
  adh    SONATA 2026 + ANBA4 on the blade's yaml, SONATA's own TE adhesive        (``Blade.sonata['adh']``; IEA-15: logs/l3v2/p7n71/sonata + sonata_extra)
  noadh  the same with the adhesive cells deleted = the yaml as written          (``Blade.sonata['noadh']``; IEA-15: logs/l3v2/p7n71/sonata_noadh)
A blade without ``Blade.sonata`` has only the ``deck`` variant unless ``--sonata adh=DIR[,DIR] --sonata noadh=DIR[,DIR]`` names the SONATA output
directories (``tools/l3xm_t9_sonata.py`` layout ``DIR/eta_<eta>/<name>_BeamDyn_Blade.dat`` + ``DIR/status.json``); the status.json yaml sha256 must equal
the blade's yaml.  IEA-22 (T8a): SONATA was run at the 30 stations of the deck blade file itself, so nothing is interpolated except a failed station.
A deck station that SONATA failed on (IEA-15 0.55, L117) is linearly interpolated between the neighbouring SONATA stations (same rule as
tools/l7n_bd.load_sonata) and listed in ``provenance.json`` (``interpolated``, ``failed_station``).

  python tools/l3xm_t2_run.py [--blade B --chord-divisions N --out-root R --sonata ...] prep                     # blade files + provenance + mass          (numpy only)
  python tools/l3xm_t2_run.py [...] modal  --variant V                                 # OpenFAST v5 BD p20 free vibration, linearize, MBC3
  python tools/l3xm_t2_run.py [...] static --variant V [--scales ...]                  # BD driver p60, LC1-LC4, tools/bd_static_reference.py harness
  python tools/l3xm_t2_run.py [...] report                                             # report_bd/results.json + table.md

Run through ``scripts/aeroenv.sh``.  Outputs under ``logs/l3xm/<blade>/N<N>/``: ``bd_prep/`` (blade files, provenance, mass), ``bd_<variant>/modal``
and ``bd_<variant>/static``, ``report_bd/``.  The BeamDyn modal harness is built from the blade's decks (``build_modal_case``); for IEA-15 the
result is checked against the recorded ``tests/IEA15MW/of_bd_modal/bp20_0/bd.dat`` (the layout template of every blade).
"""
from __future__ import annotations

import argparse
import dataclasses
import hashlib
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

FST_TEMPLATE = REPO / "tests/IEA15MW/of_bd_modal/bp20_0/case.fst"  # the v5 primary file of the BD modal harness: single member, 0 rpm, Gravity 0, linearize at 1 s; no turbine data
ORDER, SCALES = 60, (1.0e-4, 2.0e-4)
MODAL_ORDER = 20
STATIC_COMPONENT = {"LC1": "linear_shell_uy_m", "LC2": "linear_shell_uy_m", "LC3": "linear_shell_ux_m", "LC4": "linear_shell_uy_m"}  # as the S-2 v2 test


def variants(blade):
    """``deck`` plus the SONATA variants the blade has."""
    return ("deck", *(blade.sonata or {}))


def deck_values(blade):
    """Recorded deck reference numbers of the blade (the control must reproduce them); ``None`` where none is recorded."""
    modes = blade.bd_modes_parked
    return {"modes_hz": None if modes is None else [modes[k] for k in ("1F", "1E", "2F", "2E")], "mass_kg": blade.bd_mass_kg,
            **{lc: (blade.bd_static_nominal or {}).get(lc) for lc in B.LCS}}


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def parse_blade(path):
    lines = Path(path).read_text().splitlines()
    k0 = next(i for i, ln in enumerate(lines) if "DISTRIBUTED PROPERTIES" in ln) + 1
    rows = [ln.split() for ln in lines[k0:] if ln.strip()]
    eta, K, M, i = [], [], [], 0
    while i < len(rows) and len(rows[i]) == 1:
        eta.append(float(rows[i][0]))
        K.append([[float(v) for v in r] for r in rows[i + 1:i + 7]])
        M.append([[float(v) for v in r] for r in rows[i + 7:i + 13]])
        i += 13
    return np.array(eta), np.array(K), np.array(M)


def write_blade(src, dst, st, K, M):
    """The deck blade file with its DISTRIBUTED PROPERTIES replaced (same layout as tools/l7n_bd.write_blade)."""
    lines = Path(src).read_text().splitlines()
    k0 = next(i for i, ln in enumerate(lines) if "DISTRIBUTED PROPERTIES" in ln) + 1
    fmt = lambda A: ["\t " + " \t ".join(f"{v:.16e}" for v in r) for r in A]  # noqa: E731
    out = lines[:k0]
    for e, k, m in zip(st, K, M, strict=True):
        out += [f"\t {e:.6f}", *fmt(k), "", *fmt(m), ""]
    Path(dst).write_text("\n".join(out) + "\n")


def _rel(p):
    """``p`` relative to the repository when it is inside it, else as given (a ``--sonata`` directory may be anywhere)."""
    p = Path(p)
    return str(p.relative_to(REPO)) if p.is_relative_to(REPO) else str(p)


def sonata_tables(blade, variant, deck_eta):
    """(K, M, interpolated etas, {eta: file}) of SONATA at the deck stations; the rule of tools/l7n_bd.load_sonata."""
    files = {}
    for d in (REPO / src for src in blade.require("sonata")[variant]["sources"]):
        for f in sorted(d.glob("eta_*/*_BeamDyn_Blade.dat")):
            files[float(f.parent.name[4:])] = f
    have = np.array(sorted(files))
    cache = {}

    def get(e):
        if e not in cache:
            st, k, m = parse_blade(files[e])
            assert abs(st[0] - e) < 2e-6, (st, e)
            cache[e] = (k[0], m[0])
        return cache[e]

    K, M, interp, used = [], [], [], {}
    for e in deck_eta:
        hit = have[np.abs(have - e) < 1e-6]  # the directory name carries 6 decimals
        if len(hit):
            k, m = get(float(hit[0]))
            used[f"{e:.6f}"] = _rel(files[float(hit[0])])
        else:
            lo, hi = float(have[have < e].max()), float(have[have > e].min())
            w = (e - lo) / (hi - lo)
            (k0, m0), (k1, m1) = get(lo), get(hi)
            k, m = (1 - w) * k0 + w * k1, (1 - w) * m0 + w * m1
            interp.append((float(e), lo, hi))
            used[f"{e:.6f}"] = f"INTERPOLATED w={w:.6f} between {_rel(files[lo])} and {_rel(files[hi])}"
        K.append(k)
        M.append(m)
    return np.array(K), np.array(M), interp, used


def blade_path(run, variant):
    return run.blade.bd_blade if variant == "deck" else run.dir("bd_prep") / f"blades/blade_{variant}.dat"


def ref_axis_length(blade):
    """Arc length [m] of the BeamDyn reference axis (key points of the blade's primary file), the length the mass of every variant is
    integrated over.  The IEA-15 primary file lives in the OpenFAST deck checkout outside the repository (``L3XM_BD_GEOMETRY`` overrides)."""
    from beam_reference import reference_axis_length

    geom = blade.bd_primary_path()
    if not geom.is_file():
        raise SystemExit(f"BeamDyn primary file not found: {geom} (set L3XM_BD_GEOMETRY_{blade.key.upper()})")
    lines = geom.read_text().splitlines()
    first = next(k for k, line in enumerate(lines) if "kp_xr" in line) + 2
    n_kp = int(re.search(r"(\d+)\s+kp_total", "\n".join(lines)).group(1))
    kp = np.array([[float(v) for v in lines[first + k].split()[:3]] for k in range(n_kp)])
    return reference_axis_length(kp), str(geom), n_kp


def mass_of(run, variant):
    from beam_reference import beamdyn_deck_mass, load_beamdyn_blade

    deck = load_beamdyn_blade(blade_path(run, variant), blade_length=1.0)  # z = eta
    length, _, _ = ref_axis_length(run.blade)
    return beamdyn_deck_mass(deck.z, deck.mass_dens, length), length


def prep(run):
    blade = run.blade
    out = run.make("bd_prep")
    (out / "blades").mkdir(parents=True, exist_ok=True)
    eta, _Kd, _Md = parse_blade(blade.bd_blade)
    prov = {"blade": blade.key, "yaml": str(blade.yaml), "yaml_sha256": sha(blade.yaml), "deck_blade": str(blade.bd_blade.relative_to(REPO)),
            "deck_sha256": sha(blade.bd_blade), "stations_eta": eta.tolist(), "variants": {}}
    for v in variants(blade)[1:]:
        K, M, interp, used = sonata_tables(blade, v, eta)
        cfg = blade.sonata[v]
        dk = dm = None
        if cfg.get("sections"):
            js = json.loads((REPO / cfg["sections"]).read_text())  # the L117 table, an independent route to the same numbers
            dk = float(np.max(np.abs(np.array(js["K"]) - K) / (np.abs(K).max() + 1e-300)))
            dm = float(np.max(np.abs(np.array(js["M"]) - M) / (np.abs(M).max() + 1e-300)))
            assert dk < 1e-9 and dm < 1e-9, (v, dk, dm)
        write_blade(blade.bd_blade, blade_path(run, v), eta, K, M)
        src0 = REPO / cfg["sources"][0]
        stat = json.loads((src0 / "status.json").read_text())
        for src in cfg["sources"]:  # a result computed from another yaml is not this blade's (R3-sonata-stale-cache)
            sha_src = json.loads((REPO / src / "status.json").read_text()).get("sha256")
            if sha_src != prov["yaml_sha256"]:
                raise SystemExit(f"{src}/status.json: yaml sha256 {sha_src} differs from {blade.yaml} ({prov['yaml_sha256']})")
        prov["variants"][v] = {"blade_file": str(blade_path(run, v)), "sha256": sha(blade_path(run, v)), "section_table": None if not cfg.get("sections") else str(cfg["sections"]),
                               "section_table_vs_station_files_max_rel": None if dk is None else [dk, dm], "sonata_status": str(Path(cfg["sources"][0]) / "status.json"),
                               "sonata_mesh_resolution": stat.get("mesh_resolution"), "sonata_variant": stat.get("variant"),
                               "failed_station": {k: s for src in cfg["sources"] for k, s in json.loads((REPO / src / "status.json").read_text())["status"].items() if s.startswith("FAILED")},
                               "interpolated": [{"eta": a, "lo": b, "hi": c} for a, b, c in interp], "station_source": used}
    mass = {}
    for v in variants(blade):
        m, length = mass_of(run, v)
        mass[v] = {"mass_kg": m, "axis_length_m": length}
    (out / "provenance.json").write_text(json.dumps(prov, indent=1) + "\n")
    (out / "mass.json").write_text(json.dumps(mass, indent=1) + "\n")
    print(json.dumps(mass, indent=1))
    B.print_todos(blade)


def modal_blade_text():
    """tests/IEA15MW/of_bd_modal/bd_blade.dat recipe of tools/of_bd_blade_modal.build: damp_type 0 + the unused modal-damping block
    (the header regex accepts a deck whose DISTRIBUTED PROPERTIES line has no leading blank, as the IEA-22 one)."""
    from of_bd_blade_modal import replace

    def process(path):
        t = replace(Path(path).read_text(), "damp_type", 0)
        if "MODAL DAMPING" in t:       # already v5 (e.g. the IEA-3.4 conversion of T9): leave the block as written
            return t
        t, n = re.subn(r"^([ \t]*-+ DISTRIBUTED PROPERTIES)",
                       lambda m: " ---------------------- MODAL DAMPING --------------------------------------\n"
                                 "1 n_modes - Number of modal damping coefficients (unused)\n"
                                 "0 zeta - Modal damping coefficients (unused)\n" + m[1], t, count=1, flags=re.M)
        if n != 1:
            raise ValueError("DISTRIBUTED PROPERTIES header not found in the blade file")
        return t
    return process


def modal_bd_primary(primary: Path, blade_file: Path, order: int = MODAL_ORDER) -> str:
    """The single-member BeamDyn primary file of the p``order`` parked linearisation (the ``bp<order>_0`` case of tools/of_bd_blade_modal.build):
    outputs emptied (no output nodes), the v4 pitch-actuator block removed, ``rhoinf`` 0, Gauss quadrature, ``RotStates``, the deck's own member / key points."""
    from of_bd_blade_modal import empty_outputs, replace

    text = Path(primary).read_text()
    own = {k: int(re.search(rf"^[ \t]*(\d+)[ \t]+{k}[ \t]", text, flags=re.M)[1]) for k in ("member_total", "kp_total")}
    if own["member_total"] != 1:
        raise ValueError(f"{primary}: {own['member_total']} members; the rotating-free BeamDyn harness is single-member")
    bd = empty_outputs(text)
    bd = re.sub(r"---------------------- PITCH ACTUATOR PARAMETERS.*?(?=---------------------- OUTPUTS)", "", bd, flags=re.S)
    for key, value in {"rhoinf": 0, "order_elem": order, "quadrature": 1, "member_total": own["member_total"], "kp_total": own["kp_total"],
                       "RotStates": "True", "BldFile": f'"{blade_file}"'}.items():
        bd = replace(bd, key, value)
    for key in ("NNodeOuts", "OutNd"):  # the IEA-22 / IEA-3.4 decks ask for nodes of their own order (OutNd 48 > 21 at p20 is fatal); the IEA-15 deck asks for none
        pattern = rf"^([^\n]*?)([ \t]+{key}[ \t]+[^\n]*)$"
        found = re.findall(pattern, bd, flags=re.M)
        if len(found) != 1:
            raise ValueError(f"{key}: expected exactly one parameter, got {len(found)}")
        if found[0][0].strip() != "0":
            bd = re.sub(pattern, lambda m: "0" + m[2], bd, count=1, flags=re.M)
    return bd


def build_modal_case(run, variant, d: Path) -> None:
    """Write ``d/{bd_blade.dat, bd.dat, ed.dat, case.fst}`` of the OpenFAST BD p20 parked linearisation of ``variant``.  bd.dat is built from the
    blade's primary file; ed.dat is the blade's harness ElastoDyn file (``Blade.bd_modal_ed_dat``); case.fst is the shared v5 template with the two
    file names replaced.  IEA-15: the recorded ``bp20_0`` bd.dat / ed.dat are the check (``Blade.bd_modal_case``)."""
    from of_bd_blade_modal import replace

    blade = run.blade
    ed_src = blade.require("bd_modal_ed_dat")
    bd_blade = d / "bd_blade.dat"
    bd_blade.write_text(modal_blade_text()(blade_path(run, variant)))
    bd_text = modal_bd_primary(blade.bd_primary_path(), bd_blade)
    rec = blade.bd_modal_case
    if rec is not None:
        recorded_blade = rec.parent / "bd_blade.dat"
        if variant == "deck":
            assert bd_blade.read_text() == recorded_blade.read_text(), f"the processed deck blade differs from {recorded_blade.relative_to(REPO)}"
        want = (rec / "bd.dat").read_text().replace(f'"{recorded_blade}"', f'"{bd_blade}"')
        assert bd_text == want, f"the generated BeamDyn primary file differs from {(rec / 'bd.dat').relative_to(REPO)}"
        assert ed_src.read_text() == (rec / "ed.dat").read_text()
    (d / "bd.dat").write_text(bd_text)
    (d / "ed.dat").write_text(ed_src.read_text())  # ElastoDyn tower / blade files stay the harness ones (blades are BeamDyn)
    fst = FST_TEMPLATE.read_text()
    fst = replace(fst, "EDFile", f'"{d / "ed.dat"}"')
    for i in range(1, 4):
        fst = replace(fst, f"BDBldFile({i})", f'"{d / "bd.dat"}"')
    (d / "case.fst").write_text(fst)


def modal(run, variant):
    import of_bd_blade_modal as om

    d = run.dir(f"bd_{variant}") / "modal" / f"{variant}_0"
    d.mkdir(parents=True, exist_ok=False)
    build_modal_case(run, variant, d)
    t0 = time.time()
    with (d / "openfast.log").open("w") as log:
        subprocess.run([str(om.BINARY), str(d / "case.fst")], cwd=REPO, stdout=log, stderr=subprocess.STDOUT, check=True,
                       env={**os.environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"})
    run_s = time.time() - t0
    om.LOGS = d.parent
    import contextlib
    import io
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        om.post(f"{variant}_0", 1)
    (d / "post.log").write_text(buf.getvalue())
    rec = json.loads((d / "modes.json").read_text())
    res = {"blade": run.blade.key, "variant": variant, "openfast_wall_s": run_s, "binary": rec["binary"], "modes_hz": [m["hz"] for m in rec["modes"][:8]],
           "dominant": [m["dominant"][0]["state"] for m in rec["modes"][:8]], "collective_offblock_relative": rec["collective_offblock_relative"],
           "blade_file": str(blade_path(run, variant)), "blade_sha256": sha(blade_path(run, variant))}
    (d / "result.json").write_text(json.dumps(res, indent=1) + "\n")
    print(variant, "modal", [round(h, 6) for h in res["modes_hz"][:4]], f"{run_s:.1f}s", flush=True)


def static(run, variant, scales):
    import bd_static_reference as bs

    root = run.dir(f"bd_{variant}") / "static"
    bs.GEOMETRY, bs.INPUTS, bs.LOGS, bs.PROPERTIES = run.blade.bd_primary_path(), root / "inputs", root / "out", blade_path(run, variant)
    bs.INPUTS.mkdir(parents=True, exist_ok=True)
    bs.LOGS.mkdir(parents=True, exist_ok=True)
    res = {"blade": run.blade.key, "variant": variant, "order": ORDER, "blade_file": str(blade_path(run, variant)), "blade_sha256": sha(blade_path(run, variant)),
           "binary": str(bs.BINARY), "geometry": str(bs.GEOMETRY), "cases": {}}
    for case in B.LCS:
        for scale in scales:
            name = bs.build(case, ORDER, scale)
            out = bs.LOGS / name
            out.mkdir(parents=True, exist_ok=False)
            drv = out / "driver.dvr"
            drv.write_text((bs.INPUTS / name / "driver.dvr").read_text())
            t0 = time.time()
            with (out / "driver.log").open("w") as log:
                subprocess.run([str(bs.BINARY), str(drv)], cwd=out, stdout=log, stderr=subprocess.STDOUT, check=True,
                               env={**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"})
            wall = time.time() - t0
            if "terminated normally" not in (out / "driver.log").read_text():
                raise RuntimeError(f"{variant} {name}: driver did not terminate normally")
            tip = bs.parse_output((out / "driver.out").read_text())
            r = {"tip_bd_m": tip, "linear_shell_uy_m": tip["TipTDxr"] / scale, "linear_shell_ux_m": -tip["TipTDyr"] / scale, "wall_s": wall}
            r["value_m"] = r[STATIC_COMPONENT[case]]
            res["cases"].setdefault(case, {})[f"{scale:g}"] = r
            print(variant, name, f"{r['value_m']:+.6f} m", f"{wall:.1f}s", flush=True)
    (root / "result.json").write_text(json.dumps(res, indent=1) + "\n")


def pct(a, b):
    return None if a is None or b is None else 100.0 * (a / b - 1.0)


def _row(label, vals, ref, fmt):
    """One report row: the values per variant, the recorded deck value (or None), the control check and the signed % vs the deck."""
    deck = vals["deck"]
    return {"quantity": label, "values": vals, "deck_recorded": ref, "deck_vs_recorded_pct": pct(deck, ref), "vs_deck_pct": {v: pct(x, deck) for v, x in vals.items() if v != "deck"}, "fmt": fmt}


def report(run):
    blade = run.blade
    vs = variants(blade)
    ref = deck_values(blade)
    prep_dir = run.dir("bd_prep")
    mass = json.loads((prep_dir / "mass.json").read_text())
    modal_r = {v: json.loads((run.dir(f"bd_{v}") / "modal" / f"{v}_0" / "result.json").read_text()) for v in vs}
    stat = {v: json.loads((run.dir(f"bd_{v}") / "static" / "result.json").read_text()) for v in vs}
    rows = []
    for i, n in enumerate(["1F", "1E", "2F", "2E"]):
        rows.append(_row(f"parked {n} [Hz]", {v: modal_r[v]["modes_hz"][i] for v in vs}, None if ref["modes_hz"] is None else ref["modes_hz"][i], "{:.6f}"))
    rows.append(_row("blade mass [kg]", {v: mass[v]["mass_kg"] for v in vs}, ref["mass_kg"], "{:.1f}"))
    s_lo, s_hi = (f"{min(SCALES):g}", f"{max(SCALES):g}")
    for lc, label in (("LC1", "S-2 LC1 gravity tip uy [m]"), ("LC2", "S-2 LC2 tip flap uy [m]"), ("LC3", "S-2 LC3 tip edge ux [m]"), ("LC4", "S-2 LC4 distributed uy [m]")):
        rows.append(_row(label, {v: stat[v]["cases"][lc][s_lo]["value_m"] for v in vs}, ref[lc], "{:+.6f}"))
    spread = {v: {lc: abs(stat[v]["cases"][lc][s_hi]["value_m"] / stat[v]["cases"][lc][s_lo]["value_m"] - 1) for lc in B.LCS} for v in vs}
    out = run.make("report_bd")
    scaled = None  # S5: the BD response is linear, the tip deflection at the scaled load is factor x the response per nominal load
    if blade.s2_factors is not None:
        scaled = {v: {lc: blade.s2_factors[lc] * stat[v]["cases"][lc][s_lo]["value_m"] for lc in B.LCS} for v in vs}
    (out / "results.json").write_text(json.dumps({"blade": blade.key, "variants": list(vs), "table": rows, f"scale_spread_{s_hi}_vs_{s_lo}": spread, "modal": modal_r, "mass": mass,
                                                  "s2_factors": None if blade.s2_factors is None else dict(blade.s2_factors), "s2_tip_at_scaled_load_m": scaled}, indent=1) + "\n")
    head = ["quantity", "deck (this run)", "deck recorded", "deck control (this/recorded - 1)"] + [f"{v}" for v in vs[1:]] + [f"{v} vs deck" for v in vs[1:]]
    lines = ["| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
    na = lambda x, f: "n/a" if x is None else f.format(x)  # noqa: E731
    for r in rows:
        f = r["fmt"]
        cells = [r["quantity"], f.format(r["values"]["deck"]), na(r["deck_recorded"], f), na(r["deck_vs_recorded_pct"], "{:+.4f} %")]
        cells += [f.format(r["values"][v]) for v in vs[1:]] + [f"{r['vs_deck_pct'][v]:+.2f} %" for v in vs[1:]]
        lines.append("| " + " | ".join(cells) + " |")
    (out / "table.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(json.dumps(spread))
    if scaled is not None:
        print("S-2 tip [m] at the scaled loads (factor x linear response):", json.dumps({v: {lc: round(x, 6) for lc, x in d.items()} for v, d in scaled.items()}))
    print(f"modes 5-8 Hz ({'/'.join(vs)}):", [[round(modal_r[v]["modes_hz"][i], 4) for v in vs] for i in range(4, 8)])
    B.print_todos(blade)


def sonata_override(blade, items):
    """``blade`` with ``sonata`` set from ``--sonata VARIANT=DIR[,DIR]`` items (paths relative to the repository or absolute); no items: unchanged."""
    if not items:
        return blade
    cfg = {}
    for item in items:
        variant, sep, dirs = item.partition("=")
        if not sep or not variant or not dirs:
            raise ValueError(f"--sonata expects VARIANT=DIR[,DIR], got {item!r}")
        if variant in cfg:
            raise ValueError(f"--sonata variant {variant!r} given twice")
        cfg[variant] = {"sources": tuple(Path(d) for d in dirs.split(",")), "sections": None}
    return dataclasses.replace(blade, sonata=cfg)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    B.add_blade_args(ap)
    ap.add_argument("--sonata", action="append", metavar="VARIANT=DIR[,DIR]", help="SONATA output dirs per variant (adh / noadh) for a blade whose configuration has none")
    ap.add_argument("action", choices=("prep", "modal", "static", "report"))
    ap.add_argument("--variant")
    ap.add_argument("--scales", type=float, nargs="+", default=list(SCALES))
    a = ap.parse_args(argv)
    run = B.Run.from_args(a)
    if run.out_root is not None:  # the OpenFAST / driver subprocesses run in other working directories: a relative root would not resolve
        run = dataclasses.replace(run, out_root=Path(run.out_root).resolve())
    try:
        run = dataclasses.replace(run, blade=sonata_override(run.blade, a.sonata))
    except ValueError as exc:
        ap.error(str(exc))
    if a.action in ("modal", "static"):
        if not a.variant:
            ap.error("--variant required")
        if a.variant not in variants(run.blade):
            ap.error(f"variant {a.variant!r} not available for {run.blade.key}: {variants(run.blade)} ({run.blade.todo.get('sonata', '')})")
    try:
        if a.action == "prep":
            prep(run)
        elif a.action == "report":
            report(run)
        elif a.action == "modal":
            modal(run, a.variant)
        else:
            static(run, a.variant, a.scales)
    except B.MissingBladeInput as exc:
        raise SystemExit(str(exc)) from exc


if __name__ == "__main__":
    main()
