"""L3 cross-model T2 / S1 b: BeamDyn with the SONATA 6x6 of the official windIO v2 yaml (both L117 variants) vs the BeamDyn deck.

Variants (ONLY the blade sectional properties change; every other BeamDyn / OpenFAST input is the deck harness):
  deck   tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat (control)
  adh    SONATA 2026 + ANBA4 on tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml, SONATA's own TE adhesive  (logs/l3v2/p7n71/sonata + sonata_extra)
  noadh  the same with the adhesive cells deleted = the yaml as written                                     (logs/l3v2/p7n71/sonata_noadh)
Deck station 0.55 is a SONATA failure (L117): linear interpolation between the neighbouring SONATA stations 0.50 and 0.555 (same rule as tools/l7n_bd.load_sonata).

  python tools/l3xm_t2_run.py prep                                  # blade files + provenance + mass          (numpy only)
  python tools/l3xm_t2_run.py modal  --variant V                    # OpenFAST v5 BD p20 free vibration, bp20_0 harness of tools/of_bd_blade_modal.py (linearize, MBC3)
  python tools/l3xm_t2_run.py static --variant V [--scales ...]     # BD driver p60, LC1-LC4, tools/bd_static_reference.py harness
  python tools/l3xm_t2_run.py report                                # logs/l3xm/t2/results.json + report.md tables

Run through ``scripts/aeroenv.sh``.  Outputs only under logs/l3xm/t2/.
"""
from __future__ import annotations

import argparse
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
sys.dont_write_bytecode = True

OUT = REPO / "logs/l3xm/t2"
DECK = REPO / "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat"
P7 = REPO / "logs/l3v2/p7n71"
SOURCES = {"adh": (P7 / "sonata", P7 / "sonata_extra"), "noadh": (P7 / "sonata_noadh",)}
SECTIONS = {"adh": P7 / "sections/sonata_yaml.json", "noadh": P7 / "sections/sonata_noadh.json"}
VARIANTS = ("deck", "adh", "noadh")
MODAL_CASE = REPO / "tests/IEA15MW/of_bd_modal/bp20_0"  # the deck harness: single member, order 20, Gauss quadrature, 0 rpm, Gravity 0, linearize at 1 s
MODAL_BLADE_REF = REPO / "tests/IEA15MW/of_bd_modal/bd_blade.dat"
ORDER, SCALES = 60, (1.0e-4, 2.0e-4)
DECK_VALUES = {  # recorded deck reference numbers (the control must reproduce them)
    "modes_hz": [0.507082680, 0.693376286, 1.480900161, 2.136559808],
    "mass_kg": 66996.9,
    "LC1": -2.231483, "LC2": 82.273278, "LC3": 34.469441, "LC4": 9.062631,
}
STATIC_COMPONENT = {"LC1": "linear_shell_uy_m", "LC2": "linear_shell_uy_m", "LC3": "linear_shell_ux_m", "LC4": "linear_shell_uy_m"}  # as the S-2 v2 test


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


def sonata_tables(variant, deck_eta):
    """(K, M, interpolated etas, {eta: file}) of SONATA at the deck stations; the rule of tools/l7n_bd.load_sonata."""
    files = {}
    for d in SOURCES[variant]:
        for f in sorted(d.glob("eta_*/IEA-15-240-RWT_BeamDyn_Blade.dat")):
            files[float(f.parent.name[4:])] = f
    have = np.array(sorted(files))
    cache = {}

    def get(e):
        if e not in cache:
            st, k, m = parse_blade(files[e])
            assert abs(st[0] - e) < 1e-6, (st, e)
            cache[e] = (k[0], m[0])
        return cache[e]

    K, M, interp, used = [], [], [], {}
    for e in deck_eta:
        hit = have[np.abs(have - e) < 1e-9]
        if len(hit):
            k, m = get(float(hit[0]))
            used[f"{e:.6f}"] = str(files[float(hit[0])].relative_to(REPO))
        else:
            lo, hi = float(have[have < e].max()), float(have[have > e].min())
            w = (e - lo) / (hi - lo)
            (k0, m0), (k1, m1) = get(lo), get(hi)
            k, m = (1 - w) * k0 + w * k1, (1 - w) * m0 + w * m1
            interp.append((float(e), lo, hi))
            used[f"{e:.6f}"] = f"INTERPOLATED w={w:.6f} between {files[lo].relative_to(REPO)} and {files[hi].relative_to(REPO)}"
        K.append(k)
        M.append(m)
    return np.array(K), np.array(M), interp, used


def blade_path(variant):
    return DECK if variant == "deck" else OUT / f"blades/blade_{variant}.dat"


BD_GEOMETRY_DEFAULT = "/scratch/leahk/eduardo.donestevez/ofruns/OpenFAST/IEA-15-240-RWT/IEA-15-240-RWT_BeamDyn.dat"


def ref_axis_length():
    from beam_reference import reference_axis_length

    # The official BeamDyn primary file (reference-axis key points) lives in the OpenFAST deck checkout outside the
    # repository; the blade mass of every variant is integrated over this axis (117.149 m for IEA-15).
    geom = Path(os.environ.get("L3XM_BD_GEOMETRY", BD_GEOMETRY_DEFAULT))
    if not geom.is_file():
        raise SystemExit(f"BeamDyn primary file not found: {geom} (set L3XM_BD_GEOMETRY)")
    lines = geom.read_text().splitlines()
    first = next(k for k, line in enumerate(lines) if "kp_xr" in line) + 2
    n_kp = int(re.search(r"(\d+)\s+kp_total", "\n".join(lines)).group(1))
    kp = np.array([[float(v) for v in lines[first + k].split()[:3]] for k in range(n_kp)])
    return reference_axis_length(kp), str(geom), n_kp


def mass_of(variant):
    from beam_reference import beamdyn_deck_mass, load_beamdyn_blade

    deck = load_beamdyn_blade(blade_path(variant), blade_length=1.0)  # z = eta
    length, _, _ = ref_axis_length()
    return beamdyn_deck_mass(deck.z, deck.mass_dens, length), length


def prep():
    (OUT / "blades").mkdir(parents=True, exist_ok=True)
    eta, Kd, Md = parse_blade(DECK)
    prov = {"yaml": str(REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"),
            "yaml_sha256": sha(REPO / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"),
            "deck_blade": str(DECK.relative_to(REPO)), "deck_sha256": sha(DECK), "stations_eta": eta.tolist(), "variants": {}}
    for v in ("adh", "noadh"):
        K, M, interp, used = sonata_tables(v, eta)
        js = json.loads(SECTIONS[v].read_text())  # the L117 table, an independent route to the same numbers
        dk = np.max(np.abs(np.array(js["K"]) - K) / (np.abs(K).max() + 1e-300))
        dm = np.max(np.abs(np.array(js["M"]) - M) / (np.abs(M).max() + 1e-300))
        assert dk < 1e-9 and dm < 1e-9, (v, dk, dm)
        write_blade(DECK, blade_path(v), eta, K, M)
        stat = json.loads((SOURCES[v][0] / "status.json").read_text())
        prov["variants"][v] = {"blade_file": str(blade_path(v).relative_to(REPO)), "sha256": sha(blade_path(v)), "section_table": str(SECTIONS[v].relative_to(REPO)),
                               "section_table_vs_station_files_max_rel": [float(dk), float(dm)], "sonata_status": str(SOURCES[v][0].relative_to(REPO) / "status.json"),
                               "sonata_mesh_resolution": stat.get("mesh_resolution"), "sonata_variant": stat.get("variant"),
                               "failed_station": {k: s for k, s in stat["status"].items() if s.startswith("FAILED")},
                               "interpolated": [{"eta": a, "lo": b, "hi": c} for a, b, c in interp], "station_source": used}
    # mass
    mass = {}
    for v in VARIANTS:
        m, length = mass_of(v)
        mass[v] = {"mass_kg": m, "axis_length_m": length}
    (OUT / "provenance.json").write_text(json.dumps(prov, indent=1) + "\n")
    (OUT / "mass.json").write_text(json.dumps(mass, indent=1) + "\n")
    print(json.dumps(mass, indent=1))


def modal_blade_text():
    """tests/IEA15MW/of_bd_modal/bd_blade.dat recipe of tools/of_bd_blade_modal.build: damp_type 0 + the unused modal-damping block."""
    from of_bd_blade_modal import replace

    def process(path):
        t = replace(Path(path).read_text(), "damp_type", 0)
        return t.replace(" ---------------------- DISTRIBUTED PROPERTIES",
                         " ---------------------- MODAL DAMPING --------------------------------------\n"
                         "1 n_modes - Number of modal damping coefficients (unused)\n"
                         "0 zeta - Modal damping coefficients (unused)\n"
                         " ---------------------- DISTRIBUTED PROPERTIES")
    return process


def modal(variant):
    import of_bd_blade_modal as om

    d = OUT / "modal" / f"{variant}_0"
    d.mkdir(parents=True, exist_ok=False)
    blade = d / "bd_blade.dat"
    blade.write_text(modal_blade_text()(blade_path(variant)))
    if variant == "deck":
        assert blade.read_text() == MODAL_BLADE_REF.read_text(), "the processed deck blade differs from tests/IEA15MW/of_bd_modal/bd_blade.dat"
    bd = (MODAL_CASE / "bd.dat").read_text()
    old = f'"{MODAL_CASE.parent / "bd_blade.dat"}"'
    assert bd.count(old) == 1
    (d / "bd.dat").write_text(bd.replace(old, f'"{blade}"'))
    (d / "ed.dat").write_text((MODAL_CASE / "ed.dat").read_text())  # ElastoDyn tower / blade files stay the harness ones (blades are BeamDyn)
    fst = (MODAL_CASE / "case.fst").read_text()
    for name in ("ed.dat", "bd.dat"):
        fst = fst.replace(str(MODAL_CASE / name), str(d / name))
    assert str(MODAL_CASE) not in fst
    (d / "case.fst").write_text(fst)
    t0 = time.time()
    with (d / "openfast.log").open("w") as log:
        subprocess.run([str(om.BINARY), str(d / "case.fst")], cwd=REPO, stdout=log, stderr=subprocess.STDOUT, check=True,
                       env={**__import__("os").environ, "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"})
    run_s = time.time() - t0
    om.LOGS = OUT / "modal"
    import contextlib
    import io
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        om.post(f"{variant}_0", 1)
    (d / "post.log").write_text(buf.getvalue())
    rec = json.loads((d / "modes.json").read_text())
    res = {"variant": variant, "openfast_wall_s": run_s, "binary": rec["binary"], "modes_hz": [m["hz"] for m in rec["modes"][:8]],
           "dominant": [m["dominant"][0]["state"] for m in rec["modes"][:8]], "collective_offblock_relative": rec["collective_offblock_relative"],
           "blade_file": str(blade_path(variant)), "blade_sha256": sha(blade_path(variant))}
    (d / "result.json").write_text(json.dumps(res, indent=1) + "\n")
    print(variant, "modal", [round(h, 6) for h in res["modes_hz"][:4]], f"{run_s:.1f}s", flush=True)


def static(variant, scales):
    import os

    import bd_static_reference as bs

    root = OUT / "bd_static" / variant
    bs.INPUTS, bs.LOGS, bs.PROPERTIES = root / "inputs", root / "out", blade_path(variant)
    bs.INPUTS.mkdir(parents=True, exist_ok=True)
    bs.LOGS.mkdir(parents=True, exist_ok=True)
    res = {"variant": variant, "order": ORDER, "blade_file": str(blade_path(variant)), "blade_sha256": sha(blade_path(variant)), "binary": str(bs.BINARY), "cases": {}}
    for case in ("LC1", "LC2", "LC3", "LC4"):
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
    return 100.0 * (a / b - 1.0)


def report():
    mass = json.loads((OUT / "mass.json").read_text())
    modal_r = {v: json.loads((OUT / "modal" / f"{v}_0" / "result.json").read_text()) for v in VARIANTS}
    stat = {v: json.loads((OUT / "bd_static" / v / "result.json").read_text()) for v in VARIANTS}
    rows = []
    names = ["1F", "1E", "2F", "2E"]
    for i, n in enumerate(names):
        rows.append((f"parked {n} [Hz]", *[modal_r[v]["modes_hz"][i] for v in VARIANTS], DECK_VALUES["modes_hz"][i], "{:.6f}"))
    rows.append(("blade mass [kg]", *[mass[v]["mass_kg"] for v in VARIANTS], DECK_VALUES["mass_kg"], "{:.1f}"))
    for lc, label in (("LC1", "S-2 LC1 gravity tip uy [m]"), ("LC2", "S-2 LC2 tip flap uy [m]"), ("LC3", "S-2 LC3 tip edge ux [m]"), ("LC4", "S-2 LC4 distributed uy [m]")):
        rows.append((label, *[stat[v]["cases"][lc]["0.0001"]["value_m"] for v in VARIANTS], DECK_VALUES[lc], "{:+.6f}"))
    table = []
    for label, d, a, n, ref, f in rows:
        table.append({"quantity": label, "deck": d, "adh": a, "noadh": n, "deck_recorded": ref, "deck_vs_recorded_pct": pct(d, ref), "adh_vs_deck_pct": pct(a, d), "noadh_vs_deck_pct": pct(n, d), "fmt": f})
    spread = {v: {lc: abs(stat[v]["cases"][lc]["0.0002"]["value_m"] / stat[v]["cases"][lc]["0.0001"]["value_m"] - 1) for lc in ("LC1", "LC2", "LC3", "LC4")} for v in VARIANTS}
    (OUT / "results.json").write_text(json.dumps({"table": table, "scale_spread_2e-4_vs_1e-4": spread, "modal": modal_r, "mass": mass}, indent=1) + "\n")
    lines = ["| quantity | deck (this run) | deck recorded | deck control (this/recorded - 1) | SONATA own adhesive | SONATA as written (noadh) | own adhesive vs deck | as written vs deck |", "|---|---|---|---|---|---|---|---|"]
    for r in table:
        f = r["fmt"]
        lines.append(f"| {r['quantity']} | {f.format(r['deck'])} | {f.format(r['deck_recorded'])} | {r['deck_vs_recorded_pct']:+.4f} % | {f.format(r['adh'])} | {f.format(r['noadh'])} | "
                     f"{r['adh_vs_deck_pct']:+.2f} % | {r['noadh_vs_deck_pct']:+.2f} % |")
    (OUT / "table.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(json.dumps(spread))
    print("modes 5-8 Hz (deck/adh/noadh):", [[round(modal_r[v]["modes_hz"][i], 4) for v in VARIANTS] for i in range(4, 8)])


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("action", choices=("prep", "modal", "static", "report"))
    ap.add_argument("--variant", choices=VARIANTS)
    ap.add_argument("--scales", type=float, nargs="+", default=list(SCALES))
    a = ap.parse_args()
    if a.action in ("modal", "static") and not a.variant:
        ap.error("--variant required")
    if a.action == "prep":
        prep()
    elif a.action == "report":
        report()
    elif a.action == "modal":
        modal(a.variant)
    else:
        static(a.variant, a.scales)


if __name__ == "__main__":
    main()
