"""L3 v2 closure T19/T20 (odd/tasks/l3-v2-closure.md S13-S16): BeamDyn on section tables, with a verification gate.

The residual shell3D - BeamDyn(deck) is decomposed (S16) into
  B = shell3D - BD(shell sections)        the beam reduction itself, same input
  X + C = BD(shell sections) - BD(deck)   the section-property difference, through the same beam code
so the beam code's own errors cancel in X + C, and B isolates what the reduction to a beam does.

Subcommands
  deck-table  <out.json>                 the official deck in the S14 schema
  shell-table <out.json>                 the shell's S-1 extraction on the current mesh (set V2_BLADE_CHORD_DIVISIONS),
                                         substituted into the deck's 6x6 (see ``substitute``)
  identity                               substitution of the deck's own values must give the deck back (1e-10)
  gate                                   deck table -> blade file -> LC1..LC4 BeamDyn == committed result.json (1e-6)
  run <table.json> <name>                LC1..LC4 on the blade file written from the table
  summary <name>...                      tip and station values of finished variants

**Substitution (shell sections).** Per station, the axial-bending block K[2:5,2:5] = [[EA, k^T], [k, Kb]] is split
into EA, the elastic-centre offset k/EA and the Schur bending block S = Kb - k k^T / EA = V diag(lo, hi) V^T
(lo = EI_flap, hi = EI_edge at the elastic centre on principal axes, exactly as ``beam_reference`` defines them).  The
new section keeps the offset and V (principal angle) and replaces EA, lo, hi.  Torsion: GJ about the shear centre
(K55 - c^T Ks^-1 c, c = K[0:2,5], Ks = K[0:2,0:2]) is replaced, c and Ks kept.  Mass: M scaled by the mass ratio
(centre of mass and radii of gyration kept).  Shear stiffnesses, couplings, offsets and the principal angle are the
deck's: this source isolates EA, EI_flap, EI_edge, GJ and mass per length, nothing else.  Ratios shell/deck are taken
at the S-1 stations against the deck interpolated there (as S-1 itself does) and interpolated onto the deck stations.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tools"))

DECK = ROOT / "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat"
COMMITTED = ROOT / "tests/IEA15MW/bd_static"
OUT = ROOT / "logs/l3v2/bd_variants"
BLADE_LENGTH = 117.0
CASES = ("LC1", "LC2", "LC3", "LC4")
SCALE = 0.0001
ORDER = 60


# --------------------------------------------------------------------------------------------------- blade file I/O
def parse_blade(path: Path) -> tuple[list[str], list[dict]]:
    """Lines of the file and, per station, eta, K, M and the line indices of their 12 matrix rows."""
    lines = path.read_text().splitlines(keepends=True)
    i = next(k for k, line in enumerate(lines) if "DISTRIBUTED PROPERTIES" in line) + 1
    stations = []
    while i < len(lines):
        parts = lines[i].split()
        if len(parts) != 1:
            i += 1
            continue
        eta = float(parts[0])
        j = i + 1
        while not lines[j].strip():
            j += 1
        k_rows = list(range(j, j + 6))
        j += 6
        while not lines[j].strip():
            j += 1
        m_rows = list(range(j, j + 6))
        K = np.array([[float(x) for x in lines[r].split()] for r in k_rows])
        M = np.array([[float(x) for x in lines[r].split()] for r in m_rows])
        stations.append({"eta": eta, "K": K, "M": M, "k_rows": k_rows, "m_rows": m_rows})
        i = m_rows[-1] + 1
    return lines, stations


def _row(values) -> str:
    """One matrix row in the deck's own format: leading tab, ' \\t ' separators, %.16e."""
    return "\t " + " \t ".join(f"{float(v):.16e}" for v in values) + "\n"


def write_blade(table: dict, out: Path, template: Path = DECK) -> None:
    """The official blade file with its 12 matrix rows per station replaced; every other line byte for byte."""
    lines, stations = parse_blade(template)
    if len(stations) != len(table["eta"]) or any(
            abs(s["eta"] - e) > 1e-12 for s, e in zip(stations, table["eta"], strict=True)):
        raise ValueError("section table is not on the deck's station grid")
    for st, K, M in zip(stations, table["K"], table["M"], strict=True):
        for r, row in zip(st["k_rows"], K, strict=True):
            lines[r] = _row(row)
        for r, row in zip(st["m_rows"], M, strict=True):
            lines[r] = _row(row)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("".join(lines))


def deck_table() -> dict:
    _, stations = parse_blade(DECK)
    return {"source": "deck", "provenance": str(DECK.relative_to(ROOT)),
            "eta": [s["eta"] for s in stations], "z_m": [s["eta"] * BLADE_LENGTH for s in stations],
            "K": [s["K"].tolist() for s in stations], "M": [s["M"].tolist() for s in stations], "notes": []}


# --------------------------------------------------------------------------------------------------- substitution
def decompose(K: np.ndarray) -> dict:
    """EA, elastic-centre offset, principal frame and EI (lo=flap, hi=edge), shear-centre GJ of one deck section."""
    ea = K[2, 2]
    k = K[3:5, 2].copy()
    S = K[3:5, 3:5] - np.outer(k, k) / ea
    lam, V = np.linalg.eigh(S)  # ascending: lam[0] = lo = EI_flap (beam_reference convention), lam[1] = hi = EI_edge
    Ks, c = K[0:2, 0:2], K[0:2, 5]
    gj_sc = K[5, 5] - c @ np.linalg.solve(Ks, c)
    return {"ea": ea, "offset": k / ea, "V": V, "lo": lam[0], "hi": lam[1], "gj_sc": gj_sc, "c": c, "Ks": Ks}


def substitute(K: np.ndarray, M: np.ndarray, ea=None, ei_flap=None, ei_edge=None, gj=None, mass=None):
    """The section with the given values replaced and everything else of the deck kept (see module docstring)."""
    d = decompose(K)
    ea_n = d["ea"] if ea is None else ea
    lo = d["lo"] if ei_flap is None else ei_flap
    hi = d["hi"] if ei_edge is None else ei_edge
    gj_n = d["gj_sc"] if gj is None else gj
    k_n = ea_n * d["offset"]
    S_n = d["V"] @ np.diag([lo, hi]) @ d["V"].T
    Kn = K.copy()
    Kn[2, 2] = ea_n
    Kn[3:5, 2] = Kn[2, 3:5] = k_n
    Kn[3:5, 3:5] = S_n + np.outer(k_n, k_n) / ea_n
    Kn[5, 5] = gj_n + d["c"] @ np.linalg.solve(d["Ks"], d["c"])
    Mn = M * (1.0 if mass is None else mass / M[0, 0])
    return Kn, Mn


def identity_check() -> float:
    """Substituting the deck's own values must give the deck back; returns the worst relative error."""
    worst = 0.0
    for K, M in zip(*(np.array(x) for x in (deck_table()["K"], deck_table()["M"])), strict=True):
        d = decompose(K)
        Kn, Mn = substitute(K, M, d["ea"], d["lo"], d["hi"], d["gj_sc"], M[0, 0])
        worst = max(worst, float(np.max(np.abs(Kn - K)) / np.max(np.abs(K))),
                    float(np.max(np.abs(Mn - M)) / np.max(np.abs(M))))
    return worst


def shell_table(out: Path) -> dict:
    from tests.support.v2_blade import build_v2_blade, mesh_identity
    from tests.validation.blade.v2.test_v2_iea15mw_s1_sectional import compute_s1_v2

    mesh, _ = build_v2_blade(0.25, skin_reference="mid")
    ident = mesh_identity(mesh)
    print(ident, flush=True)
    r = compute_s1_v2()
    raw = {k: np.asarray(v, float).tolist() for k, v in r.items() if k != "mid"}
    (out.parent / "shell_s1_raw.json").write_text(json.dumps(raw))
    table = deck_table()
    eta = np.array(table["eta"])
    z_deck = eta * BLADE_LENGTH
    deck_d = [decompose(np.array(K)) for K in table["K"]]
    deck_mass = np.array([M[0][0] for M in table["M"]])

    def ratio_on_deck(z, shell, ref):
        z, shell, ref = (np.asarray(a, float) for a in (z, shell, ref))
        ok = np.isfinite(shell) & np.isfinite(ref) & (ref > 0) & (shell > 0)
        rat = np.interp(z_deck, z[ok], shell[ok] / ref[ok], left=np.nan, right=np.nan)
        return rat, (z_deck < z[ok].min()) | (z_deck > z[ok].max())

    ratios, notes = {}, []
    for name, (z, a, b) in {
        "ei_flap": (r["z"], r["ei_flap"], r["ei_flap_bd"]),
        "ei_edge": (r["z"], r["ei_edge"], r["ei_edge_bd"]),
        "gj": (r["z"], r["gj"], r["gj_bd"]),
        "ea": (r["z"], r["ea"], r["ea_bd"]),
        "mass": (r["z_mass"], r["mass"], r["mass_bd"]),
    }.items():
        rat, outside = ratio_on_deck(z, a, b)
        rat = np.where(outside | ~np.isfinite(rat), 1.0, rat)
        ratios[name] = rat
        if outside.any():
            notes.append(f"{name}: deck value kept (ratio 1) at eta {np.round(eta[outside], 4).tolist()} "
                         "(outside the S-1 station range)")
    K_new, M_new = [], []
    for i, (K, M) in enumerate(zip(table["K"], table["M"], strict=True)):
        d = deck_d[i]
        Kn, Mn = substitute(np.array(K), np.array(M), ea=d["ea"] * ratios["ea"][i], ei_flap=d["lo"] * ratios["ei_flap"][i],
                            ei_edge=d["hi"] * ratios["ei_edge"][i],
                            # S-1 compares the shell GJ with the deck's K55, so the ratio scales K55 (L42); the
                            # shear-centre GJ follows by subtracting the deck's own shear-torsion coupling term
                            gj=np.array(K)[5][5] * ratios["gj"][i] - (np.array(K)[5][5] - d["gj_sc"]),
                            mass=deck_mass[i] * ratios["mass"][i])
        K_new.append(Kn.tolist())
        M_new.append(Mn.tolist())
    notes.append("shear stiffnesses, couplings, offsets and principal angle are the deck's; EA, EI_flap, EI_edge, "
                 "GJ (shear centre) and mass per length are the shell's S-1 values (ratio to the deck at the S-1 "
                 "stations, interpolated onto the deck stations)")
    res = {"source": "shell_yaml", "provenance": f"compute_s1_v2 on {ident}", "eta": table["eta"],
           "z_m": table["z_m"], "K": K_new, "M": M_new, "notes": notes,
           "ratios": {k: v.tolist() for k, v in ratios.items()}}
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res))
    print(json.dumps({"notes": notes, "ratios_mid_0.2_0.85": {
        k: float(np.mean(v[(eta >= 0.2) & (eta <= 0.85)])) for k, v in ratios.items()}}, indent=1), flush=True)
    return res


# --------------------------------------------------------------------------------------------------- BeamDyn runs
def _nodes(case: str) -> tuple[int, ...]:
    d = json.loads((COMMITTED / f"{case}-p{ORDER}-s{SCALE:g}-nodes/result.json").read_text())
    return tuple(int(n["node"]) for n in d["nodes"])


def run_variant(table: dict, name: str) -> dict:
    """Build, run and post LC1..LC4 with the existing pipeline, pointed at this variant's blade file and trees."""
    import bd_static_reference as bsr

    base = OUT / name
    blade = base / "blade_source.dat"
    write_blade(table, blade)
    geometry = bsr.BLADES["iea15"][0]
    bsr.BLADES["iea15"] = (geometry, blade, base / "inputs", base / "logs")
    out = {}
    for case in CASES:
        nodes = ",".join(map(str, _nodes(case)))
        for action in ("build", "run", "post"):
            sys.argv = ["bd_static_reference.py", action, "--case", case, "--order", str(ORDER),
                        "--scale", str(SCALE), "--nodes", nodes]
            bsr.main()
        rec = json.loads((base / "logs" / f"{case}-p{ORDER}-s{SCALE:g}-nodes" / "result.json").read_text())
        out[case] = rec
    (base / "summary.json").write_text(json.dumps(out, indent=1))
    return out


def _flat(rec: dict) -> dict:
    vals = {"tip_uy": rec["linear_shell_uy_m"], "tip_ux": rec["linear_shell_ux_m"]}
    for n in rec.get("nodes", []):
        vals[f"n{n['node']}_uy"] = n["linear_shell_uy_m"]
        vals[f"n{n['node']}_ux"] = n["linear_shell_ux_m"]
    return vals


def gate() -> bool:
    table = deck_table()
    (OUT).mkdir(parents=True, exist_ok=True)
    (OUT / "deck_table.json").write_text(json.dumps(table))
    write_blade(table, OUT / "deck_roundtrip.dat")
    _, a = parse_blade(DECK)
    _, b = parse_blade(OUT / "deck_roundtrip.dat")
    file_err = max(float(np.max(np.abs(x["K"] - y["K"]) / np.maximum(np.abs(x["K"]), 1e-300)))
                   for x, y in zip(a, b, strict=True))
    print(f"gate: blade file round trip, worst relative difference of any K entry {file_err:.3e}", flush=True)
    res = run_variant(table, "deck")
    worst = 0.0
    for case in CASES:
        ref = _flat(json.loads((COMMITTED / f"{case}-p{ORDER}-s{SCALE:g}-nodes/result.json").read_text()))
        new = _flat(res[case])
        for key, v in ref.items():
            rel = abs(new[key] - v) / max(abs(v), 1e-12)
            worst = max(worst, rel) if abs(v) > 1e-9 else worst
        print(f"gate {case}: tip uy {new['tip_uy']:.10g} vs committed {ref['tip_uy']:.10g}, tip ux {new['tip_ux']:.10g} "
              f"vs {ref['tip_ux']:.10g}", flush=True)
    ok = file_err < 1e-12 and worst < 1e-6
    print(f"GATE {'PASS' if ok else 'FAIL'}: worst relative difference vs committed results {worst:.3e} (bound 1e-6)",
          flush=True)
    (OUT / "gate.json").write_text(json.dumps({"pass": ok, "file_err": file_err, "worst": worst}))
    return ok


def main() -> int:
    cmd = sys.argv[1]
    if cmd == "deck-table":
        Path(sys.argv[2]).write_text(json.dumps(deck_table()))
    elif cmd == "identity":
        err = identity_check()
        print(f"identity: worst relative error {err:.3e}")
        return 0 if err < 1e-10 else 1
    elif cmd == "shell-table":
        shell_table(Path(sys.argv[2]))
    elif cmd == "gate":
        return 0 if gate() else 1
    elif cmd == "run":
        table, name = json.loads(Path(sys.argv[2]).read_text()), sys.argv[3]
        print(json.dumps({c: _flat(r) for c, r in run_variant(table, name).items()}, indent=1))
    elif cmd == "summary":
        for name in sys.argv[2:]:
            s = json.loads((OUT / name / "summary.json").read_text())
            print(name, json.dumps({c: _flat(r) for c, r in s.items()}))
    else:
        raise SystemExit(__doc__)
    return 0


if __name__ == "__main__":
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    raise SystemExit(main())
