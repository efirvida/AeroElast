"""L5 two-way T114 Step A (S5 S14 S17): reproduce the BEM + BeamDyn column of Table 1 of Trigaux, Chatelain, Winckelmans (2024, doi 10.5194/wes-9-1765-2024) with OUR OpenFAST (v5.0.0).

Pre-set (never edited after its sha256 was taken): ``logs/l5_twoway/trigaux/STEP_A_PRESET.md``; this tool implements it and nothing else.  Every paper number below is the read-only explorer's
UNVERIFIED read of the paper (``logs/l5_twoway/trigaux/README.md`` section 1); nobody has opened the paper.

The decks are built from the surviving generated decks ``$SCRATCH/l5_twoway/openfast/{common,flex,rigid}`` (the stock deck root is gone) by value edits, one switch per case; the shared tools
``tools/l5_twoway_openfast_deck.py`` (``set_key``, ``sha256``) and ``tools/l5tw_t38_fluid_term.py`` (``G``) are imported, never edited.  OpenFAST runs are a SLURM job
(``scripts/slurm/l5_t114_run.sbatch``); the reading (``means`` / ``report``) is a login-node stage.

Commands (repo root, through ``scripts/aeroenv.sh``)::

    scripts/aeroenv.sh python tools/l5tw_t114_trigaux_stepa.py decks         # every deck under $SCRATCH/l5_twoway/t114/<case> + logs/l5_twoway/trigaux/step_a/decks_manifest.json
    scripts/aeroenv.sh python tools/l5tw_t114_trigaux_stepa.py smoke         # 2 s run of each distinct deck type on the login node: return code only, outputs not read
    scripts/aeroenv.sh python tools/l5tw_t114_trigaux_stepa.py predict       # the frame checks' closed-form expectations from the input files only (no run)
    scripts/aeroenv.sh python tools/l5tw_t114_trigaux_stepa.py means         # window means of every finished run -> step_a/means.json
    scripts/aeroenv.sh python tools/l5tw_t114_trigaux_stepa.py report        # means.json -> step_a/report.json / report.md (rows, gates, bracket, verdicts)
"""

from __future__ import annotations

import argparse
import difflib
import hashlib
import json
import math
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
import l5_twoway_openfast_deck as D  # noqa: E402
import l5tw_t38_fluid_term as T38  # noqa: E402

SCRATCH = Path(os.environ.get("SCRATCH", "/scratch/leahk/eduardo.donestevez"))
BASE = SCRATCH / "l5_twoway/openfast"  # the surviving generated decks: common/ flex/ rigid/
RUNS = SCRATCH / "l5_twoway/t114"
OUT = REPO / "logs/l5_twoway/trigaux/step_a"
BLADE = "IEA-15-240-RWT_BeamDyn_blade.dat"
INFLOW_SRC = "IEA-15-240-RWT_InflowFile.dat"
AD_BLADE = BASE / "common/IEA-15-240-RWT_AeroDyn15_blade.dat"
TABLES = {"s0r": REPO / "logs/l5_twoway/t92/products/IEA-15-240-RWT_BeamDyn_blade_sonata_style0_R.dat"}  # the L5 q0 blade table (style 0R)
OPENFAST_DP = SCRATCH / "openfast-5.0.0-dp/bin/openfast"

# ---- the operating point of the paper [P] and of the nominal run (pre-set section 2)
WIND = 9.0  # m/s uniform, PLexp 0
RPM = 6.45  # prescribed rotor speed
TMAX = 120.0  # s: 8 whole rotations need 74.42 s; ~2.4 s of wall time per simulated second (login-node timing of nom_flex), so 120 s is ~5 min single-core
DT = 0.01
GRAVITY = T38.G  # 9.80665, OpenFAST's own value
T_REV = 60.0 / RPM
N_ROT = 4  # the paper averages the last four rotations [P]
CHK_TMAX = 40.0  # parked checks: window mean over the last half
R_PAPER = 120.0  # m: TSR 9 at 9 m/s and 6.45 rpm means R = 120 m [P, arith]
RHO_NOMINAL = 1.225

# ---- Table 1, BEM + BeamDyn column [P] (explorer's read, unverified); ALM and OLAF are context
PAPER = {"flap": 11.76, "edge": -1.02, "torsion": -2.83, "ct_rigid": 0.804, "cp_rigid": 0.488, "ct_flex": 0.732, "cp_flex": 0.479}
PAPER_CONTEXT = {
    "ALM": {"flap": 11.92, "edge": -1.02, "torsion": -2.82, "ct_rigid": 0.822, "cp_rigid": 0.532, "ct_flex": 0.743, "cp_flex": 0.503},
    "OLAF": {"flap": 12.27, "edge": -1.08, "torsion": -2.80, "ct_rigid": 0.836, "cp_rigid": 0.544, "ct_flex": 0.765, "cp_flex": 0.517},
}
ROWS = ("flap", "edge", "torsion", "ct_rigid", "cp_rigid", "d_ct", "d_cp")  # TG1-TG7 of the draft
FLEX_ONLY_ROWS = ("ct_flex", "cp_flex")  # informative, not verdict rows
FRACTION = 0.05  # reproduction band: 5 % of the paper value (S5)
DELTA_BAND_PP = 0.2  # delta rows: 0.2 pp (S13, L185)
GATE_FRACTION = 0.2  # settled gate: one fifth of the reproduction band
SLACK = 1e-9  # float slack of the inclusive comparisons, nothing else
RIGID_RESIDUAL_M = 0.1  # the x1e3 blade must not deflect more than 0.1 m at the tip (< 1 % of the paper's flap)
FRAME_TOL = {"chk_edge90": 0.30, "chk_edge270": 0.30, "chk_tilt": 0.40, "chk_cone": 0.40}  # magnitude tolerance of the parked checks (closed-form beam, prebend and twist coupling included)
MINOR_FRACTION = 0.5  # the non-dominant component of a parked check stays below half of the dominant one
TWIST_REL, TWIST_ABS_DEG = 0.15, 0.05  # BD tip rotation vs minus the AeroDyn elastic twist at node 50

FILES = {"fst": "run.fst", "ed": "ElastoDyn.dat", "ad": "AeroDyn15.dat", "bd": "BeamDyn.dat", "inflow": "InflowFile.dat"}


# ---------------------------------------------------------------------------------------------------------------
# decks
# ---------------------------------------------------------------------------------------------------------------
def sha256_file(p: Path) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def read_key(text: str, key: str) -> str:
    """The first token (quotes kept) of the line whose label (second field) is ``key``."""
    m = re.search(r"^\s*(\"[^\"]*\"|\S+)\s+" + re.escape(key) + r"(?=\s|$)", text, re.M)
    if m is None:
        raise KeyError(f"key {key!r} not found")
    return m.group(1)


def num(v: float) -> str:
    return repr(float(v))


def set_bldnd_outlist(text: str, channels: list[str]) -> str:
    """Replace the blade-node OutList block (the one after ``BldNd_BlOutNd``) by ``channels``."""
    lines = text.splitlines()
    i = next(k for k, ln in enumerate(lines) if "BldNd_BlOutNd" in ln)
    i0 = next(k for k in range(i, len(lines)) if re.match(r"^\s*OutList\b", lines[k]))
    i1 = next(k for k in range(i0 + 1, len(lines)) if lines[k].startswith("END"))
    lines[i0 + 1 : i1] = channels
    return "\n".join(lines) + "\n"


def scale_mu(text: str, factors: list[float]) -> str:
    """Multiply the six BeamDyn damping coefficients mu1..mu6 (the row after the ``mu1 ... mu6`` / ``(-)`` header) by ``factors``; the stiffness rows are not touched."""
    lines = text.splitlines()
    i = next(k for k, ln in enumerate(lines) if "mu1" in ln and "mu6" in ln)
    j = i + 2
    vals = [float(v) for v in lines[j].split()]
    if len(vals) != 6:
        raise ValueError(f"expected six mu values, got {len(vals)}")
    lines[j] = "\t " + " ".join(num(v * f) for v, f in zip(vals, factors, strict=True))
    return "\n".join(lines) + "\n"


def _keys(*items: tuple[str, str, object]) -> list[tuple[str, str, str]]:
    """(file, key, value text): an int stays an integer in the deck (OpenFAST reads UA_Mod, order_elem ... as integers), a float is written in full, a str is written as given."""
    return [(f, k, v if isinstance(v, str) else str(v) if isinstance(v, int) else num(v)) for f, k, v in items]


def _touches(spec: dict) -> set[str]:
    t = {f"{FILES[f]}:{k}" for f, k, _ in spec.get("keys", [])}
    if "mu" in spec or "table" in spec:
        t.add(f"{BLADE}:*")
    return t


# one switch per case (pre-set section 2); ``paired`` = the rigid twin carries the same switch (an aerodynamic or inflow-side switch); structural-only switches reuse the nominal rigid twin
SWITCHES: dict[str, dict] = {
    "pitchm1": {"paired": True, "keys": _keys(("ed", "BlPitch(1)", -1.0), ("ed", "BlPitch(2)", -1.0), ("ed", "BlPitch(3)", -1.0)), "desc": "blade pitch -1 deg (ElastoDyn: positive = towards feather)"},
    "pitchp1": {"paired": True, "keys": _keys(("ed", "BlPitch(1)", 1.0), ("ed", "BlPitch(2)", 1.0), ("ed", "BlPitch(3)", 1.0)), "desc": "blade pitch +1 deg"},
    "rho1200": {"paired": True, "keys": _keys(("fst", "AirDens", 1.2)), "desc": "air density 1.2 kg/m^3 (AeroDyn takes it from the glue code)"},
    "ua0": {"paired": True, "keys": _keys(("ad", "UA_Mod", 0)), "desc": "unsteady aerodynamics off (quasi-steady)"},
    "skew0": {"paired": True, "keys": _keys(("ad", "Skew_Mod", 0)), "desc": "no skew model"},
    "hub3": {"paired": True, "keys": _keys(("ed", "HubRad", 3.0), ("ed", "TipRad", 120.0)), "desc": "hub radius 3 m [P] (blade length unchanged: TipRad = HubRad + 117 = 120 m)"},
    "dt020": {"paired": True, "keys": _keys(("fst", "DT", 0.02)), "desc": "glue-code step 0.02 s (loose coupling), the lag bracket"},
    "towerflex": {"paired": True, "keys": _keys(("ed", "TwFADOF1", "True"), ("ed", "TwSSDOF1", "True")), "desc": "flexible tower: first fore-aft and side-to-side modes on"},
    "toweraero": {"paired": True, "keys": _keys(("ad", "TwrPotent", 1), ("ad", "TwrShadow", 1), ("ad", "TwrAero", "True")), "desc": "tower influence on the flow (potential flow + Powles shadow) and tower drag"},
    "tors10": {"paired": False, "mu": [1, 1, 1, 1, 1, 10], "desc": "BeamDyn torsional damping mu6 x10"},
    "mu10": {"paired": False, "mu": [10] * 6, "desc": "BeamDyn all damping mu1..mu6 x10"},
    "bdord12": {"paired": False, "keys": _keys(("bd", "order_elem", 12)), "desc": "BeamDyn element order 12 (deck: 10)"},
    "bdref4": {"paired": False, "keys": _keys(("bd", "refine", 4)), "desc": "BeamDyn trapezoidal quadrature refinement 4 (deck: 2)"},
    "table0r": {"paired": False, "table": "s0r", "desc": "BeamDyn blade table swapped for the L5 q0 table (SONATA style 0R)"},
}
for _s in SWITCHES.values():
    _s["touches"] = _touches(_s)

# the parked frame checks: gravity only, no aerodynamics, rotor at rest (pre-set section 5)
CHECKS: dict[str, dict] = {
    "chk_edge90": {"azimuth": 90.0, "tilt": 0.0, "cone": 0.0, "what": "blade horizontal, gravity in the rotor plane: edge direction y_r = +z_global, expect u_y < 0"},
    "chk_edge270": {"azimuth": 270.0, "tilt": 0.0, "cone": 0.0, "what": "blade horizontal on the other side: y_r = -z_global, expect u_y > 0"},
    "chk_tilt": {"azimuth": 0.0, "tilt": -6.0, "cone": 0.0, "what": "blade up, tilt -6: the shaft component of gravity loads the flap direction, expect u_x > 0 (tilt is in the frame)"},
    "chk_cone": {"azimuth": 0.0, "tilt": 0.0, "cone": -4.0, "what": "blade up, cone -4 (tips upwind): gravity has a component against x_r, expect u_x < 0 (cone is in the frame)"},
}


def case_table() -> dict[str, dict]:
    """name -> {structure, switch, kind}: the nominal pair, every switch flexible (and rigid when paired), and the parked checks."""
    t: dict[str, dict] = {"nom_flex": {"structure": "flex", "switch": None, "kind": "run"}, "nom_rigid": {"structure": "rigid", "switch": None, "kind": "run"}}
    for sw, spec in SWITCHES.items():
        t[f"{sw}_flex"] = {"structure": "flex", "switch": sw, "kind": "run"}
        if spec["paired"]:
            t[f"{sw}_rigid"] = {"structure": "rigid", "switch": sw, "kind": "run"}
    for name in CHECKS:
        t[name] = {"structure": "flex", "switch": None, "kind": "check", "check": name, "tmax": CHK_TMAX}
    return t


def diff_lines(a: str, b: str) -> list[tuple[int, str, str]]:
    """(line number in ``a``, old, new) for every replaced / deleted / inserted line (difflib; text cut to 200 characters)."""
    la, lb = a.splitlines(), b.splitlines()
    out: list[tuple[int, str, str]] = []
    for tag, i1, i2, j1, j2 in difflib.SequenceMatcher(None, la, lb, autojunk=False).get_opcodes():
        if tag == "equal":
            continue
        old, new = la[i1:i2], lb[j1:j2]
        for k in range(max(len(old), len(new))):
            out.append((i1 + 1 + min(k, max(len(old) - 1, 0)) if old else i1 + 1, (old[k] if k < len(old) else "")[:200], (new[k] if k < len(new) else "")[:200]))
    return out


def write_case(name: str, spec: dict, base: Path = BASE, runs: Path = RUNS, tables: dict | None = None, tmax: float | None = None) -> dict:
    """Write ``runs/<name>`` from ``base/<structure>``: the nominal edits, then the case's switch or check; return the manifest record (sha256 of every file, lines changed against the base deck)."""
    tables = TABLES if tables is None else tables
    d = runs / name
    d.mkdir(parents=True, exist_ok=True)
    link = runs / "common"
    if not link.exists():
        link.symlink_to((base / "common").resolve())
    src = base / spec["structure"]
    orig = {f: (src / n).read_text() for f, n in FILES.items() if f != "inflow"}
    orig["inflow"] = (base / "common" / INFLOW_SRC).read_text()
    blade_base = (src / BLADE).read_text()
    txt = dict(orig)
    edits = [
        ("fst", "TMax", num(tmax if tmax is not None else spec.get("tmax", TMAX))),
        ("fst", "DT", num(DT)),
        ("fst", "ModCoupling", "1"),
        ("fst", "Gravity", num(GRAVITY)),
        ("fst", "OutFmt", '"ES16.8E3"'),
        ("fst", "ChkptTime", "20.0"),
        ("fst", "InflowFile", f'"{FILES["inflow"]}"'),
        ("ed", "RotSpeed", num(RPM)),
        ("inflow", "HWindSpeed", num(WIND)),
        ("inflow", "PLexp", "0.0"),
    ]
    blade = blade_base
    if spec["kind"] == "check":
        c = CHECKS[spec["check"]]
        edits += [("fst", "CompAero", "0"), ("fst", "CompInflow", "0"), ("ed", "RotSpeed", "0.0"), ("ed", "Azimuth", num(c["azimuth"])), ("ed", "ShftTilt", num(c["tilt"]))]
        edits += [("ed", f"PreCone({i})", num(c["cone"])) for i in (1, 2, 3)]
    sw = SWITCHES[spec["switch"]] if spec.get("switch") else {}
    edits += list(sw.get("keys", []))
    for f, k, v in edits:
        txt[f] = D.set_key(txt[f], k, v)
    txt["ad"] = set_bldnd_outlist(txt["ad"], ["Theta", "Alpha"])
    if "mu" in sw:
        blade = scale_mu(blade, sw["mu"])
    if "table" in sw:
        blade = Path(tables[sw["table"]]).read_text()
    for f, n in FILES.items():
        (d / n).write_text(txt[f])
    (d / BLADE).write_text(blade)
    rec = {
        "case": name,
        "structure": spec["structure"],
        "switch": spec.get("switch"),
        "kind": spec["kind"],
        "tmax": tmax if tmax is not None else spec.get("tmax", TMAX),
        "sha256": {n: sha256_file(d / n) for n in [*FILES.values(), BLADE]},
        "diff_vs_base": {n: diff_lines(orig[f], txt[f]) for f, n in FILES.items()},
        "blade_vs_base": "identical" if blade == blade_base else "different (sha256 above)",
    }
    return rec


def cmd_decks_for(base: Path = BASE, runs: Path = RUNS, tables: dict | None = None, out: Path = OUT, only: list[str] | None = None) -> dict:
    table = case_table()
    names = only or list(table)
    man = {n: write_case(n, table[n], base=base, runs=runs, tables=tables) for n in names}
    out.mkdir(parents=True, exist_ok=True)
    path = out / "decks_manifest.json"
    old = json.loads(path.read_text()) if only and path.exists() else {}
    path.write_text(json.dumps(old | man, indent=1, sort_keys=True))
    return man


def cmd_decks(a) -> int:
    man = cmd_decks_for(only=a.only)
    print(f"{len(man)} decks under {RUNS}; manifest {OUT / 'decks_manifest.json'}")
    return 0


def cmd_smoke(a) -> int:
    """2 s of each distinct deck type on the login node; prints the return code and 'terminated normally' only (the outputs are not read)."""
    kinds = a.only or ["nom_flex", "nom_rigid", "ua0_flex", "skew0_flex", "hub3_flex", "dt020_flex", "towerflex_flex", "toweraero_flex", "mu10_flex", "bdord12_flex", "bdref4_flex", "table0r_flex", "pitchm1_flex", *CHECKS]
    rc_all = 0
    for n in kinds:
        d = RUNS / n
        (d / "smoke.fst").write_text(D.set_key((d / "run.fst").read_text(), "TMax", "2.0"))
        p = subprocess.run(["nice", str(a.openfast), "smoke.fst"], cwd=d, capture_output=True, text=True)
        ok = "terminated normally" in (p.stdout + p.stderr)
        print(f"smoke {n:16s} rc {p.returncode} terminated_normally {ok}")
        rc_all |= int(p.returncode != 0 or not ok)
    return rc_all


# ---------------------------------------------------------------------------------------------------------------
# reading: windows of whole rotations, units, rotation vector
# ---------------------------------------------------------------------------------------------------------------
def window_mean(t: np.ndarray, y: np.ndarray, t0: float, t1: float) -> float:
    """Time average of the piecewise-linear signal over [t0, t1] (end points interpolated)."""
    if t0 < t[0] - 1e-9 or t1 > t[-1] + 1e-9 or t1 <= t0:
        raise ValueError(f"window [{t0}, {t1}] outside the record [{t[0]}, {t[-1]}]")
    k = (t > t0) & (t < t1)
    tt = np.concatenate([[t0], t[k], [t1]])
    yy = np.concatenate([[np.interp(t0, t, y)], y[k], [np.interp(t1, t, y)]])
    return float(np.sum(0.5 * (yy[1:] + yy[:-1]) * np.diff(tt)) / (t1 - t0))


def rotation_windows(t_end: float, rpm: float = RPM, n: int = N_ROT) -> dict[str, tuple[float, float]]:
    """The last ``n`` whole rotations ending at ``t_end`` and the ``n`` before them."""
    tr = 60.0 / rpm
    if t_end < 2 * n * tr - 1e-9:
        raise ValueError(f"{2 * n} rotations need {2 * n * tr:.3f} s, the run has {t_end}")
    return {"last": (t_end - n * tr, t_end), "prev": (t_end - 2 * n * tr, t_end - n * tr)}


def rotation_z_deg(cx: float, cy: float, cz: float) -> float:
    """z component (deg) of the rotation vector of the Wiener-Milenkovic parameters c = 4 tan(phi / 4) n (BeamDyn ``TipRD*r``, root frame)."""
    nrm = math.sqrt(cx * cx + cy * cy + cz * cz)
    if nrm == 0.0:
        return 0.0
    return math.degrees(4.0 * math.atan(nrm / 4.0) * cz / nrm)


def si_scale(unit: str, kind: str) -> float:
    table = {"force": {"(N)": 1.0, "(kN)": 1e3, "(MN)": 1e6}, "power": {"(W)": 1.0, "(kW)": 1e3, "(MW)": 1e6}, "length": {"(m)": 1.0}}[kind]
    if unit not in table:
        raise ValueError(f"unit {unit!r} is not a {kind} unit this tool converts")
    return table[unit]


def out_columns(path: Path) -> list[str]:
    with open(path) as fh:
        for _ in range(6):
            fh.readline()
        return fh.readline().split()


def read_out(path: Path, names: list[str]) -> tuple[np.ndarray, dict[str, np.ndarray], dict[str, str]]:
    """Time, the named channels and their unit strings of an OpenFAST text output (6 header lines, names, units, data)."""
    with open(path) as fh:
        for _ in range(6):
            fh.readline()
        cols, units = fh.readline().split(), fh.readline().split()
    missing = [n for n in names if n not in cols]
    if missing:
        raise KeyError(f"channels not in {path}: {missing}")
    idx = [cols.index(n) for n in names]
    data = np.loadtxt(path, skiprows=8, usecols=[0, *idx], ndmin=2)
    return data[:, 0], {n: data[:, i + 1] for i, n in enumerate(names)}, {n: units[cols.index(n)] for n in names}


BASE_CH = ["B1TipTDxr", "B1TipTDyr", "B1TipRDxr", "B1TipRDyr", "B1TipRDzr", "RtAeroFxh", "RtAeroPwr", "RtAeroCt", "RtAeroCp", "RtArea", "RtVAvgxh"]


def _quantities(ch: dict[str, np.ndarray], units: dict[str, str], extra: bool) -> dict[str, np.ndarray]:
    for n in ("B1TipTDxr", "B1TipTDyr"):
        si_scale(units[n], "length")
    fs, ps = si_scale(units["RtAeroFxh"], "force"), si_scale(units["RtAeroPwr"], "power")
    if units["B1TipRDzr"] == "(-)":  # Wiener-Milenkovic parameters
        tors = np.array([rotation_z_deg(x, y, z) for x, y, z in zip(ch["B1TipRDxr"], ch["B1TipRDyr"], ch["B1TipRDzr"], strict=True)])
    elif units["B1TipRDzr"] == "(deg)":
        tors = ch["B1TipRDzr"]
    else:
        raise ValueError(f"unit {units['B1TipRDzr']!r} of B1TipRDzr is not understood")
    q = {"flap": ch["B1TipTDxr"], "edge": ch["B1TipTDyr"], "torsion": tors, "thrust_N": ch["RtAeroFxh"] * fs, "power_W": ch["RtAeroPwr"] * ps, "ct": ch["RtAeroCt"], "cp": ch["RtAeroCp"], "area": ch["RtArea"], "vx": ch["RtVAvgxh"]}
    if extra:
        q["theta50"] = ch["AB1N050Theta"]
    return q


def read_case(path: Path) -> dict:
    """Window means of a finished run: the last and the previous four whole rotations, the eight single-rotation means of the tip quantities, the unit strings."""
    extra = "AB1N050Theta" in out_columns(path)
    names = [*BASE_CH, *(["AB1N050Theta"] if extra else [])]
    t, ch, units = read_out(path, names)
    q = _quantities(ch, units, extra)
    t_end = float(t[-1])
    w = rotation_windows(t_end)
    rec: dict = {"t_end": t_end, "units": units, "last": {}, "prev": {}, "rotations": {}}
    for tag in ("last", "prev"):
        rec[tag] = {k: window_mean(t, v, *w[tag]) for k, v in q.items()}
    for k in ("flap", "edge", "torsion", "thrust_N", "power_W"):
        rec["rotations"][k] = [window_mean(t, q[k], t_end - (2 * N_ROT - j) * T_REV, t_end - (2 * N_ROT - j - 1) * T_REV) for j in range(2 * N_ROT)]
    return rec


def read_window(path: Path, names: list[str], t0: float, t1: float) -> dict[str, float]:
    t, ch, _ = read_out(path, names)
    return {n: window_mean(t, ch[n], t0, t1) for n in names}


# ---------------------------------------------------------------------------------------------------------------
# rows, normalisations, rules
# ---------------------------------------------------------------------------------------------------------------
def paper_delta(kind: str) -> float:
    """The paper's flexible-over-rigid change, % of rigid (kind ``ct`` or ``cp``), from its own table [P, arith]."""
    return 100.0 * (PAPER[f"{kind}_flex"] / PAPER[f"{kind}_rigid"] - 1.0)


def paper_value(row: str) -> float:
    return PAPER[row] if row in PAPER else paper_delta(row[2:])


def deltas(flex: dict, rigid: dict) -> dict[str, float]:
    """Flexible minus rigid, % of rigid, on the DIMENSIONAL shaft thrust and power of two runs with the same density (independent of area and normalisation)."""
    return {"d_ct": 100.0 * (flex["thrust_N"] / rigid["thrust_N"] - 1.0), "d_cp": 100.0 * (flex["power_W"] / rigid["power_W"] - 1.0)}


def normalisations(rec: dict, rho: float, u: float, tip_rad: float, tilt_deg: float, rigid_area: float) -> dict[str, tuple[float, float]]:
    """(CT, CP) of one window of a run under each candidate normalisation (pre-set section 4); ``rec`` holds the window means ``thrust_N power_W ct cp``."""
    f, p = rec["thrust_N"], rec["power_W"]

    def c(rho_n: float, area: float, v: float) -> tuple[float, float]:
        return f / (0.5 * rho_n * area * v**2), p / (0.5 * rho_n * area * v**3)

    v_shaft = u * math.cos(math.radians(tilt_deg))
    return {
        "N1_openfast": (rec["ct"], rec["cp"]),
        "N2_R120_U": c(rho, math.pi * R_PAPER**2, u),
        "N3_Rtip_U": c(rho, math.pi * tip_rad**2, u),
        "N4_rigidarea_U": c(rho, rigid_area, u),
        "N5_rigidarea_Ucos": c(rho, rigid_area, v_shaft),
        "N6_R120_U_rho1225": c(RHO_NOMINAL, math.pi * R_PAPER**2, u),
    }


def tolerance(row: str) -> float:
    return DELTA_BAND_PP if row.startswith("d_") else FRACTION * abs(PAPER[row])


def verdict(row: str, ours: float) -> str:
    """The draft's reproduction rule: within 5 % of the paper value (delta rows: 0.2 pp) is REPRODUCED, otherwise NOT REPRODUCED."""
    return "REPRODUCED" if abs(ours - paper_value(row)) <= tolerance(row) + SLACK else "NOT REPRODUCED"


def floor(row: str, nominal: float, bracket: list[float]) -> float:
    """``max(|nominal - paper|, max_k - min_k)`` over the bracket cases k (draft section 2A)."""
    spread = (max(bracket) - min(bracket)) if bracket else 0.0
    return max(abs(nominal - paper_value(row)), spread)


def gate_tolerance(row: str) -> float:
    return GATE_FRACTION * tolerance(row)


def settled_gate(row: str, last: float, prev: float) -> dict:
    """Four-rotation mean against the previous four: the drift must not exceed one fifth of the reproduction band."""
    drift = abs(last - prev)
    return {"ok": drift <= gate_tolerance(row) + SLACK, "drift": drift, "tolerance": gate_tolerance(row)}


def bracket_effects(nominal: dict[str, float], cases: dict[str, dict[str, float]]) -> dict[str, dict[str, float]]:
    return {n: {r: v[r] - nominal[r] for r in v if r in nominal} for n, v in cases.items()}


def largest_move(effects: dict[str, dict[str, float]], row: str) -> tuple[str, float]:
    """The switch with the largest |effect| on ``row`` and that effect in units of the row's reproduction band."""
    name = max(effects, key=lambda n: abs(effects[n].get(row, 0.0)))
    return name, effects[name].get(row, 0.0) / tolerance(row)


def dt_extrapolate(fine: float, coarse: float) -> float:
    """Loose-coupling lag is linear in the step: the value at DT -> 0 from DT and 2 DT (a diagnostic, never substituted for the nominal)."""
    return 2.0 * fine - coarse


# ---------------------------------------------------------------------------------------------------------------
# frame proof: closed-form blade under a gravity acceleration, the checks' pass rule
# ---------------------------------------------------------------------------------------------------------------
def check_acceleration(name: str) -> tuple[float, float, float]:
    """Gravity as an acceleration (a_x, a_y, a_z) in the blade root frame (x_r flap, downwind at pitch 0; y_r towards the trailing edge; z_r along the blade) of a parked check.

    Frame facts used: tilt -6 is nose-up (OverHang x sin(ShftTilt) > 0 raises the hub, ``ElastoDyn_IO.f90:4445``), cone -4 has the tips upwind, the rotor turns clockwise seen from upwind.
    """
    g = GRAVITY
    c = CHECKS[name]
    if name in ("chk_edge90", "chk_edge270"):
        return (0.0, -g if c["azimuth"] == 90.0 else g, 0.0)
    if name == "chk_tilt":
        b = math.radians(-c["tilt"])
        return (g * math.sin(b), 0.0, -g * math.cos(b))
    b = math.radians(-c["cone"])
    return (-g * math.sin(b), 0.0, -g * math.cos(b))


def eb_tip_deflection(p: dict, acc: tuple[float, float, float]) -> tuple[tuple[float, float], tuple[float, float]]:
    """Euler-Bernoulli clamped blade under the body acceleration ``acc`` (root frame): tip deflection ((ux+, ux-), (uy+, uy-)) for the two signs of the section-twist convention.

    Moment about a section z of the load q = mu a: M_x(z) = int_z^L mu [a_x (s - z) - a_z (x(s) - x(z))] ds drives the x deflection (the axial part acts at the pre-bent offset), M_y likewise;
    curvature u'' = C M with C = R(+-theta) diag(1/EI_x, 1/EI_y) R(+-theta)^T; tip u(L) = int_0^L (L - z) u'' dz.
    """
    z, mu = p["z"], p["mu"]
    ax, ay, az = acc

    def tail(f: np.ndarray) -> np.ndarray:  # int_z^L f ds
        seg = 0.5 * (f[1:] + f[:-1]) * np.diff(z)
        out = np.zeros_like(z)
        out[:-1] = np.cumsum(seg[::-1])[::-1]
        return out

    j0 = tail(mu * az)
    mx = tail(mu * ax * z) - z * tail(mu * ax) - (tail(mu * az * p["x"]) - p["x"] * j0)
    my = tail(mu * ay * z) - z * tail(mu * ay) - (tail(mu * az * p["y"]) - p["y"] * j0)
    ux, uy = [], []
    for sgn in (1.0, -1.0):
        th = np.radians(sgn * p["twist_deg"])
        c, s = np.cos(th), np.sin(th)
        a, b = 1.0 / p["ei_x"], 1.0 / p["ei_y"]
        kx = (c * c * a + s * s * b) * mx + c * s * (a - b) * my
        ky = c * s * (a - b) * mx + (s * s * a + c * c * b) * my
        w = z[-1] - z
        ux.append(float(np.sum(0.5 * ((w * kx)[1:] + (w * kx)[:-1]) * np.diff(z))))
        uy.append(float(np.sum(0.5 * ((w * ky)[1:] + (w * ky)[:-1]) * np.diff(z))))
    return (ux[0], ux[1]), (uy[0], uy[1])


def parse_blade_stations(text: str) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(eta, K[n, 6, 6], M[n, 6, 6]) of a BeamDyn blade file."""
    lines = text.splitlines()
    i = next(k for k, ln in enumerate(lines) if "DISTRIBUTED PROPERTIES" in ln)
    eta, ks, ms = [], [], []
    k = i + 1
    while k < len(lines):
        if re.fullmatch(r"\s*[-+0-9.eE]+\s*", lines[k]) and k + 14 < len(lines) + 1:
            rows = [lines[k + 1 + r].split() for r in range(6)]
            mrows = [lines[k + 8 + r].split() for r in range(6)]
            if all(len(r) == 6 for r in rows) and all(len(r) == 6 for r in mrows):
                eta.append(float(lines[k]))
                ks.append(np.array(rows, dtype=float))
                ms.append(np.array(mrows, dtype=float))
                k += 14
                continue
        k += 1
    return np.array(eta), np.array(ks), np.array(ms)


def parse_keypoints(bd_text: str) -> np.ndarray:
    """(kp_xr, kp_yr, kp_zr, initial_twist) rows of the BeamDyn main file."""
    rows = []
    for ln in bd_text.splitlines():
        v = ln.split()
        if len(v) == 4:
            try:
                rows.append([float(x) for x in v])
            except ValueError:
                continue
    return np.array(rows)


def blade_profile(bd_text: str, blade_text: str, n: int = 2001) -> dict:
    """Profile arrays on a uniform grid along the blade from the BeamDyn files: mu = M[0,0]; EI for x deflection = K[4,4], for y deflection = K[3,3]; twist and pre-bend from the key points."""
    kp = parse_keypoints(bd_text)
    eta, K, M = parse_blade_stations(blade_text)
    length = float(kp[-1, 2])
    z = np.linspace(0.0, length, n)
    e = z / length
    return {
        "z": z,
        "mu": np.interp(e, eta, M[:, 0, 0]),
        "ei_x": np.interp(e, eta, K[:, 4, 4]),
        "ei_y": np.interp(e, eta, K[:, 3, 3]),
        "twist_deg": np.interp(z, kp[:, 2], kp[:, 3]),
        "x": np.interp(z, kp[:, 2], kp[:, 0]),
        "y": np.interp(z, kp[:, 2], kp[:, 1]),
    }


def frame_check(name: str, measured: tuple[float, float], estimates: tuple[tuple[float, float], tuple[float, float]]) -> dict:
    """Pass rule of a parked check: the dominant component has the predicted sign and is within the check's tolerance of the closed-form value (mean of the two twist conventions), the other component stays below half of it."""
    dom = 1 if name.startswith("chk_edge") else 0
    est = 0.5 * (estimates[0][dom] + estimates[1][dom])
    m_dom, m_minor = measured[dom], measured[1 - dom]
    out = {"check": name, "measured": list(measured), "estimate_dominant": est, "ok": False, "why": ""}
    if m_dom == 0.0 or math.copysign(1.0, m_dom) != math.copysign(1.0, est):
        out["why"] = f"sign of the dominant component: measured {m_dom:+.4g}, expected {est:+.4g}"
    elif abs(m_dom / est - 1.0) > FRAME_TOL[name] + SLACK:
        out["why"] = f"magnitude: measured/expected = {m_dom / est:.3f}, tolerance {FRAME_TOL[name]}"
    elif abs(m_minor) > MINOR_FRACTION * abs(m_dom):
        out["why"] = f"the minor component {m_minor:+.4g} exceeds {MINOR_FRACTION} of the dominant one"
    else:
        out["ok"] = True
    return out


def twist_check(rdz_deg: float, theta_deg: float, bl_twist_deg: float) -> dict:
    """BeamDyn tip rotation about z_r against minus the AeroDyn elastic twist (node 50 Theta - BlTwist: AeroDyn's twist is positive towards feather, a nose-down rotation about z_r is negative)."""
    elastic = theta_deg - bl_twist_deg
    diff = abs(rdz_deg + elastic)
    ok = math.copysign(1.0, rdz_deg) == math.copysign(1.0, -elastic) and diff <= TWIST_REL * abs(rdz_deg) + TWIST_ABS_DEG + SLACK
    return {"ok": ok, "bd_tip_rdz_deg": rdz_deg, "minus_ad_elastic_twist_deg": -elastic, "difference_deg": diff}


def rigid_residual_gate(flap_m: float) -> dict:
    return {"ok": abs(flap_m) <= RIGID_RESIDUAL_M + SLACK, "flap_m": flap_m, "limit_m": RIGID_RESIDUAL_M}


def flap_thrust_check(flap: float, thrust_N: float) -> dict:
    """x_r points downwind: the mean tip flap and the mean shaft thrust of the flexible nominal run are both positive."""
    return {"ok": flap > 0.0 and thrust_N > 0.0, "flap": flap, "thrust_N": thrust_N}


def ad_blade_twist(path: Path | None = None, node: int = 50) -> float:
    """BlTwist (deg) of AeroDyn blade node ``node`` (1-based) from the AeroDyn blade file (6 header lines, BlTwist in column 5)."""
    return float(np.loadtxt(path or AD_BLADE, skiprows=6, max_rows=50, usecols=4)[node - 1])


def predict(base: Path = BASE) -> dict:
    """Closed-form expectation of each parked check from the input files only: ((ux+, ux-), (uy+, uy-)) in metres."""
    prof = blade_profile((base / "flex" / "BeamDyn.dat").read_text(), (base / "flex" / BLADE).read_text())
    return {n: eb_tip_deflection(prof, check_acceleration(n)) for n in CHECKS}


def cmd_predict(a) -> int:
    pred = predict()
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "frame_predictions.json").write_text(json.dumps(pred, indent=1))
    for n, ((xp, xm), (yp, ym)) in pred.items():
        print(f"{n:11s} u_x {xp:+.4f} / {xm:+.4f} m   u_y {yp:+.4f} / {ym:+.4f} m   ({CHECKS[n]['what']})")
    return 0


# ---------------------------------------------------------------------------------------------------------------
# means and report (login node, after the runs)
# ---------------------------------------------------------------------------------------------------------------
def terminated_normally(log: Path) -> bool:
    return log.exists() and "OpenFAST terminated normally" in log.read_text(errors="replace")


def cmd_means(a) -> int:
    out: dict = {}
    for name, spec in case_table().items():
        run_out = RUNS / name / "run.out"
        if not run_out.exists():
            continue
        if spec["kind"] == "check":
            t_end = float(CHK_TMAX)
            vals = read_window(run_out, ["B1TipTDxr", "B1TipTDyr"], 0.5 * t_end, t_end)
            out[name] = {"kind": "check", "window": [0.5 * t_end, t_end], "ux": vals["B1TipTDxr"], "uy": vals["B1TipTDyr"]}
        else:
            out[name] = {"kind": "run", **read_case(run_out)}
        out[name]["terminated_normally"] = terminated_normally(RUNS / name / "run.log")
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "means.json").write_text(json.dumps(out, indent=1))
    print(f"{len(out)} runs read -> {OUT / 'means.json'}")
    return 0


def _rho_of(switch: str | None) -> float:
    return 1.2 if switch == "rho1200" else RHO_NOMINAL


def _tip_rad_of(switch: str | None) -> float:
    return 120.0 if switch == "hub3" else 120.97


def row_values(flex: dict, rigid: dict, window: str = "last") -> dict[str, float]:
    f, r = flex[window], rigid[window]
    return {"flap": f["flap"], "edge": f["edge"], "torsion": f["torsion"], **deltas(f, r)}


def build_report(means: dict, tmax_expected: float = TMAX) -> dict:
    """Everything the pre-set asks for from the window means: base-case table, gates, bracket table, verdicts, normalisation table, frame proof."""
    table = case_table()
    rep: dict = {"gates": {}, "base": {}, "bracket": {}, "verdict": {}, "norm": {}, "frame": {}}

    def pair(sw: str | None):
        paired = sw is None or SWITCHES[sw]["paired"]
        fl = means.get(f"{sw or 'nom'}_flex")
        rg = means.get(f"{sw or 'nom'}_rigid" if paired else "nom_rigid")
        return fl, rg

    nom_f, nom_r = pair(None)
    if nom_f is None or nom_r is None:
        raise ValueError("the nominal pair is missing")
    for n, m in means.items():
        if m["kind"] == "run":
            rep["gates"][n] = {"G1_complete": bool(m["terminated_normally"]) and m["t_end"] >= tmax_expected - 1e-6}
    vals_nom = row_values(nom_f, nom_r)
    nr = nom_r["last"]
    rep["base"] = {
        **vals_nom,
        "ct_rigid": nr["ct"], "cp_rigid": nr["cp"], "ct_flex": nom_f["last"]["ct"], "cp_flex": nom_f["last"]["cp"],
        "thrust_rigid_N": nr["thrust_N"], "power_rigid_W": nr["power_W"], "thrust_flex_N": nom_f["last"]["thrust_N"], "power_flex_W": nom_f["last"]["power_W"],
    }
    # settled gate (G2): last four against previous four rotations, every verdict row and the flexible CT / CP
    g2: dict = {}
    for row in ("flap", "edge", "torsion"):
        g2[row] = settled_gate(row, nom_f["last"][row], nom_f["prev"][row])
    g2["ct_rigid"] = settled_gate("ct_rigid", nr["ct"], nom_r["prev"]["ct"])
    g2["cp_rigid"] = settled_gate("cp_rigid", nr["cp"], nom_r["prev"]["cp"])
    g2["ct_flex"] = settled_gate("ct_flex", nom_f["last"]["ct"], nom_f["prev"]["ct"])
    g2["cp_flex"] = settled_gate("cp_flex", nom_f["last"]["cp"], nom_f["prev"]["cp"])
    pv = row_values(nom_f, nom_r, "prev")
    g2["d_ct"] = settled_gate("d_ct", vals_nom["d_ct"], pv["d_ct"])
    g2["d_cp"] = settled_gate("d_cp", vals_nom["d_cp"], pv["d_cp"])
    rep["gates"]["G2_settled_nominal"] = g2
    rep["gates"]["G3_rigid_residual"] = rigid_residual_gate(nr["flap"])
    # frame proof
    frame = {}
    pred = predict_cached()
    for n in CHECKS:
        if n in means:
            (ux_p, ux_m), (uy_p, uy_m) = pred[n]  # predict(): ((ux+, ux-), (uy+, uy-)); frame_check: ((ux+, uy+), (ux-, uy-))
            frame[n] = frame_check(n, (means[n]["ux"], means[n]["uy"]), ((ux_p, uy_p), (ux_m, uy_m)))
    frame["flap_thrust"] = flap_thrust_check(nom_f["last"]["flap"], nom_f["last"]["thrust_N"])
    if "theta50" in nom_f["last"]:
        frame["twist"] = twist_check(nom_f["last"]["torsion"], nom_f["last"]["theta50"], ad_blade_twist())
    rep["frame"] = frame
    rep["gates"]["G4_frame_proven"] = bool(frame) and all(v["ok"] for v in frame.values()) and set(CHECKS) <= set(frame) and "twist" in frame
    # bracket
    cases: dict[str, dict] = {}
    for sw in SWITCHES:
        fl, rg = pair(sw)
        if fl is None or rg is None:
            continue
        cases[sw] = row_values(fl, rg)
        pv_sw = row_values(fl, rg, "prev")
        g_sw = {r: settled_gate(r, cases[sw][r], pv_sw[r]) for r in ("flap", "edge", "torsion", "d_ct", "d_cp")}
        if SWITCHES[sw]["paired"]:
            g_sw["ct_rigid"] = settled_gate("ct_rigid", rg["last"]["ct"], rg["prev"]["ct"])
            g_sw["cp_rigid"] = settled_gate("cp_rigid", rg["last"]["cp"], rg["prev"]["cp"])
        rep["gates"][f"G2_settled_{sw}"] = g_sw
    for sw, v in list(cases.items()):  # rigid CT / CP (OpenFAST channels) only where the switch has its own rigid twin; a structural-only switch measures nothing on the rigid rotor
        if SWITCHES[sw]["paired"]:
            fl, rg = pair(sw)
            v["ct_rigid"], v["cp_rigid"] = rg["last"]["ct"], rg["last"]["cp"]
    nominal_rows = {**vals_nom, "ct_rigid": nr["ct"], "cp_rigid": nr["cp"]}
    rep["bracket"] = {"effects": bracket_effects(nominal_rows, cases), "values": cases}
    # verdicts (the draft's rule) with the floor; a row whose gate or the frame proof fails is WITHHELD, never silently passed
    for row in ROWS:
        ours = nominal_rows[row]
        excluded = [sw for sw, c in cases.items() if row in c and not rep["gates"][f"G2_settled_{sw}"].get(row, {"ok": True})["ok"]]  # an unsettled bracket case is reported, not used
        k = [c[row] for sw, c in cases.items() if row in c and sw not in excluded]
        gate_ok = rep["gates"]["G2_settled_nominal"][row]["ok"] if row in g2 else True
        frame_row = row in ("flap", "edge", "torsion")
        rep["verdict"][row] = {
            "ours": ours, "paper": paper_value(row), "gap": ours - paper_value(row), "band": tolerance(row), "floor": floor(row, ours, k),
            "range_incl_nominal": (max([*k, ours]) - min([*k, ours])),
            "bracket_excluded_unsettled": excluded,
            "rule": verdict(row, ours),
            "withheld_by": [g for g, bad in (("G2", not gate_ok), ("G4", frame_row and not rep["gates"]["G4_frame_proven"]), ("G1", not rep["gates"]["nom_flex"]["G1_complete"] or not rep["gates"]["nom_rigid"]["G1_complete"])) if bad],
        }
        rep["verdict"][row]["final"] = rep["verdict"][row]["rule"] if not rep["verdict"][row]["withheld_by"] else "WITHHELD"
        eff_row = {sw: e for sw, e in rep["bracket"]["effects"].items() if sw not in excluded and row in e}
        if eff_row:
            rep["verdict"][row]["largest_move"] = largest_move(eff_row, row)
    # normalisation candidates, nominal pair and the density / hub cases
    for sw in (None, "rho1200", "hub3"):
        fl, rg = pair(sw)
        if fl is None or rg is None:
            continue
        key = sw or "nom"
        rep["norm"][key] = {
            "rigid": normalisations(rg["last"], _rho_of(sw), WIND, _tip_rad_of(sw), -6.0, rg["last"]["area"]),
            "flex": normalisations(fl["last"], _rho_of(sw), WIND, _tip_rad_of(sw), -6.0, rg["last"]["area"]),
        }
    cand = rep["norm"]["nom"]
    within = {}
    for name in cand["rigid"]:
        ok = [abs(cand[s][name][i] - PAPER[f"{k}_{s}"]) <= FRACTION * PAPER[f"{k}_{s}"] + SLACK for s in ("rigid", "flex") for i, k in enumerate(("ct", "cp"))]
        within[name] = {"all_four_within_5pct": all(ok), "rigid_ct_cp_within_5pct": all(ok[:2])}
    rep["norm_within"] = within
    # post-freeze diagnostic (added after the nominal data were read; no verdict uses it): flexible over rigid CT / CP under each candidate normalisation
    rep["diagnostic_delta_by_normalisation"] = {
        k: {"d_ct": 100.0 * (cand["flex"][k][0] / cand["rigid"][k][0] - 1.0), "d_cp": 100.0 * (cand["flex"][k][1] / cand["rigid"][k][1] - 1.0)} for k in cand["rigid"]
    }
    pinned = [n for n, v in within.items() if v["all_four_within_5pct"]]
    rep["normalisation_pinned"] = pinned[0] if len(pinned) == 1 else None
    # DT diagnostic
    if "dt020" in cases:
        rep["dt_extrapolated"] = {r: dt_extrapolate(vals_nom[r], cases["dt020"][r]) for r in ("flap", "edge", "torsion", "d_ct", "d_cp")}
    rep["cases_read"] = sorted(n for n in means if n in table)
    return rep


def predict_cached() -> dict:
    """The frame predictions written before the freeze (``frame_predictions.json``), else computed from the input files."""
    p = OUT / "frame_predictions.json"
    return json.loads(p.read_text()) if p.exists() else {n: [list(v[0]), list(v[1])] for n, v in predict().items()}


def render_report(rep: dict) -> str:
    L = ["# T114 Step A report (machine-written by `tools/l5tw_t114_trigaux_stepa.py report`; numbers are window means, verdicts are the pre-set rule)", ""]
    L += ["## Rows: nominal against the paper BEM column [P, unverified]", "", "| row | ours | paper | gap | band | floor | bracket range (incl. nominal) | rule | final | withheld by |", "|---|---:|---:|---:|---:|---:|---:|---|---|---|"]
    for r, v in rep["verdict"].items():
        L.append(f"| {r} | {v['ours']:.4f} | {v['paper']:.4f} | {v['gap']:+.4f} | {v['band']:.4f} | {v['floor']:.4f} | {v['range_incl_nominal']:.4f} | {v['rule']} | {v['final']} | {','.join(v['withheld_by']) or '-'} |")
    L += ["", "## Gates", ""]
    for k, v in rep["gates"].items():
        L.append(f"* {k}: {json.dumps(v)}")
    L += ["", "## Frame proof", ""] + [f"* {k}: {json.dumps(v)}" for k, v in rep["frame"].items()]
    L += ["", "## Bracket: effect (switch minus nominal)", ""]
    rows = ("flap", "edge", "torsion", "ct_rigid", "cp_rigid", "d_ct", "d_cp")
    L += ["| switch | " + " | ".join(rows) + " |", "|---|" + "---:|" * len(rows)]
    for sw, e in rep["bracket"]["effects"].items():
        L.append(f"| {sw} | " + " | ".join(f"{e[r]:+.4f}" if r in e else "n/a" for r in rows) + " |")
    L += ["", "## Normalisation candidates (nominal), CT / CP", "", "| candidate | rigid CT | rigid CP | flex CT | flex CP | all four within 5 % |", "|---|---:|---:|---:|---:|---|"]
    n = rep["norm"]["nom"]
    for k in n["rigid"]:
        L.append(f"| {k} | {n['rigid'][k][0]:.4f} | {n['rigid'][k][1]:.4f} | {n['flex'][k][0]:.4f} | {n['flex'][k][1]:.4f} | {rep['norm_within'][k]['all_four_within_5pct']} |")
    L += ["", f"normalisation pinned: {rep['normalisation_pinned']}"]
    L += ["", "## Post-freeze diagnostic (added after the nominal data were read; NOT a pre-set rule, no verdict uses it): delta under each normalisation", "", "| candidate | delta CT | gap to paper | delta CP | gap to paper |", "|---|---:|---:|---:|---:|"]
    for k, v in rep["diagnostic_delta_by_normalisation"].items():
        L.append(f"| {k} | {v['d_ct']:+.4f} | {v['d_ct'] - paper_value('d_ct'):+.4f} | {v['d_cp']:+.4f} | {v['d_cp'] - paper_value('d_cp'):+.4f} |")
    L += ["", "## Values of every bracket case (flexible rows; rigid CT / CP only where the switch has its own rigid twin)", "", "| case | flap | edge | torsion | ct_rigid | cp_rigid | d_ct | d_cp |", "|---|---:|---:|---:|---:|---:|---:|---:|"]
    nom = {**{r: rep["base"][r] for r in ("flap", "edge", "torsion", "d_ct", "d_cp")}, "ct_rigid": rep["base"]["ct_rigid"], "cp_rigid": rep["base"]["cp_rigid"]}
    for name, v in {"nominal": nom, **rep["bracket"]["values"]}.items():
        L.append(f"| {name} | " + " | ".join(f"{v[r]:.4f}" if r in v else "n/a" for r in ("flap", "edge", "torsion", "ct_rigid", "cp_rigid", "d_ct", "d_cp")) + " |")
    return "\n".join(L) + "\n"


def cmd_report(a) -> int:
    means = json.loads((OUT / "means.json").read_text())
    rep = build_report(means, a.tmax)
    (OUT / "report.json").write_text(json.dumps(rep, indent=1))
    (OUT / "report.md").write_text(render_report(rep))
    print((OUT / "report.md").read_text())
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    d = sub.add_parser("decks")
    d.add_argument("--only", nargs="*")
    d.set_defaults(fn=cmd_decks)
    s = sub.add_parser("smoke")
    s.add_argument("--only", nargs="*")
    s.add_argument("--openfast", type=Path, default=Path(os.environ.get("OPENFAST", OPENFAST_DP)))
    s.set_defaults(fn=cmd_smoke)
    sub.add_parser("predict").set_defaults(fn=cmd_predict)
    sub.add_parser("means").set_defaults(fn=cmd_means)
    r = sub.add_parser("report")
    r.add_argument("--tmax", type=float, default=TMAX)
    r.set_defaults(fn=cmd_report)
    a = ap.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    sys.exit(main())
