"""Build the data behind the validation report, and fill the tables of its chapters.

    python docs/validation-report/extract_data.py            # data/*.csv from the evidence store, then the tables
    python docs/validation-report/extract_data.py --rerun    # first repeat the measurements the store does not hold
    python docs/validation-report/extract_data.py --check    # only verify: tables up to date, links and figures present

Every table of the report sits between two HTML comments, ``<!-- table: NAME -->`` and ``<!-- end table -->``. This script
writes what is between them from ``data/NAME.csv``, so a number in a table cannot differ from the data file.

Sources: the evidence store (``docs/validation/rows``), the cross-model study (``docs/validation_cross_model.md``), the
closing records of the blade and of the analytic cases, the stored readings of the coupled rotor (``logs/l5_twoway``), and
``--rerun``, which runs the public tests and keeps their numbers. ``--from-runs`` refreshes the curves of the coupled rotor
from the output of the runs themselves, which is too large for the repository (``COUPLED_RUNS`` names its folder), and
``--from-shear-runs`` those of the runs in wind shear (``dyn_shear``, beside that folder).
``--rerun`` needs the compiled extension, CCBlade and OpenFAST 5.0.0 (``OPENFAST_BIN``); it takes about five minutes.
"""

from __future__ import annotations

import argparse
import csv
import re
import subprocess
import sys
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = HERE / "data"
STORE = ROOT / "docs/validation/rows"
CROSS = ROOT / "docs/validation_cross_model.md"
BLADE = ROOT / "odd/tasks/l3-v2-closure.md"
LADDER = ROOT / "odd/tasks/fsi-analytic-ladder.md"
NUM = r"[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?"
SIGNED = r"[-+]\d+\.\d+"


# --- helpers ----------------------------------------------------------------------------------------------------------
def write(name: str, rows: list[dict]) -> None:
    if not rows:
        raise SystemExit(f"{name}: no rows")
    DATA.mkdir(exist_ok=True)
    with open(DATA / f"{name}.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def read(name: str) -> list[dict]:
    path = DATA / f"{name}.csv"
    if not path.exists():
        raise SystemExit(f"missing {path.relative_to(ROOT)} (run with --rerun if it is a repeated measurement)")
    with open(path) as f:
        return list(csv.DictReader(f))


def grab(text: str, pattern: str) -> tuple[float, ...]:
    """The numbers of the one place where ``pattern`` matches; the script stops if the source changed."""
    m = re.search(pattern, re.sub(r"\s+", " ", text))
    if not m:
        raise SystemExit(f"source text not found: {pattern[:90]}")
    return tuple(float(g) for g in m.groups())


def judge(error: float, tolerance: float) -> str:
    return "pass" if abs(error) <= tolerance else "FAIL"


def pct(value: float, reference: float) -> float:
    return 100.0 * (value / reference - 1.0)


def store_rows(group: str) -> list[dict]:
    (path,) = STORE.glob(f"{group}-*.yaml")
    return yaml.safe_load(path.read_text())["rows"]


def comparisons(group: str):
    """(test, comparison) of every asserted comparison of a store group."""
    for row in store_rows(group):
        for c in row["comparisons"]:
            if c["asserted"]:
                yield row["tests"][0], c


def clean(text: str) -> str:
    text = re.sub(r"\bS-\d( v2)? |\bV-0\d( v2)? ", "", text)
    text = re.sub(r"\(windIO v2 mesh\) ?|, V-01 point| re-implemented in this test", "", text)
    text = re.sub(r" \([^()]*\.dat[^()]*\)", "", text)
    text = text.replace("in this file's EXPECTED table", "").replace("the file's EXPECTED", "the closed-form")
    return re.sub(r"\s+", " ", text).strip(" ,:")


def flatten(test: str, c: dict, family: str) -> dict:
    """One store comparison as a flat record. Relative errors are in percent, absolute ones in their own unit."""
    m, t = c["measured"], c["tolerance"]
    text = m.get("text") or ""
    absolute = t["kind"] == "atol"
    record = dict(family=family, what="", value="", reference_value="", error="", error_unit="abs" if absolute else "%",
                  tolerance=t["value"] if absolute else float(f"{100 * t['value']:.6g}"), status="not measured",
                  reference=clean(c["reference"].get("label") or ""), test=test)
    if m["status"] != "measured" or m["margin_pct"] is None:
        return record
    pair = re.search(rf"({NUM}) vs ({NUM}) \(error", text) or re.search(
        rf"Kirchhoff: ({NUM}) \(expected: ({NUM})", text)
    if pair:
        record["value"], record["reference_value"] = pair.groups()
    record["what"] = clean(text.split(" vs ")[0]) if " vs " in text else ""
    if "Norm vs Kirchhoff" in text or not record["what"]:
        record["what"] = test.split("::")[-1].replace("test_", "", 1)
    if "production-path" in text.lower():
        record["what"], record["reference"] = "membrane energy, ply angle measured from the span", "laminate closed form"
    record["error"] = m["margin_pct"]
    record["status"] = judge(m["margin_pct"], record["tolerance"])
    return record


# --- chapters 1 and 2: families of tests --------------------------------------------------------------------------------
# (family, reference shown in the summary, [(group, substring of the test id)])
KO = "Ko et al. 2017"
ELEMENTS = [
    ("Square plate, clamped and supported", KO, [("3", "square_plate")]),
    ("Circular plate, clamped and supported", KO, [("3", "circular_plate")]),
    ("Pinched cylinder", f"{KO}; MacNeal and Harder 1985", [("3", "pinched_cylinder"), ("46", "pinched_cylinder")]),
    ("Scordelis-Lo roof", KO, [("3", "scordelis"), ("45", "")]),
    ("Scordelis-Lo roof, smoothed triangle", "Lee and Lee 2019", [("13", "")]),
    ("Twisted beam, thick and thin", f"{KO}; Simo et al. 1989", [("3", "twisted_beam"), ("46", "twisted_beam")]),
    ("Hook", KO, [("3", "hook")]),
    ("Hemisphere, with and without cut-out", KO, [("3", "hemisphere")]),
    ("Hyperbolic paraboloid", KO, [("3", "paraboloid")]),
    ("Cantilever strips, static", "beam theory", [
        ("14", "in_plane"), ("15", "linear_"), ("16", "linear_"), ("19", ""), ("22", "TestLinearStatic"),
        ("28", "TestIsotropicAnalytical")]),
    ("Cantilever strips, first frequency", "beam theory", [("22", "TestModal"), ("25", "TestModalMass")]),
    ("Laminated strips", "classical lamination theory; CalculiX", [
        ("14", "composite"), ("28", "TestOrthotropic"), ("28", "TestSymmetric"), ("28", "TestAsymmetric"),
        ("28", "production"), ("28", "triangle_span"), ("28", "in_plane_span"), ("49", "")]),
    ("D-shaped tube, bending and torsion", "beam theory; Bredt-Batho", [("50", "tip_deflection"), ("50", "torsion")]),
    ("Large rotation, end moment (up to 270 deg)", "exact elastica", [("15", "equilibrium_path"), ("16", "equilibrium_path"),
                                                                   ("16", "half_circle")]),
    ("Large deflection, tip force", "exact elastica", [("22", "TestNonlinear"), ("33", ""), ("52", "")]),
    ("Large deflection, strip and twisted beam", "CalculiX, nonlinear", [("53", ""), ("54", "")]),
    ("Plate buckling", "Kirchhoff and first-order shear closed forms", [("56", "")]),
    ("Stress of a rotating strip", "equilibrium", [("12", ""), ("57", "prestress_matches")]),
    ("Mass matrix", "exact integrals", [("25", "TestElementMass"), ("25", "TestLumped"), ("25", "TestConsistent"),
                                        ("25", "TestExact")]),
]
SOLVER = [
    ("Isotropic cantilever, four loads", "beam theory; CalculiX", [("17", "with_analytical"), ("17", "vs_ccx[b"),
                                                                 ("17", "vs_ccx[tr"), ("8", "")]),
    ("Isotropic cantilever, five modes", "CalculiX", [("17", "modal")]),
    ("Orthotropic cantilever", "beam theory; CalculiX", [("4", "orthotropic_")]),
    ("Laminate [0/90/45/-45]s, static", "lamination theory; CalculiX", [("24", "test_composite_")]),
    ("Five laminates, axial load", "lamination theory; CalculiX", [("18", "axial")]),
    ("Five laminates, bending", "lamination theory; CalculiX", [("18", "transverse")]),
    ("Membrane-bending coupling", "lamination theory; CalculiX", [("18", "asymmetric_b"), ("18", "no_b_coupling")]),
    ("Five laminates, five modes each", "CalculiX", [("18", "modal")]),
    ("Bend-twist coupling of an unbalanced strip", "free-edge lamination theory; Ritz; CalculiX solid",
     [("26", ""), ("21", "")]),
    ("Outer-fibre and ply stress", "beam and lamination theory; CalculiX", [("7", ""), ("36", "")]),
    ("Torsion of closed tubes", "Bredt-Batho", [("6", "")]),
    ("Closed box: mass and stiffness", "thin-wall theory", [("58", "mass"), ("58", "inertia"), ("58", "clt")]),
    ("Closed box: parked modes", "Timoshenko beam; torsion wave", [("58", "parked")]),
    ("Closed box: stiffening by rotation", "rotating beam equation; Wright et al. 1982", [("58", "southwell")]),
    ("Closed composite tubes: EA, EI, GJ", "thin-wall theory of the laminate", [("73", "")]),
    ("D-shaped tube under its own weight", "beam theory; CalculiX", [("55", "aeroelast")]),
    ("Free vibration, time integration", "beam theory; exact recursion", [("43", "")]),
]


def families(name: str, table: list, extra: list[dict] = ()) -> None:
    records = []
    for family, _, parts in table:
        for group, key in parts:
            found = [flatten(t, c, family) for t, c in comparisons(group) if key in t.split("::", 1)[1]]
            if not found:
                raise SystemExit(f"{family}: no test in group {group} matches {key!r}")
            records += found
    # The store has no number for the full circle; the repeated measurement below supplies it.
    records = [r for r in records if r["status"] != "not measured"] + list(extra)
    write(f"{name}_all", records)
    summary = []
    for family, reference, _ in table:
        mine = [r for r in records if r["family"] == family and r["error_unit"] == "%"]
        worst = max(mine, key=lambda r: float(r["error"]))
        tight = max(mine, key=lambda r: float(r["error"]) / float(r["tolerance"]))
        summary.append(dict(
            benchmark=family, reference=reference, comparisons=len(mine), worst_error_pct=round(float(worst["error"]), 2),
            tolerance_pct=float(f"{float(worst['tolerance']):.3g}"),
            closest_to_limit_pct=round(100 * float(tight["error"]) / float(tight["tolerance"])),
            status="FAIL" if any(r["status"] == "FAIL" for r in mine) else "pass"))
    write(f"{name}_summary", summary)


def chapter_elements() -> None:
    from math import cos, pi, sin

    rows = []
    for r in read("large_rotation"):
        if r["path"] == "load path":
            lam = float(r["angle_deg"]) * pi / 180
            exact = abs(sin(lam) / lam - 1) if r["quantity"].startswith("axial") else (1 - cos(lam)) / lam
            share = float(r["error"]) * exact if r["error_unit"] == "%" else 100 * float(r["error"]) / 10.0  # the strip is 10 long
            rows.append(dict(element=r["element"], angle_deg=r["angle_deg"], quantity=r["quantity"], exact_over_length=round(exact, 4),
                             error_pct_of_exact=r["error"] if r["error_unit"] == "%" else "", error_pct_of_length=round(share, 4)))
    write("large_rotation_length", rows)
    extra = [dict(family="Large rotation, end moment (up to 270 deg)" if r["angle_deg"] != "360" else "Full circle",
                  what=f"{r['element']} {r['quantity']}, {r['angle_deg']} deg, {r['path']}", value="", reference_value="",
                  error=r["error"], error_unit=r["error_unit"], tolerance=r["tolerance"], status=r["status"],
                  reference="exact elastica", test=r["test"])
             for r in read("large_rotation") if r["angle_deg"] == "360"]
    families("elements", ELEMENTS, extra)
    published = []
    for t, c in comparisons("3"):
        r = flatten(t, c, "")
        name = t.split("::")[1]
        shape, args = re.match(r"test_3_\d_(.*?)(?:_tables?_.*?)?\[(.*)\]", name).groups()
        distorted = "distorted" if "True" in args else "regular"
        shape = shape.replace("_", " ")
        thin = re.search(r"\b(0\.0[0-9]+)\b", args)
        detail = f"t/L = {thin.group(1)}" if thin and "hook" not in shape else ""
        if "square" in shape:
            detail += ", " + ("clamped" if "clamped" in c["reference"]["label"] else "supported")
        if "circular" in shape:
            distorted, detail = "", detail + ", " + ("clamped" if "True" in args else "supported")
        if "twisted" in shape:
            distorted, detail = "", detail + (", in-plane" if "In-plane" in args else ", out-of-plane")
        if "full" in shape or "hook" in shape:
            distorted = ""
        published.append(dict(problem=shape, detail=", ".join(x for x in (detail, distorted) if x),
                              this_code=r["value"], published=r["reference_value"],
                              error_pct=round(pct(float(r["value"]), float(r["reference_value"])), 2),
                              tolerance_pct=r["tolerance"], status=r["status"]))
    write("elements_published", published)
    text = (ROOT / "docs/validation/contract.yaml").read_text()
    series = grab(text, r"nx = 8 / 16 / 32 / 64 / 128: ([\d.]+) / ([\d.]+) / ([\d.]+) / ([\d.]+) / ([\d.]+) %")
    write("elastica_mesh", [dict(span_elements=n, error_pct=e, tolerance_pct=5.0, status=judge(e, 5.0))
                            for n, e in zip((8, 16, 32, 64, 128), series)])


def chapter_solver() -> None:
    families("solver", SOLVER)
    rows = []
    for t, c in comparisons("18"):
        if "modal" in t or "coupling" in t:
            continue
        r = flatten(t, c, "")
        rows.append(dict(laminate=re.search(r"\[(.*)\]", t).group(1), load="axial" if "axial" in t else "bending",
                         reference="CalculiX" if "CalculiX" in r["reference"] else "lamination theory",
                         error_pct=r["error"], tolerance_pct=r["tolerance"], status=r["status"]))
    write("solver_laminates", rows)


# --- chapter 3: blade -------------------------------------------------------------------------------------------------
def md_section(text: str, start: str) -> str:
    begin = text.index(start)
    end = text.find("\n## ", begin + 5)
    return text[begin:end if end > 0 else None]


def md_row(section: str, name: str) -> list[str]:
    for line in section.splitlines():
        if line.startswith(f"| {name}"):
            return [c.strip().replace("*", "") for c in line.strip("| ").split("|")]
    raise SystemExit(f"table row not found: {name}")


def first(cell: str, n: int = 1):
    values = [float(v) for v in re.findall(SIGNED + r"|(?<![\d.])0\.00", cell)[:n]]
    if len(values) != n:
        raise SystemExit(f"expected {n} numbers in {cell!r}")
    return values[0] if n == 1 else values


BLADES = {"IEA-15": "## IEA-15-240-RWT", "IEA-22": "## IEA-22-280-RWT", "IEA-3.4": "## IEA-3.4-130-RWT"}
MODES = ("1F", "1E", "2F", "2E")
MODE_NAMES = dict(zip(MODES, ("1st flap", "1st edge", "2nd flap", "2nd edge")))
LOADS = {"LC1": "weight", "LC2": "tip force, flapwise", "LC3": "tip force, edgewise", "LC4": "distributed, flapwise"}


def chapter_blade() -> None:
    cross, closure = CROSS.read_text(), BLADE.read_text()

    names = {"edgewise": "edgewise bending stiffness", "flapwise": "flapwise bending stiffness", "mass": "mass per length",
             "gj": "torsional stiffness", "ea": "axial stiffness"}
    rows = []
    for t, c in comparisons("38"):
        (key,) = [k for k in names if f"test_{k}_" in t]
        e = c["measured"]["margin_pct"]
        rows.append(dict(quantity=names[key], error_pct=round(e, 2), tolerance_pct=5.0, status=judge(e, 5.0)))
    rows.sort(key=lambda r: -r["error_pct"])
    write("blade_sections", rows)

    old_tip = grab(cross, rf"shell (-2\.1254) / ({NUM}) / ({NUM}) / ({NUM}) m\)\.")
    printed = (ROOT / "logs/blade_current/residuals.txt").read_text()
    tip = [grab(printed, rf"S-2 v2 {lc}_\w+ u[xy] \[m\]: shell tip-ring mean \(arc-weighted\) ({NUM})")[0] for lc in LOADS]
    src = (ROOT / "tests/validation/blade/v2/test_v2_iea15mw_s2_static_prescribed.py").read_text()
    lc1, lc2, lc4 = grab(src, rf'"LC1_gravity": ({NUM}), "LC2_tip_flap": ({NUM}), "LC4_distributed": ({NUM})')
    (lc3,) = grab(src, rf"_BD_STATIC_LC3_UX = ({NUM})")
    rows = []
    for (lc, load), shell, ref in zip(LOADS.items(), tip, (lc1, lc2, lc3, lc4)):
        e = pct(shell, ref)
        rows.append(dict(load=load, station="tip", shell_m=round(shell, 3), beamdyn_m=round(ref, 3), error_pct=round(e, 2),
                         tolerance_pct=5.0, status=judge(e, 5.0), asserted="yes" if lc in ("LC1", "LC4") else "no"))
    for t, c in comparisons("39"):
        if "Interior" not in t:
            continue
        shell, ref = grab(c["measured"]["text"], rf"weighted\) ({NUM}) \(BeamDyn ({NUM})")
        lc = re.search(r"\[(LC\d)\]", t).group(1)
        e = pct(shell, ref)
        rows.append(dict(load=LOADS[lc], station="z = 114.8 m", shell_m=round(shell, 3), beamdyn_m=round(ref, 3),
                         error_pct=round(e, 2), tolerance_pct=5.0, status=judge(e, 5.0), asserted="yes"))
    write("blade_static", rows)

    rows = []
    for _, c in comparisons("40"):
        text = c["measured"]["text"]
        state, mode = re.search(r"v2 (parked|rated) (.*?) vs", text).groups()
        value, ref = grab(text, rf"Hz: ({NUM}) vs ({NUM})")
        e = pct(value, ref)
        rows.append(dict(state=state, mode=mode, shell_hz=round(value, 4), beamdyn_hz=round(ref, 4), error_pct=round(e, 2),
                         tolerance_pct=5.0, status=judge(e, 5.0), mesh="N20"))
    iea15 = md_section(cross, BLADES["IEA-15"])
    contract = (ROOT / "docs/validation/contract.yaml").read_text()
    for value, ref, e, label in [(*grab(m.group(0), rf"aero=({NUM}) ref=({NUM}) signed=({SIGNED})%"), m.group(1)) for m in
                                 re.finditer(r"beamdyn-p20\[\d\] (.*?): shell mode .*", printed)]:
        rows.append(dict(state="parked", mode=label, shell_hz=value, beamdyn_hz=ref, error_pct=e, tolerance_pct=5.0,
                         status=judge(e, 5.0), mesh="uniform 0.25 m"))
    rows[5:] = sorted(rows[5:], key=lambda r: r["beamdyn_hz"])
    write("blade_modes", rows)
    local = []
    data = [r for r in read("blade_span_stiffness") if 0.03 <= float(r["span_fraction"]) <= 0.95]
    for blade, quantity in dict.fromkeys((r["blade"], r["quantity"]) for r in data):
        mine = [r for r in data if (r["blade"], r["quantity"]) == (blade, quantity)]
        low, high = min(mine, key=lambda r: float(r["ratio"])), max(mine, key=lambda r: float(r["ratio"]))
        local.append(dict(blade=blade, quantity=quantity.split(",")[0], lowest=low["ratio"],
                          lowest_at_pct=round(100 * float(low["span_fraction"])), highest=high["ratio"],
                          highest_at_pct=round(100 * float(high["span_fraction"]))))
    write("blade_local", local)
    # The averages of the station data must be the results of the test on the mesh the stations come from, which is the one before
    # the correction of the trailing edge (measured 2026-11-30 at 841f277e; the store holds the present mesh).
    for quantity, before in (("axial", 7.0168), ("mass", 3.9696), ("torsional", 8.1623), ("flapwise", 4.9663), ("edgewise", 7.5774)):
        mine = [r for r in read("blade_span_stiffness") if r["blade"] == "IEA-15" and r["quantity"].startswith(quantity)]
        last = max(float(r["z_m"]) for r in mine)  # the test takes its band from the last station, not from the tip
        band = [abs(float(r["ratio"]) - 1) for r in mine if 0.2 * last <= float(r["z_m"]) <= 0.85 * last]
        mean = 100 * sum(band) / len(band)
        if abs(mean - before) > 0.1:
            raise SystemExit(f"{quantity}: stations average {mean:.2f} %, the test gave {before:.2f} %")
    write("blade_section_origin", [
        dict(quantity=q, shell_signed_error_pct=first(md_row(iea15, key)[1]), layup_alone_error_pct=first(md_row(iea15, key)[7]))
        for key, q in (("S-1 EI_flap", "flapwise bending stiffness"), ("S-1 EI_edge", "edgewise bending stiffness"),
                       ("S-1 EA", "axial stiffness"))])

    rows = []
    for g, what in (("41", "total mass"),):
        ((_, c),) = comparisons(g)
        value, ref = grab(c["measured"]["text"], rf": ({NUM}) vs ({NUM}) \(error")
        rows.append(dict(quantity=what, shell_kg=value, beamdyn_kg=ref, error_pct=round(pct(value, ref), 2), tolerance_pct=5.0,
                         status=judge(pct(value, ref), 5.0)))
    write("blade_mass", rows)

    ratios = grab(contract, rf"Mesh: ({NUM}) / ({NUM}) / ({NUM}) at N15 / N20 / N30")
    write("blade_torsion_mesh", [dict(mesh=m, twist_ratio=r, error_pct=round(100 * (r - 1), 2), tolerance_pct=5.0,
                                      status=judge(100 * (r - 1), 5.0)) for m, r in zip(("N15", "N20", "N30"), ratios)])
    ref_, sec, est = grab(contract, rf"Telescoping: ({SIGNED}) reference .*?({SIGNED}) S-1 GJ deficit.*?({SIGNED}) S-7\s+ring")
    (inner, outer) = grab(closure, r"\(z < 0\.2 z_tip (\+13\.32), 0\.2-0\.85 (\+4\.46)\)")
    (ccx,) = grab(contract, r"shell/ccx\s+(1\.000620)")
    write("blade_torsion_terms", [
        dict(term="choice of the reference stiffness", points=ref_),
        dict(term="softer sections, inner 20 % of the span", points=inner),
        dict(term="softer sections, 20 % to 85 % of the span", points=outer),
        dict(term="way of reading the section rotation", points=est),
        dict(term="total", points=round(100 * (ratios[1] - 1), 2)),
        dict(term="check: difference from CalculiX", points=round(100 * (ccx - 1), 2))])

    d2, a2, w2 = grab(contract, rf"BeamDyn theta_BD / theta_ref66: deck ({NUM}), SONATA own adhesive ({NUM}), SONATA yaml as written ({NUM})")
    a0, w0 = grab(contract, rf"SONATA own adhesive ({NUM}), yaml as written ({NUM}) \(T5")
    write("blade_torsion_inputs", [
        dict(model="beam, released section data", twist_ratio=d2, twist_ratio_full_cap=""),
        dict(model="beam, SONATA sections with trailing-edge adhesive", twist_ratio=a2, twist_ratio_full_cap=a0),
        dict(model="beam, SONATA sections without adhesive", twist_ratio=w2, twist_ratio_full_cap=w0),
        dict(model="shell (no adhesive)", twist_ratio=round(ratios[1], 4), twist_ratio_full_cap="")])
    iea22 = first(md_row(md_section(cross, BLADES["IEA-22"]), "S-7 ratio vs the deck")[1])
    small = grab(cross, rf"\(({NUM}) / ({NUM}) / ({NUM}) / ({NUM}) at N15-N40, closing at N40\)")
    write("blades_torsion", [dict(blade="IEA-15", mesh="N20", error_pct=round(100 * (ratios[1] - 1), 2), tolerance_pct=5.0, status="FAIL"),
                             dict(blade="IEA-22", mesh="N20", error_pct=iea22, tolerance_pct=5.0, status=judge(iea22, 5.0))]
          + [dict(blade="IEA-3.4", mesh=m, error_pct=round(100 * (v - 1), 1), tolerance_pct=5.0, status=judge(100 * (v - 1), 5.0))
             for m, v in zip(("N15", "N20", "N30", "N40"), small)])

    # Effect of each miss on the rotor: the loads of the one-way rated case with the stiffness set to the deck's.
    t = closure[closure.index("- L89 (2026-11-27"):][:3500]
    gj = grab(t, r"torque (\+0\.599) %, power \+0\.599 %, thrust\s+(\+0\.891) %")
    edge = grab(t, r"EI_edge -7\.58 % \((-0\.025) % / (-0\.084) %\)")
    flap = grab(t, r"tip 5\.23 % \((-0\.32) % / (-0\.29) %\)")
    prod = grab(closure, r"torque/power (\+0\.29) % \(min-norm\), \+0\.36 % \(wall-flow\); thrust (\+0\.68) / \+0\.70 %")
    write("blade_effect_on_rotor", [
        dict(difference="torsional stiffness (8.16 %)", torque_and_power_pct=gj[0], thrust_pct=gj[1]),
        dict(difference="torsional stiffness, as the coupled solver applies the loads", torque_and_power_pct=prod[0],
             thrust_pct=prod[1]),
        dict(difference="edgewise bending stiffness (7.58 %)", torque_and_power_pct=edge[0], thrust_pct=edge[1]),
        dict(difference="flapwise bending stiffness (4.97 %) and distributed load (5.23 %)", torque_and_power_pct=flap[0],
             thrust_pct=flap[1])])

    # The three blades.
    addendum = md_section(cross, "## Style-0 SONATA addendum")
    calculix, decks, beams = [], [], []
    for k, (blade, title) in enumerate(BLADES.items()):
        sec_ = md_section(cross, title)
        pairs = sec_[sec_.index("Shell vs the same-input models"):]
        for state in ("parked", "rated"):
            cell = md_row(pairs, f"{state} 1F / 1E / 2F / 2E")[1]
            for m, e in zip(MODES, first(cell, 4)):
                calculix.append(dict(blade=blade, case=f"{state}, {MODE_NAMES[m]}", error_pct=e, tolerance_pct=1.0,
                                     status=judge(e, 1.0)))
        for lc, e in zip(LOADS, first(md_row(pairs, "S-2 LC1 / LC2 / LC3 / LC4")[1], 4)):
            calculix.append(dict(blade=blade, case=LOADS[lc], error_pct=e, tolerance_pct=1.0, status=judge(e, 1.0)))
        for name, label in ([("mass", "mass")] + [(f"parked {m}", f"parked, {MODE_NAMES[m]}") for m in MODES]
                            + [(f"S-2 {lc}", LOADS[lc]) for lc in LOADS]):
            e = first(md_row(sec_, name)[1])
            other = [] if name == "mass" else re.findall(SIGNED, md_row(sec_, name)[2])  # the mass cell compares with the shell
            decks.append(dict(blade=blade, case=label, error_pct=e, calculix_error_pct=float(other[0]) if other else "",
                              tolerance_pct=5.0, status=judge(e, 5.0)))
        for lc in LOADS:
            row = [r for r in addendum.splitlines() if re.match(rf"\| \**{lc}\b", r)][0].split("|")
            a2, w2, a0, w0 = first(row[2 + k].replace("*", ""), 4)
            if blade == "IEA-15":  # the beams are the same; the shell was measured again
                n = list(LOADS).index(lc)
                a2, w2, a0, w0 = (round(pct((1 + x / 100) * tip[n], old_tip[n]), 2) for x in (a2, w2, a0, w0))
            for setting, a, w in (("default", a2, w2), ("full cap", a0, w0)):
                best = min(abs(a), abs(w))
                beams.append(dict(blade=blade, load=LOADS[lc], sonata_setting=setting, with_adhesive_pct=a,
                                  without_adhesive_pct=w, tolerance_pct=5.0, status=judge(best, 5.0)))
    write("blades_vs_calculix", calculix)
    write("blades_vs_deck", decks)
    write("blades_vs_sonata", beams)
    worst = []
    for blade in BLADES:
        mine = [r for r in calculix if r["blade"] == blade]
        w = max(mine, key=lambda r: abs(r["error_pct"]))
        worst.append(dict(blade=blade, pairs=len(mine), within_1_pct=sum(r["status"] == "pass" for r in mine),
                          worst_error_pct=w["error_pct"], worst_case=w["case"],
                          status="pass" if all(r["status"] == "pass" for r in mine) else "FAIL"))
    write("blades_vs_calculix_summary", worst)
    wide = []
    for case in [r["case"] for r in decks if r["blade"] == "IEA-15"]:
        e = {r["blade"]: r["error_pct"] for r in decks if r["case"] == case}
        wide.append({"case": case, **e})
    write("blades_vs_deck_wide", wide)
    a, b = grab(cross, rf"beam-consistent load and reading / converged beam S\*+ \| \**({SIGNED}) %\** \| \**({SIGNED}) %")
    write("blades_tip_force_refined", [
        dict(blade="IEA-22", error_pct=a, tolerance_pct=5.0, status=judge(a, 5.0)),
        dict(blade="IEA-3.4", error_pct=b, tolerance_pct=5.0, status=judge(b, 5.0))])

    rows = []
    for t, c in comparisons("32"):
        value, ref = grab(c["measured"]["text"], rf": ({NUM}) vs ({NUM}) \(error")
        mode = "1st flap" if "flap" in t else "1st edge"
        rows.append(dict(mode=mode, shell_hz=value, report_hz=ref, error_pct=round(pct(value, ref), 2), tolerance_pct=5.0,
                         status=judge(pct(value, ref), 5.0)))
    write("blade_modes_vs_report", rows)
    series = (ROOT / "logs/blade_current/mesh_series.txt").read_text()
    rows = []
    for size, gaps in re.findall(r"es=([\d.]+) m gaps by finest CCX mode: \[(.*)\]", series):
        g = [float(x) for x in re.findall(r"([\d.]+)%", gaps)]
        rows.append(dict(element_size_m={"0.18": 0.177, "0.12": 0.125}.get(size, float(size)), first_seven_pct=max(g[:-1]), error_pct=max(g),
                         tolerance_pct=5.0, status=judge(max(g), 5.0)))
    write("blade_high_mode_mesh", rows)


# --- chapter 4: rigid rotor ---------------------------------------------------------------------------------------------

    # written by tools/rated_mode_preload_check.py
    import json

    known, rows = json.loads((ROOT / "logs/l3xm/preload_modes.json").read_text()), []
    for blade, name in (("iea22", "IEA-22"), ("iea34", "IEA-3.4")):  # the stored CalculiX run of the IEA-15 blade is on an older mesh
        for i, mode in enumerate(("1st flap", "1st edge", "2nd flap", "2nd edge")):
            ours, full, ccx = (known[blade][k][i] for k in ("stress only", "stress and deformation", "calculix"))
            rows.append({"blade": name, "mode": mode, "ours": f"{ours:.4f}", "full": f"{full:.4f}", "calculix": f"{ccx:.4f}", "error": f"{100 * (ours / ccx - 1):+.2f}", "error_full": f"{100 * (full / ccx - 1):+.2f}"})
    write("preload_modes", rows)

    # written by tools/edge_stiffness_34.py
    edge = [r for r in read("edge_stiffness_34") if 0.10 < float(r["span_fraction"]) < 0.30]
    write("edge_stiffness_34_table", [r | {"ratio": f"{float(r['shell']) / float(r['deck']):.2f}", "cut_ratio": f"{float(r['cut_section']) / float(r['deck']):.2f}"} for r in edge])


def chapter_aero() -> None:
    rows, stored = read("aero_rotor"), {}
    for t, c in comparisons("11"):
        m = re.search(r"::test_(\w+)\[(\d+)\]", t)
        if m and c["tolerance"]["kind"] == "rtol":
            quantity = re.match(r"rotor (\w+)|(\w+)[, ]", c["measured"]["text"])
            stored[(m.group(1), int(m.group(2)), next(q for q in quantity.groups() if q))] = c["measured"]["margin_pct"]
    keys = {"steady": "rotor_performance_matches_aerodyn", "schedule": "v01_points_match_aerodyn",
            "yaw or shear": "yaw_and_shear_match_aerodyn", "windIO airfoils": "bem_with_repo_default_polars_matches_aerodyn"}
    worst, polar_shift = 0.0, 0.0
    for r in rows:
        for q in ("thrust", "torque"):
            old, new = stored[(keys[r["set"]], int(r["index"]), q)], abs(float(r[f"{q}_error_pct"]))
            if r["set"] == "windIO airfoils":
                polar_shift = max(polar_shift, abs(old - new))
            else:
                worst = max(worst, abs(old - new))
    if worst > 0.02:
        raise SystemExit(f"repeated AeroDyn comparison differs from the store by {worst:.3f} points")
    write("aero_repeatability", [
        dict(set="same airfoil tables", largest_change_points=round(worst, 3)),
        dict(set="airfoil tables of the windIO file", largest_change_points=round(polar_shift, 2))])
    names = {"steady": "uniform wind, zero pitch", "schedule": "operating schedule", "yaw or shear": "yaw 10 deg / shear 0.2",
             "windIO airfoils": "airfoil tables of the windIO file"}
    summary = []
    for key, name in names.items():
        mine = [r for r in rows if r["set"] == key]
        tol = float(mine[0]["tolerance_pct"])
        th = max((float(r["thrust_error_pct"]) for r in mine), key=abs)
        tq = max((float(r["torque_error_pct"]) for r in mine), key=abs)
        summary.append(dict(set=name, points=len(mine), worst_thrust_error_pct=th, worst_torque_error_pct=tq, tolerance_pct=tol,
                            status=judge(max(abs(th), abs(tq)), tol)))
    write("aero_rotor_summary", summary)
    span = []
    data = [r for r in read("aero_span") if r["compared"] == "yes"]
    for wind in ("8.0", "9.0", "12.0"):
        mine = [r for r in data if r["wind_m_s"] == wind]
        angle = max(abs(float(r["alpha_deg"]) - float(r["alpha_aerodyn_deg"])) for r in mine)
        errors = [abs(pct(float(r["cn"]), float(r["cn_aerodyn"]))) for r in mine]
        span.append(dict(wind_m_s=wind, largest_angle_difference_deg=round(angle, 3),
                         mean_force_difference_pct=round(sum(errors) / len(errors), 2), largest_force_difference_pct=round(max(errors), 2),
                         at_radius_m=mine[errors.index(max(errors))]["radius_m"]))
    write("aero_span_summary", span)
    text = (ROOT / "logs/dyn_shear/tip_station.txt").read_text()  # logs/dyn_shear/tip_station.py
    write("aero_tip_rule", [
        dict(wind_m_s=v, thrust=f"{float(a):+.2f}", thrust_all=f"{float(b):+.2f}", torque=f"{float(c):+.2f}", torque_all=f"{float(d):+.2f}")
        for v, a, b, c, d in re.findall(r"\((\S+), .*?total (\S+), .*?all stations (\S+) \| torque (\S+) \S+ (\S+)", text)])
    write("aero_outboard_angle", [
        dict(point=int(re.search(r"\[(\d)\]", t).group(1)), difference_deg=round(c["measured"]["margin_pct"], 3), tolerance_deg=0.07)
        for t, c in comparisons("11") if "prebend_outboard" in t])
    rows = []
    for t, c in list(comparisons("11")) + list(comparisons("60")):
        if "viterna" not in t:
            continue
        r = flatten(t, c, "")
        rows.append(dict(what=r["what"].split(",")[0] if "11-" not in t else r["what"], against="AeroDyn Theory Manual" if "manual" in t
                         else "official airfoil table", error=r["error"], unit="%" if r["error_unit"] == "%" else "-",
                         tolerance=r["tolerance"], status=r["status"]))
    write("aero_post_stall", rows)


# --- chapter 5: analytic aeroelastic cases --------------------------------------------------------------------------------
def rotating_timoshenko(edgewise: bool, elements: int = 800, speed: float = 0.4) -> float:
    """Stiffening coefficient of the box beam *with* shear deformation and rotary inertia (the test's reference has neither)."""
    import numpy as np
    from scipy.linalg import eigh

    length, b, h, t, e_mod, nu, rho = 30.0, 0.6, 1.0, 0.05, 70e9, 0.3, 2700.0
    area = 2 * (b + h) * t
    inertia = (t * (h * b**2 / 2 + b**3 / 6) + h * t**3 / 6) if edgewise else (t * (b * h**2 / 2 + h**3 / 6) + b * t**3 / 6)
    flap = t * (b * h**2 / 2 + h**3 / 6) + b * t**3 / 6
    shear = e_mod / 2 / (1 + nu) * 2 * (b if edgewise else h) * t * 5 / 6
    omega = speed * 1.8751040687**2 * np.sqrt(e_mod * flap / (rho * area * length**4))
    le, size = length / elements, 2 * (elements + 1)
    k, g, m = np.zeros((size, size)), np.zeros((size, size)), np.zeros((size, size))
    bs, bb, bw = np.array([-1 / le, -0.5, 1 / le, -0.5]), np.array([0, -1 / le, 0, 1 / le]), np.array([-1 / le, 0, 1 / le, 0])
    line = np.array([[2, 1], [1, 2]]) * le / 6
    for i in range(elements):
        d, x = np.arange(2 * i, 2 * i + 4), (i + 0.5) * le
        k[np.ix_(d, d)] += le * (e_mod * inertia * np.outer(bb, bb) + shear * np.outer(bs, bs))
        g[np.ix_(d, d)] += le * 0.5 * rho * area * (length**2 - x**2) * np.outer(bw, bw)
        m[np.ix_(d[::2], d[::2])] += rho * area * line
        m[np.ix_(d[1::2], d[1::2])] += rho * inertia * line
    if edgewise:
        g[::2, ::2] -= m[::2, ::2]
    k, g, m = k[2:, 2:], g[2:, 2:], m[2:, 2:]
    parked = eigh(k, m, subset_by_index=[0, 0])[0][0]
    return float((eigh(k + omega**2 * g, m, subset_by_index=[0, 0])[0][0] - parked) / omega**2)


# V. Maes, PhD thesis, University of Bristol: quadratic solid (tables 4.4 to 4.8) and tests (tables 5.8 to 5.11), in 1e-6 / (N m^2).
# Tests: average, smallest and largest of the load positions. Bending is derived there by two fits; the average is the mean of both, the range covers both.
MAES_TESTS = {
    "D1": ("box", {"S44": (321, (321.1 + 313.4) / 2, 308.0, 331.6), "S66": (499, 499.3, 482.9, 515.8), "S46": (90.8, 92.9, 86.1, 98.6)}),
    "D2": ("ellipse", {"S44": (449, (406.4 + 411.8) / 2, 403.7, 418.5), "S66": (650, 632.8, 593.4, 677.8), "S46": (204, 218.2, 201.2, 232.5)}),
    "D3": ("box with a central web", {"S44": (316, (291.9 + 291.3) / 2, 258.3, 313.4), "S66": (455, 468.5, 459.8, 477.2), "S46": (96.4, 103.3, 99.4, 110.2)}),
    "D5": ("airfoil-like", {"S44": (571, (494.4 + 536.1) / 2, 345.0, 626.6), "S66": (759, 876.9, 870.8, 881.6), "S46": (200, 235.5, 194.4, 296.9)}),
}


def chapter_beams() -> None:
    """Tested glass beams: section compliances of the shell, finest mesh, beside theory, a solid model and the tests of the thesis."""
    import json

    rows = []
    for beam, (shape, values) in MAES_TESTS.items():
        d = json.loads((ROOT / f"logs/maes_beams/{beam}_1.25.json").read_text())
        for key, name in (("S44", "bending"), ("S66", "torsion"), ("S46", "bend-twist")):
            solid, test, low, high = values[key]
            ours, theory = abs(d[f"shell_{key}"]), abs(d[f"theory_{key}"])
            rows.append({"beam": f"{beam}, {shape}", "term": name, "shell": f"{ours:.1f}", "theory_pct": f"{100 * (ours / theory - 1):+.1f}", "solid_pct": f"{100 * (ours / solid - 1):+.1f}",
                         "test": f"{test:.1f}", "test_range": f"{low:.1f} to {high:.1f}", "test_pct": f"{100 * (ours / test - 1):+.1f}"})
    write("tested_beams", rows)


def chapter_task47() -> None:
    """Case V2.2 of IEA Wind Task 47: section twist of our runs, of OpenFAST and of BeamDyn under our loads, beside the published codes."""
    import json

    import numpy as np

    logs = ROOT / "logs/task47"
    load = lambda name: json.loads((logs / f"{name}.json").read_text())  # noqa: E731
    result, published, openfast = load("result"), load("digitised")["stations"], {q[0]: q[1] for q in load("gate")["deg"]}
    rows = []
    for s in (60, 70, 80, 90, 100, 110):
        codes = [v[0] for v in published[str(s)] if v[0] < -0.05]  # rigid participants and codes without torsion are left out
        row = {"radius": s, "published": f"{max(codes):.2f} to {min(codes):.2f}", "codes": len(codes), "openfast": f"{openfast[s]:+.2f}"}
        for n in ("n20", "n30"):
            box, beam = load(f"box_{n}"), load(f"beam_{n}")
            row[f"{n}_skin"] = f"{np.interp(s, result[n]['r_m'], result[n]['twist_deg']):+.2f}"
            row[f"{n}_box"] = f"{np.interp(s, box['r_m'], -box['sense'] * np.array(box['box_skin'])):+.2f}"
            z = np.array(beam["z_m"]) + 3.97
            sign = np.sign(np.interp(110, z, beam["nonlinear"]["twist_deg"])) * np.sign(openfast[110])
            row[f"{n}_beam_linear"], row[f"{n}_beam_nonlinear"] = (f"{sign * np.interp(s, z, beam[k]['twist_deg']):+.2f}" for k in ("linear", "nonlinear"))
        rows.append(row)
    write("task47_twist", rows)
    of = load("openfast")["cases"]
    power = 100 * (of["flex"]["power_W"] / of["rigid"]["power_W"] - 1)
    lines = [("Tip deflection, flapwise, m", "flap_m", abs(of["flex"]["flap"]), 2), ("Tip deflection, edgewise, size, m", "edge_m", abs(of["flex"]["edge"]), 3),
             ("Change of thrust due to flexibility, %", "thrust_change_pct", of["flex"]["thrust_change_pct"], 2), ("Change of power due to flexibility, %", "power_change_pct", power, 2)]
    write("task47_global", [{"quantity": q, "openfast": f"{ref:.{n}f}", **{m: f"{result[m][k]:.{n}f}" for m in ("n20", "n30")}} for q, k, ref, n in lines])


def chapter_analytic() -> None:
    text = LADDER.read_text()
    TIMOSHENKO = {"flapwise": round(rotating_timoshenko(False), 5), "edgewise": round(rotating_timoshenko(True), 5)}
    rows = []
    labels = [("Total mass in each direction", "exact wall mass"), ("Lumped mass of each degree of freedom", "row sums of the mass matrix"),
              ("Tip history, 32 steps per period", "exact recursion"), ("Period error, 32 steps per period", "(omega dt)^2 / 12"),
              ("Tip history, 64 steps per period", "exact recursion"), ("Period error, 64 steps per period", "(omega dt)^2 / 12"),
              ("Ratio of the two period errors", "second-order accuracy"), ("First flapwise frequency, 160 x 8 mesh", "Timoshenko beam")]
    found = [flatten("", c, "") for _, c in comparisons("74")]
    for (check, reference), key, r in zip(labels, ("total", "m_diag", "history, N=32", "elongation, N=32", "history, N=64",
                                                   "elongation, N=64", "trend", "frequency"), found, strict=True):
        assert key in r["what"], r["what"]
        rows.append(dict(check=check, reference=reference, error_pct=r["error"], tolerance_pct=r["tolerance"],
                         status=r["status"]))
    peak, band, mean, mband = grab(text, rf"step load peak/static ({NUM}) \(2 \+- ({NUM}) from .*?periods ({NUM}) \(1 \+- ({NUM})\)")
    rows.append(dict(check="Step load, peak over static deflection", reference="2, less the share of the higher modes",
                     error_pct=round(100 * abs(peak / 2 - 1), 2), tolerance_pct=round(50 * band, 2),
                     status=judge(peak - 2, band)))
    rows.append(dict(check="Step load, mean over static deflection", reference="1", error_pct=round(100 * abs(mean - 1), 4),
                     tolerance_pct=round(100 * mband, 3), status=judge(mean - 1, mband)))
    write("analytic_integrator", rows)

    k = grab(text, r"flap ([\d.]+) / ([\d.]+) / ([\d.]+) /\s+([\d.]+) vs ([\d.]+) \(")
    g = grab(text, r"lag ([\d.]+) / ([\d.]+) / ([\d.]+) /\s+([\d.]+) vs ([\d.]+) \(")
    ff = grab(text, r"absolute rotating frequency flap ([\d.]+) / ([\d.]+) / ([\d.]+) / ([\d.]+) %")
    fl = grab(text, r", lag ([\d.]+) / ([\d.]+) / ([\d.]+) / ([\d.]+) %\s+\(bound 2 %")
    rows = []
    for direction, coef, freq in (("flapwise", k, ff), ("edgewise", g, fl)):
        for i, mesh in enumerate(("40 x 2", "80 x 4", "160 x 8", "240 x 12")):
            e = pct(coef[i], coef[4])
            rows.append(dict(direction=direction, mesh=mesh, coefficient=coef[i], reference=coef[4],
                             with_shear_and_rotary_inertia=TIMOSHENKO[direction], error_pct=round(e, 2),
                             tolerance_pct=3.0, status=judge(e, 3.0), frequency_error_pct=freq[i], frequency_tolerance_pct=2.0,
                             frequency_status=judge(freq[i], 2.0)))
    write("analytic_rotation", rows)
    s = grab(text, r"axis/mode sum\s+rule K\(y\) - K\(x\) = ([\d.]+) / ([\d.]+) vs 1")
    write("analytic_spin_softening", [dict(mesh_series=i + 1, difference=v, reference=1.0, error_pct=round(pct(v, 1), 2),
                                           tolerance_pct=2.0, status=judge(pct(v, 1), 2.0)) for i, v in enumerate(s)])
    # The same divergence case, run through the coupling library in two processes, against the repeated static flow.
    two = grab(text, rf"one-way q/q_D 0\.4 ({SIGNED}) % \(2 %\); two-way 0\.2 ({SIGNED}) % \(2\.5 %\), 0\.4 ({SIGNED}) % \(3\.4 %\), "
                     rf"0\.6 ({SIGNED}) %\s+\(5\.0 %\), 0\.8 ({SIGNED}) % \(10 %\); e = -0\.25 at 0\.6 ({SIGNED}) %")
    for r, coupled in zip(read("analytic_divergence"), two):
        if abs(float(r["tip_error_pct"]) - coupled) > 0.02:
            raise SystemExit("the static flow and the coupled run disagree on the divergence case")


# --- summary -------------------------------------------------------------------------------------------------------------
# --- chapter 6: the coupled rotor -------------------------------------------------------------------------------------------
COUPLED = ROOT / "logs/l5_twoway"
RESOLUTION = 0.2  # percentage points: smaller differences between two changes due to flexibility are not interpreted


def coupled_json(name: str) -> dict:
    import json

    return json.loads((COUPLED / name).read_text())


def chapter_coupled() -> None:
    def pick(rows, key, nodal=True):
        return next(r for r in rows if r["id"] == key and r["diagnostic"] is not nodal)

    # N20 and N30 are the runs with the default twist reading, ``box_cut``; "skin" is ``flat_cut``, the default until 31 December 2026.
    read_box = {m: coupled_json(f"boxcut/read/boxcut_{m}/result.json")["rows"] for m in ("n20", "n30")}
    main = [dict(r, values={m: next(q["box"]["value"] for q in read_box[m] if (q["id"], q["diagnostic"]) == (r["id"], r["diagnostic"]))
                            for m in ("n20", "n30")}) for r in coupled_json("t128/result.json")["rows"]]
    names = {"P1": ("Power", "MW"), "P2": ("Torque", "MN m"), "P3": ("Thrust", "MN"), "F1": ("Tip deflection, flapwise", "m"),
             "E1": ("Tip deflection, edgewise", "m"), "R1": ("Power", "MW"), "R2": ("Torque", "MN m"), "R3": ("Thrust", "MN")}
    rows = []
    for key in ("R1", "R2", "R3", "P1", "P2", "P3", "F1", "E1"):
        r = pick(main, key)
        ref, a, b = r["q0_0R"], r["values"]["n20"], r["values"]["n30"]
        ea, eb = pct(a, ref), pct(b, ref)
        rows.append(dict(rotor="rigid" if key[0] == "R" else "flexible", quantity=names[key][0], unit=names[key][1],
                         openfast=round(ref, 3), n20=round(a, 3), n30=round(b, 3), n20_error_pct=round(ea, 2),
                         n30_error_pct=round(eb, 2), tolerance_pct=5, status=judge(max(abs(ea), abs(eb)), 5)))
    write("coupled_openfast", rows)

    rows = []
    for key, name in (("D1", "power"), ("D2", "torque"), ("D3", "thrust")):
        for nodal, how in ((True, "nodal forces"), (False, "BEM integral")):
            r = pick(main, key, nodal)
            a, b = r["values"]["n20"], r["values"]["n30"]
            rows.append(dict(quantity=name, sum_of=how, openfast=round(r["q0_0R"], 2), n20=round(a, 2), n30=round(b, 2),
                             n20_minus_openfast=f"{a - r['q0_0R']:+.2f}", n30_minus_openfast=f"{b - r['q0_0R']:+.2f}",
                             resolved="yes" if min(abs(a - r["q0_0R"]), abs(b - r["q0_0R"])) > RESOLUTION else "no"))
    write("coupled_flexibility", rows)

    rows = []
    for key, station in (("W1", 0.6), ("W2", 0.8), ("W3", 0.95)):
        r = pick(main, key)
        ref, a, b = r["q0_0R"], r["values"]["n20"], r["values"]["n30"]
        judged = station < 0.9
        rows.append(dict(station=station, openfast=round(ref, 2), n20=round(a, 2), n30=round(b, 2), n20_minus_openfast=f"{a - ref:+.2f}",
                         n30_minus_openfast=f"{b - ref:+.2f}", n20_error_pct=round(pct(a, ref), 1), n30_error_pct=round(pct(b, ref), 1),
                         status="FAIL" if judged else "not judged"))
    write("coupled_twist_stations", rows)

    # The same reference rotor with the blade stiffness computed in three ways.
    ref = coupled_json("t92/closing_table.json")["rows"]
    builds = (("style2", "sections cut at the ply ends (default of the section tool)"),
              ("style0", "full plies"), ("style0R", "full plies, resampled airfoils (used here)"))
    rows = []
    for key, name in builds:
        q = {i: next(r for r in ref if r["id"] == i)["q0"][key] for i in ("P2", "P3", "F1", "E1", "D3")}
        own = {i: pick(main, i)["values"]["n20"] for i in q}
        rows.append(dict(build=name, flap_m=round(q["F1"], 2), our_flap_error_pct=round(pct(own["F1"], q["F1"]), 2), edge_m=round(q["E1"], 3),
                         our_edge_error_pct=round(pct(own["E1"], q["E1"]), 2), thrust_MN=round(q["P3"], 3),
                         our_thrust_error_pct=round(pct(own["P3"], q["P3"]), 2), torque_MNm=round(q["P2"], 2),
                         our_torque_error_pct=round(pct(own["P2"], q["P2"]), 2), thrust_change=round(q["D3"], 2)))
    write("coupled_reference_builds", rows)

    zhou = {r["id"]: r for r in coupled_json("t131/result.json")["rows"]}
    rows = []
    for key, state, name in (("Z1", "rigid", "Thrust, MN"), ("Z2", "rigid", "Power, MW"), ("Z3", "flexible", "Thrust, MN"),
                             ("Z4", "flexible", "Power, MW"), ("Z7", "flexible", "Tip deflection, flapwise, m"),
                             ("Z8", "flexible", "Tip deflection, edgewise, m"), ("Z9a", "flexible", "Tip twist, deg")):
        r = zhou[key]
        a, b = (r["columns"][f"zhou_{m}"]["ours"] for m in ("n20", "n30"))
        ea, eb = pct(a, r["zhou"]), pct(b, r["zhou"])
        rows.append(dict(rotor=state, quantity=name, zhou=r["zhou"], zhou_second_code={"Z7": 14.10, "Z8": -1.27, "Z9a": -3.77}.get(key, ""),
                         n20=round(a, 3), n30=round(b, 3), n20_error_pct=round(ea, 2), n30_error_pct=round(eb, 2), tolerance_pct=5,
                         status=judge(max(abs(ea), abs(eb)), 5)))
    write("coupled_zhou", rows)
    rows = []
    for key, name in (("Z5", "thrust"), ("Z6", "power")):
        r = zhou[key]
        a, b = (r["columns"][f"zhou_{m}"]["ours"] for m in ("n20", "n30"))
        rows.append(dict(quantity=name, zhou=round(r["zhou"], 2), n20=round(a, 2), n30=round(b, 2),
                         n20_minus_zhou=f"{a - r['zhou']:+.2f}", n30_minus_zhou=f"{b - r['zhou']:+.2f}"))
    write("coupled_zhou_flexibility", rows)

    # The same case in OpenFAST (no tilt or precone, gravity on, loose coupling), with four sets of blade sections.
    cases, rows = coupled_json("t110/report.json")["cases"], []
    keys = ("Z7", "Z8", "Z9b", "Z5", "Z6")
    names = ("flap_m", "edge_m", "twist_deg", "thrust_change", "power_change")
    for key, name in (("deck_g_lc", "OpenFAST, sections released with the turbine"), ("s0r_g_lc", "OpenFAST, sections of this chapter"),
                      ("s0_g_lc", "OpenFAST, full plies"), ("s2_g_lc", "OpenFAST, sections cut at the ply ends")):
        rows.append(dict(source=name) | {n: f"{cases[key]['values'][k]:.2f}" for n, k in zip(names, keys)})
    ours = [zhou[k]["columns"]["zhou_n20"]["ours"] for k in ("Z7", "Z8", "Z9a", "Z5", "Z6")]
    rows += [dict(source="this code, N20") | {n: f"{v:.2f}" for n, v in zip(names, ours)},
             dict(source="Zhou et al.") | {n: f"{zhou[k]['zhou']:.2f}" for n, k in zip(names, ("Z7", "Z8", "Z9a", "Z5", "Z6"))},
             dict(source="second code in the paper", flap_m="14.10", edge_m="-1.27", twist_deg="-3.77", thrust_change="-", power_change="-")]
    write("coupled_zhou_openfast", rows)

    rows = []
    for key, name, nodal in (("P3", "Thrust, MN", True), ("P2", "Torque, MN m", True), ("F1", "Tip deflection, flapwise, m", True),
                             ("D3", "Change of thrust due to flexibility, % of rigid", True),
                             ("D2", "Change of torque due to flexibility, % of rigid", True),
                             ("W1", "Twist at 0.6 R, deg", True), ("W2", "Twist at 0.8 R, deg", True), ("W3", "Twist at 0.95 R, deg", True)):
        row = dict(quantity=name)
        for mesh in ("N20", "N30"):
            r = pick(read_box[mesh.lower()], key, nodal)
            ref, cut, bx = r["q0_0R"], r["cut"]["value"], r["box"]["value"]
            row["openfast"] = round(ref, 3 if abs(ref) < 5 and key[0] == "P" else 2)
            for reading, v in (("box_cut", bx), ("flat_cut", cut)):
                gap = f"{round(pct(v, ref), 1) or 0.0:+.1f} %".replace("+0.0", "0.0") if key in ("P3", "P2", "F1") else f"{v - ref:+.2f}"
                row[f"{reading}_{mesh.lower()}"] = f"{v:.3f} ({gap})" if key == "P3" else f"{v:.2f} ({gap})"
        rows.append(row)
    write("coupled_twist_reading", rows)

    rows = []
    for key, name, unit in (("P1", "Power", "MW"), ("P2", "Torque", "MN m"), ("P3", "Thrust", "MN"), ("F1", "Tip deflection, flapwise", "m"),
                            ("E1", "Tip deflection, edgewise", "m"), ("D2", "Change of torque due to flexibility", "% of rigid"),
                            ("D3", "Change of thrust due to flexibility", "% of rigid"), ("W1", "Twist at 0.6 R", "deg"),
                            ("W2", "Twist at 0.8 R", "deg"), ("W3", "Twist at 0.95 R", "deg")):
        v = pick(main, key)["values"]
        a, b = v["n20"], v["n30"]
        delta = key[0] == "D"
        rows.append(dict(quantity=name, unit=unit, n20=f"{a:.4g}", n30=f"{b:.4g}", difference=f"{b - a:+.2g}",
                         relative_pct="" if delta else round(100 * (b - a) / abs(b), 2), criterion="0.2 points" if delta else "1 %",
                         status=judge(b - a, RESOLUTION) if delta else judge(100 * (b - a) / b, 1.0)))
    write("coupled_meshes", rows)

    # Where along the span the thrust is lost: the normal load integrated over parts of the blade, in % of the rigid blade.
    import numpy as np

    loads, bend = read("coupled_loads"), read("coupled_deflection")

    def curve(rows, x, y, **which):
        mine = [r for r in rows if all(r[k] == v for k, v in which.items())]
        return np.array([float(r[x]) for r in mine]), np.array([float(r[y]) for r in mine])

    parts = ((0.0, 0.4), (0.4, 0.7), (0.7, 0.85), (0.85, 1.0), (0.0, 1.0))
    rows = [dict(part=f"{a:g} to {b:g} R" if (a, b) != (0.0, 1.0) else "whole blade") for a, b in parts]
    for column, source, rigid in (("openfast", "OpenFAST", "OpenFAST"), ("n20", "N20", "this code"), ("n30", "N30", "this code"),
                                  ("skin_n20", "N20 skin", "this code")):
        r, flexible = curve(loads, "radius_m", "normal_N_m", source=source, rotor="flexible")
        _, stiff = curve(loads, "radius_m", "normal_N_m", source=rigid, rotor="rigid")
        for row, (a, b) in zip(rows, parts):
            x = np.unique(np.clip(np.r_[a * 120.97, r, b * 120.97], max(a * 120.97, r[0]), min(b * 120.97, r[-1])))
            row[column] = round(float(100 * np.trapezoid(np.interp(x, r, flexible - stiff), x) / np.trapezoid(stiff, r)), 2)
    write("coupled_load_split", rows)

    rows = []
    for station in (0.5, 0.6, 0.7, 0.8, 0.9):
        row = dict(station=station)
        for key, name in (("flap_m", "flap"), ("edge_m", "edge")):
            v = {k: float(np.interp(station * 120.97, *curve(bend, "radius_m", key, source=k))) for k in ("OpenFAST", "N20", "N30")}
            row |= {f"{name}_openfast_m": round(v["OpenFAST"], 3), f"{name}_n20_m": round(v["N20"], 3),
                    f"{name}_n20_error_pct": round(pct(v["N20"], v["OpenFAST"]), 2), f"{name}_n30_error_pct": round(pct(v["N30"], v["OpenFAST"]), 2)}
        rows.append(row)
    write("coupled_deflection_errors", rows)


def from_runs() -> None:
    """Curves along the span and in time from the output of the coupled runs and of OpenFAST; two minutes."""
    import json
    import os

    import numpy as np

    sys.path[:0] = [str(ROOT), str(ROOT / "tools")]
    import l5tw_t4_run as beam_nodes
    import l5tw_t4_shape as shape
    import l5tw_t5_core as core
    import l5tw_t5d_core as section
    import l5tw_t5d_defs as axis
    import l5tw_t5f_core as frames

    from aeroelast.models.blade.aerodynamics import load_blade_aero
    from aeroelast.solvers.bem.engine import BEMSolver

    runs = Path(os.environ.get("COUPLED_RUNS") or Path(os.environ["SCRATCH"]) / "l5_twoway")
    turn, hub = 60 / 7.56, 3.97
    ours = {"N20": "boxcut/boxcut_n20-11803917", "N30": "boxcut/boxcut_n30-11803919", "N20 skin": "t126/cut_n20-11800099", "N30 skin": "t126/cut_n30-11800097"}
    means = {"N20": "boxcut/read/boxcut_n20/boxcut_n20", "N30": "boxcut/read/boxcut_n30/boxcut_n30", "N20 skin": "t128/cut_n20", "N30 skin": "t128/cut_n30"}
    loads, twist, bend, history, ripple = [], [], [], [], {}

    def add_loads(source, rotor, r, alpha, normal, tangential):
        for x, a, n, t in zip(r, alpha, normal, tangential):
            loads.append(dict(source=source, rotor=rotor, radius_m=round(float(x), 3), alpha_deg=round(float(a), 4),
                              normal_N_m=round(float(n), 1), tangential_N_m=round(float(t), 1)))

    # The rigid rotor: the BEM of the runs at 24 blade positions. It must give the thrust and torque of the stored rigid rotor.
    rigid = json.loads((COUPLED / "t128/rigid_n20.json").read_text())
    solver = BEMSolver(load_blade_aero(str(ROOT / "tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml")), rho=1.225, mu=1.81206e-5,
                       shear_exp=0.0, tilt=-6.0, precone=-4.0, hub_height=150.0)
    around = [solver.compute(10.59, 7.56, 0.0, azimuth=15.0 * i) for i in range(24)]
    for name, stored in (("thrust", "thrust_N"), ("torque", "torque_Nm")):
        if abs(np.mean([getattr(a, name) for a in around]) / rigid[stored] - 1) > 1e-6:
            raise SystemExit(f"the rigid rotor does not reproduce the stored {name}")
    add_loads("this code", "rigid", around[0].r, *(np.mean([getattr(a, k) for a in around], axis=0) for k in ("alpha", "Np", "Tp")))

    # The same with the airfoil tables of the AeroDyn files, to tell a difference of input from a difference of method.
    import tempfile

    import tests.validation.bem.test_bem_openfast_parity as p

    with tempfile.TemporaryDirectory() as td:
        deck = p.ob.build_blade_aero_from_aerodyn(p.ob.write_bem_primary(p.PRIMARY, Path(td) / "AD.dat"))
    solver = BEMSolver(deck, rho=1.225, mu=1.81206e-5, shear_exp=0.0, tilt=-6.0, precone=-4.0, hub_height=150.0)
    around = [solver.compute(10.59, 7.56, 0.0, azimuth=15.0 * i) for i in range(24)]
    add_loads("this code, AeroDyn tables", "rigid", around[0].r, *(np.mean([getattr(a, k) for a in around], axis=0) for k in ("alpha", "Np", "Tp")))

    def turn_statistics(source, t, values):
        if source.endswith("skin"):
            return
        for name, v in values.items():
            now, before = v[(t > 60 - turn + 1e-6)], v[(t > 60 - 2 * turn + 1e-6) & (t <= 60 - turn + 1e-6)]
            row = ripple.setdefault(name, dict(quantity=name))
            key = source.lower()
            row[f"{key}_swing"] = f"{np.ptp(now):.3g}"
            row[f"{key}_change_pct"] = f"{abs(100 * (now.mean() / before.mean() - 1)):.1g}"

    def add_history(source, t, thrust, torque, flap, edge):
        # The BEM report gives three times one blade. The rotor is the sum of the blades, a third of a turn apart.
        rotor = [v if source == "OpenFAST" else sum(np.interp(t - k * turn / 3, t, v) for k in range(3)) / 3 for v in (thrust, torque)]
        turn_statistics(source, t, {"Rotor thrust, MN": rotor[0], "Rotor torque, MN m": rotor[1], "Tip deflection, flapwise, m": flap,
                                    "Tip deflection, edgewise, m": edge})
        step = int(round(0.1 / (t[1] - t[0])))
        first = step - 1 if t[0] > 0 else 0
        for i in range(first, len(t), step):
            history.append(dict(source=source, time_s=round(float(t[i]), 2), thrust_MN=round(float(thrust[i]), 4), torque_MNm=round(float(torque[i]), 3),
                                tip_flap_m=round(float(flap[i]), 3), tip_edge_m=round(float(edge[i]), 3)))

    key_points = beam_nodes.kp_rows((runs / "t92/runs/flex_dt00125/flex/BeamDyn.dat").read_text())[0]
    sense = float(rigid["twist_mesh_to_bem"])
    iterations = []
    for source, folder in ours.items():
        root = runs / folder
        times = [round(60 - 0.04 * k, 6) for k in range(199)]
        strips = [core.read_csv_columns(root / "bem_fsi_results" / core.window_dir_name(t) / "bem_sectional.csv") for t in times]
        mean = {k: np.mean([s[k] for s in strips], axis=0) for k in ("alpha[deg]", "Np[N/m]", "Tp[N/m]", "twist[deg]")}
        r = np.array(rigid["r_m"])
        add_loads(source, "flexible", r, mean["alpha[deg]"], mean["Np[N/m]"], mean["Tp[N/m]"])
        for x, v in zip(r, core.elastic_twist_mesh_deg(mean["twist[deg]"], np.array(rigid["twist_ref_deg"]), sense)):
            twist.append(dict(source=source, radius_m=round(float(x), 3), twist_deg=round(float(v), 4)))
        d = np.load(COUPLED / means[source] / "long/means.npz")
        skin = np.linalg.norm(d["U"], axis=1) > 0
        profile = axis.ours_profiles(*frames.blade_frame_fields(d["X"][skin], d["U"][skin], -4.0), key_points)
        keep = np.unique(np.r_[np.arange(0, len(profile["z"]), 4), len(profile["z"]) - 1])
        for i in keep:
            bend.append(dict(source=source, radius_m=round(float(profile["z"][i]) + hub, 3), flap_m=round(float(profile["flap"][i]), 4),
                             edge_m=round(float(profile["edge"][i]), 4)))
        rep = core.read_csv_columns(root / "bem_fsi_results/bem_report.csv")
        tip = section.mesh_to_bd(section.to_blade_frame_vectors(np.column_stack([rep[f"Tip Disp {k} [m]"] for k in "XYZ"]), -4.0))
        add_history(source, rep["Time [s]"], rep["Thrust [N]"] / 1e6, rep["Torque [N.m]"] / 1e6, tip[:, 0], tip[:, 1])
        log = np.loadtxt(root / "precice-Solid-iterations.log", skiprows=1)
        late = log[:, 0] * 0.01 > 60 - turn
        bad = log[log[:, 3] != 1, 0] * 0.01
        fails = np.loadtxt(root / "bem_fsi_results/bem_root_failures.csv", delimiter=",", skiprows=1, usecols=(0, 3))
        kept = fails[fails[:, 1] == 1, 0]
        iterations.append(dict(run=source, steps=len(log), mean_iterations=round(float(log[:, 2].mean()), 2), last_turn_mean=round(float(log[late, 2].mean()), 2),
                               last_turn_max=int(log[late, 2].max()), not_converged=len(bad),
                               not_converged_at_s=" and ".join(f"{b:.2f}" for b in bad), no_bem_solution_until_s=round(float(kept.max()), 2)))
    write("coupled_convergence", iterations)

    # OpenFAST: the finest of its four time steps. Fx and Fy are normal and tangential to the rotor plane, like our loads.
    for rotor, folder in (("rigid", "rig_dt00125/rigid"), ("flexible", "flex_dt00125/flex")):
        with open(runs / "t92/runs" / folder / "run.out") as f:
            head = [next(f) for _ in range(8)]
            names = {n: i for i, n in enumerate(head[6].split())}
            wanted = ["Time", "RtAeroFxh", "RtAeroMxh", "B1TipTDxr", "B1TipTDyr"]
            wanted += [f"AB1N{k:03d}{c}" for c in ("Alpha", "Fx", "Fy") for k in range(1, 51)]
            wanted += [f"B1N{k:03d}_{c}" for c in ("TDxr", "TDyr", "RDzr") for k in range(1, 52)]
            index = [names[w] for w in wanted]
            data = []
            for n, line in enumerate(f):
                late = 60 - float(line.split(None, 1)[0]) < turn - 1e-6
                if late or n % 2 == 0:  # the start at 0.01 s, the last turn in full
                    cells = line.split()
                    data.append([float(cells[i]) for i in index])
        data = np.array(data)
        t = data[:, 0]
        last = data[t > 60 - turn + 1e-6].mean(axis=0)
        stations = [float(line.split()[0]) + hub for line in (runs / "t92/runs/flex_dt0025/common/IEA-15-240-RWT_AeroDyn15_blade.dat").read_text().splitlines()[6:56]]
        add_loads("OpenFAST", rotor, stations, last[5:55], last[55:105], last[105:155])
        if rotor == "flexible":
            z = shape.arc_to_z(key_points[:, 0], key_points[:, 2], beam_nodes.qp_arcs())
            for i, x in enumerate(z):
                twist.append(dict(source="OpenFAST", radius_m=round(float(x) + hub, 3), twist_deg=round(float(core.wm_angle_deg(last[257 + i])), 4)))
                bend.append(dict(source="OpenFAST", radius_m=round(float(x) + hub, 3), flap_m=round(float(last[155 + i]), 4), edge_m=round(float(last[206 + i]), 4)))
            grid = np.arange(0, 6001) * 0.01
            pickup = [np.interp(grid, t, data[:, k]) for k in range(1, 5)]
            add_history("OpenFAST", grid, pickup[0] / 1e6, pickup[1] / 1e6, pickup[2], pickup[3])
    write("coupled_loads", loads)
    write("coupled_twist", twist)
    write("coupled_deflection", bend)
    write("coupled_history", history)
    write("coupled_last_turn", list(ripple.values()))


# --- chapter 7: the coupled rotor in wind shear ------------------------------------------------------------------------------
SHEAR = ROOT / "logs/dyn_shear"
SHEAR_TOL = (5.0, 2.9)  # amplitude in %, phase in deg; fixed before the runs
SHEAR_QUANTITIES = {"torque": ("Torque", "MN m", 1e6), "thrust": ("Thrust", "kN", 1e3),
                    "flap": ("Flap deflection near the tip", "m", 1), "edge": ("Edge deflection near the tip", "m", 1)}


def from_shear_runs() -> None:
    """Harmonics, curves and twist of the runs in sheared wind and of their twins in uniform wind; three minutes."""
    import json
    import os

    import numpy as np

    sys.path[:0] = [str(ROOT), str(ROOT / "tools")]
    import l5tw_t5d_defs as axis

    from tools import dynshear_read as rd

    scratch = Path(os.environ.get("COUPLED_RUNS") or Path(os.environ["SCRATCH"]) / "l5_twoway").parent
    names = tuple(SHEAR_QUANTITIES)
    grid = np.arange(0, 361, 5.0)
    station = 115.36  # distance from the root of the skin node whose motion our runs record
    key_points = axis.T4.kp_rows(axis.BD_MAIN.read_text())[0]
    z = np.asarray(axis.S.arc_to_z(key_points[:, 0], key_points[:, 2], axis.T4.qp_arcs()))
    i = int(np.searchsorted(z, station))
    w = (station - z[i - 1]) / (z[i] - z[i - 1])
    harmonics, curves, twist, checks = [], [], [], []

    def add_harmonics(rotor, source, wind, quantity, mean, h, drift):
        row = dict(rotor=rotor, source=source, wind=wind, quantity=quantity, mean=f"{mean:.8g}")
        for n in range(3):
            row |= {f"re{n + 1}": f"{h[n].real:.8g}", f"im{n + 1}": f"{h[n].imag:.8g}"}
        harmonics.append(row | dict(drift_pct="" if drift is None else f"{100 * drift:.2g}"))

    def on_grid(psi, x):
        a = np.degrees(psi) % 360
        o = np.argsort(a)
        return np.interp(grid, a[o], x[o], period=360)

    def add_curves(rotor, source, uniform, sheared):
        for k, a in enumerate(grid):
            row = dict(rotor=rotor, source=source, azimuth_deg=int(a))
            for q in names:
                known = q in uniform
                row |= {f"{q}_uniform": f"{uniform[q][k]:.6g}" if known else "", f"{q}_increment": f"{sheared[q][k] - uniform[q][k]:.6g}" if known else ""}
            curves.append(row)

    def openfast(folder, flexible):
        t, psi, s, d = rd.read_openfast(scratch / "dyn_shear" / folder / "deck/run.out")
        for q, c in (("flap", "TDxr"), ("edge", "TDyr")):
            s[q] = (1 - w) * d[f"B1N{i:03d}_{c}"] + w * d[f"B1N{i + 1:03d}_{c}"]
        return t, psi, {q: s[q] for q in (names if flexible else names[:2])}, d

    def add_pair(rotor, source, runs):
        last = []
        for wind, (t, psi, s, _) in zip(("uniform", "shear"), runs):
            for q, r in rd.reading(t, psi, s).items():
                add_harmonics(rotor, source, wind, q, r["mean"], r["h"], r["drift"])
            m = rd.window(t, 1)
            last.append({q: on_grid(psi[m], x[m]) / SHEAR_QUANTITIES[q][2] for q, x in s.items()})
        return last

    def add_twist(source, radius, uniform, sheared):
        """Rows from the twist, nose-up positive: (azimuth, twist [time, station])."""
        read_one = lambda p, y: [rd.harmonics(p, y[:, j], 3) for j in range(y.shape[1])]  # noqa: E731
        for r, a, b in zip(radius, read_one(*uniform), read_one(*sheared)):
            d = b[1][0] - a[1][0]
            twist.append(dict(source=source, radius_m=round(float(r), 3), re_deg=f"{d.real:.6f}", im_deg=f"{d.imag:.6f}"))

    # OpenFAST, flexible.
    for source, tail in (("OpenFAST, unsteady", ""), ("OpenFAST, quasi-steady", "_ua0_mu6"), ("OpenFAST, unsteady, step 0.005 s", "_dt005"),
                         ("OpenFAST, unsteady, damping x 6", "_mu6")):
        runs = [openfast(f"of/flex_{k}{tail}", True) for k in "us"]
        pair = add_pair("flexible", source, runs)
        if tail in ("", "_ua0_mu6"):
            add_curves("flexible", source, *pair)
            both = []
            for t, psi, _, d in runs:
                m = rd.window(t, 2)
                both.append((psi[m], np.column_stack([axis.C5.wm_angle_deg(d[f"B1N{k:03d}_RDzr"][m]) for k in range(1, len(z) + 1)])))
            add_twist(source, z + 3.97, *both)

    # This code, flexible. The BEM file counts twist nose-down positive.
    for source, uniform, sheared in (("N20", "l5_twoway/t126/cut_n20-11800099", "dyn_shear/n20-11802573"),
                                     ("N30", "l5_twoway/t126/cut_n30-11800097", "dyn_shear/n30-11802574")):
        runs, both = [], []
        for wind, folder in (("uniform", uniform), ("shear", sheared)):
            root = scratch / folder
            t, psi, s = rd.read_ours(root)
            runs.append((t, psi, {"torque": s["torque"], "thrust": s["thrust"], "flap": s["flap"], "edge": -s["edge_x"]}, None))
            steps = np.arange(6000 - 1580, 6001, 10)  # 159 of the 0.1 s samples: two turns
            strips = np.array([np.loadtxt(root / f"bem_fsi_results/{n / 100:g}/bem_sectional.csv", delimiter=",", skiprows=1, usecols=(0, 3, 16, 17)) for n in steps])
            radius = strips[0, :, 0]
            both.append((rd.OMEGA * steps / 100, -strips[:, :, 1]))
            mean, first = rd.harmonics(both[-1][0], (strips[:, :, 2] * strips[:, :, 3]).sum(axis=1), 3)
            add_harmonics("flexible", source, wind, "pitching moment", mean, first, None)
            log = np.loadtxt(root / "precice-Solid-iterations.log", skiprows=1)
            fails = np.loadtxt(root / "bem_fsi_results/bem_root_failures.csv", delimiter=",", skiprows=1, usecols=(0, 3), ndmin=2)
            late = log[:, 0] * 0.01 > 60 - 2 * rd.PERIOD
            checks.append(dict(run=source, wind=wind, steps=len(log), not_converged=int((log[:, 3] != 1).sum()),
                               not_converged_last_two_turns=int((log[late, 3] != 1).sum()), mean_iterations=round(float(log[late, 2].mean()), 2),
                               last_failure_accepted_s=f"{fails[fails[:, 1] == 1, 0].max(initial=0):.2f}",
                               failures_in_iterations_last_two_turns=int((fails[:, 0] > 60 - 2 * rd.PERIOD).sum())))
        add_curves("flexible", source, *add_pair("flexible", source, runs))
        add_twist(source, radius, *both)

    # The rigid blade: our BEM swept over the azimuth against AeroDyn on a blade of 1000 times the stiffness.
    for source, tail in (("OpenFAST, unsteady", ""), ("OpenFAST, quasi-steady", "_ua0")):
        add_curves("rigid", source, *add_pair("rigid", source, [openfast(f"of/rig_{k}{tail}", False) for k in "us"]))
    for state in ("on", "off"):
        t, psi, s, _ = openfast(f"of_skew/{state}", False)
        for q, r in rd.reading(t, psi, s).items():
            add_harmonics("rigid", f"OpenFAST, quasi-steady, skew correction {state}", "uniform", q, r["mean"], r["h"], r["drift"])
    stored = json.loads((SHEAR / "rigid_ours.json").read_text())
    for wind in ("uniform", "shear"):
        for q in ("torque", "thrust"):
            r = stored[wind][q]
            add_harmonics("rigid", "this code", wind, q, r["mean"], np.array(r["re"]) + 1j * np.array(r["im"]), None)
    d = np.load(SHEAR / "rigid_curves.npz")
    add_curves("rigid", "this code", *({q: on_grid(d[f"ours_{k}_psi"], d[f"ours_{k}_{q}"]) / SHEAR_QUANTITIES[q][2] for q in ("torque", "thrust")}
                                       for k in "us"))
    write("shear_harmonics", harmonics)
    write("shear_curves", curves)
    write("shear_twist", twist)
    write("shear_runs", checks)


def chapter_shear() -> None:
    import json

    import numpy as np

    data = {(r["rotor"], r["source"], r["wind"], r["quantity"]): r for r in read("shear_harmonics")}
    unsteady, quasi = "OpenFAST, unsteady", "OpenFAST, quasi-steady"

    def h(rotor, source, wind, q, n=1):
        r = data[rotor, source, wind, q]
        return complex(float(r[f"re{n}"]), float(r[f"im{n}"]))

    def increment(rotor, source, q):
        return h(rotor, source, "shear", q) - h(rotor, source, "uniform", q)

    def gap(a, b):
        return 100 * (abs(a) / abs(b) - 1), float(np.degrees(np.angle(a / b)))

    def result(*gaps):
        return judge(max(max(abs(a) / SHEAR_TOL[0], abs(p) / SHEAR_TOL[1]) for a, p in gaps), 1.0)

    angle = lambda c: float(np.degrees(np.angle(c)))  # noqa: E731
    names = {unsteady: "unsteady airfoils", quasi: "quasi-steady airfoils"}

    rows = []
    for source in (quasi, unsteady):
        for q in ("torque", "thrust"):
            name, unit, scale = SHEAR_QUANTITIES[q]
            a, b = increment("rigid", "this code", q), increment("rigid", source, q)
            g = gap(a, b)
            rows.append(dict(reference=names[source], quantity=name, unit=unit, openfast=f"{abs(b) / scale:.4g}", this_code=f"{abs(a) / scale:.4g}",
                             amplitude_pct=f"{g[0]:+.2f}", openfast_phase=f"{angle(b):.2f}", this_phase=f"{angle(a):.2f}",
                             phase_deg=f"{g[1]:+.2f}", status=result(g)))
    write("shear_rigid", rows)

    rows = []
    for source, name in (("this code", "this code"), ("OpenFAST, quasi-steady, skew correction off", "OpenFAST, quasi-steady, skewed-wake correction off"),
                         ("OpenFAST, quasi-steady, skew correction on", "OpenFAST, quasi-steady, skewed-wake correction on")):
        t, f = h("rigid", source, "uniform", "torque"), h("rigid", source, "uniform", "thrust")
        rows.append(dict(model=name, torque_MNm=f"{abs(t) / 1e6:.3f}", torque_phase=f"{angle(t):.1f}", thrust_kN=f"{abs(f) / 1e3:.1f}", thrust_phase=f"{angle(f):.1f}"))
    write("shear_skew", rows)

    rows, short = [], []
    for source, label in ((unsteady, "unsteady"), (quasi, "quasi")):
        for q, (name, unit, scale) in SHEAR_QUANTITIES.items():
            b = increment("flexible", source, q)
            a = {m: increment("flexible", m, q) for m in ("N20", "N30")}
            g = {m: gap(v, b) for m, v in a.items()}
            for m in a:  # the first reading of the runs must give the same numbers
                old = json.loads((SHEAR / f"coupled_{m.lower()}.json").read_text())[f"{q}_{label}"]
                if abs(100 * old["amp"] - g[m][0]) > 0.01 or abs(old["phase_deg"] - g[m][1]) > 0.01:
                    raise SystemExit(f"shear, {q}, {m}: the runs do not give the stored reading")
            rows.append(dict(reference=names[source], quantity=name, unit=unit, openfast=f"{abs(b) / scale:.4g}", n20=f"{abs(a['N20']) / scale:.4g}",
                             n30=f"{abs(a['N30']) / scale:.4g}", n20_amplitude_pct=f"{g['N20'][0]:+.2f}", n30_amplitude_pct=f"{g['N30'][0]:+.2f}",
                             n20_phase_deg=f"{g['N20'][1]:+.2f}", n30_phase_deg=f"{g['N30'][1]:+.2f}",
                             status=result(*g.values()) + (", supplementary" if q == "edge" else "")))
    write("shear_flexible", rows)

    rows = []
    for q, (name, unit, scale) in SHEAR_QUANTITIES.items():
        g = gap(increment("flexible", "N30", q), increment("flexible", "N20", q))
        rows.append(dict(quantity=name, amplitude_pct=f"{g[0]:+.2f}", phase_deg=f"{g[1]:+.3f}"))
    write("shear_meshes", rows)

    rows = []
    for source, what in ((f"{unsteady}, step 0.005 s", "time step 0.005 s instead of 0.0025 s"), (f"{unsteady}, damping x 6", "structural damping six times larger")):
        for q, (name, *_) in SHEAR_QUANTITIES.items():
            g = gap(increment("flexible", source, q), increment("flexible", unsteady, q))
            rows.append(dict(change=what, quantity=name, amplitude_pct=f"{g[0]:+.2f}", phase_deg=f"{g[1]:+.2f}"))
    write("shear_reference_checks", rows)

    rows = []
    for source in ("N20", "N30", unsteady, quasi):
        for wind in ("uniform", "shear"):
            rows.append(dict(run=source, wind=wind) | {q: data["flexible", source, wind, q]["drift_pct"] for q in SHEAR_QUANTITIES})
    write("shear_periodicity", rows)

    rows = []
    for q, (name, unit, scale) in SHEAR_QUANTITIES.items():
        row = dict(quantity=name, unit=unit)
        for source, key in ((unsteady, "openfast"), ("N20", "n20"), ("N30", "n30")):
            u, s = (float(data["flexible", source, wind, q]["mean"]) / scale for wind in ("uniform", "shear"))
            row |= {f"{key}_change": f"{s - u:+.3g}", f"{key}_2p": f"{abs(h('flexible', source, 'shear', q, 2)) / scale:.3g}",
                    f"{key}_3p": f"{abs(h('flexible', source, 'shear', q, 3)) / scale:.2g}"}
        rows.append(row)
    write("shear_mean_and_harmonics", rows)

    # Twist: in phase with the thrust of the same model, so that "nose-up when the load rises" has a sign.
    twist, rows = read("shear_twist"), []
    mean_ratio = {q: abs(increment("flexible", "N20", q) / float(data["flexible", "N20", "uniform", q]["mean"])) for q in ("thrust", "torque", "pitching moment")}
    static = (ROOT / "logs/l5_twoway/t133/tables_both_reads.md").read_text()

    def unit_twist(load, station):  # twist under the mean flapwise (F) or edgewise (E) load or pitching moment (M) alone: shell, linear beam
        cells = [c.strip() for c in re.search(rf"^\| {station} \|.*$", static.split(f"\n## {load}\n")[1], re.M).group(0).split("|")]
        return float(cells[3].split("/")[0]), float(cells[4].split("/")[0])

    for station in (0.4, 0.6, 0.8, 0.9, 0.95):
        row = dict(station=station)
        for source, key in (("N20", "n20"), ("N30", "n30"), (unsteady, "openfast"), (quasi, "openfast_quasi")):
            mine = [r for r in twist if r["source"] == source]
            r = np.array([float(x["radius_m"]) for x in mine])
            c = complex(*(np.interp(station * 120.97, r, [float(x[k]) for x in mine]) for k in ("re_deg", "im_deg")))
            load = increment("flexible", source, "thrust")
            row |= {key: f"{abs(c):.3f}", f"{key}_phase": f"{angle(c / load):.0f}"}
        shell, beam = (mean_ratio["thrust"] * f + mean_ratio["torque"] * e for f, e in zip(unit_twist("F", station), unit_twist("E", station)))
        shell_all, beam_all = (v + mean_ratio["pitching moment"] * m for v, m in zip((shell, beam), unit_twist("M", station)))
        rows.append(row | dict(static_shell=f"{shell:+.2f}", static_shell_moment=f"{shell_all:+.2f}", static_beam=f"{beam:+.2f}",
                               static_beam_moment=f"{beam_all:+.2f}"))
    write("shear_twist_stations", rows)

    # The same increment of load on one beam model, linear and nonlinear, beside the coupled beam (in phase with its thrust).
    beam, rows = json.loads((ROOT / "logs/beam_increment/result.json").read_text()), []
    mine = [r for r in twist if r["source"] == quasi]
    r, load = np.array([float(x["radius_m"]) for x in mine]), increment("flexible", quasi, "thrust")
    for station in (0.4, 0.6, 0.8, 0.9, 0.95):
        c = complex(*(np.interp(station * 120.97, r, [float(x[k]) for x in mine]) for k in ("re_deg", "im_deg")))
        linear, nonlinear = (np.interp(station * 120.97 - 3.97, beam["z"], beam[k]["rdzr"]) for k in ("linear", "nonlinear"))
        rows.append(dict(station=station, linear=f"{linear:+.3f}", nonlinear=f"{nonlinear:+.3f}", openfast=f"{(c / load).real * abs(load):+.3f}"))
    write("shear_beam_increment", rows)

    # Twist under the oscillating edgewise load of an unloaded cantilever, its axis moved towards the working shape (tools/edge_torsion_lever.py).
    lever, rows = (ROOT / "logs/shell_shear_sign/edge_torsion_lever.txt").read_text(), []
    for offset, values in re.findall(r"tip offset from the root axis\s+(\S+) m\s+twist \[(.*?)\]", lever):
        rows.append(dict(offset=f"{float(offset):+.1f}") | {f"r{k}": f"{float(v):+.3f}" for k, v in zip((40, 60, 80, 90), values.split(","))})
    write("shear_twist_offset", rows)

    # Our BEM driven by recorded motions of the blade (logs/dyn_shear/replay.py), against the loads of quasi-steady OpenFAST.
    replay, rows = json.loads((SHEAR / "replay.json").read_text()), []
    for key, name in (("rigid", "none, rigid blade"), ("OpenFAST motion", "OpenFAST"), ("our twist, mean and oscillation", "OpenFAST, twist from this code"),
                      ("our flap", "OpenFAST, flapwise motion from this code"), ("our edge", "OpenFAST, edgewise motion from this code"),
                      ("all ours", "this code")):
        row = dict(motion=name)
        for k, q in enumerate(("thrust", "torque")):
            ratio = complex(*replay[key][k]) / complex(*replay["openfast"][q])
            row |= {q: f"{100 * (abs(ratio) - 1):+.1f}", f"{q}_phase": f"{angle(ratio):+.1f}"}
        rows.append(row)
    write("shear_replay", rows)




def chapter_nonlinear() -> None:
    """Twist of the nonlinear shell under the loads of the rated point, beside BeamDyn with the same loads; stable states only."""
    import json

    import numpy as np

    logs = ROOT / "logs/shell_shear_sign"
    runs = {"n20": ("half", "full"), "n30": ("main", "main2", "direct3", "full", "full2", "full3", "full4")}
    at = lambda x, r, v: float(np.interp(x, r, v))  # noqa: E731
    # The beam integrated directly (tools/beam_arbiter.py): the change of the twist free of the error of BeamDyn's polynomial.
    arbiter = json.loads((logs / "beam_arbiter.json").read_text())
    exact = lambda kind, load, x: at(x, arbiter["profile"]["r_R"], arbiter["profile"]["loads"][f"{load:g}"][f"{kind}_change"])  # noqa: E731
    rows, mean, curves = [], [], []
    for mesh, names in runs.items():
        for name in names:
            path = logs / f"shell_{mesh}_{name}.json"
            d = json.loads(path.read_text()) if path.exists() else {"states": []}
            for q in d["states"]:
                load = round(q["load"], 4)
                b = json.loads((logs / f"beam_w0_E{'' if load == 1 else f'_m{load:g}'}.json").read_text())
                r = (np.array(b["z"]) + 3.97) / 120.97
                for x in (0.4, 0.6, 0.7, 0.8, 0.9):
                    sl, sn, bl, bn = at(x, d["r_R"], d["linear"]["E"]), at(x, d["r_R"], q["E"]), at(x, r, b["rdzr"]["linear"]), at(x, r, b["rdzr"]["nonlinear"])
                    rows.append({"mesh": mesh.upper(), "load_pct": f"{100 * load:g}", "station": x, "shell_linear": f"{sl:+.4f}", "shell_nonlinear": f"{sn:+.4f}",
                                 "beam_linear": f"{bl:+.4f}", "beam_nonlinear": f"{bn:+.4f}", "change_ratio": f"{(sn - sl) / (bn - bl):.2f}",
                                 "change_exact": f"{exact('edge', load, x):+.4f}", "ratio_exact": f"{(sn - sl) / exact('edge', load, x):.2f}"})
                if load >= 0.75:
                    for x in np.arange(0.2, 0.951, 0.025):
                        curves.append({"mesh": mesh.upper(), "load_pct": f"{100 * load:g}", "station": f"{x:.3f}", "shell_linear": f"{at(x, d['r_R'], d['linear']['E']):.4f}",
                                       "shell_nonlinear": f"{at(x, d['r_R'], q['E']):.4f}", "beam_linear": f"{at(x, r, b['rdzr']['linear']):.4f}",
                                       "beam_nonlinear": f"{at(x, r, b['rdzr']['nonlinear']):.4f}"})
    for q in json.loads((logs / "mean_twist.json").read_text())["rows"]:
        mesh, name = q["run"].split("_")
        if name in runs[mesh]:
            mean.append({"mesh": mesh.upper(), "load_pct": f"{100 * round(q['load'], 4):g}", "station": q["station"],
                         **{k: f"{q[k]:+.2f}" for k in ("shell_linear", "shell_nonlinear", "beam_linear", "beam_nonlinear")},
                         "change_ratio": f"{(q['shell_nonlinear'] - q['shell_linear']) / (q['beam_nonlinear'] - q['beam_linear']):.2f}",
                         "ratio_exact": f"{(q['shell_nonlinear'] - q['shell_linear']) / exact('mean', round(q['load'], 4), q['station']):.2f}"})
    spread = []
    for mesh, suffix in (("N20", ""), ("N30", "_n30")):
        d = json.loads((logs / f"outboard_check{suffix}.json").read_text())
        for load in ("0.5", "0.75", "1"):
            if f"{load}|skin" not in d:
                continue
            b = json.loads((logs / f"beam_w0_E{'' if load == '1' else '_m' + load}.json").read_text())
            r = (np.array(b["z"]) + 3.97) / 120.97
            for x in (0.6, 0.8, 0.9):
                new = {k: at(x, d["r_R"], d[f"{load}|{k}"]["twist"]) for k in ("caps", "skin")}
                old = {k: at(x, d["r_R"], d[f"0|{k}"]["twist"]) for k in ("caps", "skin")}
                change = exact("edge", float(load), x)
                spread.append({"mesh": mesh, "load_pct": f"{100 * float(load):g}", "station": x, "caps": f"{new['caps']:+.4f}", "skin": f"{new['skin']:+.4f}",
                               "beam": f"{at(x, r, b['rdzr']['nonlinear']):+.4f}", "beam_change": f"{change:+.4f}", "caps_ratio": f"{(new['caps'] - old['caps']) / change:.2f}",
                               "skin_ratio": f"{(new['skin'] - old['skin']) / change:.2f}"})
            for c in curves:
                if c["mesh"] == mesh and c["load_pct"] == f"{100 * float(load):g}":
                    c["shell_skin"] = f"{at(float(c['station']), d['r_R'], d[f'{load}|skin']['twist']):.4f}"

    # Why: the same march with the skin behind the webs made too stiff to buckle, and the linear blade with sections that keep their shape
    # (tools/shear_mechanism_check.py). Changes are nonlinear minus linear, each from its own linear value.
    cause, origin = [], []
    for mesh, suffix in (("N20", ""), ("N30", "_n30")):
        stiff = json.loads((logs / f"mechanism_aft_{mesh.lower()}.json").read_text())
        built = json.loads((logs / f"outboard_check{suffix}.json").read_text())
        r = stiff["r_R"]
        per_load = at(0.9, r, stiff["linear"]["as built"]["E_skin"]) / at(0.9, built["r_R"], built["0|skin"]["twist"])  # one is for the whole load, the other for its oscillation
        march = {}  # sections that keep their shape, with the mean load on the caps (held) and on the skin (heldskin)
        for mode in ("held", "heldskin"):
            path = logs / f"mechanism_{mode}_{mesh.lower()}.json"
            d = json.loads(path.read_text()) if path.exists() else {"states": []}
            for q in d["states"]:
                march[mode, q["load"]] = (d["r_R"], q["change"], (np.array(q["E_skin"]) - np.array(d["linear"]["with layer"]["E_skin"])) / per_load)
        for q in stiff["states"]:
            load = q["load"]
            edge = exact("edge", load, 0.9)
            row = {"mesh": mesh, "load_pct": f"{100 * load:g}", "negative": q["negative"], "mean_stiff": f"{at(0.9, r, q['change']):+.3f}",
                   "edge_stiff": f"{(at(0.9, r, q['E_skin']) - at(0.9, r, stiff['linear']['with layer']['E_skin'])) / per_load / edge:.2f}", "mean_built": "", "mean_beam": f"{exact('mean', load, 0.9):+.3f}", "edge_built": "",
                   "mean_held": "", "edge_held": ""}
            if f"{load:g}|skin" in built:
                row["edge_built"] = f"{(at(0.9, built['r_R'], built[f'{load:g}|skin']['twist']) - at(0.9, built['r_R'], built['0|skin']['twist'])) / edge:.2f}"
            if ("heldskin", load) in march:
                x, m, e = march["heldskin", load]
                row["mean_held"], row["edge_held"] = f"{at(0.9, x, m):+.3f}", f"{at(0.9, x, e) / edge:.2f}"
            for m in json.loads((logs / "mean_twist.json").read_text())["rows"]:
                run_mesh, name = m["run"].split("_")
                if run_mesh == mesh.lower() and name in runs[run_mesh] and abs(m["load"] - load) < 1e-3 and m["station"] == 0.9:
                    row["mean_built"] = f"{m['shell_nonlinear'] - m['shell_linear']:+.3f}"
            cause.append(row)
        for q in stiff["states"]:
            if q["load"] not in ((0.5, 1.0) if mesh == "N20" else (0.5,)):
                continue
            for x in (0.25, 0.4, 0.6, 0.8, 0.9):
                ref = exact("mean", q["load"], x)
                row = {"mesh": mesh, "load_pct": f"{100 * q['load']:g}", "station": x, "beam": f"{ref:+.3f}", "shell": f"{at(x, r, q['change']):+.3f}"}
                for mode in ("held", "heldskin"):
                    row[mode] = f"{at(x, *march[mode, q['load']][:2]):+.3f}" if (mode, q["load"]) in march else ""
                row["edge_ratio"] = f"{at(x, march['heldskin', q['load']][0], march['heldskin', q['load']][2]) / exact('edge', q['load'], x):.2f}" if ("heldskin", q["load"]) in march else ""
                origin.append(row)
    resolution = [{"model": f"BeamDyn, order {order}" + (", as in the reference" if order == "10" else ""), "values": d} for order, d in arbiter["beamdyn"].items() if order != "6"]
    resolution.append({"model": "integrated directly", "values": arbiter["direct"]["301"]})
    write("beam_resolution", [{"model": e["model"]} | {f"{k}_{x:g}": f"{at(x, arbiter['stations'], v):{f}}" for x in (0.6, 0.8, 0.9)
                               for k, v, f in (("linear", e["values"]["mean_linear"], "+.2f"), ("mean", e["values"]["loads"]["1"]["mean_change"], "+.3f"), ("edge", e["values"]["loads"]["1"]["edge_change"], "+.4f"))} for e in resolution])
    write("nonlinear_cause", cause)
    write("nonlinear_origin", origin)

    # Linear response to the loads of the coupled runs, with the blade as it is and with sections that keep their shape (tools/tip_twist_shape_check.py).
    shape, wave = [], []
    for mesh in ("n20", "n30"):
        d = json.loads((logs / f"tip_shape_{mesh}.json").read_text())
        name = mesh.upper()
        x = np.array(d["radius_m"]) / 120.97
        for k, r in enumerate(x):
            if d["mean"]["run, box"][k] is None:
                continue
            shape.append({"mesh": name, "station": f"{r:.3f}"} | {key.replace(", ", "_").replace(" ", "_"): f"{v[k]:+.3f}" for key, v in d["mean"].items()})
            wave.append({"mesh": name, "station": f"{r:.3f}", "run": f"{d['oscillation']['run, stored field'][k]:.3f}", "built": f"{d['oscillation']['as built'][k]:.3f}",
                         "held": f"{d['oscillation']['held in shape'][k]:.3f}"})
    write("section_shape_mean", shape)
    write("section_shape_wave", wave)
    near = lambda rows, stations: [min((r for r in rows if r["mesh"] == m), key=lambda r: abs(float(r["station"]) - s)) for m in ("N20", "N30") for s in stations]  # noqa: E731
    write("section_shape_root", near(shape, (0.15, 0.19, 0.23, 0.6, 0.8)))
    write("section_shape_tip", near(wave, (0.6, 0.8, 0.96, 0.99, 1.0)))
    write("nonlinear_spread", [r for r in spread if float(r["load_pct"]) >= 75])
    write("nonlinear_edge", rows)
    write("nonlinear_edge_span", curves)
    write("nonlinear_mean", mean)
    write("nonlinear_edge_high", [r for r in rows if float(r["load_pct"]) >= 50 and r["station"] in (0.6, 0.8, 0.9)])
    write("nonlinear_mean_high", [r for r in mean if float(r["load_pct"]) >= 75 and r["station"] in (0.6, 0.8, 0.9)])


def chapter_other_studies() -> None:
    """Published results for the same or similar blades. Each was read in the source named in chapter 9; our own values come from the current data."""
    write("other_studies", [dict(zip(("difference", "study", "reports", "verdict"), row, strict=True)) for row in OTHER_STUDIES])
    write("fluid_or_structure", [dict(zip(("changed", "codes", "twist", "edge"), row, strict=True)) for row in FLUID_OR_STRUCTURE])
    own = {(r["state"], r["mode"]): r for r in read("blade_modes")}
    modes = ("1st flap", "1st edge", "2nd flap", "2nd edge", "1st torsion")
    keys = ("flap_1", "edge_1", "flap_2", "edge_2", "torsion_1")
    rows = [("this code, shell", *(own["parked", m]["shell_hz"] for m in modes)), ("BeamDyn, reference of chapter 3", *(own["parked", m]["beamdyn_hz"] for m in modes)), *PUBLISHED_HZ]
    write("published_frequencies", [dict(source=n, **{k: f"{float(v):.3f}" for k, v in zip(keys, values, strict=True)}) for n, *values in rows])


PUBLISHED_HZ = (
    ("BeamDyn, Rinker et al. (2020)", 0.517, 0.630, 1.603, 1.964, 4.694),
    ("HAWC2, Rinker et al. (2020)", 0.521, 0.619, 1.559, 1.933, 4.475),
    ("HAWC2, Li et al. (2023)", 0.512, 0.692, 1.509, 2.120, 4.314),
    ("nonlinear beam, Ma, Li et al. (2025)", 0.523, 0.665, 1.475, 2.124, 4.072),
    ("3D model, Lu et al. (2022)", 0.555, 0.642, 1.598, 1.925, 3.911),
    ("3D model, Zhang et al. (2023)", 0.465, 0.547, 1.452, 1.671, 4.295),
)
# Read from figures 4.8 and 4.9 of the Task 47 report: twist 110 m and edgewise deflection 118 m from the rotor axis (EllipSys3D twist: +-0.02 deg).
FLUID_OR_STRUCTURE = (
    ("only the fluid", "BeamDyn (IWES): BEM, then free-vortex wake", "-1.64 and -1.64", "0.69 and 0.76"),
    ("only the fluid", "HAWC2 (DTU): BEM, then BEM with a near-wake model", "-2.32 and -2.32", "0.67 and 0.67"),
    ("the fluid; both structures are multibody, of the same group", "DTU: HAWC2 with BEM, then EllipSys3D (CFD)", "-2.32 and -2.16", "0.67 and 0.65"),
    ("code, structure, blade input and user, all with BEM", "all BEM codes that model torsion", "-1.64 to -2.61", "0.55 to 0.83"),
)
OTHER_STUDIES = (
    ("In wind shear, oscillating thrust and flap are too large; means are good", "Gözcü and Verelst (2020): two 10 MW turbines, HAWC2",
     "at the worst station of the more flexible turbine the linear model overestimates the fatigue moment by 24 % in flap and 26 % edgewise, by 9 % and 5 % on the other; it underestimates torsion; power and thrust hardly change", "**supports** for flap. It gives no fatigue value for thrust"),
    ("same", "Ma, Peng et al. (2024): DTU 10 MW", "the linear beam *underestimates* flap and edge fatigue moments at the root by 7 % to 8 %",
     "**contradicts**. Their linear beam does not couple bending and torsion at all, a different simplification from ours"),
    ("Flexibility costs 1.7 points less power than in Zhou et al., who use a vortex wake", "Trigaux et al. (2024): this turbine at 9 m/s, one beam model, three kinds of aerodynamics",
     "the power coefficient falls by 1.8 % with BEM, 5.0 % with a vortex wake and 5.5 % with an actuator line. Their reason: BEM predicts less change of the axial induction when the blade bends out of the rotor plane",
     "**suggests a cause**, no more. Their rigid rotor gives less power with BEM than with a vortex wake, ours gives more than Zhou et al.; IEA Wind Task 47 finds a loss of 3 % at most; and our own test with a vortex wake was not conclusive"),
    ("Edgewise tip deflection 14.7 % larger than in Zhou et al.", "IEA Wind Task 47 (2025): this turbine at 7.5 m/s", "the codes give 0.35 m to 0.86 m at the tip; most of those with a linear modal blade are among the lowest",
     "**context only**. The quantity depends strongly on the model and the blade data"),
    ("Section twist 0.5 to 0.8 deg from OpenFAST", "IEA Wind Task 47 (2025)", "codes with torsion give -1.9 to -3.1 deg at the tip and about -1.2 to -2.0 deg at 0.8 R",
     "**context only**. The codes disagree by more than our difference; that does not make ours right"),
    ("Under a tip moment the shell twists 18 % more than the beam, on average along the span", "Tavares et al. (2022): 43 m blade", "under a tip moment, shells on the middle surface, like ours, twist 11 % (quadratic elements) to 19 % (linear) more than solids. Shells on the outer surface twist 30 % to 35 % more, mostly because the software makes the drilling rotation too soft. With the thickness of the solid model corrected, 5 % to 12 % remain for the middle surface (our arithmetic; the paper states 5 %)",
     "**supports** the direction. Their reference is a solid model, ours is a beam"),
    ("same", "Camarena and Anderson (2025): 100 m blade", "under a distributed load and large deflection, shells on the outer surface twist 24 % *less* than solid elements, already on the refined mesh; the beam is within 5.6 %",
     "**contradicts** the direction, and warns against shells where torsion matters"),
    ("same", "Antunes et al. (2024): 12.6 m blade", "under pure torsion beam, shell and solid agree within 0.1 to 0.2 deg at the tip; the first torsion frequency of the beam is about 15 % higher than that of the solid model",
     "**against us** for the static twist, for us in the frequency"),
    ("same", "two 3D models of this blade: Lu et al., quoted by Ma, Li et al. (2025), and Zhang et al. (2023)", "first torsion mode at 3.91 Hz (Lu et al.) and at 4.30 Hz (Zhang et al.); beams give 4.07 to 4.69 Hz", "**mixed**: ours is at 3.87 Hz, near the first and 10 % below the second"),
    ("Shell and beam twist differently along the span under a real load", "Antunes et al. (2024): 12.6 m blade", "over part of the span the twist of shells and solids varies in the opposite direction to the beam; deflections agree. The cause is not settled; they suspect abrupt changes of the structure and 3D effects",
     "the same symptom"),
    ("The reference beam treats each section as part of a prismatic beam", "Bertolini et al. (2019)", "taper couples bending and shear; prismatic sections miss it and give wrong shear stresses",
     "**supports** that such sections miss effects of taper; it does not show the effect on twist. Camarena and Anderson see no harm from it in the twist of their blade"),
    ("A thin trailing panel moves far more than the box, and buckles", "Eder et al. (2015): three 34 m blades **tested to failure**", "strong waves (buckling) of the trailing edge at about half the load; measurements and simulations show them growing from low load, faster than the load, because of geometric nonlinearity",
     "**supports** that trailing panels deform locally and nonlinearly. The report describes growing waves, not a sudden jump"),
    ("same", "Haselbach (2017): the same kind of blade, with test data", "a model of shells alone gives much larger waves than measured; with the glue joint as solid elements they are about right",
     "**against us**. Our blade has no glue, because its file places none, so our panel is probably too free"),
)


def chapter_summary() -> None:
    e, s = read("elements_summary"), read("solver_summary")

    def top(rows, key):
        return max((abs(float(r[key])) for r in rows))

    fails = lambda rows: sum(r["status"] == "FAIL" for r in rows)  # noqa: E731
    sec, st, mo = read("blade_sections"), read("blade_static"), read("blade_modes")
    cc, sch = read("blades_vs_calculix"), read("aero_rotor")
    aero = [r for r in sch if r["set"] in ("steady", "schedule", "yaw or shear")]
    an = read("analytic_divergence")
    son = read("blades_vs_sonata")
    coarse = [dict(r, status=judge(float(r["error_pct"]), 5.0)) for r in read("elements_convergence")
              if r["element"] == "MITC4+" and r["mesh"] == "regular" and int(r["elements_per_side"]) <= 8]
    other = [r for r in read("blades_vs_deck") if r["blade"] != "IEA-15"]
    tor = [r for r in read("blades_torsion") if (r["blade"], r["mesh"]) in (("IEA-15", "N20"), ("IEA-22", "N20"), ("IEA-3.4", "N40"))]
    wis = read("aero_vs_wisdem")
    aero_worst = max(top(aero, "thrust_error_pct"), top(aero, "torque_error_pct"))
    wis_worst = top(wis, "error_pct")
    co = [r for r in read("coupled_openfast") if r["rotor"] == "flexible"]
    tw = [r for r in read("coupled_twist_stations") if r["status"] != "not judged"]
    zh = read("coupled_zhou")

    def both(rows):  # the two meshes
        return max(top(rows, "n20_error_pct"), top(rows, "n30_error_pct"))

    sr, sf = read("shear_rigid"), read("shear_flexible")

    def sheared(rows, reference):  # amplitude and phase of each reading: number, failures, worst amplitude, worst share of a tolerance
        keys = [(a, t) for k in ("n20", "n30") for a, t in ((f"{k}_amplitude_pct", SHEAR_TOL[0]), (f"{k}_phase_deg", SHEAR_TOL[1]))]
        keys = keys if "n20" in rows[0] else [("amplitude_pct", SHEAR_TOL[0]), ("phase_deg", SHEAR_TOL[1])]
        mine = [r for r in rows if r["reference"] == reference and "supplementary" not in r["status"]]
        share = [max(abs(float(r[a])) / ta, abs(float(r[p])) / tp) for r in mine for (a, ta), (p, tp) in zip(keys[::2], keys[1::2])]
        worst = max(abs(float(r[a])) for r in mine for a, _ in keys[::2])
        n = sum(x > 1 for x in share)
        return len(share), worst, f"{n} of {len(share)} fail" if n else "pass", max(share)

    shear = [sheared(sr, "quasi-steady airfoils"), sheared(sr, "unsteady airfoils"), sheared(sf, "unsteady airfoils")]

    rot = [r for r in read("analytic_rotation") if r["mesh"] == "240 x 12"]
    out = [
        ("1", "Shell elements", "published benchmarks, closed forms", sum(int(r["comparisons"]) for r in e),
         top(e, "worst_error_pct"), "5 or less", "pass" if not fails(e) else "FAIL"),
        ("1", "Curved shells on coarse meshes, 4 and 8 elements per side", "published element", len(coarse), top(coarse, "error_pct"), "5",
         f"{fails(coarse)} of {len(coarse)} fail"),
        ("2", "Linear solver and laminates", "closed forms, CalculiX", sum(int(r["comparisons"]) for r in s),
         top(s, "worst_error_pct"), "5 or less", "pass" if not fails(s) else "FAIL"),
        ("3", "Blade against a second shell code, three blades", "CalculiX, same mesh", len(cc), top(cc, "error_pct"), "1",
         f"{fails(cc)} of {len(cc)} fail"),
        ("3", "Blade sections, IEA 15 MW", "BeamDyn deck", len(sec), top(sec, "error_pct"), "5", f"{fails(sec)} of {len(sec)} fail"),
        ("3", "Blade deflections, IEA 15 MW", "BeamDyn", len(st), top(st, "error_pct"), "5", f"{fails(st)} of {len(st)} fail"),
        ("3", "Blade torsion under a tip moment, three blades", "BeamDyn decks", 3, top(tor, "error_pct"), "5",
         f"{fails(tor)} of {len(tor)} fail"),
        ("3", "Blade frequencies, IEA 15 MW", "BeamDyn", len(mo), top(mo, "error_pct"), "5",
         f"{fails(mo)} of {len(mo)} fail"),
        ("3", "IEA 22 MW and 3.4 MW blades: mass, modes, deflections", "their BeamDyn decks", len(other), top(other, "error_pct"), "5",
         f"{fails(other)} of {len(other)} fail"),
        ("3", "Deflections of the three blades", "BeamDyn with SONATA sections", len(son),
         max(min(abs(float(r["with_adhesive_pct"])), abs(float(r["without_adhesive_pct"]))) for r in son), "5",
         f"{fails(son)} of {len(son)} fail"),
        ("4", "Rigid rotor, thrust and torque", "OpenFAST AeroDyn", 2 * len(aero), round(aero_worst, 2), "1.5", "pass"),
        ("4", "Rigid rotor, performance table", "WISDEM (same method, not independent)", len(wis), round(wis_worst, 2), "5",
         "agrees, not counted as validation"),
        ("5", "Rotating beam, frequencies", "beam equation", len(rot), top(rot, "frequency_error_pct"), "2", "pass"),
        ("5", "Torsional divergence, two-way", "closed form", len(an), top(an, "tip_error_pct"), "2 to 10", "pass"),
        ("6", "Coupled rotor: power, torque, thrust, tip deflections", "OpenFAST with BeamDyn", 2 * len(co), both(co), "5",
         f"{2 * fails(co)} of {2 * len(co)} fail"),
        ("6", "Coupled rotor: section twist at 0.6 and 0.8 R", "OpenFAST with BeamDyn", 2 * len(tw), both(tw), "5", f"{2 * fails(tw)} of {2 * len(tw)} fail"),
        ("6", "Coupled and rigid rotor, no tilt or cone, with weight", "Zhou et al. 2025", 2 * len(zh), both(zh), "5",
         f"{2 * fails(zh)} of {2 * len(zh)} fail"),
        ("7", "Rigid blade in wind shear, one airfoil model", "AeroDyn, quasi-steady airfoils", *shear[0][:2], "5 and 2.9 deg", shear[0][2]),
        ("7", "Rigid blade in wind shear, different airfoil models", "AeroDyn, unsteady airfoils", *shear[1][:2], "5 and 2.9 deg", f"{shear[1][2]}, by phase"),
        ("7", "Coupled rotor in wind shear: oscillating torque, thrust, flap", "OpenFAST, unsteady airfoils", *shear[2][:2], "5 and 2.9 deg", shear[2][2]),
    ]
    # Checks whose tolerance is itself the expected discretisation error, or round-off, are left out of the closest approach.
    def closest(rows):
        return max(int(r["closest_to_limit_pct"]) for r in rows if float(r["tolerance_pct"]) > 0.1) / 100

    share = {0: closest(e), 2: closest(s),
             13: max(abs(float(r["tip_error_pct"])) / float(r["tolerance_pct"]) for r in an)}
    share |= {len(out) - 3 + k: s[3] for k, s in enumerate(shear)}
    out = [(*r, round(share.get(i) or r[4] / float(r[5]), 2)) for i, r in enumerate(out)]
    keys = ("level", "what", "reference", "comparisons", "worst_error_pct", "tolerance_pct", "status", "worst_share_of_tolerance")
    write("summary", [dict(zip(keys, r)) for r in out])


# --- data along the span, from the stored runs --------------------------------------------------------------------------------
def from_logs() -> None:
    """Station-by-station results of the stored blade runs (``logs/``, not in the repository): only needed to refresh the CSVs."""
    import json
    import os

    import numpy as np

    logs = ROOT / "logs"
    rows = []

    def add(blade, quantity, length, z, shell, ref):
        for a, b, c in zip(z, shell, ref):
            rows.append(dict(blade=blade, quantity=quantity, z_m=round(float(a), 3), span_fraction=round(float(a) / length, 4),
                             shell=f"{b:.5g}", reference=f"{c:.5g}", ratio=round(float(b) / float(c), 4)))

    for blade, folder in (("IEA-15", "iea15"), ("IEA-22", "iea22"), ("IEA-3.4", "iea34")):
        d = json.loads((logs / f"l3xm/{folder}/N20/ei_sonata/result.json").read_text())
        for q in ("flap", "edge"):
            add(blade, f"{q}wise bending stiffness, N m2", d["blade_length_m"], d["z_m"], d["ei"]["shell"][q], d["ei"]["deck_lc"][q])
    raw = json.loads((logs / "l3v2/sections/shell_s1_raw.json").read_text())
    add("IEA-15", "axial stiffness, N", 117.0, raw["z"], raw["ea"], raw["ea_bd"])
    add("IEA-15", "mass per length, kg/m", 117.0, raw["z_mass"], raw["mass"], raw["mass_bd"])
    d = np.load(logs / "l3v2/p7w80/N20/decompose_N20.npz")
    add("IEA-15", "torsional stiffness, N m2", 117.0, d["z_eg"], d["gj_shell"], d["gj_lc"])
    write("blade_span_stiffness", rows)

    ccx = np.load(logs / "l3v2/p7w80/N20/ccx_N20.npz")
    beamdyn = json.loads((logs / "l3v2/p7w80/N20/bd_N20.json").read_text())["variants"]["deck"]["theta_about_tangent_deg"]
    rows = []
    for mesh in ("N15", "N20", "N30"):
        d = np.load(logs / f"l3v2/p7w80/{mesh}/decompose_{mesh}.npz")
        shell, beam = d["th_s7"], d["th_ref66"]
        for i, z in enumerate(d["z"]):
            if beam[i] <= 1e-9:
                continue
            valid = z <= 111.2  # the integral of the deck stiffness stops there: the last deck station is degenerate
            rows.append(dict(mesh=mesh, z_m=round(float(z), 3), shell_deg=f"{shell[i]:.5g}",
                             calculix_deg=f"{ccx['th_ccx'][i]:.5g}" if mesh == "N20" else "",
                             beam_deg=f"{beam[i]:.5g}" if valid else "", beamdyn_deg=f"{beamdyn[i]:.5g}" if mesh == "N20" else "",
                             ratio=round(float(shell[i] / beam[i]), 4) if valid else "",
                             ratio_beamdyn=round(float(shell[i] / beamdyn[i]), 4) if mesh == "N20" else "",
                             local_stiffness_ratio=round(float((beam[i] - beam[i - 1]) / (shell[i] - shell[i - 1])), 4) if valid else ""))
    write("blade_span_twist", rows)

    # Last five metres: the shell averaged over slices of 0.5 m, against every BeamDyn output node there.
    # The displacements are in the solver's node order, so the coordinates must come from the same model, not from the mesh cache.
    os.environ["V2_BLADE_CHORD_DIVISIONS"] = "20"
    sys.path.insert(0, str(ROOT))
    from tests.support.v2_blade import build_v2_blade

    fields = np.load(Path(os.environ["SCRATCH"]) / "tmp/l3xm/iea15/N20/shell_static_fields.npz")
    mesh = build_v2_blade(0.25, skin_reference="mid")
    mesh = next(m for m in (mesh if isinstance(mesh, tuple) else (mesh,)) if hasattr(m, "coords_array"))
    nodes = np.asarray(mesh.coords_array)
    near = np.abs(nodes[:, 2] - 114.845) < 0.25
    station = float(fields["LC4"][near, 1].mean())
    if len(nodes) != len(fields["LC4"]) or abs(station / 8.235775 - 1) > 0.005:
        raise SystemExit(f"the mesh does not match the stored displacements (114.8 m: {station:.4f} m, stored test value 8.2358 m)")
    rows = []
    for lc in LOADS:
        bd = json.loads((ROOT / f"tests/IEA15MW/bd_static/{lc}-p60-s0.0001-nodes/result.json").read_text())["nodes"]
        k, key = (0, "linear_shell_ux_m") if lc == "LC3" else (1, "linear_shell_uy_m")
        for n in bd:
            near = np.abs(nodes[:, 2] - n["z"]) < 0.25
            shell = float(fields[lc][near, k].mean())
            rows.append(dict(load=LOADS[lc], z_m=round(n["z"], 3), shell_m=round(shell, 4), beamdyn_m=round(n[key], 4),
                             error_pct=round(pct(shell, n[key]), 2)))
    write("blade_tip_region", rows)


# --- repeated measurements ---------------------------------------------------------------------------------------------
def pytest_output(*nodes: str) -> str:
    cmd = [sys.executable, "-m", "pytest", "-q", "-s", "-p", "no:cacheprovider", *nodes]
    run = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True)
    if run.returncode:
        raise SystemExit(run.stdout[-3000:] + run.stderr[-2000:])
    return run.stdout


def rerun() -> None:
    sys.path.insert(0, str(ROOT))
    rows = []
    for element, file in (("MITC3+", "test_mitc3_benchmarks"), ("MITC4+", "test_large_rotation_benchmarks")):
        path = f"tests/validation/benchmarks/{file}.py"
        text = pytest_output(path)
        for lam, q, e, unit, tol in re.findall(rf"λ=([\d.]+)π (\w)_tip vs .*?: ({NUM})(%| m) \(bound: ({NUM})", text):
            rows.append((element, "load path", float(lam), q, e, unit, tol, path + "::test_equilibrium_path"))
        for q, e, unit, tol in re.findall(rf"full-circle (\w)_tip.*? vs .*?: ({NUM})(%| m) \(bound: ({NUM})", text):
            rows.append((element, "ten elements", 2.0, q, e, unit, tol, path + "::test_simo_vu_quoc_rollup_360"))
    write("large_rotation", [dict(
        element=a, path=p, angle_deg=round(180 * lam), quantity="axial displacement" if q == "u" else "transverse displacement",
        error=float(e), error_unit="%" if u == "%" else "m", tolerance=float(tol), status=judge(float(e), float(tol)), test=t)
        for a, p, lam, q, e, u, tol, t in rows])

    text = pytest_output("tests/validation/fsi_analytic/test_case3_static_flow.py")
    rows = []
    e = grab(text, rf"tip: measured {NUM} closed {NUM} \(({SIGNED})%\)")
    rows.append(dict(case="no feedback", q_ratio=0.4, tip_error_pct=round(e[0], 2), tolerance_pct=2.0, amplification="",
                     amplification_closed_form="", status=judge(e[0], 2.0)))
    for r, e, a, b, tol in re.findall(
            rf"two-way q/q_D=([\d.]+): iterations \d+, tip {NUM} vs closed {NUM} \(({SIGNED})%\), .*?amplification ([\d.]+) vs "
            rf"([\d.]+) .*?band ([\d.]+)%", text):
        rows.append(dict(case="with feedback", q_ratio=float(r), tip_error_pct=round(float(e), 2), tolerance_pct=float(tol),
                         amplification=float(a), amplification_closed_form=float(b), status=judge(float(e), float(tol))))
    e, a, b, tol = grab(text, rf"sign check .*?tip {NUM} vs closed {NUM} \(({SIGNED})%\), .*?amplification ([\d.]+) vs ([\d.]+); band ([\d.]+)%")
    rows.append(dict(case="with feedback, lift behind the axis", q_ratio=0.6, tip_error_pct=round(e, 2), tolerance_pct=tol,
                     amplification=a, amplification_closed_form=b, status=judge(e, tol)))
    write("analytic_divergence", rows)
    rerun_profiles()
    rerun_aero()


# Ko et al. 2017, displacement over the reference solution for 4, 8, 16, 32 and 64 elements per side.
PUBLISHED = {
    ("Scordelis-Lo roof", "regular", "MITC4+"): (1.048, 1.005, 0.9973, 0.9958, 0.9960),
    ("Scordelis-Lo roof", "regular", "MITC4"): (0.9432, 0.9726, 0.9886, 0.9936, 0.9955),
    ("Scordelis-Lo roof", "regular", "MITC3+"): (0.6695, 0.8577, 0.9550, 0.9851, 0.9932),
    ("Scordelis-Lo roof", "distorted", "MITC4+"): (1.040, 0.9973, 0.9942, 0.9948, 0.9957),
    ("Scordelis-Lo roof", "distorted", "MITC4"): (0.9389, 0.9607, 0.9831, 0.9919, 0.9949),
    ("Scordelis-Lo roof", "distorted", "MITC3+"): (0.7982, 0.9223, 0.9757, 0.9909, 0.9948),
    ("Pinched cylinder", "regular", "MITC4+"): (0.3904, 0.7548, 0.9313, 0.9878, 1.005),
    ("Pinched cylinder", "regular", "MITC4"): (0.3788, 0.7469, 0.9286, 0.9871, 1.005),
    ("Pinched cylinder", "regular", "MITC3+"): (0.4074, 0.7681, 0.9308, 0.9847, 1.002),
    ("Pinched cylinder", "distorted", "MITC4+"): (0.3793, 0.7535, 0.9321, 0.9886, 1.005),
    ("Pinched cylinder", "distorted", "MITC4"): (0.3751, 0.7498, 0.9308, 0.9882, 1.005),
    ("Pinched cylinder", "distorted", "MITC3+"): (0.4088, 0.7237, 0.8986, 0.9734, 0.9992),
}


def rerun_profiles() -> None:
    """Refinement series of the two curved benchmarks, and the twist along the span of the divergence case."""
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve

    import tests.validation.benchmarks.test_ko2017_performance as k
    import tests.validation.fsi_analytic.test_case3_static_flow as flow

    def displacement(problem, n, distorted, triangular):
        roof = problem.startswith("Scordelis")
        radius, angle, t, mat, ref = (25.0, 40.0, 0.25, k.MAT_SC, 0.3024) if roof else (300.0, 90.0, 3.0, k.MAT_CYL, 1.8248e-5)
        geometry = dict(radius=radius, length=radius, angle_deg=angle, nx=n, ny=n)
        # The published triangle meshes are cut along opposite diagonals in the two problems.
        mesh = k._build_cylindrical_patch(**geometry, triangular=triangular, other_diagonal=triangular and not roof)
        if distorted:
            k._distort_cylindrical_patch(mesh, **geometry, roof=roof)
        nodes = sorted(mesh.nodes, key=lambda a: a.id)
        index = {a.id: i for i, a in enumerate(nodes)}
        connectivity = [[index[a.id] for a in e.nodes] for e in mesh.elements]
        asm = k.PyMeshAssembler(node_coords=np.array([a.coords[:3] for a in nodes], float), connectivity=connectivity,
                                elem_types=[len(c) for c in connectivity],
                                materials=[k._material_dict(mat, t)] * len(connectivity))
        i, j, v = asm.assemble_k()
        size = 6 * len(nodes)
        stiffness = coo_matrix((v, (i, j)), shape=(size, size)).tocsr()
        if roof:
            load = k._gravity_load(mesh, index, rho=360.0, g=1.0, thickness=t, dof=0)
            fixed = k._scordelis_fixed(mesh, index, length=radius)
            point = (radius * np.cos(np.radians(angle)), radius * np.sin(np.radians(angle)), 0.0)
        else:
            load = k._pinched_cylinder_load(mesh, index, radius=radius)
            fixed = k._pinched_cylinder_fixed(mesh, index, length=radius)
            point = (radius, 0.0, 0.0)
        free = np.setdiff1d(np.arange(size), fixed)
        u = np.zeros(size)
        u[free] = spsolve(stiffness[free][:, free].tocsc(), load[free])
        return abs(u[index[k._find_node_by_xyz(mesh, *point).id] * 6]) / ref

    rows = []
    for (problem, mesh, element), published in PUBLISHED.items():
        for n, value in zip((4, 8, 16, 32, 64), published):
            own = "" if element == "MITC4" else round(float(displacement(problem, n, mesh == "distorted", element == "MITC3+")), 4)
            rows.append(dict(problem=problem, mesh=mesh, element=element, elements_per_side=n, this_code=own, published=value,
                             error_pct="" if own == "" else round(pct(own, value), 2)))
    write("elements_convergence", rows)

    case = flow.h.build_wing(*flow.MESH)
    structure = flow.h.WingStructure(case)
    wing = (case, structure, flow.h.torsion_rigidity(structure)["gj_slope"])
    rows = []
    for ratio in (0.4, 0.8):
        div, q, _, result, z = flow._run(wing, ratio, two_way=True)
        for a, b, c in zip(z, result["twist"], div.theta(z, q)):
            rows.append(dict(q_ratio=ratio, z_m=round(float(a), 3), twist_deg=f"{np.degrees(b):.6g}",
                             closed_form_deg=f"{np.degrees(c):.6g}"))
    write("analytic_twist_profile", rows)


def rerun_aero() -> None:
    import tempfile

    import numpy as np

    import tests.test_iea15mw_v01_rotor_performance as wisdem
    import tests.validation.bem.test_bem_openfast_parity as p
    from aeroelast.models.blade.aerodynamics import load_blade_aero

    driver = p.ob.aerodyn_driver_of(p.ob.find_openfast_bin())
    common = dict(rho=1.225, mu=1.464e-5, precone=p.ob.IEA15MW_PRECONE_DEG, tilt=p.ob.IEA15MW_SHAFT_TILT_DEG,
                  hub_height=p.ob.IEA15MW_HUB_HEIGHT)
    rows, span = [], []
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        primary = p.ob.write_bem_primary(p.PRIMARY, td / "AD_clean.dat")
        deck = p.ob.build_blade_aero_from_aerodyn(primary)

        def aerodyn(name, cases, **kw):
            folder = td / name  # one folder per run: the driver's outputs are collected by folder
            folder.mkdir()
            dvr = p.ob.write_aerodyn_dvr(folder / "case.dvr", primary, cases, **kw)
            refs = p.ob.parse_aerodyn_outs(p.ob.run_aerodyn_driver(driver, dvr, folder))
            assert [round(r.wind_speed, 2) for r in refs] == [round(c[0], 2) for c in cases]
            return refs

        steady = aerodyn("a", p.CASES, tmax=60.0)
        sets = [("steady", deck, [(*c, 0.0, 0.0) for c in p.CASES], steady, 1.5),
                ("schedule", deck, [(*c, 0.0, 0.0) for c in p.V01_CASES], aerodyn("b", p.V01_CASES, tmax=60.0), 1.5),
                ("yaw or shear", deck, p.A2_CASES, aerodyn("c", p.A2_CASES, dt=p.A2_DT, tmax=p.A2_TMAX), 1.5),
                ("windIO airfoils", load_blade_aero(str(p.YAML_BLADE)), [(*c, 0.0, 0.0) for c in p.CASES], steady, 3.0)]
        for name, blade, cases, refs, tol in sets:
            for i, ((v, rpm, pitch, shear, yaw), ref) in enumerate(zip(cases, refs)):
                r = p.BEMSolver(blade, yaw=yaw, shear_exp=shear, **common).compute(v, rpm, pitch)
                et, eq = pct(r.thrust, ref.thrust), pct(r.torque, ref.torque)
                rows.append(dict(set=name, index=i, wind_m_s=v, rotor_rpm=rpm, pitch_deg=pitch, shear=shear, yaw_deg=yaw,
                                 thrust_MN=round(r.thrust / 1e6, 4), thrust_aerodyn_MN=round(ref.thrust / 1e6, 4),
                                 thrust_error_pct=round(et, 2), torque_MNm=round(r.torque / 1e6, 3),
                                 torque_aerodyn_MNm=round(ref.torque / 1e6, 3), torque_error_pct=round(eq, 2), tolerance_pct=tol,
                                 status=judge(max(abs(et), abs(eq)), tol)))
        # Along the blade both sides are averaged over a revolution (12 positions here, 0.25 s steps in AeroDyn), and the force
        # coefficient is normal to the chord on both sides: the solver's own Cn is normal to the rotor plane.
        fine = aerodyn("d", p.CASES, dt=0.25, tmax=40.0)
        solver = p.BEMSolver(deck, shear_exp=0.0, **common)
        for (v, rpm, pitch), ref in zip(p.CASES, fine):
            around = [solver.compute(v, rpm, pitch, azimuth=30.0 * i) for i in range(12)]
            angle = np.array([r.alpha for r in around])
            normal = np.array([r.cl for r in around]) * np.cos(np.radians(angle)) + np.array([r.cd for r in around]) * np.sin(
                np.radians(angle))
            plane = np.mean([r.cn for r in around], axis=0)
            radius = around[0].r
            for i, x in enumerate(radius):
                compared = p.INTERIOR[0] < x / radius[-1] < p.INTERIOR[1]
                span.append(dict(wind_m_s=v, radius_m=round(float(x), 3), alpha_deg=round(float(angle[:, i].mean()), 4),
                                 alpha_aerodyn_deg=round(float(ref.alpha_deg[i]), 4), cn=round(float(normal[:, i].mean()), 5),
                                 cn_aerodyn=round(float(ref.cn[i]), 5), cn_rotor_plane=round(float(plane[i]), 5),
                                 compared="yes" if compared else "no"))
    write("aero_rotor", rows)
    write("aero_span", span)

    yaml_blade = load_blade_aero(str(p.YAML_BLADE))
    as_tested = p.BEMSolver(yaml_blade, rho=wisdem._RHO, mu=1.81206e-5)
    attitude = p.BEMSolver(yaml_blade, rho=wisdem._RHO, mu=1.81206e-5, tilt=common["tilt"], precone=common["precone"])
    points = {5.006: (5.0, 2.893), 7.159: (5.10, 0.0), 9.027: (6.43, 0.0), 10.659: (7.518, 0.0), 12.259: (7.518, 6.76),
              15.471: (7.518, 12.19)}
    rows = []

    def add(v, what, value, tilted, ref):
        rows.append(dict(wind_m_s=v, quantity=what, wisdem=ref, this_code=round(float(value), 4),
                         error_pct=round(pct(value, ref), 2), with_tilt_and_cone=round(float(tilted), 4),
                         with_tilt_and_cone_error_pct=round(pct(tilted, ref), 2), tolerance_pct=5.0,
                         status=judge(pct(value, ref), 5.0)))

    a, b = as_tested.compute(10.659, 7.518, 0.0), attitude.compute(10.659, 7.518, 0.0)
    add(10.659, "thrust, MN", a.thrust / 1e6, b.thrust / 1e6, wisdem._REF_THRUST_ROTOR / 1e6)
    add(10.659, "torque, MN m", a.torque / 1e6, b.torque / 1e6, wisdem._REF_TORQUE_ROTOR / 1e6)
    for v, cp, ct in wisdem._PERF_CURVE:
        a, b = as_tested.compute(v, *points[v]), attitude.compute(v, *points[v])
        add(v, "power coefficient", a.CP, b.CP, cp)
        add(v, "thrust coefficient", a.CT, b.CT, ct)
    write("aero_vs_wisdem", rows)


# --- tables in the chapters -----------------------------------------------------------------------------------------------
def fmt(value: str, column: str, name: str) -> str:
    if name.startswith("shear_"):
        return value.replace("FAIL", "**fail**")
    if name.startswith("coupled_") and column in ("n20", "n30", "openfast", "zhou"):
        return value
    if value == "FAIL":
        return "**fail**"
    if value == "":
        return "-"
    if name == "blades_vs_deck_wide" and column != "case":
        return f"**{value}**" if abs(float(value)) > 5 else value
    if column.endswith("error_pct") or column in ("error", "points"):
        try:
            x = float(value)
        except ValueError:
            return value
        if x == 0:
            return "< 0.0001" if name in ("analytic_integrator", "elements_summary") else "0"
        return f"{x:.2f}" if abs(x) >= 0.01 else f"{x:.2g}"
    return value


# table name -> (csv, row filter, [(heading, column)])
ERR = [("Error, %", "error_pct"), ("Tolerance, %", "tolerance_pct"), ("Result", "status")]
FAMILY = [("Benchmark", "benchmark"), ("Reference", "reference"), ("Comparisons", "comparisons"),
          ("Worst error, %", "worst_error_pct"), ("Its tolerance, %", "tolerance_pct"),
          ("Closest approach to a tolerance, % of it", "closest_to_limit_pct"), ("Result", "status")]
ROTOR = [("Wind, m/s", "wind_m_s"), ("Rotor speed, rpm", "rotor_rpm"), ("Pitch, deg", "pitch_deg"), ("Shear exponent", "shear"),
         ("Yaw, deg", "yaw_deg"), ("Thrust, MN", "thrust_MN"), ("AeroDyn", "thrust_aerodyn_MN"), ("Error, %", "thrust_error_pct"),
         ("Torque, MN m", "torque_MNm"), ("AeroDyn", "torque_aerodyn_MNm"), ("Error, %", "torque_error_pct"),
         ("Tolerance, %", "tolerance_pct"), ("Result", "status")]
TABLES = {
    "summary": ("summary", None, [("Level", "level"), ("What is tested", "what"), ("Reference", "reference"),
                                  ("Comparisons", "comparisons"), ("Worst error, %", "worst_error_pct"),
                                  ("Tolerance, %", "tolerance_pct"), ("Result", "status")]),
    "elements_summary": ("elements_summary", None, FAMILY),
    "elements_published": ("elements_published", None, [("Problem", "problem"), ("Case", "detail"), ("This code", "this_code"),
                                                        ("Published", "published"), *ERR]),
    "full_circle": ("large_rotation", lambda r: r["angle_deg"] == "360",
                    [("Element", "element"), ("Run", "path"), ("Quantity", "quantity"), ("Error", "error"), ("Unit", "error_unit"),
                     ("Tolerance", "tolerance"), ("Result", "status")]),
    "elastica_mesh": ("elastica_mesh", None, [("Elements along the span", "span_elements"), *ERR]),
    "solver_summary": ("solver_summary", None, FAMILY),
    "blade_sections": ("blade_sections", None, [("Section property", "quantity"), ("Mean absolute error, %", "error_pct"), *ERR[1:]]),
    "blade_section_origin": ("blade_section_origin", None, [
        ("Section property", "quantity"), ("Shell over deck, band averages, %", "shell_signed_error_pct"),
        ("Layup alone, no finite elements, %", "layup_alone_error_pct")]),
    "blade_static": ("blade_static", None, [("Load", "load"), ("Station", "station"), ("Shell, m", "shell_m"),
                                            ("BeamDyn, m", "beamdyn_m"), *ERR, ("Asserted by the test", "asserted")]),
    "blade_modes": ("blade_modes", None, [("State", "state"), ("Mode", "mode"), ("Shell, Hz", "shell_hz"),
                                          ("BeamDyn, Hz", "beamdyn_hz"), *ERR, ("Mesh", "mesh")]),
    "blade_mass": ("blade_mass", None, [("Quantity", "quantity"), ("Shell, kg", "shell_kg"), ("BeamDyn deck, kg", "beamdyn_kg"), *ERR]),
    "blade_torsion_mesh": ("blade_torsion_mesh", None, [("Mesh", "mesh"), ("Twist, shell over beam", "twist_ratio"), *ERR]),
    "blade_torsion_terms": ("blade_torsion_terms", None, [("Contribution", "term"), ("Percentage points", "points")]),
    "blade_torsion_inputs": ("blade_torsion_inputs", None, [
        ("Model", "model"), ("Twist over the reference", "twist_ratio"), ("Same, full cap setting", "twist_ratio_full_cap")]),
    "blades_torsion": ("blades_torsion", None, [("Blade", "blade"), ("Mesh", "mesh"), *ERR]),
    "blade_effect_on_rotor": ("blade_effect_on_rotor", None, [("Difference removed", "difference"),
                                                              ("Change of torque and power, %", "torque_and_power_pct"),
                                                              ("Change of thrust, %", "thrust_pct")]),
    "blades_vs_calculix_summary": ("blades_vs_calculix_summary", None, [
        ("Blade", "blade"), ("Comparisons", "pairs"), ("Within 1 %", "within_1_pct"), ("Worst error, %", "worst_error_pct"),
        ("Worst case", "worst_case"), ("Result", "status")]),
    "blades_vs_deck_wide": ("blades_vs_deck_wide", None, [("Quantity", "case"), *[(f"{b}, %", b) for b in BLADES]]),
    "blades_vs_sonata": ("blades_vs_sonata", None, [
        ("Blade", "blade"), ("Load", "load"), ("SONATA setting", "sonata_setting"), ("Error, with adhesive, %", "with_adhesive_pct"),
        ("Error, without adhesive, %", "without_adhesive_pct"), ("Tolerance, %", "tolerance_pct"), ("Result", "status")]),
    "blades_tip_force_refined": ("blades_tip_force_refined", None, [("Blade", "blade"), *ERR]),
    "blade_modes_vs_report": ("blade_modes_vs_report", None, [("Mode", "mode"), ("Shell, Hz", "shell_hz"), ("Report, Hz", "report_hz"), *ERR]),
    "blade_high_mode_mesh": ("blade_high_mode_mesh", None, [("Element size, m", "element_size_m"),
                                                           ("Worst of modes 1 to 7, %", "first_seven_pct"), *ERR]),
    "aero_rotor_summary": ("aero_rotor_summary", None, [
        ("Set", "set"), ("Points", "points"), ("Worst thrust error, %", "worst_thrust_error_pct"),
        ("Worst torque error, %", "worst_torque_error_pct"), ("Tolerance, %", "tolerance_pct"), ("Result", "status")]),
    "aero_rotor": ("aero_rotor", lambda r: r["set"] != "windIO airfoils", ROTOR),
    "aero_tip_rule": ("aero_tip_rule", None, [
        ("Wind, m/s", "wind_m_s"), ("Thrust error, %", "thrust"), ("with the full last interval, %", "thrust_all"),
        ("Torque error, %", "torque"), ("with the full last interval, %", "torque_all")]),
    "aero_span_summary": ("aero_span_summary", None, [
        ("Wind, m/s", "wind_m_s"), ("Largest angle difference, deg", "largest_angle_difference_deg"),
        ("Mean force difference, %", "mean_force_difference_pct"), ("Largest force difference, %", "largest_force_difference_pct"),
        ("at radius, m", "at_radius_m")]),
    "elements_convergence": ("elements_convergence", lambda r: r["element"] == "MITC4+", [
        ("Problem", "problem"), ("Mesh", "mesh"), ("Elements per side", "elements_per_side"), ("This code", "this_code"),
        ("Published", "published"), ("Difference, %", "error_pct")]),
    "blade_local": ("blade_local", None, [("Blade", "blade"), ("Property", "quantity"), ("Lowest ratio", "lowest"), ("at span, %", "lowest_at_pct"),
                                          ("Highest ratio", "highest"), ("at span, %", "highest_at_pct")]),
    "aero_post_stall": ("aero_post_stall", None, [("Quantity", "what"), ("Against", "against"), ("Largest difference", "error"),
                                                  ("Unit", "unit"), ("Tolerance", "tolerance"), ("Result", "status")]),
    "aero_vs_wisdem": ("aero_vs_wisdem", None, [("Wind, m/s", "wind_m_s"), ("Quantity", "quantity"), ("This code", "this_code"),
                                                ("WISDEM", "wisdem"), ("Difference, %", "error_pct"),
                                                ("Difference with tilt and precone, %", "with_tilt_and_cone_error_pct")]),
    "analytic_integrator": ("analytic_integrator", None, [("Check", "check"), ("Reference", "reference"), *ERR]),
    "analytic_rotation": ("analytic_rotation", None, [
        ("Direction", "direction"), ("Mesh, span x wall", "mesh"), ("Stiffening coefficient", "coefficient"), ("Reference", "reference"),
        ("With shear and rotary inertia", "with_shear_and_rotary_inertia"), *ERR,
        ("Frequency error, %", "frequency_error_pct"), ("Tolerance, %", "frequency_tolerance_pct"), ("Result", "frequency_status")]),
    "analytic_divergence": ("analytic_divergence", None, [
        ("Case", "case"), ("Dynamic pressure over divergence", "q_ratio"), ("Amplification", "amplification"),
        ("Closed form", "amplification_closed_form"), ("Tip twist error, %", "tip_error_pct"), *ERR[1:]]),
    "coupled_openfast": ("coupled_openfast", None, [
        ("Rotor", "rotor"), ("Quantity", "quantity"), ("Unit", "unit"), ("OpenFAST", "openfast"), ("N20", "n20"), ("N30", "n30"),
        ("Error N20, %", "n20_error_pct"), ("Error N30, %", "n30_error_pct"), *ERR[1:]]),
    "coupled_flexibility": ("coupled_flexibility", None, [
        ("Change of", "quantity"), ("Our value from", "sum_of"), ("OpenFAST, %", "openfast"), ("N20, %", "n20"), ("N30, %", "n30"),
        ("N20 minus OpenFAST, points", "n20_minus_openfast"), ("N30 minus OpenFAST, points", "n30_minus_openfast"),
        ("Larger than 0.2 points", "resolved")]),
    "coupled_twist_stations": ("coupled_twist_stations", None, [
        ("Radius over tip radius", "station"), ("OpenFAST, deg", "openfast"), ("N20, deg", "n20"), ("N30, deg", "n30"),
        ("N20 minus OpenFAST, deg", "n20_minus_openfast"), ("N30 minus OpenFAST, deg", "n30_minus_openfast"),
        ("Error N20, %", "n20_error_pct"), ("Error N30, %", "n30_error_pct"), ("Result", "status")]),
    "coupled_reference_builds": ("coupled_reference_builds", None, [
        ("Blade sections of the reference", "build"), ("Tip flap, m", "flap_m"), ("Our error, %", "our_flap_error_pct"), ("Tip edge, m", "edge_m"),
        ("Our error, %", "our_edge_error_pct"), ("Thrust, MN", "thrust_MN"), ("Our error, %", "our_thrust_error_pct"),
        ("Torque, MN m", "torque_MNm"), ("Our error, %", "our_torque_error_pct"), ("Change of thrust, %", "thrust_change")]),
    "coupled_load_split": ("coupled_load_split", None, [
        ("Part of the blade", "part"), ("OpenFAST", "openfast"), ("N20", "n20"), ("N30", "n30"), ("Whole skin, N20", "skin_n20")]),
    "coupled_deflection_errors": ("coupled_deflection_errors", None, [
        ("Radius over tip radius", "station"), ("Flap, OpenFAST, m", "flap_openfast_m"), ("Flap, N20, m", "flap_n20_m"), ("Error, %", "flap_n20_error_pct"),
        ("Edge, OpenFAST, m", "edge_openfast_m"), ("Edge, N20, m", "edge_n20_m"), ("Error, %", "edge_n20_error_pct")]),
    "coupled_zhou": ("coupled_zhou", None, [
        ("Rotor", "rotor"), ("Quantity", "quantity"), ("Zhou et al.", "zhou"), ("Second code in the paper", "zhou_second_code"), ("N20", "n20"), ("N30", "n30"),
        ("Error N20, %", "n20_error_pct"), ("Error N30, %", "n30_error_pct"), *ERR[1:]]),
    "coupled_zhou_flexibility": ("coupled_zhou_flexibility", None, [
        ("Change of", "quantity"), ("Zhou et al., %", "zhou"), ("N20, %", "n20"), ("N30, %", "n30"), ("N20 minus Zhou, points", "n20_minus_zhou"),
        ("N30 minus Zhou, points", "n30_minus_zhou")]),
    "coupled_zhou_openfast": ("coupled_zhou_openfast", None, [
        ("Source", "source"), ("Tip flap, m", "flap_m"), ("Tip edge, m", "edge_m"), ("Tip twist, deg", "twist_deg"),
        ("Change of thrust, %", "thrust_change"), ("Change of power, %", "power_change")]),
    "coupled_twist_reading": ("coupled_twist_reading", None, [
        ("Quantity", "quantity"), ("OpenFAST", "openfast"), ("Box (default), N20", "box_cut_n20"), ("Whole skin, N20", "flat_cut_n20"),
        ("Box (default), N30", "box_cut_n30"), ("Whole skin, N30", "flat_cut_n30")]),
    "coupled_meshes": ("coupled_meshes", None, [
        ("Quantity", "quantity"), ("Unit", "unit"), ("N20", "n20"), ("N30", "n30"), ("N30 minus N20", "difference"),
        ("Relative, %", "relative_pct"), ("Criterion", "criterion"), ("Result", "status")]),
    "coupled_last_turn": ("coupled_last_turn", None, [
        ("Quantity", "quantity"), ("Swing, N20", "n20_swing"), ("Swing, N30", "n30_swing"), ("Swing, OpenFAST", "openfast_swing"),
        ("Drift N20, %", "n20_change_pct"), ("Drift N30, %", "n30_change_pct"), ("Drift OpenFAST, %", "openfast_change_pct")]),
    "coupled_convergence": ("coupled_convergence", None, [
        ("Run", "run"), ("Time steps", "steps"), ("Mean iterations", "mean_iterations"), ("Mean, last revolution", "last_turn_mean"),
        ("Most, last revolution", "last_turn_max"), ("Steps not converged", "not_converged"), ("at, s", "not_converged_at_s"),
        ("Last accepted step with a section without BEM solution, s", "no_bem_solution_until_s")]),
    "shear_rigid": ("shear_rigid", None, [
        ("AeroDyn with", "reference"), ("Quantity", "quantity"), ("Unit", "unit"), ("Amplitude, AeroDyn", "openfast"), ("Amplitude, this code", "this_code"),
        ("Difference, %", "amplitude_pct"), ("Phase, AeroDyn, deg", "openfast_phase"), ("Phase, this code, deg", "this_phase"),
        ("Difference, deg", "phase_deg"), ("Result", "status")]),
    "shear_skew": ("shear_skew", None, [
        ("Model", "model"), ("Torque, MN m", "torque_MNm"), ("Phase, deg", "torque_phase"), ("Thrust, kN", "thrust_kN"), ("Phase, deg", "thrust_phase")]),
    "shear_flexible": ("shear_flexible", None, [
        ("OpenFAST with", "reference"), ("Quantity", "quantity"), ("Unit", "unit"), ("OpenFAST", "openfast"), ("N20", "n20"), ("N30", "n30"),
        ("Amplitude N20, %", "n20_amplitude_pct"), ("Amplitude N30, %", "n30_amplitude_pct"), ("Phase N20, deg", "n20_phase_deg"),
        ("Phase N30, deg", "n30_phase_deg"), ("Result", "status")]),
    "shear_meshes": ("shear_meshes", None, [("Quantity", "quantity"), ("Amplitude, N30 against N20, %", "amplitude_pct"), ("Phase, deg", "phase_deg")]),
    "shear_reference_checks": ("shear_reference_checks", None, [
        ("Change in OpenFAST", "change"), ("Quantity", "quantity"), ("Amplitude, %", "amplitude_pct"), ("Phase, deg", "phase_deg")]),
    "shear_periodicity": ("shear_periodicity", None, [
        ("Run", "run"), ("Wind", "wind"), ("Torque, %", "torque"), ("Thrust, %", "thrust"), ("Flap, %", "flap"), ("Edge, %", "edge")]),
    "shear_mean_and_harmonics": ("shear_mean_and_harmonics", None, [
        ("Quantity, one blade", "quantity"), ("Unit", "unit"), ("Change of mean, OpenFAST", "openfast_change"), ("N20", "n20_change"), ("N30", "n30_change"),
        ("Twice per revolution, OpenFAST", "openfast_2p"), ("N20", "n20_2p"), ("N30", "n30_2p"),
        ("Three times, OpenFAST", "openfast_3p"), ("N20", "n20_3p"), ("N30", "n30_3p")]),
    "shear_twist_stations": ("shear_twist_stations", None, [
        ("Radius over tip radius", "station"), ("N20, deg", "n20"), ("phase, deg", "n20_phase"), ("N30, deg", "n30"), ("phase, deg", "n30_phase"),
        ("OpenFAST unsteady, deg", "openfast"), ("phase, deg", "openfast_phase"), ("OpenFAST quasi-steady, deg", "openfast_quasi"),
        ("phase, deg", "openfast_quasi_phase")]),
    "shear_twist_static": ("shear_twist_stations", None, [
        ("Radius over tip radius", "station"), ("Coupled run, N20, deg", "n20"), ("Linear shell, flap and edge loads, deg", "static_shell"),
        ("with pitching moment, deg", "static_shell_moment"), ("Linear beam, flap and edge loads, deg", "static_beam"),
        ("with pitching moment, deg", "static_beam_moment")]),
    "shear_twist_offset": ("shear_twist_offset", None, [
        ("Tip offset from the root axis, m (positive: downwind)", "offset"), ("Twist at 0.4 R, deg", "r40"), ("0.6 R", "r60"), ("0.8 R", "r80"), ("0.9 R", "r90")]),
    "shear_beam_increment": ("shear_beam_increment", None, [
        ("Radius over tip radius", "station"), ("Beam, linear, deg", "linear"), ("Beam, nonlinear, deg", "nonlinear"),
        ("Coupled OpenFAST, quasi-steady, deg", "openfast")]),
    "shear_replay": ("shear_replay", None, [
        ("Motion of the blade taken from", "motion"), ("Thrust, amplitude, %", "thrust"), ("phase, deg", "thrust_phase"),
        ("Torque, amplitude, %", "torque"), ("phase, deg", "torque_phase")]),
    "shear_runs": ("shear_runs", None, [
        ("Run", "run"), ("Wind", "wind"), ("Time steps", "steps"), ("Steps not converged", "not_converged"),
        ("of these in the last two revolutions", "not_converged_last_two_turns"), ("Mean iterations, last two revolutions", "mean_iterations"),
        ("Last accepted step with a section without BEM solution, s", "last_failure_accepted_s")]),
    "nonlinear_edge_high": ("nonlinear_edge_high", None, [("Mesh", "mesh"), ("Load, % of rated", "load_pct"), ("Radius over tip radius", "station"), ("Shell, linear, deg", "shell_linear"), ("Shell, nonlinear, deg", "shell_nonlinear"),
        ("Beam, linear, deg", "beam_linear"), ("Beam, nonlinear, deg", "beam_nonlinear"), ("Change, shell over beam", "change_ratio"), ("Same, beam integrated directly", "ratio_exact")]),
    "tested_beams": ("tested_beams", None, [("Beam", "beam"), ("Compliance", "term"), ("Shell, 1e-6 / (N m2)", "shell"), ("From theory, %", "theory_pct"), ("From the solid model, %", "solid_pct"),
        ("Test, average", "test"), ("Test, range", "test_range"), ("From the test average, %", "test_pct")]),
    "task47_global": ("task47_global", None, [("Quantity", "quantity"), ("OpenFAST", "openfast"), ("N20", "n20"), ("N30", "n30")]),
    "task47_twist": ("task47_twist", None, [("Radius, m", "radius"), ("Published codes, deg", "published"), ("Number of codes", "codes"), ("OpenFAST, our run", "openfast"), ("Shell N20, whole skin", "n20_skin"),
        ("N30, whole skin", "n30_skin"), ("N20, box", "n20_box"), ("N30, box", "n30_box"), ("Beam, linear, loads of N30", "n30_beam_linear"), ("Beam, nonlinear, same loads", "n30_beam_nonlinear")]),
    "nonlinear_spread": ("nonlinear_spread", None, [("Mesh", "mesh"), ("Load, % of rated", "load_pct"), ("Radius over tip radius", "station"),
        ("Shell, change on the caps, deg", "caps"), ("Shell, change on the skin, deg", "skin"), ("Beam, deg", "beam"), ("Change of the beam integrated directly, deg", "beam_change"),
        ("Change, shell over this beam, caps", "caps_ratio"), ("Same, skin", "skin_ratio")]),
    "nonlinear_cause": ("nonlinear_cause", None, [("Mesh", "mesh"), ("Load, % of rated", "load_pct"), ("Mean load: shell as built, deg", "mean_built"), ("Shell that cannot buckle, deg", "mean_stiff"), ("Sections keep their shape, deg", "mean_held"), ("Beam, deg", "mean_beam"),
        ("Edgewise load, shell over beam: as built", "edge_built"), ("Same, cannot buckle", "edge_stiff"), ("Same, sections keep their shape", "edge_held")]),
    "nonlinear_origin": ("nonlinear_origin", None, [("Mesh", "mesh"), ("Load, % of rated", "load_pct"), ("Radius over tip radius", "station"), ("Beam, deg", "beam"), ("Shell that cannot buckle, deg", "shell"),
        ("Sections keep their shape, load on the caps, deg", "held"), ("Same, load on the skin, deg", "heldskin"), ("Edgewise load, same shell over beam", "edge_ratio")]),
    "beam_resolution": ("beam_resolution", None, [("Beam", "model"), ("Linear twist, mean load, 0.6 R, deg", "linear_0.6"), ("0.8 R", "linear_0.8"), ("0.9 R", "linear_0.9"),
        ("Nonlinear change, mean load, 0.6 R, deg", "mean_0.6"), ("0.8 R", "mean_0.8"), ("0.9 R", "mean_0.9"),
        ("Nonlinear change, edgewise load, 0.6 R, deg", "edge_0.6"), ("0.8 R", "edge_0.8"), ("0.9 R", "edge_0.9")]),
    "section_shape_root": ("section_shape_root", None, [("Mesh", "mesh"), ("Radius over tip radius", "station"), ("Coupled run, box, deg", "run_box"), ("Static, blade as it is, box, deg", "as_built_box"),
        ("Static, sections keep their shape, box, deg", "held_in_shape_box"), ("Coupled run, whole skin, deg", "run_skin"), ("Static, sections keep their shape, whole skin, deg", "held_in_shape_skin")]),
    "taper_twist": ("taper_twist", None, [("Mesh", "mesh"), ("Radius over tip radius", "station"), ("Torsional flexibility, shell over beam", "compliance"), ("Shell minus beam, blade as it is, deg", "built"),
        ("Same, sections keep their shape, deg", "held"), ("Estimate from the inclination of the walls, deg", "walls")]),
    "preload_modes": ("preload_modes", None, [("Blade", "blade"), ("Mode at rated speed", "mode"), ("This code, Hz", "ours"), ("With the centrifugal deformation, Hz", "full"), ("CalculiX, Hz", "calculix"),
        ("Error, %", "error"), ("Error with the deformation, %", "error_full")]),
    "section_shape_tip": ("section_shape_tip", None, [("Mesh", "mesh"), ("Radius over tip radius", "station"), ("Coupled run, deg", "run"), ("Steady oscillation, blade as it is, deg", "built"),
        ("Same, sections keep their shape, deg", "held")]),
    "edge_stiffness_34": ("edge_stiffness_34_table", None, [("Span fraction", "span_fraction"), ("Shell, 10⁹ N m²", "shell"), ("CalculiX", "calculix"), ("Shell, sections keep their shape", "rigid_sections"),
        ("From the cut section, no deformation", "cut_section"), ("Released beam data", "deck"), ("Shell over released data", "ratio"), ("Cut section over released data", "cut_ratio")]),
    "nonlinear_mean_high": ("nonlinear_mean_high", None, [("Mesh", "mesh"), ("Load, % of rated", "load_pct"), ("Radius over tip radius", "station"), ("Shell, linear, deg", "shell_linear"), ("Shell, nonlinear, deg", "shell_nonlinear"),
        ("Beam, linear, deg", "beam_linear"), ("Beam, nonlinear, deg", "beam_nonlinear"), ("Change, shell over beam", "change_ratio"), ("Same, beam integrated directly", "ratio_exact")]),
    "other_studies": ("other_studies", None, [("Our difference", "difference"), ("Study", "study"), ("What it reports", "reports"), ("Verdict", "verdict")]),
    "fluid_or_structure": ("fluid_or_structure", None, [("What changes", "changed"), ("Codes", "codes"), ("Twist, deg", "twist"), ("Edgewise deflection, m", "edge")]),
    "published_frequencies": ("published_frequencies", None, [("Source", "source"), ("1st flap", "flap_1"), ("1st edge", "edge_1"), ("2nd flap", "flap_2"), ("2nd edge", "edge_2"), ("1st torsion", "torsion_1")]),
}


def table(name: str) -> str:
    source, keep, columns = TABLES[name]
    lines = ["| " + " | ".join(h for h, _ in columns) + " |",
             "|" + "|".join("---" if i == 0 else "---:" if c not in ("status", "reference", "what", "study", "reports", "verdict", "codes") else "---"
                            for i, (_, c) in enumerate(columns)) + "|"]
    for r in read(source):
        if keep is None or keep(r):
            lines.append("| " + " | ".join(fmt(r[c], c, name) for _, c in columns) + " |")
    return "\n".join(lines)


BLOCK = re.compile(r"(<!-- table: (\w+) -->\n).*?(<!-- end table -->)", re.S)


def fill(check: bool) -> list[str]:
    problems = []
    for md in sorted(HERE.glob("*.md")):
        text = md.read_text()
        new = BLOCK.sub(lambda m: f"{m.group(1)}\n{table(m.group(2))}\n\n{m.group(3)}", text)
        if new != text:
            if check:
                problems.append(f"{md.name}: a table differs from data/")
            else:
                md.write_text(new)
        outside = BLOCK.sub("", new)
        if re.search(r"^\|.*\d.*%", outside, re.M):
            problems.append(f"{md.name}: a table with numbers is not generated from data/")
        for target in re.findall(r"\]\(([^)#]+)(?:#[^)]*)?\)", new):
            if not re.match(r"https?:", target) and not (md.parent / target).exists():
                problems.append(f"{md.name}: broken link {target}")
    return problems


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--rerun", action="store_true", help="repeat the measurements that the evidence store does not hold")
    parser.add_argument("--rerun-aero", action="store_true", help="the same, for the rigid-rotor chapter only (one minute)")
    parser.add_argument("--from-logs", action="store_true", help="refresh the data along the span from the stored blade runs")
    parser.add_argument("--from-runs", action="store_true", help="refresh the curves of the coupled rotor from the output of the runs")
    parser.add_argument("--from-shear-runs", action="store_true", help="the same for the runs in wind shear")
    parser.add_argument("--rerun-profiles", action="store_true", help="refinement series and twist profile only (two minutes)")
    parser.add_argument("--check", action="store_true", help="write nothing; report stale tables and broken links")
    args = parser.parse_args()
    if args.rerun:
        rerun()
    if args.from_logs:
        from_logs()
    if args.from_runs:
        from_runs()
    if args.from_shear_runs:
        from_shear_runs()
    if args.rerun_aero:
        sys.path.insert(0, str(ROOT))
        rerun_aero()
    if args.rerun_profiles:
        sys.path.insert(0, str(ROOT))
        rerun_profiles()
    if not args.check:
        for step in (chapter_elements, chapter_solver, chapter_blade, chapter_aero, chapter_analytic, chapter_coupled, chapter_shear,
                     chapter_beams, chapter_task47, chapter_nonlinear, chapter_other_studies, chapter_summary):
            step()
    problems = fill(args.check)
    print("\n".join(problems) or "tables, links and figures: consistent with data/")
    sys.exit(bool(problems))


if __name__ == "__main__":
    main()
