"""Build the data behind the validation report, and fill the tables of its chapters.

    python docs/validation-report/extract_data.py            # data/*.csv from the evidence store, then the tables
    python docs/validation-report/extract_data.py --rerun    # first repeat the measurements the store does not hold
    python docs/validation-report/extract_data.py --check    # only verify: tables up to date, links and figures present

Every table of the report sits between two HTML comments, ``<!-- table: NAME -->`` and ``<!-- end table -->``. This script
writes what is between them from ``data/NAME.csv``, so a number in a table cannot differ from the data file.

Sources: the evidence store (``docs/validation/rows``), the cross-model study (``docs/validation_cross_model.md``), the
closing records of the blade and of the analytic cases, and ``--rerun``, which runs the public tests and keeps their numbers.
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

    tip = grab(cross, rf"shell (-2\.1254) / ({NUM}) / ({NUM}) / ({NUM}) m\)\.")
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
    e = first(md_row(iea15, "parked 2E")[1])
    (hz,) = grab(iea15, rf"shell 0\.518182 / 0\.684404 / 1\.480665 / ({NUM})\)")
    rows.append(dict(state="parked", mode="2nd edge", shell_hz=round(hz, 4), beamdyn_hz=round(hz / (1 + e / 100), 4), error_pct=e,
                     tolerance_pct=5.0, status=judge(e, 5.0), mesh="N20"))
    contract = (ROOT / "docs/validation/contract.yaml").read_text()
    higher = [("3rd flap", None, 2.9355, "beamdyn_p20[4]"), ("1st torsion", 3.8044, 4.0937, "beamdyn_p20[5]"),
              ("3rd edge", 4.1588, 4.3798, "beamdyn_p20[6]")]
    for mode, value, ref, key in higher:
        (e,) = [c["measured"]["margin_pct"] for t, c in comparisons("23") if key in t]
        if value:
            grab(contract, rf"({re.escape(str(value))}) Hz vs (?:BeamDyn )?({re.escape(str(ref))}) Hz")
        rows.append(dict(state="parked", mode=mode, shell_hz=value or "", beamdyn_hz=ref or "", error_pct=-round(e, 2),
                         tolerance_pct=5.0, status=judge(round(e, 3), 5.0), mesh="uniform 0.25 m"))
    e4 = grab(contract, r"4\.6340 Hz, (-4\.35) %\) at bending MAC (0\.924)")
    rows.append(dict(state="parked", mode="4th flap", shell_hz=4.6340, beamdyn_hz=4.8448, error_pct=e4[0], tolerance_pct=5.0,
                     status="not identified", mesh="uniform 0.25 m"))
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
    # The averages of the station data must be the stored results.
    for quantity, key in (("axial", "ea"), ("mass", "mass"), ("torsional", "gj"), ("flapwise", "flapwise"), ("edgewise", "edgewise")):
        mine = [r for r in read("blade_span_stiffness") if r["blade"] == "IEA-15" and r["quantity"].startswith(quantity)]
        last = max(float(r["z_m"]) for r in mine)  # the test takes its band from the last station, not from the tip
        band = [abs(float(r["ratio"]) - 1) for r in mine if 0.2 * last <= float(r["z_m"]) <= 0.85 * last]
        (stored,) = [c["measured"]["margin_pct"] for t, c in comparisons("38") if f"test_{key}_" in t]
        mean = 100 * sum(band) / len(band)
        if abs(mean - stored) > 0.1:
            raise SystemExit(f"{quantity}: stations average {mean:.2f} %, stored {stored:.2f} %")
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
    doc = (ROOT / "tests/validation/parity/test_blade_iea15mw_mesh_convergence.py").read_text()
    s = grab(doc, r"mode 8 is \+([\d.]+) / \+([\d.]+) / \+([\d.]+) % at 0\.5 / 0\.35 / 0\.25 m")
    (fine,) = grab(doc, r"it measures ([\d.]+) % there with")
    low, high = [c["measured"]["margin_pct"] for _, c in comparisons("5")]
    if round(high, 2) != s[0]:
        raise SystemExit("the stored high-mode gap is not the 0.5 m value")
    write("blade_high_mode_mesh", [dict(element_size_m=h, error_pct=e, tolerance_pct=5.0, status=judge(e, 5.0))
                                   for h, e in zip((0.5, 0.35, 0.25, 0.125), (*s, fine))])


# --- chapter 4: rigid rotor ---------------------------------------------------------------------------------------------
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
         f"{fails(mo)} of {len(mo)} fail, 1 not identified"),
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
    ]
    # Checks whose tolerance is itself the expected discretisation error, or round-off, are left out of the closest approach.
    def closest(rows):
        return max(int(r["closest_to_limit_pct"]) for r in rows if float(r["tolerance_pct"]) > 0.1) / 100

    share = {0: closest(e), 2: closest(s),
             13: max(abs(float(r["tip_error_pct"])) / float(r["tolerance_pct"]) for r in an)}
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
    e = grab(text, rf"tip: measured {NUM}  closed {NUM} \(({SIGNED})%\)")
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
        mesh = k._build_cylindrical_patch(**geometry, triangular=triangular)
        if distorted:
            k._distort_cylindrical_patch(mesh, **geometry)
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
    "blade_high_mode_mesh": ("blade_high_mode_mesh", None, [("Element size, m", "element_size_m"), *ERR]),
    "aero_rotor_summary": ("aero_rotor_summary", None, [
        ("Set", "set"), ("Points", "points"), ("Worst thrust error, %", "worst_thrust_error_pct"),
        ("Worst torque error, %", "worst_torque_error_pct"), ("Tolerance, %", "tolerance_pct"), ("Result", "status")]),
    "aero_rotor": ("aero_rotor", lambda r: r["set"] != "windIO airfoils", ROTOR),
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
}


def table(name: str) -> str:
    source, keep, columns = TABLES[name]
    lines = ["| " + " | ".join(h for h, _ in columns) + " |",
             "|" + "|".join("---" if i == 0 else "---:" if c not in ("status", "reference", "what") else "---"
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
    parser.add_argument("--rerun-profiles", action="store_true", help="refinement series and twist profile only (two minutes)")
    parser.add_argument("--check", action="store_true", help="write nothing; report stale tables and broken links")
    args = parser.parse_args()
    if args.rerun:
        rerun()
    if args.from_logs:
        from_logs()
    if args.rerun_aero:
        sys.path.insert(0, str(ROOT))
        rerun_aero()
    if args.rerun_profiles:
        sys.path.insert(0, str(ROOT))
        rerun_profiles()
    if not args.check:
        for step in (chapter_elements, chapter_solver, chapter_blade, chapter_aero, chapter_analytic, chapter_summary):
            step()
    problems = fill(args.check)
    print("\n".join(problems) or "tables, links and figures: consistent with data/")
    sys.exit(bool(problems))


if __name__ == "__main__":
    main()
