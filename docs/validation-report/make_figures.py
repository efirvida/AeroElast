"""Draw every figure of the validation report from data/*.csv.

    python docs/validation-report/make_figures.py

Colours are the Okabe-Ito set, which stays distinct under the common forms of colour blindness; every series also has its own
marker. The shaded band, or the short vertical line, is the accepted tolerance.
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE / "figures"
BLUE, ORANGE, GREEN, RED, PURPLE, GREY = "#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#666666"
plt.rcParams.update({"font.size": 11, "axes.grid": True, "grid.alpha": 0.3, "axes.axisbelow": True, "figure.dpi": 150,
                     "savefig.dpi": 150, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})


def read(name: str) -> list[dict]:
    with open(HERE / "data" / f"{name}.csv") as f:
        return list(csv.DictReader(f))


def col(rows, key):
    return np.array([float(r[key]) for r in rows])


def save(fig, name: str) -> None:
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / f"{name}.png", bbox_inches="tight", facecolor="white")
    plt.close(fig)


def status_colour(rows):
    return [RED if "FAIL" in r["status"] or "fail" in r["status"] else BLUE for r in rows]


def overview() -> None:
    rows = [r for r in read("summary") if "not counted" not in r["status"]][::-1]
    fig, ax = plt.subplots(figsize=(9, 6.1))
    x, y = col(rows, "worst_share_of_tolerance"), np.arange(len(rows))
    ax.axvspan(0, 1, color=GREEN, alpha=0.10)
    ax.axvline(1, color="black", lw=1.2)
    for xi, yi, c in zip(x, y, status_colour(rows)):
        ax.plot(xi, yi, "o" if c == BLUE else "X", color=c, ms=9)
        ax.annotate(f"{xi:.2g}", (xi, yi), xytext=(8, -4), textcoords="offset points", fontsize=10,
                    bbox=dict(fc="white", ec="none", alpha=0.8, pad=0.5))
    ax.set_yticks(y, [f"{r['level']}  {r['what']}" for r in rows])
    ax.set_xscale("log")
    ax.set_xlim(0.2, 30)
    ax.set_xticks([0.25, 0.5, 1, 2, 5, 10, 20], ["0.25", "0.5", "1", "2", "5", "10", "20"])
    ax.minorticks_off()
    ax.set_xlabel("worst error divided by its tolerance (circle: all pass, cross: at least one fails)")
    save(fig, "overview")


def family_errors(name: str, figure: str) -> None:
    """Every comparison of a chapter, as error over its own tolerance (families mix tolerances)."""
    rows = [r for r in read(f"{name}_all") if r["error_unit"] == "%"]
    order = [r["benchmark"] for r in read(f"{name}_summary")]
    fig, ax = plt.subplots(figsize=(9, 0.36 * len(order) + 1.3))
    floor = 1e-3
    ax.axvspan(floor * 0.7, 1, color=GREEN, alpha=0.10)
    ax.axvline(1, color=RED, lw=2)
    for i, family in enumerate(order):
        mine = [r for r in rows if r["family"] == family]
        share = np.maximum(col(mine, "error") / col(mine, "tolerance"), floor)
        ax.plot(share, np.full(len(share), len(order) - 1 - i), "o", color=BLUE, ms=6, alpha=0.5)
    ax.set_yticks(range(len(order)), order[::-1])
    ax.set_ylim(-0.7, len(order) - 0.3)
    ax.set_xscale("log")
    ax.set_xlim(floor * 0.7, 20)
    ax.set_xticks([0.001, 0.01, 0.1, 0.5, 1, 10], ["≤ 0.001", "0.01", "0.1", "0.5", "1", "10"])
    ax.minorticks_off()
    ax.set_xlabel("error divided by its tolerance (one point per comparison; right of the line fails)")
    save(fig, figure)


def elements_published() -> None:
    rows = read("elements_published")
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(10, 6), sharex=True, height_ratios=[2, 1])
    x = np.arange(len(rows))
    ax.plot(x, col(rows, "published"), "s", mfc="none", mec=ORANGE, mew=1.8, ms=9, label="published (Ko et al. 2017)")
    ax.plot(x, col(rows, "this_code"), "o", color=BLUE, ms=5, label="this code")
    ax.axhline(1, color="black", lw=0.8)
    ax.set_ylabel("displacement over\nreference solution")
    ax.set_ylim(0.9, 1.02)
    for i, r in enumerate(rows):
        if float(r["this_code"]) < 0.9:
            ax.annotate(f"{float(r['this_code']):.2f}", (i, 0.9), (i, 0.925), color=BLUE, ha="right", arrowprops=dict(arrowstyle="->", color=BLUE))
            bx.annotate(f"{float(r['error_pct']):.0f} %", (i - 0.45, -7), color=BLUE, ha="right", va="center")
    bx.set_ylim(-8, 6)
    ax.legend(loc="lower left")
    names, starts = [], []
    for i, r in enumerate(rows):
        if not names or names[-1] != r["problem"]:
            names.append(r["problem"])
            starts.append(i)
    ends = [*starts[1:], len(rows)]
    for a in (ax, bx):
        for s in starts[1:]:
            a.axvline(s - 0.5, color=GREY, lw=0.7, ls=":")
        a.grid(axis="x", visible=False)
    t = col(rows, "tolerance_pct")
    bx.fill_between(np.append(x, x[-1] + 1) - 0.5, -np.append(t, t[-1]), np.append(t, t[-1]), step="post", color=GREEN,
                    alpha=0.15, label="tolerance")
    bx.bar(x, col(rows, "error_pct"), color=BLUE, width=0.7)
    bx.set_ylabel("error against\npublished, %")
    bx.set_xlim(-0.5, len(rows) - 0.5)
    label = {"scordelis lo": "Scordelis-Lo"}
    bx.set_xticks([(s + e - 1) / 2 for s, e in zip(starts, ends)], [label.get(n, n) for n in names], rotation=35, ha="right")
    bx.legend(loc="lower left")
    save(fig, "elements_published")


def elements_convergence() -> None:
    """Refinement of the two curved benchmarks: a single mesh cannot tell slow convergence from a wrong limit."""
    rows = read("elements_convergence")
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), sharex=True, sharey="row")
    for i, problem in enumerate(("Scordelis-Lo roof", "Pinched cylinder")):
        for j, mesh in enumerate(("regular", "distorted")):
            ax = axes[i, j]
            ax.axhspan(0.95, 1.05, color=GREEN, alpha=0.12)
            ax.axhline(1, color="black", lw=0.8)
            for element, c, m, ls in (("MITC4+", BLUE, "o", "-"), ("MITC3+", ORANGE, "^", "-"), ("MITC4", GREY, "x", ":")):
                mine = [r for r in rows if (r["problem"], r["mesh"], r["element"]) == (problem, mesh, element)]
                n = col(mine, "elements_per_side")
                ax.plot(n, col(mine, "published"), ls="--" if element != "MITC4" else ls, marker=m, mfc="none", color=c, ms=8,
                        label=f"{element}, published")
                if element != "MITC4":
                    ax.plot(n, col(mine, "this_code"), "-", marker=m, color=c, ms=5, label=f"{element}, this code")
            ax.set_xscale("log")
            ax.set_xticks(n, [f"{int(v)}" for v in n])
            ax.minorticks_off()
            ax.set_title(f"{problem}, {mesh} mesh", fontsize=11)
        axes[i, 0].set_ylabel("displacement over reference")
    for ax in axes[1]:
        ax.set_xlabel("elements per side (band: ±5 % of the reference)")
    axes[1, 1].legend(loc="lower right", fontsize=9)
    fig.tight_layout()
    save(fig, "elements_convergence")


def elements_cause() -> None:
    """Independent elements with and without the drilling strain, and about which normal it is measured."""
    rows = [r for r in read("elements_independent") if r["element"] == "quadrilateral"]
    styles = {
        "published": (ORANGE, "s", "--", "published MITC4+", 9),
        "this code": (BLUE, "o", "-", "this code", 9),
        "drilling about the element normal": ("black", "x", "none", "independent, drilling about the element normal", 7),
        "no drilling term": (GREY, "^", ":", "independent, no drilling term", 6),
        "drilling about the surface normal at the node": (GREEN, "D", "-", "independent, drilling about the normal at the node", 5),
    }
    titles = {"roof": "Scordelis-Lo roof, regular", "cylinder": "Pinched cylinder, regular",
              "hemisphere": "Hemisphere, thickness 1/2500 of R, distorted", "paraboloid": "Paraboloid, thickness 1/10000 of L, distorted"}
    fig, axes = plt.subplots(2, 2, figsize=(10, 7.4), sharex=True)
    for ax, (problem, title) in zip(axes.ravel(), titles.items()):
        for variant, (color, marker, line, label, size) in styles.items():
            mine = [r for r in rows if (r["problem"], r["variant"]) == (problem, variant)]
            ax.plot(col(mine, "elements_per_side"), col(mine, "displacement"), ls=line, marker=marker, color=color, ms=size,
                    mfc="none" if variant == "published" else color, label=label)
        ax.axhline(1, color="black", lw=0.8)
        ax.set_title(title, fontsize=11)
        ax.set_xscale("log")
        ax.set_xticks([4, 8, 16], ["4", "8", "16"])
        ax.minorticks_off()
    for ax in axes[:, 0]:
        ax.set_ylabel("displacement over reference")
    for ax in axes[1]:
        ax.set_xlabel("elements per side")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="lower center", ncol=2, fontsize=9)
    fig.tight_layout(rect=(0, 0.11, 1, 1))
    save(fig, "elements_cause")


def large_rotation() -> None:
    """Error as a distance: a relative error grows by itself where the exact displacement goes to zero."""
    rows = read("large_rotation_length")
    lam = np.linspace(0.01, 2 * np.pi, 200)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10, 4))
    ax.plot(np.degrees(lam), 1 - np.sin(lam) / lam, color=GREY, label="axial, exact")
    ax.plot(np.degrees(lam), (1 - np.cos(lam)) / lam, color=GREY, ls="--", label="transverse, exact")
    ax.set_ylabel("tip displacement over length")
    ax.legend()
    styles = {("MITC3+", "axial displacement"): (BLUE, "o", "-"), ("MITC3+", "transverse displacement"): (BLUE, "^", "--"),
              ("MITC4+", "axial displacement"): (ORANGE, "s", "-"), ("MITC4+", "transverse displacement"): (ORANGE, "D", "--")}
    for (e, q), (c, m, ls) in styles.items():
        mine = [r for r in rows if r["element"] == e and r["quantity"] == q]
        bx.plot(col(mine, "angle_deg"), col(mine, "error_pct_of_length"), color=c, marker=m, ls=ls, label=f"{e}, {q.split()[0]}")
    bx.set_ylabel("error of the tip position, % of the length")
    bx.set_ylim(0)
    bx.legend()
    for a in (ax, bx):
        a.set_xticks([0, 90, 180, 270, 360])
        a.set_xlabel("rotation of the free end, degrees")
    fig.tight_layout()
    save(fig, "large_rotation")


def solver_laminates() -> None:
    rows = read("solver_laminates")
    names = {"uni_0": "[0]", "uni_90": "[90]", "sym_0_90s": "[0/90]s", "asym_0_90": "[0/90]", "quasi_iso": "[0/45/-45/90]s"}
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
    for ax, load in zip(axes, ("axial", "bending")):
        for k, (ref, c) in enumerate((("lamination theory", BLUE), ("CalculiX", ORANGE))):
            mine = [r for r in rows if r["load"] == load and r["reference"] == ref]
            x = np.arange(len(mine)) + (k - 0.5) * 0.38
            ax.bar(x, col(mine, "error_pct"), 0.36, color=c, label=f"against {ref}", hatch="//" if k else None, edgecolor="white")
            tol = float(mine[0]["tolerance_pct"])
            ax.axhline(tol, color=c, ls="--" if k else "-", lw=1.5)
            ax.annotate(f"tolerance, {ref}", (-0.4, tol), xytext=(0, 3), textcoords="offset points", ha="left", fontsize=9, color="black")
        ax.set_xticks(range(5), [names[r["laminate"]] for r in mine], rotation=20)
        ax.set_title(f"{load} load", fontsize=11)
        ax.grid(axis="x", visible=False)
    axes[0].set_ylabel("error, %")
    axes[0].set_ylim(0, 3.5)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", bbox_to_anchor=(0.5, 0.95), ncols=2)
    save(fig, "solver_laminates")


def span_panels(name: str, keys: tuple[str, ...], width: float) -> None:
    """Value and reference together along the span of the 15 MW blade, and their ratio below."""
    rows = [r for r in read("blade_span_stiffness") if r["blade"] == "IEA-15"]
    fig, axes = plt.subplots(2, len(keys), figsize=(width, 6.4), sharex=True)
    for k, key in enumerate(keys):
        mine = [r for r in rows if r["quantity"].startswith(key)]
        x, ratio = 100 * col(mine, "span_fraction"), col(mine, "ratio")
        ax, bx = axes[:, k]
        ax.plot(x, col(mine, "reference"), "-", color=ORANGE, lw=2.5, label="BeamDyn deck")
        ax.plot(x, col(mine, "shell"), "o", color=BLUE, ms=4, label="shell")
        ax.set_yscale("log")
        ax.set_title(mine[0]["quantity"], fontsize=11)
        bx.axhspan(0.95, 1.05, color=GREEN, alpha=0.2)
        bx.axvspan(20, 84.1, color=GREY, alpha=0.10)
        bx.axhline(1, color="black", lw=0.8)
        bx.plot(x, np.minimum(ratio, 1.95), "o-", color=BLUE, ms=4, lw=1, label="section extraction")
        for a, v in zip(x, ratio):
            if v > 1.95:
                bx.annotate(f"off scale: {v:.1f}", (a, 1.95), xytext=(-8, -12), textcoords="offset points", ha="right", fontsize=9)
        if key == "torsional":
            twist = [r for r in read("blade_span_twist") if r["mesh"] == "N20" and r["local_stiffness_ratio"]]
            bx.plot(100 * col(twist, "z_m") / 117.0, col(twist, "local_stiffness_ratio"), "D-", color=RED, ms=3.5, lw=1,
                    label="from the twist curve")
            bx.legend(fontsize=9, loc="lower center")
        bx.set_ylim(0, 2)
        bx.set_xlabel("span, %")
    axes[0, 0].legend(fontsize=10)
    axes[1, 0].set_ylabel("shell over deck")
    fig.tight_layout()
    save(fig, name)


def blade_stiffness() -> None:
    span_panels("blade_stiffness", ("flapwise", "edgewise", "torsional"), 12)


def blade_mass_axial() -> None:
    span_panels("blade_mass_axial", ("mass", "axial"), 9)


def blades_stiffness() -> None:
    rows = read("blade_span_stiffness")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
    for ax, q in zip(axes, ("flapwise", "edgewise")):
        ax.axhspan(0.95, 1.05, color=GREEN, alpha=0.2)
        ax.axhline(1, color="black", lw=0.8)
        for blade, c, m in BLADES:
            mine = [r for r in rows if r["blade"] == blade and r["quantity"].startswith(q)]
            ax.plot(100 * col(mine, "span_fraction"), col(mine, "ratio"), marker=m, color=c, ms=3.5, lw=1, label=blade)
        ax.set_title(f"{q} bending stiffness", fontsize=11)
        ax.set_xlabel("span, %  (band: ±5 %)")
    axes[0].set_ylabel("shell over deck")
    axes[0].set_ylim(0, 1.6)
    axes[0].legend(loc="lower center")
    fig.tight_layout()
    save(fig, "blades_stiffness")


def blade_errors() -> None:
    """Residual of each mode against its frequency: a trend here would be a mesh or stiffness error, not scatter."""
    rows = [r for r in read("blade_modes") if r["beamdyn_hz"]]
    series = read("blade_high_mode_mesh")
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.4), width_ratios=[1.5, 1])
    ax.axhspan(-5, 5, color=GREEN, alpha=0.12)
    ax.axhline(0, color="black", lw=0.8)
    kinds = {"flap": (BLUE, "o"), "edge": (ORANGE, "s"), "torsion": (RED, "D")}
    for kind, (c, m) in kinds.items():
        for state, fill in (("parked", c), ("rated", "white")):
            mine = [r for r in rows if r["mode"].endswith(kind) and r["state"] == state]
            if mine:
                ax.plot(col(mine, "beamdyn_hz"), col(mine, "error_pct"), m, color=c, mfc=fill, ms=8, label=f"{kind}, {state}")
    for r in rows:
        if r["state"] == "parked":
            note = r["mode"].split()[0] + ("*" if r["status"].startswith("not") else "")
            ax.annotate(note, (float(r["beamdyn_hz"]), float(r["error_pct"])), xytext=(6, 6), textcoords="offset points", fontsize=9)
    ax.set_xlabel("frequency, Hz  (band: ±5 %)")
    ax.set_ylabel("shell against BeamDyn, %")
    ax.set_ylim(-9, 7)
    ax.legend(fontsize=9, ncols=3, loc="upper right")
    h, e = col(series, "element_size_m"), col(series, "error_pct")
    bx.plot(h, e, "o-", color=BLUE, label="worst of the first eight modes")
    bx.axhline(5, color=RED, lw=1.5, label="tolerance")
    bx.set_xscale("log")
    bx.set_xticks(h, [f"{v:g}" for v in h])
    bx.minorticks_off()
    bx.set_ylim(0)
    bx.set_xlabel("element size, m")
    bx.set_ylabel("against CalculiX on the same mesh, %")
    bx.set_ylim(0, 6.2)
    bx.legend(loc="upper left", frameon=False)
    fig.tight_layout()
    save(fig, "blade_errors")


def blade_tip_region() -> None:
    rows = read("blade_tip_region")
    fig, ax = plt.subplots(figsize=(9, 4.2))
    ax.axhspan(-5, 5, color=GREEN, alpha=0.12)
    ax.axhline(0, color="black", lw=0.8)
    for load, c, m in zip(dict.fromkeys(r["load"] for r in rows), (BLUE, ORANGE, RED, GREEN), "osD^"):
        mine = [r for r in rows if r["load"] == load]
        ax.plot(col(mine, "z_m"), col(mine, "error_pct"), marker=m, color=c, label=load)
    ax.set_xlabel("distance from the root, m (tip at 117 m; band: ±5 %)")
    ax.set_ylabel("shell against BeamDyn, %")
    ax.legend(loc="upper left", bbox_to_anchor=(1, 1))
    save(fig, "blade_tip_region")


def blades_vs_deck() -> None:
    """Shell and CalculiX against the same beam: where the two markers coincide, the difference is not this code."""
    rows = read("blades_vs_deck")
    cases = [r["case"] for r in rows if r["blade"] == "IEA-15"]
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.6), sharey=True)
    for ax, (blade, _, _) in zip(axes, BLADES):
        mine = [r for r in rows if r["blade"] == blade]
        ax.axvspan(-5, 5, color=GREEN, alpha=0.12)
        ax.axvline(0, color="black", lw=0.8)
        for i, r in enumerate(mine):
            if r["calculix_error_pct"]:
                ax.plot(float(r["calculix_error_pct"]), i, "s", mfc="none", mec=ORANGE, mew=2, ms=11, label="CalculiX" if i == 1 else None)
            ax.plot(float(r["error_pct"]), i, "o", color=BLUE, ms=6, label="this code" if i == 0 else None)
        ax.set_title(blade, fontsize=11)
        ax.set_yticks(range(len(cases)), cases)
        ax.set_xlim(-10, 35)
    axes[0].invert_yaxis()
    axes[0].legend(loc="lower right")
    axes[1].set_xlabel("against the BeamDyn deck of each blade, %  (band: ±5 %)")
    fig.tight_layout()
    save(fig, "blades_vs_deck")


def blade_torsion() -> None:
    rows = read("blade_span_twist")
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.8))
    n20 = [r for r in rows if r["mesh"] == "N20"]
    x = col(n20, "z_m")
    ax.plot(x, col(n20, "beamdyn_deg"), "-", color=GREEN, lw=2, label="BeamDyn")
    beam = [r for r in n20 if r["beam_deg"]]
    ax.plot(col(beam, "z_m"), col(beam, "beam_deg"), "-", color="black", lw=1.2, label="integral of the deck stiffness")
    ax.plot(x, col(n20, "calculix_deg"), "s", mfc="none", mec=ORANGE, ms=8, mew=1.5, label="CalculiX")
    ax.plot(x, col(n20, "shell_deg"), "o", color=BLUE, ms=4, label="this code")
    ax.set_yscale("log")
    ax.set_ylabel("twist under 1 kN m at the tip, deg")
    ax.legend()
    bx.axhspan(0.95, 1.05, color=GREEN, alpha=0.2)
    bx.axhline(1, color="black", lw=0.8)
    bx.axvspan(23.4, 99.4, color=GREY, alpha=0.10)
    for mesh, c, m in (("N15", ORANGE, "s"), ("N20", BLUE, "o"), ("N30", PURPLE, "^")):
        mine = [r for r in rows if r["mesh"] == mesh and r["ratio"]]
        bx.plot(col(mine, "z_m"), col(mine, "ratio"), marker=m, color=c, ms=4, lw=1, label=f"over the integral, mesh {mesh}")
    outer = [r for r in n20 if float(r["z_m"]) > 25]
    bx.plot(col(outer, "z_m"), col(outer, "ratio_beamdyn"), "--", color=GREEN, lw=1.5, label="over BeamDyn, mesh N20")
    bx.set_ylabel("twist of the shell over the beam")
    bx.set_ylim(0.8, 2.6)
    bx.legend(fontsize=9)
    ax.set_xlabel("distance from the root, m")
    bx.set_xlabel("distance from the root, m")
    fig.tight_layout()
    save(fig, "blade_torsion")


BLADES = (("IEA-15", BLUE, "o"), ("IEA-22", ORANGE, "s"), ("IEA-3.4", GREEN, "^"))


def blades_calculix() -> None:
    rows = read("blades_vs_calculix")
    cases = [r["case"] for r in rows if r["blade"] == "IEA-15"]
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.axvspan(-1, 1, color=GREEN, alpha=0.12)
    ax.axvline(0, color="black", lw=0.8)
    for k, (blade, c, m) in enumerate(BLADES):
        e = [float(r["error_pct"]) for r in rows if r["blade"] == blade]
        ax.plot(e, np.arange(len(cases)) + (k - 1) * 0.22, m, color=c, ms=7, label=blade)
    ax.set_yticks(range(len(cases)), cases)
    ax.invert_yaxis()
    ax.set_xlim(-1.5, 1.5)
    ax.set_xlabel("this code against CalculiX on the same mesh, %  (band: ±1 %)")
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncols=3)
    save(fig, "blades_calculix")


def blades_loads() -> None:
    rows = read("blades_vs_sonata")
    loads = list(dict.fromkeys(r["load"] for r in rows))
    fig, axes = plt.subplots(1, 3, figsize=(11, 4), sharey=True)
    for ax, (blade, _, _) in zip(axes, BLADES):
        ax.axvspan(-5, 5, color=GREEN, alpha=0.12)
        ax.axvline(0, color="black", lw=0.8)
        for setting, c, m, dy in (("default", ORANGE, "s", -0.15), ("full cap", BLUE, "o", 0.15)):
            for i, load in enumerate(loads):
                (r,) = [r for r in rows if (r["blade"], r["load"], r["sonata_setting"]) == (blade, load, setting)]
                pair = [float(r["with_adhesive_pct"]), float(r["without_adhesive_pct"])]
                ax.plot(pair, [i + dy] * 2, "-", color=c, lw=2)
                ax.plot(pair, [i + dy] * 2, m, color=c, ms=7,
                        label=f"beam sections: {setting}" if i == 0 and blade == "IEA-15" else None)
        ax.set_title(blade, fontsize=11)
        ax.set_xlim(-12, 35)
        ax.set_yticks(range(len(loads)), loads)
    axes[0].invert_yaxis()
    axes[1].set_xlabel("tip deflection of the shell against BeamDyn, %  (band: ±5 %)")
    fig.legend(loc="lower center", bbox_to_anchor=(0.5, 0.97), ncols=2)
    save(fig, "blades_loads")


def aero_rotor() -> None:
    rows = [r for r in read("aero_rotor") if r["set"] == "schedule"]
    v = col(rows, "wind_m_s")
    fig, axes = plt.subplots(2, 2, figsize=(10, 6), sharex=True, height_ratios=[2, 1])
    for k, (q, unit, label) in enumerate((("thrust", "MN", "rotor thrust, MN"), ("torque", "MNm", "rotor torque, MN m"))):
        ax, bx = axes[:, k]
        ax.plot(v, col(rows, f"{q}_aerodyn_{unit}"), "s", mfc="none", mec=ORANGE, mew=2, ms=11, label="OpenFAST AeroDyn")
        ax.plot(v, col(rows, f"{q}_{unit}"), "o", color=BLUE, ms=6, label="this code")
        ax.set_ylabel(label)
        ax.set_ylim(0, 1.12 * col(rows, f"{q}_aerodyn_{unit}").max())
        ax.legend(loc="lower right")
        bx.axhspan(-1.5, 1.5, color=GREEN, alpha=0.12)
        bx.axhline(0, color="black", lw=0.8)
        bx.bar(v, col(rows, f"{q}_error_pct"), 0.45, color=BLUE)
        bx.set_ylim(-2.2, 2.2)
        bx.set_ylabel("error, %")
        bx.set_xlabel("wind speed, m/s")
    fig.tight_layout()
    save(fig, "aero_rotor")


def aero_span() -> None:
    rows = [r for r in read("aero_span") if r["compared"] == "yes"]
    fig, axes = plt.subplots(2, 2, figsize=(10, 6.6), sharex=True, height_ratios=[1.6, 1])
    for wind, c, m in ((8.0, BLUE, "o"), (9.0, GREEN, "^"), (12.0, ORANGE, "s")):
        mine = [r for r in rows if float(r["wind_m_s"]) == wind]
        x = col(mine, "radius_m")
        for k, (own, ref) in enumerate((("alpha_deg", "alpha_aerodyn_deg"), ("cn", "cn_aerodyn"))):
            a, b = col(mine, own), col(mine, ref)
            axes[0, k].plot(x, b, "-", color=c, lw=1.8, label=f"AeroDyn, {wind:.0f} m/s")
            axes[0, k].plot(x[::2], a[::2], m, color=c, ms=5, mfc="white", label=f"this code, {wind:.0f} m/s")
            axes[1, k].plot(x, a - b if k == 0 else 100 * (a / b - 1), "-", color=c, marker=m, ms=3.5, lw=1.2)
    axes[0, 0].set_ylabel("angle of attack, deg")
    axes[0, 1].set_ylabel("force coefficient normal to the chord")
    axes[1, 0].set_ylabel("difference, deg")
    axes[1, 1].set_ylabel("difference, %")
    axes[1, 1].axhspan(-2.5, 2.5, color=GREEN, alpha=0.12)
    axes[0, 0].legend(fontsize=9, ncols=2)
    for ax in axes[1]:
        ax.axhline(0, color="black", lw=0.8)
        ax.set_xlabel("radius, m")
    fig.tight_layout()
    save(fig, "aero_span")


def aero_pitch() -> None:
    """The same errors against blade pitch, where the trend is; and the offset from WISDEM with and without tilt and precone."""
    rows = [r for r in read("aero_rotor") if r["set"] in ("schedule", "steady")]
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11, 4.2))
    ax.axhspan(-1.5, 1.5, color=GREEN, alpha=0.12)
    ax.axhline(0, color="black", lw=0.8)
    for q, c, m in (("thrust", BLUE, "o"), ("torque", ORANGE, "s")):
        ax.plot(col(rows, "pitch_deg"), col(rows, f"{q}_error_pct"), m, color=c, ms=7, label=q)
    ax.set_xlabel("blade pitch, deg")
    ax.set_ylabel("against AeroDyn, %  (band: ±1.5 %)")
    ax.legend()
    wis = [r for r in read("aero_vs_wisdem") if r["quantity"].endswith("coefficient")]
    bx.axhline(0, color="black", lw=0.8)
    for q, c, m in (("thrust", BLUE, "o"), ("power", ORANGE, "s")):
        mine = [r for r in wis if r["quantity"].startswith(q)]
        v = col(mine, "wind_m_s")
        bx.plot(v, col(mine, "error_pct"), marker=m, ls="--", mfc="none", color=c, label=f"{q}, tilt and precone zero")
        bx.plot(v, col(mine, "with_tilt_and_cone_error_pct"), marker=m, color=c, label=f"{q}, tilt and precone set")
    bx.set_xlabel("wind speed, m/s")
    bx.set_ylabel("coefficient against WISDEM, %")
    bx.set_ylim(-2, 6)
    bx.legend(fontsize=9)
    fig.tight_layout()
    save(fig, "aero_pitch")


def analytic_rotation() -> None:
    rows = read("analytic_rotation")
    n = np.array([40, 80, 160, 240])
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.2))
    for ax, direction, c, m in zip(axes, ("flapwise", "edgewise"), (BLUE, ORANGE), "os"):
        mine = [r for r in rows if r["direction"] == direction]
        ref, full = float(mine[0]["reference"]), float(mine[0]["with_shear_and_rotary_inertia"])
        ax.plot(n, col(mine, "coefficient"), marker=m, color=c, label="this code")
        ax.axhline(ref, color="black", lw=1.2, label="beam without shear (the test's reference)")
        ax.axhline(full, color=GREEN, ls="--", lw=1.5, label="beam with shear and rotary inertia")
        ax.set_ylim(full - 0.0035, ref + 0.0035)
        ax.ticklabel_format(useOffset=False)
        ax.set_title(f"stiffening coefficient, {direction}", fontsize=11)
        ax.legend(fontsize=9, loc="lower left" if direction == "flapwise" else "upper right")
        axes[2].plot(n, col(mine, "frequency_error_pct"), marker=m, color=c, label=direction)
    axes[2].plot(n, 17.2 * (40 / n) ** 2, ":", color=GREY, label="second order")
    axes[2].axhline(2, color=RED, lw=1.5, label="tolerance")
    axes[2].set_yscale("log")
    axes[2].set_yticks([0.5, 1, 2, 5, 20], ["0.5", "1", "2", "5", "20"])
    axes[2].set_title("frequency error, %", fontsize=11)
    axes[2].legend(fontsize=9)
    for ax in axes:
        ax.set_xscale("log")
        ax.set_xticks(n, n)
        ax.minorticks_off()
        ax.set_xlabel("elements along the span")
    fig.tight_layout()
    save(fig, "analytic_rotation")


def analytic_divergence() -> None:
    rows = [r for r in read("analytic_divergence") if r["case"] == "with feedback"]
    q = np.linspace(0.01, 0.86, 200)
    x = np.pi / 2 * np.sqrt(q)
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2))
    axes[0].plot(q, (1 / np.cos(x) - 1) / (x**2 / 2), "-", color="black", label="closed form")
    axes[0].plot(col(rows, "q_ratio"), col(rows, "amplification"), "o", color=BLUE, ms=8, label="this code")
    axes[0].set_ylabel("twist with feedback over twist without")
    axes[0].set_ylim(0, 8)
    axes[0].legend()
    r, e, t = col(rows, "q_ratio"), col(rows, "tip_error_pct"), col(rows, "tolerance_pct")
    axes[1].fill_between(r, 0, t, color=GREEN, alpha=0.15, label="tolerance")
    axes[1].plot(r, t, color=GREEN, lw=1)
    axes[1].plot(r, e, "o-", color=BLUE, ms=7, label="error")
    axes[1].set_ylabel("error of the tip twist, %")
    axes[1].set_ylim(0, 11)
    axes[1].legend(loc="upper left")
    for ax in axes[:2]:
        ax.set_xlabel("dynamic pressure over divergence pressure")
    for ratio, c, m in ((0.4, ORANGE, "s"), (0.8, BLUE, "o")):
        mine = [p for p in read("analytic_twist_profile") if float(p["q_ratio"]) == ratio]
        axes[2].plot(col(mine, "z_m"), col(mine, "closed_form_deg"), "-", color="black", lw=1.2, label="closed form" if ratio == 0.4 else None)
        axes[2].plot(col(mine, "z_m"), col(mine, "twist_deg"), m, color=c, ms=5, label=f"this code, {ratio} of divergence")
    axes[2].set_xlabel("distance from the root, m")
    axes[2].set_ylabel("twist, deg")
    axes[2].legend(fontsize=9)
    fig.tight_layout()
    save(fig, "analytic_divergence")


# source in the data -> (label, colour, line, marker)
COUPLED = {"OpenFAST": ("OpenFAST, BeamDyn", "black", "-", None), "N20": ("this code, N20", BLUE, "-", "o"),
           "N30": ("this code, N30", ORANGE, "--", "s"), "N20 skin": ("whole-skin reading, N20", GREEN, "-", "^"),
           "N30 skin": ("whole-skin reading, N30", PURPLE, "--", "v")}
RADIUS = 120.97


def coupled_twist() -> None:
    rows = read("coupled_twist")
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(12, 4.6))
    data = {k: [r for r in rows if r["source"] == k] for k in COUPLED}
    x0, y0 = (col(data["OpenFAST"], k) for k in ("radius_m", "twist_deg"))
    for source, (label, c, ls, m) in COUPLED.items():
        x, y = col(data[source], "radius_m"), col(data[source], "twist_deg")
        ax.plot(x / RADIUS, y, ls, color=c, marker=m, ms=3.5, lw=2 if m is None else 1.2, label=label)
        if m:
            bx.plot(x / RADIUS, y - np.interp(x, x0, y0), ls, color=c, marker=m, ms=3.5, lw=1.2, label=label)
    bx.axhline(0, color="black", lw=2)
    ax.set_ylabel("elastic twist, deg (negative: nose-down)")
    bx.set_ylabel("difference from OpenFAST, deg")
    ax.legend(fontsize=9)
    bx.annotate("webs end", (116.2 / RADIUS, -0.72), ha="right", xytext=(-4, 0), textcoords="offset points", fontsize=9)
    for a in (ax, bx):
        a.axvspan(0.7, 1.0, color=GREY, alpha=0.10, lw=0)
        a.axvline(116.2 / RADIUS, color=GREY, ls=":", lw=1.2)
        a.set_xlabel("radius over tip radius")
    fig.tight_layout()
    save(fig, "coupled_twist")


def coupled_loads() -> None:
    rows = read("coupled_loads")

    def pick(source, rotor):
        return [r for r in rows if r["source"] == source and r["rotor"] == rotor]

    fig, axes = plt.subplots(2, 3, figsize=(14, 7.2), sharex=True)
    quantities = (("alpha_deg", 1, "angle of attack, deg"), ("normal_N_m", 1e-3, "normal load, kN/m"), ("tangential_N_m", 1e-3, "tangential load, kN/m"))
    for j, (key, scale, label) in enumerate(quantities):
        ax, bx = axes[:, j]
        for rotor, ls in (("rigid", "--"), ("flexible", "-")):
            ref, own = pick("OpenFAST", rotor), pick("this code" if rotor == "rigid" else "N20", rotor)
            ax.plot(col(ref, "radius_m") / RADIUS, scale * col(ref, key), ls, color="black", lw=1.6, label=f"OpenFAST, {rotor}")
            ax.plot(col(own, "radius_m") / RADIUS, scale * col(own, key), "o" if rotor == "flexible" else "s", color=BLUE if rotor == "flexible" else ORANGE,
                    ms=4, mfc="white", label=f"this code, {rotor}")
        for source, rigid, c, ls, m, name in (("OpenFAST", "OpenFAST", "black", "-", None, "OpenFAST"), ("N20", "this code", BLUE, "-", "o", "this code, N20"),
                                              ("N20 skin", "this code", GREEN, "-", "^", "whole-skin reading, N20")):
            bend, stiff = pick(source, "flexible"), pick(rigid, "rigid")
            bx.plot(col(stiff, "radius_m") / RADIUS, scale * (col(bend, key) - col(stiff, key)), ls, color=c, marker=m, ms=3.5, lw=1.4, label=name)
        tables = pick("this code, AeroDyn tables", "rigid")
        if key == "tangential_N_m":
            inner = [r for r in tables if float(r["radius_m"]) < 0.3 * RADIUS]
            ax.plot(col(inner, "radius_m") / RADIUS, scale * col(inner, key), "+", color=RED, ms=8, label="this code, rigid,\nAeroDyn's airfoil tables")
            ax.legend(fontsize=9, loc="lower center")
        bx.axhline(0, color=GREY, lw=0.8)
        ax.set_ylabel(label)
        bx.set_ylabel("flexible minus rigid, " + label.split(", ")[1])
        bx.set_xlabel("radius over tip radius")
    axes[0, 0].set_ylim(0, 20)
    axes[1, 0].set_ylim(-4, 2)
    axes[0, 1].legend(fontsize=9)
    axes[1, 1].legend(fontsize=9)
    fig.tight_layout()
    save(fig, "coupled_loads")


def coupled_deflection() -> None:
    rows = read("coupled_deflection")
    fig, axes = plt.subplots(2, 2, figsize=(11, 6.6), sharex=True, height_ratios=[1.6, 1])
    data = {k: [r for r in rows if r["source"] == k] for k in COUPLED}
    ref = data["OpenFAST"]
    for j, (key, label) in enumerate((("flap_m", "flapwise deflection, m (positive: downwind)"), ("edge_m", "edgewise deflection, m"))):
        for source in ("OpenFAST", "N20", "N30", "N20 skin"):
            name, c, ls, m = COUPLED[source]
            x, y = col(data[source], "radius_m"), col(data[source], key)
            axes[0, j].plot(x / RADIUS, y, ls, color=c, marker=m, ms=3, markevery=3, lw=2 if m is None else 1.2, label=name)
            if m:
                axes[1, j].plot(x / RADIUS, y - np.interp(x, col(ref, "radius_m"), col(ref, key)), ls, color=c, marker=m, ms=3, markevery=3, lw=1.2)
        axes[0, j].set_ylabel(label)
        axes[1, j].set_ylabel("minus OpenFAST, m")
        axes[1, j].axhline(0, color="black", lw=2)
        axes[1, j].set_xlabel("radius over tip radius")
    axes[0, 0].legend(fontsize=9)
    fig.tight_layout()
    save(fig, "coupled_deflection")


def coupled_history() -> None:
    rows = read("coupled_history")
    fig, axes = plt.subplots(2, 2, figsize=(12, 6.8), width_ratios=[1.5, 1])
    for i, (key, label) in enumerate((("tip_flap_m", "tip deflection, flapwise, m"), ("thrust_MN", "three times the thrust of one blade, MN"))):
        for source in ("OpenFAST", "N20", "N30"):
            name, c, ls, _ = COUPLED[source]
            mine = [r for r in rows if r["source"] == source]
            t, y = col(mine, "time_s"), col(mine, key)
            if source == "OpenFAST" and key == "thrust_MN":
                name = "OpenFAST, whole rotor"
            for ax in axes[i]:
                ax.plot(t, y, ls, color=c, lw=1.6, label=name)
        axes[i, 0].set_ylabel(label)
        axes[i, 0].set_xlim(0, 30)
        axes[i, 1].set_xlim(60 - 2 * 60 / 7.56, 60)
        late = [float(r[key]) for r in rows if float(r["time_s"]) > 44 and "skin" not in r["source"]]
        pad = 0.15 * (max(late) - min(late))
        axes[i, 1].set_ylim(min(late) - pad, max(late) + pad)
        axes[i, 0].legend(fontsize=9, loc="lower right")
    axes[0, 0].set_title("start", fontsize=11)
    axes[0, 1].set_title("last two revolutions", fontsize=11)
    for ax in axes[1]:
        ax.set_xlabel("time, s")
    fig.tight_layout()
    save(fig, "coupled_history")


# source in the data -> (label, colour, line)
SHEAR = {"OpenFAST, unsteady": ("OpenFAST, unsteady airfoils", "black", "-"), "OpenFAST, quasi-steady": ("OpenFAST, quasi-steady airfoils", GREEN, "--"),
         "N20": ("this code, N20", BLUE, "-"), "N30": ("this code, N30", ORANGE, "--"), "this code": ("this code", BLUE, "-")}


def shear_curves(rotor: str) -> dict:
    data = {}
    for r in read("shear_curves"):
        if r["rotor"] == rotor:
            data.setdefault(r["source"], []).append(r)
    return data


def azimuth_axis(ax) -> None:
    ax.set_xlim(0, 360)
    ax.set_xticks(range(0, 361, 90))


def shear_rigid() -> None:
    data = shear_curves("rigid")
    fig, axes = plt.subplots(2, 3, figsize=(14, 7), sharex=True)
    for ax, (q, name) in zip(axes, (("torque", "torque of one blade, MN m"), ("thrust", "thrust of one blade, kN"))):
        for source in ("OpenFAST, unsteady", "OpenFAST, quasi-steady", "this code"):
            label, c, ls = SHEAR[source]
            rows, x = data[source], col(data[source], "azimuth_deg")
            own = col(data["this code"], f"{q}_increment")
            ax[0].plot(x, col(rows, f"{q}_uniform"), ls, color=c, lw=2, label=label.replace("OpenFAST", "AeroDyn"))
            ax[1].plot(x, col(rows, f"{q}_increment"), ls, color=c, lw=2)
            if source != "this code":
                ax[2].plot(x, own - col(rows, f"{q}_increment"), ls, color=c, lw=2)
        ax[2].axhline(0, color=GREY, lw=0.8)
        ax[0].set_ylabel(name)
        for a in ax:
            azimuth_axis(a)
    axes[0, 0].legend(fontsize=9)
    for a, title in zip(axes[0], ("uniform wind (tilt only)", "change caused by shear", "this change: this code minus each AeroDyn")):
        a.set_title(title, fontsize=11)
    for a in axes[1]:
        a.set_xlabel("azimuth, deg (0: blade up)")
    fig.tight_layout()
    save(fig, "shear_rigid")


def shear_increment() -> None:
    data = shear_curves("flexible")
    fig, axes = plt.subplots(4, 2, figsize=(12, 13), sharex=True)
    for ax, (q, name) in zip(axes, (("torque", "torque, MN m"), ("thrust", "thrust, kN"), ("flap", "flap deflection, m"), ("edge", "edge deflection, m"))):
        for source in ("OpenFAST, unsteady", "OpenFAST, quasi-steady", "N20", "N30"):
            label, c, ls = SHEAR[source]
            ax[0].plot(col(data[source], "azimuth_deg"), col(data[source], f"{q}_increment"), ls, color=c, lw=2, label=label)
        for source in ("OpenFAST, unsteady", "OpenFAST, quasi-steady"):
            for mesh, ls in (("N20", "-"), ("N30", ":")):
                ax[1].plot(col(data[mesh], "azimuth_deg"), col(data[mesh], f"{q}_increment") - col(data[source], f"{q}_increment"), ls,
                           color=SHEAR[source][1], lw=2, label=f"{mesh} minus {SHEAR[source][0]}")
        ax[1].axhline(0, color=GREY, lw=0.8)
        ax[0].set_ylabel(name)
        for a in ax:
            azimuth_axis(a)
    axes[0, 0].set_title("change caused by shear, one blade", fontsize=11)
    axes[0, 1].set_title("difference from OpenFAST", fontsize=11)
    axes[0, 0].legend(fontsize=9)
    axes[2, 1].legend(fontsize=8, loc="upper right")
    for a in axes[-1]:
        a.set_xlabel("azimuth, deg (0: blade up)")
    fig.tight_layout()
    save(fig, "shear_increment")


def shear_errors() -> None:
    """Amplitude and phase differences in one plane, with the accepted region."""
    fig, ax = plt.subplots(figsize=(8.5, 5.6))
    ax.add_patch(plt.Rectangle((-5, -2.9), 10, 5.8, color=GREEN, alpha=0.15, lw=0))
    ax.axhline(0, color=GREY, lw=0.8)
    ax.axvline(0, color=GREY, lw=0.8)
    marker = {"Torque": "o", "Thrust": "s", "Flap deflection near the tip": "^", "Edge deflection near the tip": "D"}
    for r in read("shear_flexible"):
        full = r["reference"].startswith("unsteady")
        x, y = float(r["n30_amplitude_pct"]), float(r["n30_phase_deg"])
        ax.plot(x, y, marker[r["quantity"]], color=BLUE, mfc=BLUE if full else "white", ms=9, mew=1.8)
        name = r["quantity"].split()[0].lower()
        ax.annotate(name, (x, y), xytext=(9, -4), textcoords="offset points", fontsize=10)
    for r in read("shear_rigid"):
        full = r["reference"].startswith("unsteady")
        x, y = float(r["amplitude_pct"]), float(r["phase_deg"])
        ax.plot(x, y, marker[r["quantity"]], color=ORANGE, mfc=ORANGE if full else "white", ms=9, mew=1.8)
        if full:
            ax.annotate(r["quantity"].lower(), (x, y), xytext=(9, -4), textcoords="offset points", fontsize=10)
    for c, face, label in ((BLUE, BLUE, "flexible, against unsteady airfoils"), (BLUE, "white", "flexible, against quasi-steady airfoils"),
                           (ORANGE, ORANGE, "rigid, against unsteady airfoils"), (ORANGE, "white", "rigid, against quasi-steady airfoils")):
        ax.plot([], [], "o", color=c, mfc=face, mew=1.8, ms=8, label=label)
    ax.set_xlim(-8, 30)
    ax.set_ylim(-11, 8)
    ax.set_xlabel("difference in amplitude, %")
    ax.set_ylabel("difference in phase, deg (negative: this code is later)")
    ax.legend(fontsize=9, loc="upper right")
    save(fig, "shear_errors")


def shear_twist() -> None:
    rows, readings = read("shear_twist"), read("shear_harmonics")
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))
    for source in ("OpenFAST, unsteady", "OpenFAST, quasi-steady", "N20", "N30"):
        label, c, ls = SHEAR[source]
        mine = [r for r in rows if r["source"] == source]
        x, y = col(mine, "radius_m") / RADIUS, col(mine, "re_deg") + 1j * col(mine, "im_deg")
        load = {r["wind"]: complex(float(r["re1"]), float(r["im1"])) for r in readings
                if (r["rotor"], r["source"], r["quantity"]) == ("flexible", source, "thrust")}
        turn = np.angle(load["shear"] - load["uniform"])
        style = dict(color=c, lw=1.6, marker="." if source in ("N20", "N30") else None, ms=5)
        axes[0].plot(x, abs(y), ls, label=label, **style)
        axes[1].plot(x, (np.degrees(np.angle(y) - turn) + 270) % 360 - 270, ls, **style)
        axes[2].plot(x, (y * np.exp(-1j * turn)).real, ls, **style)
    st = read("shear_twist_stations")
    axes[2].plot(col(st, "station"), col(st, "static_shell_moment"), "^", color=RED, ms=8, label="static estimate, linear shell")
    axes[2].plot(col(st, "station"), col(st, "static_beam_moment"), "v", color=PURPLE, ms=8, label="static estimate, linear beam")
    axes[2].axhline(0, color=GREY, lw=0.8)
    axes[1].set_ylim(-275, 95)
    axes[1].set_yticks(range(-270, 91, 45))
    axes[0].set_ylabel("amplitude, deg")
    axes[1].set_ylabel("phase against the thrust of the same model, deg")
    axes[2].set_ylabel("part in phase with the thrust, deg (positive: nose-up)")
    axes[0].legend(fontsize=9)
    axes[2].legend(fontsize=9, loc="upper left")
    for ax in axes:
        ax.axvline(116.2 / RADIUS, color=GREY, ls=":", lw=1.2)
        ax.set_xlabel("radius over tip radius")
    axes[0].annotate("webs end", (116.2 / RADIUS, 0.09), ha="right", xytext=(-4, 0), textcoords="offset points", fontsize=9)
    fig.tight_layout()
    save(fig, "shear_twist")


def shear_twist_offset() -> None:
    rows = read("shear_twist_offset")
    fig, ax = plt.subplots(figsize=(7.6, 4.8))
    x = col(rows, "offset")
    for key, label, c, marker in (("r60", "0.6 R", BLUE, "o"), ("r80", "0.8 R", ORANGE, "s")):
        ax.plot(x, col(rows, key), marker=marker, color=c, lw=1.8, label=label)
    ax.axhline(0, color=GREY, lw=0.8)
    ax.axvline(0, color=GREY, lw=0.8, ls=":")
    for at, text, side in ((x[0], "shape as built", "left"), (x[-1], "shape under the mean load", "right")):
        ax.axvline(at, color=GREY, lw=0.8, ls="--")
        ax.annotate(text, (at, -0.235 if side == "left" else 0.03), xytext=(5 if side == "left" else -5, 0), textcoords="offset points", ha=side, fontsize=9)
    ax.set_xlabel("tip offset from the root axis, m (positive: downwind)")
    ax.set_ylabel("twist under the oscillating edgewise load, deg\n(positive: nose-up)")
    ax.legend(title="radius")
    fig.tight_layout()
    save(fig, "shear_twist_offset")


def nonlinear_twist() -> None:
    """Twist under the edgewise load along the span, and the nonlinear change against the load."""
    span, rows = read("nonlinear_edge_span"), read("nonlinear_edge")
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8))
    ax = axes[0]
    for mesh, load, c, m in (("N20", "100", BLUE, "o"), ("N20", "75", BLUE, "o"), ("N30", "75", ORANGE, "s")):
        mine = [r for r in span if r["mesh"] == mesh and r["load_pct"] == load]
        x = col(mine, "station")
        if load == "75":
            ax.plot(x, col(mine, "shell_nonlinear"), "-" if mesh == "N20" else "--", color=c, marker=m, ms=4, markevery=2 if mesh == "N20" else (1, 2), lw=1.3, label=f"shell, nonlinear, {mesh}")
        elif mesh == "N20":
            ax.plot(x, col(mine, "shell_linear"), ":", color=c, lw=2, label="shell, linear")
    beam = [r for r in span if r["mesh"] == "N20" and r["load_pct"] == "75"]
    ax.plot(col(beam, "station"), col(beam, "shell_skin"), "-.", color=GREEN, lw=1.8, label="the same, change of load on the skin, N20")
    ax.plot(col(beam, "station"), col(beam, "beam_linear"), ":", color="black", lw=2, label="BeamDyn, linear")
    ax.plot(col(beam, "station"), col(beam, "beam_nonlinear"), "-", color="black", lw=1.8, label="BeamDyn, nonlinear")
    ax.axhline(0, color=GREY, lw=0.8)
    ax.set_xlabel("radius over tip radius")
    ax.set_ylabel("twist from the edgewise load, deg (positive: nose-up)")
    ax.set_title("at 75 % of the load", fontsize=11)
    ax.legend(fontsize=9, loc="upper left")
    bx = axes[1]
    for station, c in (("0.6", BLUE), ("0.8", ORANGE), ("0.9", GREEN)):
        for mesh, m, ls in (("N20", "o", "-"), ("N30", "s", " ")):
            mine = sorted((r for r in rows if r["mesh"] == mesh and r["station"] == station), key=lambda r: float(r["load_pct"]))
            bx.plot(col(mine, "load_pct"), col(mine, "shell_nonlinear") - col(mine, "shell_linear"), ls, color=c, marker=m, mfc=c if mesh == "N20" else "none", ms=6 if mesh == "N20" else 9, lw=1.3,
                    label=f"shell, {mesh}, {station} R")
        mine = sorted((r for r in rows if r["mesh"] == "N20" and r["station"] == station), key=lambda r: float(r["load_pct"]))
        bx.plot(col(mine, "load_pct"), col(mine, "beam_nonlinear") - col(mine, "beam_linear"), "--", color=c, lw=1.3, label=f"BeamDyn, {station} R")
        bx.plot(col(mine, "load_pct"), col(mine, "change_exact"), ":", color=c, lw=2, label=f"beam, direct, {station} R")
    bx.set_xlabel("load, % of the rated point")
    bx.set_ylabel("nonlinear minus linear twist, deg")
    bx.set_title("change of load on the spar caps", fontsize=11)
    bx.set_ylim(-0.3, 0.005)
    bx.legend(fontsize=8, ncols=3, loc="lower left")
    fig.tight_layout()
    save(fig, "nonlinear_twist")


def nonlinear_cause() -> None:
    """The change at 0.9 R with and without buckling of the skin behind the webs."""
    rows = read("nonlinear_cause")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4))
    for mesh, c, m, ls in (("N20", BLUE, "o", "-"), ("N30", ORANGE, "s", "--")):
        mine = [r for r in rows if r["mesh"] == mesh]
        for ax, key in zip(axes, ("mean", "edge")):
            for kind, face, label in (("built", c, "shell as built"), ("stiff", "none", "shell that cannot buckle"), ("held", GREEN, "sections keep their shape")):
                part = [r for r in mine if r[f"{key}_{kind}"] != ""]
                if not part:
                    continue
                ax.plot(col(part, "load_pct"), col(part, f"{key}_{kind}"), ls, color=GREEN if kind == "held" else c, marker=m, mfc=face, ms=6 if mesh == "N20" else 9, lw=1.3, label=f"{label}, {mesh}")
    beam = [r for r in rows if r["mesh"] == "N20" and r["mean_beam"] != ""]
    axes[0].plot(col(beam, "load_pct"), col(beam, "mean_beam"), color="black", lw=1.8, label="beam, integrated directly")
    axes[1].axhline(1, color="black", lw=1.2)
    axes[0].set_ylabel("nonlinear minus linear twist, deg")
    axes[1].set_ylabel("nonlinear change, shell over beam")
    axes[1].set_ylim(0, 1.25)
    axes[0].set_title("mean load, 0.9 R", fontsize=11)
    axes[1].set_title("change of the edgewise load on the skin, 0.9 R", fontsize=11)
    for ax in axes:
        ax.set_xlabel("load, % of the rated point")
        ax.legend(fontsize=9, loc="lower left")
    fig.tight_layout()
    save(fig, "nonlinear_cause")


def nonlinear_mean() -> None:
    rows = read("nonlinear_mean")
    fig, axes = plt.subplots(1, 3, figsize=(13, 4.3))
    for ax, station in zip(axes, ("0.6", "0.8", "0.9")):
        for mesh, m, ls in (("N20", "o", "-"), ("N30", "s", " ")):
            mine = sorted((r for r in rows if r["mesh"] == mesh and r["station"] == station), key=lambda r: float(r["load_pct"]))
            x = col(mine, "load_pct")
            ax.plot(x, col(mine, "shell_nonlinear"), ls, color=BLUE if mesh == "N20" else ORANGE, marker=m, mfc=BLUE if mesh == "N20" else "none", ms=5 if mesh == "N20" else 9, lw=1.4, label=f"shell, nonlinear, {mesh}")
            if mesh == "N20":
                ax.plot(x, col(mine, "shell_linear"), ":", color=BLUE, lw=2, label="shell, linear")
                ax.plot(x, col(mine, "beam_linear"), ":", color="black", lw=2, label="BeamDyn, linear")
                ax.plot(x, col(mine, "beam_nonlinear"), "-", color="black", lw=1.6, label="BeamDyn, nonlinear")
        ax.set_title(f"{station} R", fontsize=11)
        ax.set_xlabel("load, % of the rated point")
    axes[0].set_ylabel("elastic twist, deg (negative: nose-down)")
    axes[0].legend(fontsize=9)
    fig.tight_layout()
    save(fig, "nonlinear_mean")


def section_shape() -> None:
    """The same loads on the blade as it is and on a blade whose sections keep their shape: mean twist near the root, oscillating twist near the tip."""
    rows = read("section_shape_mean")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
    for ax, mesh in zip(axes, ("N20", "N30")):
        mine = [r for r in rows if r["mesh"] == mesh and float(r["station"]) <= 0.6]
        x = col(mine, "station")
        for key, c, m, label in (("run_box", BLUE, "o", "coupled run, box"), ("run_skin", GREEN, "s", "coupled run, whole skin")):
            ax.plot(x, col(mine, key), m, color=c, ms=5, label=label)
        ax.plot(x, col(mine, "as_built_box"), color=BLUE, lw=1.2, label="static, blade as it is, box")
        ax.plot(x, col(mine, "as_built_skin"), color=GREEN, lw=1.2, label="static, blade as it is, whole skin")
        ax.plot(x, col(mine, "held_in_shape_box"), color=RED, lw=1.8, label="static, sections keep their shape, both readings")
        ax.axhline(0, color=GREY, lw=0.8)
        ax.set_title(mesh, fontsize=11)
        ax.set_xlabel("radius over tip radius")
    axes[0].set_ylabel("mean elastic twist, deg (positive: nose-up)")
    axes[0].legend(fontsize=9, loc="lower left")
    fig.tight_layout()
    save(fig, "section_shape_root")

    rows = read("section_shape_wave")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
    for ax, mesh in zip(axes, ("N20", "N30")):
        mine = [r for r in rows if r["mesh"] == mesh and float(r["station"]) >= 0.6]
        x = col(mine, "station")
        ax.plot(x, col(mine, "run"), "o", color=BLUE, ms=6, label="coupled run")
        ax.plot(x, col(mine, "built"), color=BLUE, lw=1.3, label="steady oscillation, blade as it is")
        ax.plot(x, col(mine, "held"), color=RED, lw=1.8, label="same, sections keep their shape")
        ax.axvline(116.2 / RADIUS, color=GREY, ls=":", lw=1.2)
        ax.annotate("webs end", (116.2 / RADIUS, 0.02), ha="right", xytext=(-4, 0), textcoords="offset points", fontsize=9)
        ax.set_ylim(0, 0.38)
        ax.set_title(mesh, fontsize=11)
        ax.set_xlabel("radius over tip radius")
    axes[0].set_ylabel("amplitude of the twist, deg")
    axes[0].legend(fontsize=9, loc="lower left")
    fig.tight_layout()
    save(fig, "section_shape_tip")


if __name__ == "__main__":
    overview()
    family_errors("elements", "elements_errors")
    family_errors("solver", "solver_errors")
    for draw in (elements_published, elements_convergence, elements_cause, large_rotation, solver_laminates, blade_stiffness, blade_mass_axial, blade_errors,
                 blade_tip_region,
                 blade_torsion, blades_calculix, blades_vs_deck, blades_stiffness, blades_loads, aero_rotor, aero_span, aero_pitch,
                 analytic_rotation, analytic_divergence, coupled_twist, coupled_loads, coupled_deflection, coupled_history,
                 shear_rigid, shear_increment, shear_errors, shear_twist, shear_twist_offset, nonlinear_twist, nonlinear_mean, nonlinear_cause, section_shape):
        draw()
    print(f"{len(list(OUT.glob('*.png')))} figures in {OUT.name}/")
