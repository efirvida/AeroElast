"""L5 two-way T10 (S8.2 S2, user L14 item 2): pure helpers for the CalculiX linear / NLGEOM runs of the rotating IEA-15 shell blade.

No ``aeroelast`` import: deck cards, FRD block reading, increments per unit load and the comparison tables are plain numpy / text so they
are unit-tested (``tools/tests/test_l5tw_t10_core.py``).  The driver is ``tools/l5tw_t10_run.py``.

Conventions (the T8 frame, ``tools/l5tw_t8_run.py``): blade axis +z with the root at z = 0, rotor axis +y through ``(0, 0, -hub_radius)``,
nodal DEAD loads (``*CLOAD`` keeps its direction under ``*STEP, NLGEOM``), rotor speed as ``*DLOAD ... CENTRIF`` (omega^2, point on the axis,
axis direction).  ``lam`` is the load factor of the aero load (1 = rated); all responses are per unit load, ``(u(lam) - u0) / lam`` with ``u0``
the state at lam = 0 (zero parked, the centrifugal state rotating), BeamDyn's ``(x(s) - x0) / s``.
"""

from __future__ import annotations

import numpy as np

SETS = ("EALLOUTERSHELLELS", "EALLWEBELS")  # skin and web element sets of the deck writer: their union is every element
FRACTIONS = (0.6, 0.8, 0.95)

# Optional tighter *CONTROLS, PARAMETERS=FIELD (R_n 1e-4, C_n 1e-3; the rest are the CalculiX defaults).  NOT used by default: measured on the
# uniform-thickness proxy, the tighter residual test never passes (corrections reach 1e-14 and ccx still reports "no convergence" until the
# increment is cut back); the defaults converge in 2 iterations per increment with a final correction ~1e-5 of the increment.
FIELD_CONTROLS = "*CONTROLS, PARAMETERS=FIELD\n1.e-4, 1.e-3, 0.01, 0.01, 0.02, 1.e-5, 1.e-3, 0.01\n"


def centrif_block(omega2: float, point, axis) -> str:
    """``*DLOAD`` CENTRIF over every element: ``omega2`` [rad^2/s^2], ``point`` a point of the rotation axis, ``axis`` its direction."""
    p, a = np.asarray(point, float), np.asarray(axis, float)
    if p.shape != (3,) or a.shape != (3,) or not np.linalg.norm(a) > 0.0:
        raise ValueError("point and axis must be 3-vectors, axis non-zero")
    a = a / np.linalg.norm(a)
    out = "*DLOAD\n"
    for s in SETS:
        out += f"{s}, CENTRIF, {omega2:.12e}, {p[0]:.9g}, {p[1]:.9g}, {p[2]:.9g}, {a[0]:.9g}, {a[1]:.9g}, {a[2]:.9g}\n"
    return out


def cload_block(f3, lam: float = 1.0, op: str = "NEW") -> str:
    """``*CLOAD`` card of the (n, 3) nodal force array times ``lam`` (node label = index + 1, components 1..3, zeros skipped)."""
    f3 = np.asarray(f3, float)
    out = f"*CLOAD, OP={op}\n"
    for i in np.nonzero(np.any(f3 != 0.0, axis=1))[0]:
        for d in range(3):
            if f3[i, d] != 0.0:
                out += f"{i + 1}, {d + 1}, {lam * f3[i, d]:.12e}\n"
    return out


def static_step(*, nlgeom: bool, body: str, init: float = 1.0, minimum: float = 1.0e-5, maximum: float = 1.0, max_inc: int = 300,
                perturbation: bool = False, controls: bool = False) -> str:
    """One ``*STEP`` of ``*STATIC`` (time 1) writing the nodal displacements at its last increment only.

    ``perturbation`` = ``*STEP, PERTURBATION`` (linear response about the preloaded state, stress stiffening kept); it excludes ``nlgeom``.
    """
    if nlgeom and perturbation:
        raise ValueError("a perturbation step is linear")
    head = "*STEP, PERTURBATION\n" if perturbation else (f"*STEP, NLGEOM, INC={max_inc}\n" if nlgeom else "*STEP\n")
    ctl = FIELD_CONTROLS if (nlgeom and controls) else ""
    return (head + ctl + f"*STATIC\n{init:g}, 1., {minimum:g}, {maximum:g}\n" + body
            + "*NODE FILE, OUTPUT=2D, FREQUENCY=100000\nU\n*END STEP\n")


def case_steps(*, state: str, kind: str, lams, f3, omega2: float, point, axis, nlgeom_init: float = 0.25) -> tuple[str, list[float]]:
    """Cards after ``*BOUNDARY`` (root clamp excluded) and the load factor of each output block, in file order.

    ``state``: ``parked`` | ``rot``; ``kind``: ``lin`` | ``nl``.  Block layout (the frd carries one DISP block per step):
    * parked: one step per factor of ``lams`` (``lin``: linear ``*STATIC``, ``nl``: ``NLGEOM``); the loads of a step REPLACE the previous one.
    * rot: block 0 = the centrifugal state (``lin``: linear ``*STATIC``; ``nl``: ``NLGEOM`` from zero speed), the label ``0.0``; then one block
      per factor of ``lams``: ``nl`` = NLGEOM steps with the centrifugal DLOAD kept (default ``OP=MOD``), ``lin`` = ``*STEP, PERTURBATION`` steps
      (the aero response linearised about the preloaded state; ``K + K_G + K_SP`` of the production solve).
    Dead aero load factors must be increasing for ``nl``; the output of a block is the TOTAL field, ``u0`` is the block 0 of a rotating case.
    """
    lams = [float(x) for x in lams]
    if state not in ("parked", "rot") or kind not in ("lin", "nl"):
        raise ValueError(f"unknown state/kind {state!r}/{kind!r}")
    if not lams or any(x <= 0.0 for x in lams):
        raise ValueError("load factors must be positive")
    if kind == "nl" and lams != sorted(lams):
        raise ValueError("NLGEOM load factors must be increasing")
    nl = kind == "nl"
    steps, labels = "", []
    if state == "rot":
        steps += static_step(nlgeom=nl, body=centrif_block(omega2, point, axis), init=nlgeom_init if nl else 1.0, maximum=nlgeom_init if nl else 1.0)
        labels.append(0.0)
    for k, lam in enumerate(lams):
        first = k == 0
        body = cload_block(f3, lam, "NEW" if first or state == "parked" else "MOD")
        pert = state == "rot" and not nl
        steps += static_step(nlgeom=nl, body=body, init=nlgeom_init if nl else 1.0, maximum=nlgeom_init if nl else 1.0, perturbation=pert)
        labels.append(lam)
    return steps, labels


def cut_before_boundary(text: str) -> str:
    """Model-data part of a ``write_ccx_mesh`` deck: everything before its own ``*BOUNDARY`` (and the comment lines just above it)."""
    lines = text.splitlines(keepends=True)
    cut = next((i for i, ln in enumerate(lines) if ln.startswith("*BOUNDARY")), None)
    if cut is None:
        raise ValueError("no *BOUNDARY card in the deck")
    while cut > 0 and lines[cut - 1].startswith("**"):
        cut -= 1
    return "".join(lines[:cut])


def frd_disp_blocks(lines, n_nodes: int) -> list[np.ndarray]:
    """Every DISP block of an FRD (iterable of lines) as an (n_nodes, 3) array of corner nodes 1..n_nodes, NaN where a node is absent.

    Fixed width ``(1X,'-1',I10,3E12.5)``: node in columns 4-13, components in the next 12-wide fields (a negative component abuts the
    previous one, so no whitespace split).  Mid-side labels above ``n_nodes`` are skipped.
    """
    blocks, cur = [], None
    for line in lines:
        if line.startswith(" -4") and "DISP" in line.upper():
            cur = np.full((n_nodes, 3), np.nan)
            blocks.append(cur)
        elif cur is None:
            continue
        elif line.startswith(" -3"):
            cur = None
        elif line.startswith(" -1"):
            nid = int(line[3:13])
            if 1 <= nid <= n_nodes:
                cur[nid - 1] = (float(line[13:25]), float(line[25:37]), float(line[37:49]))
    return blocks


def increments(blocks, labels, rot: bool) -> dict[float, np.ndarray]:
    """``{lam: u(lam) - u0}`` (n, 3) from the output blocks and their load factors; ``u0`` = block of label 0 (rotating) else zero."""
    if len(blocks) != len(labels):
        raise ValueError(f"{len(blocks)} DISP blocks for {len(labels)} expected")
    u0 = np.zeros_like(blocks[0])
    if rot:
        if labels[0] != 0.0:
            raise ValueError("rotating case: block 0 must be the centrifugal state")
        u0 = blocks[0]
    return {lam: np.asarray(b, float) - u0 for lam, b in zip(labels, blocks, strict=True) if lam != 0.0}


def per_unit(du, lam: float):
    """Response per unit load."""
    if not lam > 0.0:
        raise ValueError("load factor must be positive")
    return np.asarray(du, float) / float(lam)


def at_stations(r, y, fractions=FRACTIONS) -> dict[float, float]:
    """``y`` of the strip profile ``y(r)`` at ``r = frac * r[-1]`` (linear interpolation, non-finite samples dropped)."""
    r, y = np.asarray(r, float), np.asarray(y, float)
    ok = np.isfinite(r) & np.isfinite(y)
    return {f: float(np.interp(f * float(r[-1]), r[ok], y[ok])) for f in fractions}


def rel_gap(a: float, b: float) -> float | None:
    """``a / b - 1`` (None when ``b`` is zero)."""
    return None if abs(b) < 1e-300 else a / b - 1.0


def reading_diff(a: dict, b: dict) -> dict:
    """Entry-wise ``a - b`` of two readings ``{tip_flap, tip_edge, twist: {frac: deg}}`` (absolute, per unit load)."""
    return {"tip_flap": a["tip_flap"] - b["tip_flap"], "tip_edge": a["tip_edge"] - b["tip_edge"],
            "twist": {f: a["twist"][f] - b["twist"][f] for f in a["twist"]}}


def nl_minus_lin_gap(ccx_nl: dict, ccx_lin: dict, bd_nl: dict, bd_lin: dict) -> dict:
    """``{ccx: nl - lin, bd: nl - lin, ratio}``; ratio = ccx / bd per quantity (None where BeamDyn's difference vanishes)."""
    c, b = reading_diff(ccx_nl, ccx_lin), reading_diff(bd_nl, bd_lin)

    def ratio(x, y):
        return None if abs(y) < 1e-12 else x / y

    return {"ccx": c, "bd": b, "ratio": {"tip_flap": ratio(c["tip_flap"], b["tip_flap"]), "tip_edge": ratio(c["tip_edge"], b["tip_edge"]),
                                        "twist": {f: ratio(c["twist"][f], b["twist"][f]) for f in c["twist"]}}}


def _f(v, p=3):
    return "n/a" if v is None else f"{v:+.{p}f}"


def reading_row(label: str, rd: dict, extra: str = "") -> str:
    return (f"| {label} | {_f(rd['tip_flap'])} | {_f(rd['tip_edge'])} | " + " | ".join(_f(rd["twist"][f]) for f in FRACTIONS) + f" | {extra} |")


TABLE_HEAD = ["| source | tip flap [m] | tip edge [m] | tw 0.6 | tw 0.8 | tw 0.95 | note |", "|---|---|---|---|---|---|---|"]


def shell_reading(strips_r, deg, tip_flap: float, tip_edge: float) -> dict:
    """Reading of a shell field: production strip twist ``deg`` (per strip, NaN allowed) interpolated at r/R 0.6 / 0.8 / 0.95 + the tip."""
    return {"tip_flap": float(tip_flap), "tip_edge": float(tip_edge), "twist": at_stations(strips_r, deg)}


def bd_reading(strips_r, strips_z, bd_z, bd_u, bd_twist_deg) -> dict:
    """BeamDyn reading: tip flap / edge = last node of ``bd_u`` (mesh frame, columns x = edge, y = flap) and its twist interpolated at the
    span ``z`` of r = frac R (``strips_r -> strips_z`` of the shell strips), as ``tools/l5tw_t8_report.at_stations``."""
    r, z = np.asarray(strips_r, float), np.asarray(strips_z, float)
    bz, bt = np.asarray(bd_z, float), np.asarray(bd_twist_deg, float)
    u = np.asarray(bd_u, float)
    tw = {}
    for f in FRACTIONS:
        z0 = float(np.interp(f * float(r[-1]), r, z))
        tw[f] = float(np.interp(z0, bz, bt))
    return {"tip_flap": float(u[-1, 1]), "tip_edge": float(u[-1, 0]), "twist": tw}


# --------------------------------------------------------------------------------------------- deck transformations (diagnostic probes)
import re  # noqa: E402

_SEC = re.compile(r"\*SHELL SECTION, ELSET=(\w+), COMPOSITE\n((?:[^\n*][^\n]*\n)+)")
_ENG = re.compile(r"\*ELASTIC, TYPE=ENGINEERING CONSTANTS\n[^\n]*\n[^\n]*\n")


def section_thickness(text: str) -> dict[str, float]:
    """Total thickness (sum of the layers of the first data column) of every ``*SHELL SECTION, COMPOSITE`` block."""
    return {m.group(1): sum(float(ln.split(",")[0]) for ln in m.group(2).strip().splitlines()) for m in _SEC.finditer(text)}


def iso_sections(text: str, thickness: float | None = None, material: str = "ISO") -> str:
    """Replace every composite section by one isotropic layer of the section's total thickness (``thickness``: the same value everywhere)."""
    def sub(m):
        t = thickness if thickness is not None else sum(float(ln.split(",")[0]) for ln in m.group(2).strip().splitlines())
        return f"*SHELL SECTION, ELSET={m.group(1)}, MATERIAL={material}\n{t:.6E}\n"

    return _SEC.sub(sub, text)


def define_iso_material(text: str, young: float, poisson: float, density: float, name: str = "ISO") -> str:
    """Insert an isotropic ``*MATERIAL`` before the first existing one."""
    card = f"*MATERIAL, NAME={name}\n*ELASTIC\n{young:.6E}, {poisson:.6f}\n*DENSITY\n{density:.6E}\n**\n"
    i = text.index("*MATERIAL")
    return text[:i] + card + text[i:]


def isotropic_plies(text: str, young: float, poisson: float) -> str:
    """Replace every orthotropic ``ENGINEERING CONSTANTS`` card by one isotropic ``*ELASTIC`` card."""
    return _ENG.sub(f"*ELASTIC\n{young:.6E}, {poisson:.6f}\n", text)


def scale_loads(steps_text: str, factor: float) -> str:
    """Multiply the value of every ``node, dof, value`` line (CLOAD data) by ``factor``."""
    def sub(m):
        return f"{m.group(1)}, {float(m.group(2)) * factor:.10E}"

    return re.sub(r"^(\d+, [123]), ([-+0-9.eE]+)$", sub, steps_text, flags=re.M)


def first_step_only(deck: str) -> str:
    """The deck up to the end of its first ``*STEP`` after the marker line ``** ===== T10 steps``."""
    i = deck.index("** ===== T10 steps")
    j = deck.index("*END STEP", i) + len("*END STEP\n")
    return deck[:j]


def newton_corrections(stdout: str) -> list[dict]:
    """Per iteration ``{max_correction, node, dof, verdict}`` from a CalculiX NLGEOM stdout (``largest correction to disp`` lines,
    verdict = the next ``no convergence`` / ``convergence`` / ``divergence`` line, '' if the run stopped first)."""
    out = []
    pat = re.compile(r"largest correction to disp=\s*([-+0-9.eE]+) in node (\d+) and dof (\d+)")
    lines = stdout.splitlines()
    for k, ln in enumerate(lines):
        m = pat.search(ln)
        if m:
            verdict = ""
            for nxt in lines[k + 1:k + 3]:
                s = nxt.strip().lower()
                if s.startswith(("no convergence", "convergence", "divergence")):
                    verdict = s.split(";")[0]
                    break
            out.append({"max_correction": float(m.group(1)), "node": int(m.group(2)), "dof": int(m.group(3)), "verdict": verdict})
    return out
