"""L5 two-way T11a (S8 S2): pure helpers of the check of our total-Lagrangian static path against CalculiX NLGEOM on the T10 proxy.

No ``aeroelast`` import (numpy and ``tools/l5tw_t10_core`` only), unit-tested in ``tools/tests/test_l5tw_t11a_core.py``.  Drivers: ``tools/l5tw_t11a_ours.py``
(our assembler on the proxy: linear, TL Newton march, rotating) and ``tools/l5tw_t11a_ccx.py`` (the rotating proxy in CalculiX); tables:
``tools/l5tw_t11a_report.py``.

The proxy (T10, ``tools/l5tw_t10_run.main`` ``--proxy``): the gmsh N8 geometry, every element one ISOTROPIC layer of the SAME thickness (0.05 m),
Young's modulus scaled so that the CalculiX linear parked channel-a tip flap equals the composite shell's (18.665 m per unit load), nu 0.3, density 1900.
Readings are per unit load, ``(u(lam) - u0) / lam`` (``tools/l5tw_t10_core`` conventions): tip flap, tip edge, tip axial, twist (deg) at r/R 0.6 / 0.8 / 0.95
by the production strip read.

Acceptance rule (declared before any result was read, odd/tasks/l5-two-way.md T11a / L22):
  * floor of a quantity = the LINEAR gap |ours_lin - ccx_lin| (same mesh, load and clamp, no nonlinearity: the element-formulation difference MITC4 vs
    S8R that both codes carry anyway);
  * the nonlinear increment is ``D(lam) = q(lam) - q_lin`` per unit load; the codes agree on it at ``lam`` when ``|D_ours - D_ccx| <= max(floor, 5 % |D_ccx|)``
    (5 % = thesis plan / S5 tolerance).  The band is not moved by the outcome; a quantity outside it is reported as such.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

import l5tw_t10_core as K10

FRACTIONS = K10.FRACTIONS
QUANTITIES = ("tip_flap", "tip_edge", "tw0.6", "tw0.8", "tw0.95")
REL_BAND = 0.05  # S5 / thesis plan tolerance, fraction of the ccx increment


def reading_from_summ(summ: dict) -> dict:
    """T10 reading ``{tip_flap, tip_edge, tip_axial, twist: {0.6: deg, ...}}`` from a T9 ``Setup.summ`` dict (``twist_deg`` keys are strings)."""
    return {"tip_flap": float(summ["tip_flap_y_m"]), "tip_edge": float(summ["tip_edge_x_m"]), "tip_axial": float(summ["tip_axial_z_m"]),
            "twist": {float(k): float(v) for k, v in summ["twist_deg"].items()}}


def reading_from_json(rd: dict) -> dict:
    """The same reading from a T10 json entry (``twist`` keys are strings of the fractions)."""
    return {"tip_flap": float(rd["tip_flap"]), "tip_edge": float(rd["tip_edge"]), "tip_axial": float(rd.get("tip_axial", float("nan"))),
            "twist": {float(k): float(v) for k, v in rd["twist"].items()}}


def scale_reading(rd: dict, factor: float) -> dict:
    """Every displacement-like entry of a reading times ``factor`` (twist included: it is linear in the field).

    Parked proxy scaling law: the residual of modulus ``s E`` at load ``lam`` is ``s f_int(u) - lam f`` = the residual of modulus ``E`` at load ``lam / s``, so
    ``u_{sE}(lam) = u_E(lam / s)`` exactly and the reading per unit load is ``scale_reading(reading_E(lam / s), 1 / s)`` (the linear one ``reading_lin_E / s``).
    """
    out = {k: v * factor for k, v in rd.items() if k != "twist"}
    out["twist"] = {f: v * factor for f, v in rd["twist"].items()}
    return out


def flat(rd: dict) -> dict:
    """``{quantity: value}`` over ``QUANTITIES``."""
    out = {"tip_flap": rd["tip_flap"], "tip_edge": rd["tip_edge"]}
    for f in FRACTIONS:
        out[f"tw{f:g}"] = rd["twist"][min(rd["twist"], key=lambda k: abs(k - f))]
    return out


def increment(nl: dict, lin: dict) -> dict:
    """``{quantity: nl - lin}`` of two readings (per unit load)."""
    a, b = flat(nl), flat(lin)
    return {q: a[q] - b[q] for q in QUANTITIES}


def linear_floor(ours_lin: dict, ccx_lin: dict) -> dict:
    """``{quantity: |ours_lin - ccx_lin|}``: the discretisation floor of each quantity."""
    a, b = flat(ours_lin), flat(ccx_lin)
    return {q: abs(a[q] - b[q]) for q in QUANTITIES}


def judge(d_ours: float, d_ccx: float, floor: float, rel_band: float = REL_BAND) -> dict:
    """Verdict of one quantity at one load: ``gap = |d_ours - d_ccx|``, ``allowed = max(floor, rel_band |d_ccx|)``, ``ok = gap <= allowed``."""
    gap = abs(d_ours - d_ccx)
    allowed = max(floor, rel_band * abs(d_ccx))
    return {"d_ours": d_ours, "d_ccx": d_ccx, "gap": gap, "floor": floor, "allowed": allowed, "ok": bool(gap <= allowed),
            "gap_over_allowed": None if allowed <= 0.0 else gap / allowed, "gap_rel_ccx": None if abs(d_ccx) < 1e-300 else gap / abs(d_ccx)}


def compare_increments(ours_lin: dict, ours_nl: dict, ccx_lin: dict, ccx_nl: dict) -> dict:
    """``{lam: {quantity: judge(...)}}`` for every load factor present in BOTH nonlinear dicts (keys: float lam -> reading)."""
    floor = linear_floor(ours_lin, ccx_lin)
    out = {}
    for lam in sorted(set(ours_nl) & set(ccx_nl)):
        d_o, d_c = increment(ours_nl[lam], ours_lin), increment(ccx_nl[lam], ccx_lin)
        out[lam] = {q: judge(d_o[q], d_c[q], floor[q]) for q in QUANTITIES}
    return out


def verdict(table: dict) -> dict:
    """``{lam: n_ok / n}`` plus ``all_ok`` of a ``compare_increments`` table."""
    per = {lam: {"ok": sum(v["ok"] for v in row.values()), "n": len(row)} for lam, row in table.items()}
    return {"per_lam": per, "all_ok": bool(per) and all(p["ok"] == p["n"] for p in per.values())}


def half_fu(f3, u3) -> float:
    """``1/2 sum f . u`` of nodal (n, 3) force and displacement arrays (the work of the load; ``W`` of the convergence rule)."""
    f3, u3 = np.asarray(f3, float), np.asarray(u3, float)
    return 0.5 * float(np.sum(f3 * u3))


def rel_l2(a, b, mask=None) -> float:
    """``|a - b| / |b|`` over the rows ``mask`` (NaN rows dropped); both (n, 3)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    ok = np.isfinite(a).all(axis=1) & np.isfinite(b).all(axis=1)
    if mask is not None:
        ok &= np.asarray(mask, bool)
    nb = float(np.linalg.norm(b[ok]))
    return float("nan") if nb == 0.0 else float(np.linalg.norm(a[ok] - b[ok]) / nb)


def march_state(march: dict, targets) -> dict:
    """Where a ``l5tw_t8_core.march`` result stopped: ``{reached, lam_stop, complete, halvings, attempts}`` (``reached`` = the targets with a state)."""
    reached = [float(s["lam"]) for s in march["states"]]
    return {"reached": reached, "lam_stop": float(march["lam"]), "complete": bool(march["converged"]) and len(reached) == len(list(targets)),
            "halvings": int(march["halvings"]), "attempts": int(march["attempts"])}


def proxy_deck_prefix(writer_prefix: str, young: float, e0: float = 3.0e10, nu: float = 0.3, rho: float = 1900.0, thickness: float = 0.05) -> str:
    """Model-data text of the T10 proxy deck (``tools/l5tw_t10_run.main`` ``--proxy``) from a writer prefix (``write_prefix``): every composite section one
    isotropic layer of ``thickness``, the orthotropic cards replaced by ``*ELASTIC e0, nu`` and the modulus then rescaled to ``young``; ends with ``**\\n``
    exactly as the T10 deck text before its steps marker."""
    text = writer_prefix + "**\n"
    pre = K10.define_iso_material(K10.isotropic_plies(K10.iso_sections(text, thickness), e0, nu), e0, nu, rho)
    return pre.replace(f"{e0:.6E}, {nu:.6f}", f"{young:.6E}, {nu:.6f}")


def cload_from_deck(text: str, n_nodes: int) -> np.ndarray:
    """(n_nodes, 3) nodal force array of the FIRST ``*CLOAD`` card of a deck (node label = index + 1, components 1..3); the unit channel-a load of a ``lam = 1`` case."""
    lines = text.splitlines()
    start = next((i for i, ln in enumerate(lines) if ln.startswith("*CLOAD")), None)
    if start is None:
        raise ValueError("no *CLOAD card in the deck")
    f = np.zeros((n_nodes, 3))
    for ln in lines[start + 1:]:
        if ln.startswith("*"):
            break
        node, dof, val = (t.strip() for t in ln.split(","))
        f[int(node) - 1, int(dof) - 1] += float(val)
    return f


def read_ccx_parked_lin(path, mesh: str | None = None) -> dict | None:
    """Reading of ``ccx.uni_parked_lin_a.1`` of a ccx proxy json, or None while the file is missing, half written or lacks the case; ``mesh`` (when given) must equal the
    json's ``mesh`` (a reading of another mesh is an error, not a missing file)."""
    path = Path(path)
    if not path.exists():
        return None
    try:
        doc = json.loads(path.read_text())
        rd = doc["ccx"]["uni_parked_lin_a"]["1"]
    except (ValueError, KeyError):
        return None
    if mesh is not None and doc.get("mesh") != mesh:
        raise ValueError(f"{path} is from another mesh: {doc.get('mesh')!r}")
    return reading_from_json(rd)


def decks_equivalent(a: str, b: str, rtol: float = 1e-9) -> dict:
    """Line-by-line comparison of two decks: ``{identical, equivalent, n_diff_lines, max_rel_diff}``.

    ``equivalent`` = the same number of lines, every differing line a ``node, dof, value`` load line (same node and dof) whose values agree to ``rtol`` (the BEM
    load is summed by threads: its last digits move between runs); any other difference makes it False.
    """
    la, lb = a.splitlines(), b.splitlines()
    if la == lb:
        return {"identical": True, "equivalent": True, "n_diff_lines": 0, "max_rel_diff": 0.0}
    if len(la) != len(lb):
        return {"identical": False, "equivalent": False, "n_diff_lines": abs(len(la) - len(lb)), "max_rel_diff": None}
    n, worst, ok = 0, 0.0, True
    for x, y in zip(la, lb, strict=True):
        if x == y:
            continue
        n += 1
        px, py = [t.strip() for t in x.split(",")], [t.strip() for t in y.split(",")]
        try:
            if len(px) != 3 or len(py) != 3 or px[:2] != py[:2]:
                raise ValueError
            vx, vy = float(px[2]), float(py[2])
        except ValueError:
            ok = False
            continue
        rel = abs(vx - vy) / max(abs(vx), abs(vy), 1e-300)
        worst = max(worst, rel)
        ok = ok and rel <= rtol
    return {"identical": False, "equivalent": bool(ok), "n_diff_lines": n, "max_rel_diff": worst}


def deck_with_steps(prefix_text: str, steps: str) -> str:
    """The T10 deck layout: prefix + steps marker + root clamp + steps."""
    return prefix_text + "**\n** ===== T10 steps =====\n*BOUNDARY\nNROOTNODES, 1, 6, 0.0\n" + steps
