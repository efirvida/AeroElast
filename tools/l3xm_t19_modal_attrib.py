"""T19 (odd/tasks/l3-cross-model-multiblade.md, S15, questions 1 and 2): where along the span do the parked-mode differences of IEA-3.4 come from?  Euler-Bernoulli modes of each property set and a
Rayleigh (first-order) split of the frequency difference by span band.

    scripts/aeroenv.sh python tools/l3xm_t19_modal_attrib.py --out-dir logs/l3xm/t19/modal_attrib        # numpy / scipy only, no mesh, no solve

Property sets (flap and edge EI, mass per length; every one is a piecewise-linear function of z on the blade length 63 m, the first / last value held to the ends, as BeamDyn does between stations):
  deck21    BD deck 6x6, 21 stations (principal EI of the Schur block, ``l3xm_t19_sections.props_6x6``)
  son40     SONATA own adhesive, 40 stations (T10c + T16)
  clt40     the plane-cut CLT EI of the shell mesh at the same 40 stations, SONATA mass (``logs/l3xm/t19/sections/result.json``)
  shell     the shell S-1 EI (tip-force extraction, 49 stations, ``result.json`` ``shell_s1``) and the shell mass per length (``mass`` at ``z_mass``)
Each set is solved as two uncoupled clamped-free EB beams (flap: EI_flap, edge: EI_edge; no shear, twist or offsets; 1500 elements), the 1st and 2nd mode of each.  The check of the model is
``son40`` / ``deck21`` against the BeamDyn p20 frequencies of the same 6x6 (``logs/l3xm/t19/bd/report/results.json`` / the cross-model table): the EB model is not a reference, it carries the
per-band split.  The split: for a perturbation ``EI -> EI (1 + e(z))``, ``m -> m (1 + g(z))`` of a base set, ``df / f = 1/2 (sum_b U_b e_b - sum_b T_b g_b)`` with ``U_b`` the share of the mode's strain
energy and ``T_b`` of its kinetic energy in band ``b`` (``e_b`` and ``g_b`` the energy-weighted means of the perturbation in the band); the sum is compared with the exact EB difference.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

REPO = Path(__file__).resolve().parents[1]
BANDS = ((0.0, 0.1), (0.1, 0.2), (0.2, 0.5), (0.5, 0.85), (0.85, 1.0))
LENGTH = 63.0
N_EL = 1500


def eb_modes(z_ei, ei, z_m, m, n_modes=2, length=LENGTH, n_el=N_EL):
    """Clamped-free EB beam modes: ``(freqs Hz, x (n_el + 1), shapes (n_modes, n_el + 1) as displacement)`` for EI and m piecewise linear in z (``np.interp``, held outside the stations).
    Consistent Hermite elements on a uniform grid, element properties at the element middle."""
    s = np.linspace(0.0, 1.0, n_el + 1)
    x = length * s
    xm = 0.5 * (x[1:] + x[:-1])
    eie, me = np.interp(xm, z_ei, ei), np.interp(xm, z_m, m)
    h = np.diff(x)
    n = 2 * (n_el + 1)
    K, M = np.zeros((n, n)), np.zeros((n, n))
    for e in range(n_el):
        L = h[e]
        ke = eie[e] / L**3 * np.array([[12, 6 * L, -12, 6 * L], [6 * L, 4 * L**2, -6 * L, 2 * L**2], [-12, -6 * L, 12, -6 * L], [6 * L, 2 * L**2, -6 * L, 4 * L**2]])
        me_ = me[e] * L / 420.0 * np.array([[156, 22 * L, 54, -13 * L], [22 * L, 4 * L**2, 13 * L, -3 * L**2], [54, 13 * L, 156, -22 * L], [-13 * L, -3 * L**2, -22 * L, 4 * L**2]])
        idx = slice(2 * e, 2 * e + 4)
        K[idx, idx] += ke
        M[idx, idx] += me_
    free = np.arange(2, n)
    w2, v = eigh(K[np.ix_(free, free)], M[np.ix_(free, free)], subset_by_index=[0, n_modes - 1])
    shapes = np.zeros((n_modes, n_el + 1))
    for k in range(n_modes):
        full = np.zeros(n)
        full[free] = v[:, k]
        shapes[k] = full[0::2]
    return np.sqrt(w2) / (2 * np.pi), x, shapes


def energy_fractions(x, shape, ei_f, m_f, bands=BANDS, length=LENGTH):
    """Per band the share of the strain energy ``int EI phi''^2`` and of the kinetic energy ``int m phi^2`` of a displacement ``shape`` on the nodes ``x`` (``ei_f`` / ``m_f`` callables of z)."""
    xm = 0.5 * (x[1:] + x[:-1])
    h = np.diff(x)
    curv = np.gradient(np.gradient(shape, x), x)
    curv_m = 0.5 * (curv[1:] + curv[:-1])
    u = ei_f(xm) * curv_m**2 * h
    sm = 0.5 * (shape[1:] + shape[:-1])
    t = m_f(xm) * sm**2 * h
    out = []
    for k, (lo, hi) in enumerate(bands):
        b = (xm >= lo * length) & ((xm < hi * length) if k < len(bands) - 1 else (xm <= hi * length))
        out.append((float(u[b].sum() / u.sum()), float(t[b].sum() / t.sum()), b))
    return out


def set_from_6x6(eta, K, M, length=LENGTH):
    """``(z, EI_flap, EI_edge, mass)`` of 6x6 stations: principal values of the Schur bending block (flap = the smaller), M11."""
    from l3xm_t19_sections import props_6x6

    p = [props_6x6(k, m) for k, m in zip(K, M, strict=True)]
    return np.asarray(eta) * length, np.array([q["ei_flap"] for q in p]), np.array([q["ei_edge"] for q in p]), np.array([q["mass"] for q in p])


def main(argv=None):
    import sys

    sys.path.insert(0, str(REPO / "tools"))
    from l3xm_t2_run import parse_blade
    from l3xm_t19_bd import SONATA_DIRS
    from l3xm_t19_sections import load_6x6_stations
    import l3xm_blade as B

    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args(argv)
    blade = B.get_blade("iea34")
    sec = json.loads((REPO / "logs/l3xm/t19/sections/result.json").read_text())
    eta_s, Ks, Ms = load_6x6_stations([REPO / d for d in SONATA_DIRS], LENGTH)
    eta_d, Kd, Md = parse_blade(blade.bd_blade)
    sets = {}
    z, f, e, m = set_from_6x6(eta_d, Kd, Md)
    sets["deck21"] = {"zf": z, "f": f, "ze": z, "e": e, "zm": z, "m": m}
    z, f, e, m = set_from_6x6(eta_s, Ks, Ms)
    sets["son40"] = {"zf": z, "f": f, "ze": z, "e": e, "zm": z, "m": m}
    rows = sec["rows"]
    sets["clt40"] = {"zf": z, "f": np.array([r["clt"]["ei_flap"] for r in rows]), "ze": z, "e": np.array([r["clt"]["ei_edge"] for r in rows]), "zm": z, "m": m}
    sh = sec["shell_s1"]
    sets["shell"] = {"zf": np.array(sh["z"]), "f": np.array(sh["shell"]["ei_flap"]), "ze": np.array(sh["z"]), "e": np.array(sh["shell"]["ei_edge"]), "zm": np.array(sh["z_mass"]), "m": np.array(sh["shell"]["mass"])}
    shell_fe = json.loads((REPO / "logs/l3xm/iea34/N20/modal_shell/result.json").read_text())["cases"]["parked"]["families"]
    res = {"length_m": LENGTH, "n_elements": N_EL, "sets": {}, "shell_fe_hz": shell_fe}
    modes = {}
    for name, s in sets.items():
        ff, x, shf = eb_modes(s["zf"], s["f"], s["zm"], s["m"])
        fe, _, she = eb_modes(s["ze"], s["e"], s["zm"], s["m"])
        modes[name] = {"x": x, "flap": shf, "edge": she}
        res["sets"][name] = {"1F": float(ff[0]), "2F": float(ff[1]), "1E": float(fe[0]), "2E": float(fe[1])}
    base = "son40"
    sb = sets[base]
    split = {}
    for target in ("shell", "clt40", "deck21"):
        st = sets[target]
        out = {}
        for fam, kind, (zk, key), nu in (("1F", "flap", ("zf", "f"), 0), ("2F", "flap", ("zf", "f"), 1), ("1E", "edge", ("ze", "e"), 0), ("2E", "edge", ("ze", "e"), 1)):
            x = modes[base]["x"]
            shape = modes[base][kind][nu]
            ei_b = lambda xx: np.interp(xx, sb[zk], sb[key])  # noqa: E731
            m_b = lambda xx: np.interp(xx, sb["zm"], sb["m"])  # noqa: E731
            fr = energy_fractions(x, shape, ei_b, m_b)
            e_t = lambda xx: np.interp(xx, st[zk], st[key])  # noqa: E731
            m_t = lambda xx: np.interp(xx, st["zm"], st["m"])  # noqa: E731
            xm = 0.5 * (x[1:] + x[:-1])
            de = e_t(xm) / ei_b(xm) - 1.0
            dm = m_t(xm) / m_b(xm) - 1.0
            curv = np.gradient(np.gradient(shape, x), x)
            cm = 0.5 * (curv[1:] + curv[:-1])
            h = np.diff(x)
            w_u = ei_b(xm) * cm**2 * h
            sm = 0.5 * (shape[1:] + shape[:-1])
            w_t = m_b(xm) * sm**2 * h
            rowb = []
            for (u_b, t_b, b) in fr:
                e_b = float((w_u[b] * de[b]).sum() / w_u[b].sum())
                g_b = float((w_t[b] * dm[b]).sum() / w_t[b].sum())
                rowb.append({"U_share": u_b, "T_share": t_b, "dEI_mean": e_b, "dm_mean": g_b, "df_over_f_ei": 0.5 * u_b * e_b, "df_over_f_mass": -0.5 * t_b * g_b})
            pred = sum(r["df_over_f_ei"] + r["df_over_f_mass"] for r in rowb)
            exact = res["sets"][target][fam] / res["sets"][base][fam] - 1.0
            out[fam] = {"bands": rowb, "predicted": pred, "exact_eb": exact}
        split[target] = out
    res["split_vs_son40"] = split
    out_dir = Path(a.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "result.json").write_text(json.dumps(res, indent=1) + "\n")
    (out_dir / "table.md").write_text(table_md(res))
    print((out_dir / "table.md").read_text())


def table_md(res):
    L = ["# T19 EB modes of each property set and the per-band split (IEA-3.4, parked, L = 63 m, 1500 elements)", "",
         "| set | 1F Hz | 1E Hz | 2F Hz | 2E Hz | vs son40 (1F / 1E / 2F / 2E %) | vs shell FE N20 (%) |", "|---|---|---|---|---|---|---|"]
    fe = res["shell_fe_hz"]
    base = res["sets"]["son40"]
    for n, s in res["sets"].items():
        vb = " / ".join(f"{100 * (s[k] / base[k] - 1):+.2f}" for k in ("1F", "1E", "2F", "2E"))
        vs = " / ".join(f"{100 * (s[k] / fe[k] - 1):+.2f}" for k in ("1F", "1E", "2F", "2E"))
        L.append(f"| {n} | {s['1F']:.4f} | {s['1E']:.4f} | {s['2F']:.4f} | {s['2E']:.4f} | {vb} | {vs} |")
    L += ["", "shell FE N20 (parked): " + " / ".join(f"{k} {fe[k]:.4f}" for k in ("1F", "1E", "2F", "2E")) + " Hz", ""]
    for target, out in res["split_vs_son40"].items():
        L += [f"## split of f({target}) / f(son40) - 1 by band, percent (EI term + mass term; strain-energy share U, kinetic share T of the son40 mode)", "",
              "| mode | band | U share | T share | mean dEI % | mean dm % | EI term % | mass term % |", "|---|---|---|---|---|---|---|---|"]
        for fam in ("1F", "1E", "2F", "2E"):
            for (lo, hi), r in zip(BANDS, out[fam]["bands"], strict=True):
                L.append(f"| {fam} | {lo:g}-{hi:g} | {r['U_share']:.3f} | {r['T_share']:.3f} | {100 * r['dEI_mean']:+.1f} | {100 * r['dm_mean']:+.1f} | {100 * r['df_over_f_ei']:+.3f} | {100 * r['df_over_f_mass']:+.3f} |")
            L.append(f"| {fam} | sum | | | | | predicted {100 * out[fam]['predicted']:+.3f} | exact EB {100 * out[fam]['exact_eb']:+.3f} |")
        L.append("")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    main()
