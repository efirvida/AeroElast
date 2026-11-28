"""L3 v2 phase 7b, S36(c): is the shell S-1 (EI(z), m(z)) consistent with the shell S-4 frequencies?  Read-only, nothing asserted.

A decoupled Euler-Bernoulli cantilever (Hermite FE, ``N_EL`` equal elements on 0..117 m, parked, no shear, no rotary inertia,
flap and edge independent) is run with

* D  : the BeamDyn deck properties, EI_flap = 1/(K^-1)[5,5] (K55 load case) / EI_edge = 1/(K^-1)[4,4] (K44 load case) and the deck
       mass per length -- the same references S-1 asserts since T48a (``tools/beam_reference.load_beamdyn_load_case``);
* S  : the shell S-1 N20 table ``logs/l3v2/sections/shell_s1_raw.json`` (EI at ``z``, mass at ``z_mass``): the property is the deck
       value times the shell/deck ratio at the stations, linear in z and HELD at the nearest station outside z 1.12-115.80, so the
       root and tip stubs carry the deck value times the end ratio and S differs from D only through the measured ratio;
* S_EI (shell EI, deck mass) and S_m (deck EI, shell mass), to split the shift; S_mid: the shell ratio only from the stations inside
  eta 0.2-0.85 (the band S-1 asserts), held at its ends outside it (root and tip stations of S-1 are in the flexure transient, L82).

Frequencies 1F, 1E, 2F of each variant, the shift S vs D, and -- when the log of the S-4 job is given -- the shell/BeamDyn
frequency ratio the 3D shell measured in that job.  The first-order split of the shift per span band uses the deck mode shape:
``d(omega^2)/omega^2 = sum_e eps_e U_e / U - sum_e eta_e T_e / T`` (eps = dEI/EI, eta = dm/m per element, U, T the element share of
the modal strain / kinetic energy) and ``df/f = 1/2`` of that.  The cumulative mass difference integral(m_shell - m_deck) dz is
printed per eta band (z = eta * 117).

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l7b_beam.py [--s4-log logs/l3v2/p7b/s4_pytest.out] [--out logs/l3v2/p7b/beam_consistency.json]
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import scipy.linalg

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
DECK = ROOT / "tests/IEA15MW/reference/IEA-15-240-RWT_BeamDyn_blade.dat"
SHELL = ROOT / "logs/l3v2/sections/shell_s1_raw.json"
BLADE_LENGTH = 117.0
N_EL = 468  # 0.25 m elements
BD_P20_PARKED = {"1st flap": 0.507082680, "1st edge": 0.693376286, "2nd flap": 1.480900161}  # the S-4 test's targets
ED_PARKED = {"1st flap": 0.544, "1st edge": 0.739, "2nd flap": 1.610}
ETA_BANDS = ((0.0, 0.2), (0.2, 0.4), (0.4, 0.6), (0.6, 0.8), (0.8, 1.0))
MODES = (("1st flap", "flap", 0), ("1st edge", "edge", 0), ("2nd flap", "flap", 1))


def element_matrices(length: float) -> tuple[np.ndarray, np.ndarray]:
    """Hermite beam element stiffness for EI = 1 and consistent mass for m = 1 (dofs w1, th1, w2, th2)."""
    ell = length
    k = np.array([[12, 6 * ell, -12, 6 * ell], [6 * ell, 4 * ell**2, -6 * ell, 2 * ell**2],
                  [-12, -6 * ell, 12, -6 * ell], [6 * ell, 2 * ell**2, -6 * ell, 4 * ell**2]], float) / ell**3
    m = np.array([[156, 22 * ell, 54, -13 * ell], [22 * ell, 4 * ell**2, 13 * ell, -3 * ell**2],
                  [54, 13 * ell, 156, -22 * ell], [-13 * ell, -3 * ell**2, -22 * ell, 4 * ell**2]], float) * ell / 420.0
    return k, m


def cantilever_modes(ei_el: np.ndarray, m_el: np.ndarray, length: float, n_modes: int = 3):
    """Lowest ``n_modes`` frequencies [Hz] and full-dof mode vectors of a clamped-free beam; per-element EI [N m2], m [kg/m]."""
    n = len(ei_el)
    ell = length / n
    ke, me = element_matrices(ell)
    ndof = 2 * (n + 1)
    kg = np.zeros((ndof, ndof))
    mg = np.zeros((ndof, ndof))
    for e in range(n):
        s = slice(2 * e, 2 * e + 4)
        kg[s, s] += ei_el[e] * ke
        mg[s, s] += m_el[e] * me
    free = np.arange(2, ndof)
    # the pencil M x = mu K x (mu = 1/omega^2), largest mu first: the lowest frequencies are then the well-conditioned end
    # (K x = w2 M x lost ~1e-5 of the first frequency at 468 elements to round-off, K being ill-conditioned)
    kf, mf = kg[np.ix_(free, free)], mg[np.ix_(free, free)]
    mu, vec = scipy.linalg.eigh(mf, kf, subset_by_index=[len(free) - n_modes, len(free) - 1])
    mu, vec = mu[::-1], vec[:, ::-1]
    full = np.zeros((ndof, n_modes))
    full[free] = vec
    return 1.0 / np.sqrt(mu) / (2 * np.pi), full, ke, me


def element_energy_shares(mode: np.ndarray, ei_el, m_el, ke, me):
    """Element share of the modal strain energy U_e/U and kinetic-energy-like T_e/T (omega^2 = U/T)."""
    n = len(ei_el)
    u = np.empty(n)
    t = np.empty(n)
    for e in range(n):
        q = mode[2 * e: 2 * e + 4]
        u[e] = ei_el[e] * (q @ ke @ q)
        t[e] = m_el[e] * (q @ me @ q)
    return u / u.sum(), t / t.sum()


def ratio_property(deck_fn, z_st: np.ndarray, shell_st: np.ndarray, deck_st: np.ndarray, z_el: np.ndarray):
    """Shell property on the element centres: deck(z) times the shell/deck ratio interpolated at the stations, held at the ends."""
    ratio = np.interp(z_el, z_st, np.asarray(shell_st) / np.asarray(deck_st))
    return deck_fn(z_el) * ratio, ratio


def band_integrals(z_el: np.ndarray, dm_el: np.ndarray, deck_m_el: np.ndarray, ell: float):
    out = []
    for lo, hi in ETA_BANDS:
        sel = (z_el >= lo * BLADE_LENGTH) & (z_el < hi * BLADE_LENGTH + (1e-9 if hi == 1.0 else 0.0))
        out.append({"eta": [lo, hi], "dM_kg": float((dm_el[sel]).sum() * ell), "deck_M_kg": float((deck_m_el[sel]).sum() * ell)})
    return out


def parse_s4_log(path: Path) -> dict:
    """{ 'parked'|'rotating': {family: (shell, bd, ed)} } from the lines ``S-4 v2 <key> <family> [Hz]: shell X | BeamDyn p20 Y (...) | ElastoDyn MBC3 Z (``."""
    pat = re.compile(r"S-4 v2 (parked|rotating) (1st flap|1st edge|2nd flap) \[Hz\]: shell (\S+) \| BeamDyn p20 (\S+) .*ElastoDyn MBC3 (\S+) \(")
    out: dict = {}
    for line in path.read_text().splitlines():
        m = pat.search(line)
        if m:
            out.setdefault(m.group(1), {})[m.group(2)] = tuple(float(m.group(i)) for i in (3, 4, 5))
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--s4-log", default=None)
    ap.add_argument("--out", default=str(ROOT / "logs/l3v2/p7b/beam_consistency.json"))
    args = ap.parse_args()
    from beam_reference import load_beamdyn_blade, load_beamdyn_load_case

    lc = load_beamdyn_load_case(DECK)
    bd = load_beamdyn_blade(DECK)
    sh = json.loads(SHELL.read_text())
    z_st, z_m = np.asarray(sh["z"]), np.asarray(sh["z_mass"])
    ell = BLADE_LENGTH / N_EL
    z_el = (np.arange(N_EL) + 0.5) * ell
    deck = {"flap": lambda z: np.interp(z, lc.z, lc.ei_flap_moment), "edge": lambda z: np.interp(z, lc.z, lc.ei_edge_moment),
            "m": lambda z: np.interp(z, bd.z, bd.mass_dens)}
    d_ei = {"flap": deck["flap"](z_el), "edge": deck["edge"](z_el)}
    d_m = deck["m"](z_el)
    s_ei, r_ei = {}, {}
    for key in ("flap", "edge"):
        s_ei[key], r_ei[key] = ratio_property(deck[key], z_st, np.asarray(sh[f"ei_{key}"]), deck[key](z_st), z_el)
    s_m, r_m = ratio_property(deck["m"], z_m, np.asarray(sh["mass"]), deck["m"](z_m), z_el)

    mid = (z_st > 0.2 * z_st.max()) & (z_st < 0.85 * z_st.max())
    midm = (z_m > 0.2 * z_m.max()) & (z_m < 0.85 * z_m.max())
    print(f"mesh of the shell table: gmsh chord-scaled N=20 AR1 (logs/l3v2/sections/shell_s1_raw.json); beam: {N_EL} Hermite elements, EB, parked")
    sig = {"EI_flap": np.mean(np.asarray(sh["ei_flap"])[mid] / deck["flap"](z_st[mid]) - 1),
           "EI_edge": np.mean(np.asarray(sh["ei_edge"])[mid] / deck["edge"](z_st[mid]) - 1),
           "mass": np.mean(np.asarray(sh["mass"])[midm] / deck["m"](z_m[midm]) - 1)}
    print("sanity, signed mean over 0.2-0.85 vs the load-case deck (must equal the L81 N20 line of logs/l3v2/t48a_S1_n20.out: edge -4.08, flap +4.53, mass +2.48): "
          + ", ".join(f"{k} {100 * v:+.2f} %" for k, v in sig.items()))

    s_mid_ei, s_mid_m = {}, None
    for key in ("flap", "edge"):
        s_mid_ei[key], _ = ratio_property(deck[key], z_st[mid], np.asarray(sh[f"ei_{key}"])[mid], deck[key](z_st[mid]), z_el)
    s_mid_m, _ = ratio_property(deck["m"], z_m[midm], np.asarray(sh["mass"])[midm], deck["m"](z_m[midm]), z_el)
    print("shell/deck ratio at the stations (linear in z, held at the ends): " + "  ".join(f"eta {e:.1f}: flap {np.interp(e * BLADE_LENGTH, z_el, r_ei['flap']):.3f} "
          f"edge {np.interp(e * BLADE_LENGTH, z_el, r_ei['edge']):.3f} m {np.interp(e * BLADE_LENGTH, z_el, r_m):.3f}" for e in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.85, 0.95)))
    variants = {
        "D": {"flap": d_ei["flap"], "edge": d_ei["edge"], "m": d_m},
        "S": {"flap": s_ei["flap"], "edge": s_ei["edge"], "m": s_m},
        "S_EI": {"flap": s_ei["flap"], "edge": s_ei["edge"], "m": d_m},
        "S_m": {"flap": d_ei["flap"], "edge": d_ei["edge"], "m": s_m},
        "S_mid": {"flap": s_mid_ei["flap"], "edge": s_mid_ei["edge"], "m": s_mid_m},
    }
    freqs: dict = {}
    modes_d: dict = {}
    for name, v in variants.items():
        freqs[name] = {}
        for fam, key, order in MODES:
            f, vec, ke, me = cantilever_modes(v[key], v["m"], BLADE_LENGTH, n_modes=2)
            freqs[name][fam] = float(f[order])
            if name == "D":
                modes_d[fam] = (vec[:, order], ke, me)
    s4 = parse_s4_log(Path(args.s4_log)) if args.s4_log and Path(args.s4_log).exists() else {}
    shell3d = s4.get("parked", {})

    print("\nparked frequencies [Hz]")
    print(f"  {'':9} | {'1D deck':>9} {'1D shell':>9} {'1D shell':>9} {'1D shell':>9} | {'BD p20':>8} {'1D deck':>8} | {'1D S vs D':>9} {'S_EI':>8} {'S_m':>8} {'S_mid':>8} | "
          f"{'3D shell':>9} {'3D/BD':>8} | {'ED':>6}")
    print(f"  {'':9} | {'(D)':>9} {'(S)':>9} {'(S_EI)':>9} {'(S_m)':>9} | {'':>8} {'vs BD':>8} | {'':>9} {'':>8} {'':>8} {'':>8} | {'':>9} {'':>8} |")
    rows = {}
    for fam, _k, _o in MODES:
        fd, fs, fe, fm, fmid = (freqs[n][fam] for n in ("D", "S", "S_EI", "S_m", "S_mid"))
        bd_f = BD_P20_PARKED[fam]
        s3, b3 = (shell3d[fam][0], shell3d[fam][1]) if fam in shell3d else (float("nan"), float("nan"))
        rows[fam] = {"deck_1d": fd, "shell_1d": fs, "shell_ei_1d": fe, "shell_m_1d": fm, "bd_p20": bd_f, "deck_1d_vs_bd": fd / bd_f - 1,
                     "shell_vs_deck_1d": fs / fd - 1, "ei_only": fe / fd - 1, "mass_only": fm / fd - 1, "shell_mid_1d_vs_deck": fmid / fd - 1,
                     "shell_3d": s3, "shell_3d_vs_bd": s3 / b3 - 1 if fam in shell3d else None}
        print(f"  {fam:9} | {fd:9.5f} {fs:9.5f} {fe:9.5f} {fm:9.5f} | {bd_f:8.5f} {100 * (fd / bd_f - 1):+7.2f}% | {100 * (fs / fd - 1):+8.2f}% "
              f"{100 * (fe / fd - 1):+7.2f}% {100 * (fm / fd - 1):+7.2f}% {100 * (fmid / fd - 1):+7.2f}% | {s3:9.5f} {100 * (s3 / b3 - 1) if fam in shell3d else float('nan'):+7.2f}% | {ED_PARKED[fam]:6.3f}")
    if not shell3d:
        print("  (no S-4 log given or parsable: the 3D columns are empty)")

    print("\nfirst-order split of the 1D shift S vs D per eta band, in % of f (EI term | mass term | sum), deck mode shape")
    split: dict = {}
    for fam, key, _o in MODES:
        vec, ke, me = modes_d[fam]
        u_sh, t_sh = element_energy_shares(vec, d_ei[key], d_m, ke, me)
        eps = s_ei[key] / d_ei[key] - 1
        eta = s_m / d_m - 1
        split[fam] = []
        line = f"  {fam:9}"
        tot = 0.0
        for lo, hi in ETA_BANDS:
            sel = (z_el >= lo * BLADE_LENGTH) & (z_el < hi * BLADE_LENGTH + (1e-9 if hi == 1.0 else 0.0))
            a = 0.5 * float((eps[sel] * u_sh[sel]).sum())
            b = -0.5 * float((eta[sel] * t_sh[sel]).sum())
            tot += a + b
            split[fam].append({"eta": [lo, hi], "ei_term": a, "mass_term": b})
            line += f" | {lo:.1f}-{hi:.1f}: {100 * a:+.2f} {100 * b:+.2f} = {100 * (a + b):+.2f}"
        print(line + f" | total {100 * tot:+.2f} (1D nonlinear {100 * (freqs['S'][fam] / freqs['D'][fam] - 1):+.2f})")

    print("\ncumulative integral (m_shell - m_deck) dz per eta band (z = eta * 117; the shell table covers z 1.12-115.80, the stubs "
          "carry the end ratio)")
    bands = band_integrals(z_el, s_m - d_m, d_m, ell)
    cum = 0.0
    for b in bands:
        cum += b["dM_kg"]
        b["cumulative_kg"] = cum
        print(f"  eta {b['eta'][0]:.1f}-{b['eta'][1]:.1f}: dM {b['dM_kg']:+9.1f} kg of deck {b['deck_M_kg']:9.1f} kg ({100 * b['dM_kg'] / b['deck_M_kg']:+.2f} %), cumulative {cum:+9.1f} kg")
    tot_d = float(d_m.sum() * ell)
    print(f"  total: deck {tot_d:.0f} kg, shell {float(s_m.sum() * ell):.0f} kg ({100 * (float(s_m.sum() * ell) / tot_d - 1):+.2f} %)")
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps({"sanity_signed_mean": {k: float(v) for k, v in sig.items()}, "freqs": freqs, "rows": rows,
                                          "split": split, "mass_bands": bands, "deck_total_kg": tot_d,
                                          "shell_total_kg": float(s_m.sum() * ell)}, indent=1))
    print(f"\nwrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
