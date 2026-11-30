"""T72 / S48: tables of the CalculiX solid shear-centre arbiter (``logs/l3v2/p7p72/res/z<z>_<tag>.json`` from ``tools/l7p_solid.py``) against the T71 models.

  conv     per station: length convergence (A8 / A12 / A16), thickness (tmax 0.03 -> 0.015), in-plane (h /2), both (B8), span mesh (hz /2, nmid 10): D_F, D_E, GJ_eff, x_sc, y_sc
  table    the D_F / D_E table at z 55 70 85 100: solid, shell N20 (T71 / mid / oml), SONATA own adhesive, SONATA yaml as written, deck (BeamDyn response and 6x6 recon)
  te       TE closure sensitivity of the solid: yaml as written, adhesive 0.04 / 0.08 / 0.16 m, web through

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l7p_report.py conv|table|te
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "tools"))
P = REPO / "logs/l3v2/p7p72"
T71 = REPO / "logs/l3v2/p7n71"
ZS = (55, 70, 85, 100)
KEY = "mid_third/area"


def res(z, tag, key=KEY):
    f = P / "res" / f"z{z}_{tag}.json"
    return json.loads(f.read_text())[key] if f.exists() else None


def fmt(r, k, w=8, p=4):
    return f"{'--':>{w}s}" if r is None else f"{r[k]:+{w}.{p}f}"


def conv():
    for z in ZS:
        print(f"\n== z {z} (read {KEY}; D_F = zero-twist-rate shift of the flap tip force, D_E edge; x_sc/y_sc pure shear centre; GJ_eff = 1/S_TT)")
        print(f"{'tag':5s} {'L/chord':>7s} {'elems':>7s} {'D_F':>8s} {'D_E':>8s} {'x_sc':>8s} {'y_sc':>8s} {'GJ_eff':>10s}  {'D_F oml':>8s} {'D_F fifth':>9s}")
        for tag in ("A8", "A12", "A16", "T8", "H8", "B8", "Z8", "N8", "F4", "F8", "F12", "F16", "W8", "TA8", "TA12", "TF8", "TF12"):
            f = P / "res" / f"z{z}_{tag}.json"
            if not f.exists():
                continue
            d = json.loads(f.read_text())
            r, m = d[KEY], d["meta"]
            print(f"{tag:5s} {m['nchord']:7.0f} {m['nelem']:7d} {r['D_F']:+8.4f} {r.get('D_E', float('nan')):+8.4f} {r.get('x_sc', float('nan')):+8.4f} {r.get('y_sc', float('nan')):+8.4f} {r['GJ_eff']:10.4e}  {d['mid_third/oml']['D_F']:+8.4f} {d['mid_fifth/area']['D_F']:+9.4f}")


def axis_shell(path):
    import l7n_report as R

    u = json.loads(Path(path).read_text())
    z = np.asarray(u["z_ring"], float)
    pr = u["profile"]["K0"]
    out = {}
    for rd in ("twist_eq", "twist_skin"):
        out[rd] = R.axis_rows(z, *(np.asarray(pr[k][rd], float) for k in ("flap", "tors", "edge")), ZS)
    return out


def table():
    import l7p_recon as RC

    rows = {}
    ax = json.loads((T71 / "axis_rows.json").read_text())
    zi = {40: 0, 55: 1, 70: 2, 85: 3, 100: 4}
    pick = lambda name: np.array([ax[name][zi[z]] for z in ZS])  # noqa: E731
    for nm, key in (("shell N20 eq (T71)", "shell N20 eq"), ("shell N20 skin (T71)", "shell N20 skin"), ("ccx S8R N20 eq (T71)", "ccx (ccx job) N20 eq"), ("BD deck", "BD deck"),
                    ("BD SONATA own adhesive", "BD son_full"), ("BD SONATA yaml as written", "BD noadh_full")):
        rows[nm] = pick(key)
    for sk in ("mid", "oml", "te025", "tes0.5", "tes0.2", "tes0.05"):
        f = P / f"shell_N20_{sk}.json"
        if f.exists():
            a = axis_shell(f)
            for rd in ("twist_eq", "twist_skin"):
                rows[f"shell N20 {rd[6:]} ({sk}, T72)"] = a[rd]
    print("response-based D_F [m] | GJ_eff = 1/phi_M' [N m2] | D_E [m]; z =", list(ZS))
    for k, v in rows.items():
        print(f"  {k:34s} D_F " + " ".join(f"{x:+8.3f}" for x in v[:, 0]) + " | GJ " + " ".join(f"{x:9.3e}" for x in v[:, 1]) + " | D_E " + " ".join(f"{x:+8.3f}" for x in v[:, 2]))
    print("\n6x6 recon (same procedure as the solid) and pure shear centre x_sc / y_sc:")
    for nm, (eta, K) in RC.sets().items():
        rr = [RC.recon_set(K, eta, z) for z in ZS]
        print(f"  {nm:34s} D_F " + " ".join(f"{r['D_F']:+8.3f}" for r in rr) + " | GJ " + " ".join(f"{r['GJ_eff']:9.3e}" for r in rr) + " | D_E " + " ".join(f"{r['D_E']:+8.3f}" for r in rr)
              + " | x_sc " + " ".join(f"{r['x_sc']:+7.3f}" for r in rr) + " | y_sc " + " ".join(f"{r['y_sc']:+7.3f}" for r in rr))
    for tag in ("A16", "A12", "A8", "F8", "B8"):
        rr = [res(z, tag) for z in ZS]
        if all(r is not None for r in rr):
            print(f"  solid {tag:28s} D_F " + " ".join(f"{r['D_F']:+8.3f}" for r in rr) + " | GJ " + " ".join(f"{r['GJ_eff']:9.3e}" for r in rr) + " | D_E " + " ".join(f"{r['D_E']:+8.3f}" for r in rr)
                  + " | x_sc " + " ".join(f"{r['x_sc']:+7.3f}" for r in rr) + " | y_sc " + " ".join(f"{r['y_sc']:+7.3f}" for r in rr))


def te():
    print(f"TE closure / web junction sensitivity of the solid, D_F [m] ({KEY}), mesh level A, L = 8 chords; z =", list(ZS))
    for tag, lab in (("A8", "yaml as written"), ("F4", "adhesive 0.04 m"), ("F8", "adhesive 0.08 m (SONATA)"), ("F16", "adhesive 0.16 m"), ("W8", "web through to the OML")):
        rr = [res(z, tag) for z in ZS]
        print(f"  {lab:26s} D_F " + " ".join(fmt(r, "D_F") for r in rr) + " | GJ_eff " + " ".join(f"{r['GJ_eff']:9.3e}" if r else "       --" for r in rr))


def final():
    """The T72 table: D_F, D_E (m) at z 55 70 85 100 for every model, tip-load definition of L117."""
    import l7p_recon as RC

    ax = json.loads((T71 / "axis_rows.json").read_text())
    zi = {55: 1, 70: 2, 85: 3, 100: 4}
    sets_ = RC.sets()

    def solid(tags, k="D_F"):
        for t in tags:
            r = res_ = None
            return None

    def get(z, tags, k):
        for t in tags:
            r = res(z, t)
            if r is not None and k in r:
                return r[k]
        return float("nan")

    def line(name, vals, fmtc="{:+8.3f}"):
        print(f"  {name:46s} " + " ".join(fmtc.format(v) for v in vals))

    print("D_F [m], z =", list(ZS))
    line("solid prismatic, closed TE (F12 adhesive; z70 A16: wedge, no room)", [get(z, ["F12", "F8", "A16"], "D_F") for z in ZS])
    line("solid prismatic, yaml as written (A16; z55 ill-posed)", [get(z, ["A16", "A12"], "D_F") for z in ZS])
    line("solid tapered loft, closed TE, tip lever (TF12; z70 TA12)", [get(z, ["TF12", "TF8", "TA12", "TA8"], "D_F") for z in ZS])
    line("solid tapered loft, as written, tip lever (TA12)", [get(z, ["TA12", "TA8"], "D_F") for z in ZS])
    line("shell N20 eq / (T71)", [ax["shell N20 eq"][zi[z]][0] for z in ZS])
    line("shell N20 skin (T71)", [ax["shell N20 skin"][zi[z]][0] for z in ZS])
    line("BD SONATA own adhesive (response)", [ax["BD son_full"][zi[z]][0] for z in ZS])
    line("BD SONATA yaml as written (response)", [ax["BD noadh_full"][zi[z]][0] for z in ZS])
    line("BD deck (response)", [ax["BD deck"][zi[z]][0] for z in ZS])
    for nm, (eta, K) in sets_.items():
        line(f"recon {nm}", [RC.recon_set(K, eta, z)["D_F"] for z in ZS])
    print("\nD_E [m] (straight-beam recon of the section; the response-based values of BD / shell include the non-prismatic terms)")
    line("solid prismatic closed TE recon (F12; z70 A16)", [get(z, ["F12", "F8", "A16"], "D_E") for z in ZS])
    line("solid prismatic as written recon (A16)", [get(z, ["A16", "A12"], "D_E") for z in ZS])
    line("shell N20 eq (T71 response)", [ax["shell N20 eq"][zi[z]][2] for z in ZS])
    line("BD deck (response)", [ax["BD deck"][zi[z]][2] for z in ZS])
    line("BD SONATA own (response)", [ax["BD son_full"][zi[z]][2] for z in ZS])
    line("BD SONATA as written (response)", [ax["BD noadh_full"][zi[z]][2] for z in ZS])
    for nm, (eta, K) in sets_.items():
        line(f"recon {nm}", [RC.recon_set(K, eta, z)["D_E"] for z in ZS])
    print("\ny_sc / x_sc pure shear centre of the solid (F12):  x_sc", " ".join(f"{get(z, ['F12', 'F8', 'A16'], 'x_sc'):+8.3f}" for z in ZS), " y_sc", " ".join(f"{get(z, ['F12', 'F8', 'A16'], 'y_sc'):+8.3f}" for z in ZS))
    print("GJ_eff 1/S_TT: solid F12", " ".join(f"{get(z, ['F12', 'F8', 'A16'], 'GJ_eff'):.3e}" for z in ZS), "| shell (T71) ", " ".join(f"{ax['shell N20 eq'][zi[z]][1]:.3e}" for z in ZS),
          "| SONATA own K^-1", " ".join(f"{RC.recon_set(sets_['sonata_own_adhesive'][1] if False else sets_['sonata_own_adhesive'][1], sets_['sonata_own_adhesive'][0], z)['GJ_eff']:.3e}" for z in ZS))


if __name__ == "__main__":
    {"conv": conv, "table": table, "te": te, "final": final}[sys.argv[1]]()
