"""T71 / S48: reports on the T71 data (``logs/l3v2/p7n71``).

  twist     BeamDyn (T70 harness, order 32 / refine 32) with deck / SONATA-full / term-swapped 6x6 vs the shell production twist (T67 shell_p0.json, N20 production solve): tip twist,
            z >= 90 profile ratio alpha = sum(s b)/sum(b^2) and rms, the C / X+B split of the twist gap;
  axis      response-based elastic axis of the unit TIP loads: D_F(z) = -phi_F'(z) / phi_M'(z) (the chordwise shift of a flap tip force that leaves station z without twist rate;
            = (load-line arm) - (shear-centre offset)), 1/phi_M' = effective torsional stiffness, D_E(z) = phi_E'/phi_M' for the edge force; shell (N15/N20/N30, K0), BeamDyn variants, CalculiX S8R;
  weights   S8: equal vs skin wall-length twist read of the production rated solve at N15 / N20 / N30 (tip, profile z >= 90, ring-to-ring roughness).

    scripts/aeroenv.sh env PYTHONPATH=$PWD python tools/l7n_report.py twist|axis|weights [--bdmain F]
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
P = REPO / "logs/l3v2/p7n71"
T67 = REPO / "logs/l3v2/p7l67"


def lin(c, key):
    n = np.asarray(c["noload"][key], float)
    return n + 100.0 * (np.asarray(c["rot"][key], float) - n)


def prof_fit(zs, ys, zq, yb, zmin=90.0):
    m = (zs >= zmin) & np.isfinite(ys)
    b = np.interp(zs[m], zq, yb)
    return float((ys[m] @ b) / (b @ b)), float(np.sqrt(np.mean((ys[m] - b) ** 2)))


def report_twist(bdmain):
    bd = json.loads(Path(bdmain).read_text())
    sh = json.loads((T67 / "shell_p0.json").read_text())
    extra = P / "bd_main_noadh.json"
    if extra.exists():  # the yaml-as-written SONATA variants (same harness, same disc), merged into up+0
        bd["cases"]["up+0"].update(json.loads(extra.read_text())["cases"]["up+0"])
    print(f"BD file {bdmain}; shell {T67 / 'shell_p0.json'} (N20 production, K2 total, frozen src == 88a1771 src)")
    for up in ("up+0", "up-4"):
        c = bd["cases"][up]
        deck = lin(c["deck"], "tip_twist_deg")
        print(f"\n== BeamDyn {up}: tip lin twist [deg] / flap / edge, % of deck (twist, edge) ==")
        for v, cv in c.items():
            t, f, e = lin(cv, "tip_twist_deg"), lin(cv, "tip_flap_m"), lin(cv, "tip_edge_m")
            nl = f"nonlin {cv['x1']['tip_flap_m']:.3f} {cv['x1']['tip_edge_m']:.4f} {cv['x1']['tip_twist_deg']:+.4f}" if "x1" in cv else ""
            print(f"  {v:11s} twist {t:+.4f} ({100 * (t / deck - 1):+6.1f} %)  flap {f:8.3f} ({100 * (f / lin(c['deck'], 'tip_flap_m') - 1):+5.1f} %)  edge {e:7.4f} ({100 * (e / lin(c['deck'], 'tip_edge_m') - 1):+5.1f} %)  {nl}")
    c = bd["cases"]["up+0"]
    zq = np.asarray(c["deck"]["rot"]["z_qp"], float)
    print("\n== shell (precone 0, total = K2 aero + cf) vs BD lin: z >= 90 twist-profile ratio alpha (rms deg), tip last ring ==")
    print(f"  {'':11s} " + " ".join(f"{r + '/' + d:>16s}" for r in ("wf", "mn") for d in ("eq", "skin")))
    for v, cv in c.items():
        yb = lin(cv, "twist_qp_deg")
        cells = []
        for r in ("wf", "mn"):
            p = sh["solves"][f"K2/total_{r}"]["profile"]
            zs = np.asarray(p["z"], float)
            for d in ("eq_deg", "skin_deg"):
                a, rms = prof_fit(zs, np.asarray(p[d], float), zq, yb)
                cells.append(f"{a:6.2f} ({rms:4.2f})")
        print(f"  {v:11s} " + " ".join(f"{x:>16s}" for x in cells))
    print("\n== twist gap split (tip, deg; % of |BD deck lin|): shell total (last ring) - BD deck = C (BD son_full - BD deck) + (shell - BD son_full) ==")
    deck, son = lin(c["deck"], "tip_twist_deg"), lin(c["son_full"], "tip_twist_deg")
    for r in ("wf", "mn"):
        for d, key in (("eq", "tip_twist_eq_deg"), ("skin", "tip_twist_skin_deg")):
            s = sh["solves"][f"K2/total_{r}"][key]
            print(f"  shell {r}/{d}: {s:+.4f}  G = {100 * (s - deck) / abs(deck):+6.1f} %  =  C {100 * (son - deck) / abs(deck):+6.1f} %  +  shell-BDson {100 * (s - son) / abs(deck):+6.1f} %"
                  f"   (shell/BDson = {s / son:.3f}, vs deck {s / deck:.3f})")
    print("  twist-profile alpha vs BD son_full is in the table above; the last ring is NOT a resolved number (T66): use alpha.")


def slope(z, y, z0, h=5.0):
    m = (z > z0 - h) & (z < z0 + h) & np.isfinite(y)
    return float(np.polyfit(z[m], y[m], 1)[0])


def axis_rows(z, tw_F, tw_M, tw_E, zlist):
    out = []
    for z0 in zlist:
        a, b, e = slope(z, tw_F, z0), slope(z, tw_M, z0), slope(z, tw_E, z0)
        out.append((-a / b, 1.0 / b, e / b))
    return np.array(out)


def report_axis(zlist=(40, 55, 70, 85, 100)):
    rows = {}
    for n in (15, 20, 30):
        f = P / f"unit_N{n}.json"
        if f.exists():
            u = json.loads(f.read_text())
            z = np.asarray(u["z_ring"], float)
            for rd in ("twist_eq", "twist_skin"):
                pr = u["profile"]["K0"]
                rows[f"shell N{n} {rd[6:]}"] = axis_rows(z, *(np.asarray(pr[k][rd], float) for k in ("flap", "tors", "edge")), zlist)
    for load in ("flap", "tors", "edge"):
        pass
    for n in (15, 20):
        f = P / f"conj_N{n}.json"
        if f.exists():
            d = json.loads(f.read_text())
            rows[f"shell N{n} conj (Maxwell)"] = axis_rows(np.asarray(d["z_ring"], float), *(np.asarray(d["phi_conj"][k], float) for k in ("flap", "tors", "edge")), zlist)
    cc = {ld: P / f"ccx_N20_{ld}.json" for ld in ("flap", "tors", "edge")}
    if all(f.exists() for f in cc.values()):
        d = {ld: json.loads(f.read_text()) for ld, f in cc.items()}
        z = np.asarray(d["flap"]["z_ring"], float)
        for who in ("shell", "ccx"):
            for rd in ("twist_eq", "twist_skin"):
                rows[f"{who} (ccx job) N20 {rd[6:]}"] = axis_rows(z, *(np.asarray(d[ld]["profile"][who][rd], float) for ld in ("flap", "tors", "edge")), zlist)
        for ld in d:
            print(f"ccx job {ld}: max|u_shell-u_ccx|/max|u| = {d[ld]['rel_diff_max_disp']:.3e}, jobid {d[ld]['jobid']}")
    bf = P / "bd_comp.json"
    if bf.exists():
        c = json.loads(bf.read_text())
        for vn in c["states"]:
            st = c["states"][vn]["stat"]
            z = np.asarray(st["z_qp"], float)
            rows[f"BD {vn}"] = axis_rows(z, *(np.asarray(st["cols"][f"117/{k}"]["profile"]["twist"], float) for k in ("flap", "tors", "edge")), zlist)
    cn = P / "bd_comp_noadh.json"
    if cn.exists():
        c = json.loads(cn.read_text())
        for vn in c["states"]:
            st = c["states"][vn]["stat"]
            rows[f"BD {vn}"] = axis_rows(np.asarray(st["z_qp"], float), *(np.asarray(st["cols"][f"117/{k}"]["profile"]["twist"], float) for k in ("flap", "tors", "edge")), zlist)
    cj = P / "sections/centres_deck_sonata.json"
    print("\nD_F [m] (flap tip force shift that cancels the twist rate; = arm - shear-centre offset)  |  1/phi_M' = GJ_eff [N m^2]  |  D_E [m]; z =", list(zlist))
    for k, v in rows.items():
        print(f"  {k:30s} D_F " + " ".join(f"{x:+7.3f}" for x in v[:, 0]) + " | GJeff " + " ".join(f"{x:8.2e}" for x in v[:, 1]) + " | D_E " + " ".join(f"{x:+7.3f}" for x in v[:, 2]))
    if cj.exists():
        t = json.loads(cj.read_text())
        eta = np.asarray(t["eta"])
        print("  section SC y_sc [m] (BD frame, from K^-1): z =", list(zlist))
        tn = json.loads((P / "sections/centres_deck_noadh.json").read_text()) if (P / "sections/centres_deck_noadh.json").exists() else None
        for src in ("deck", "sonata", "noadh"):
            if src == "noadh":
                if tn is None:
                    continue
                t = {"sonata": tn["sonata"], "deck": t["deck"]}
                src = "sonata"
            y = np.array([np.interp(z0 / 117.0, eta, np.asarray(t[src]["sc"])[:, 1]) for z0 in zlist])
            g = np.array([np.interp(z0 / 117.0, eta, t[src]["gj"]) for z0 in zlist])
            print(f"  {src:10s} y_sc " + " ".join(f"{x:+7.3f}" for x in y) + " | GJeff " + " ".join(f"{x:8.2e}" for x in g))
    (P / "axis_rows.json").write_text(json.dumps({k: v.tolist() for k, v in rows.items()}) + "\n")


def report_weights():
    sols = {}
    for n in (15, 20, 30):
        f = T67 / "shell_p0.json" if n == 20 else P / f"shell_N{n}.json"
        if f.exists():
            sols[n] = json.loads(f.read_text())
        else:
            print(f"missing {f}")
    zg = np.array([60.0, 80.0, 90.0, 95.0, 100.0, 105.0, 110.0, 114.0])
    for r in ("wf", "mn"):
        print(f"\n== production rated twist (K2 total {r}), deg, interpolated at z =", zg.tolist(), "==")
        res = {}
        for n, d in sols.items():
            p = d["solves"][f"K2/total_{r}"]["profile"]
            zs = np.asarray(p["z"], float)
            for rd in ("eq_deg", "skin_deg"):
                y = np.asarray(p[rd], float)
                ok = np.isfinite(y)
                yi = np.interp(zg, zs[ok], y[ok])
                m = (zs >= 90) & ok
                d2 = np.diff(y[m], 2)
                res[(n, rd)] = yi
                print(f"  N{n} {rd[:4]:4s} " + " ".join(f"{x:+7.3f}" for x in yi) + f" | tip {d['solves'][f'K2/total_{r}']['tip_twist_' + ('eq' if rd[:2] == 'eq' else 'skin') + '_deg']:+.3f}"
                      f" | rings z>=90 {m.sum():3d}, rms 2nd diff {np.sqrt(np.mean(d2 ** 2)):.4f}, max |step| {np.abs(np.diff(y[m])).max():.3f}")
        for rd in ("eq_deg", "skin_deg"):
            ns = sorted(n for n, k in res if k == rd)
            if len(ns) >= 2:
                a, b = res[(ns[0], rd)], res[(ns[-1], rd)]
                m = zg >= 90
                print(f"  {rd[:4]:4s} N{ns[0]} vs N{ns[-1]} at z >= 90: rms diff {np.sqrt(np.mean((a[m] - b[m]) ** 2)):.3f} deg, max {np.abs(a[m] - b[m]).max():.3f}; relative to mean |tw| {100 * np.sqrt(np.mean((a[m] - b[m]) ** 2)) / np.mean(np.abs(b[m])):.1f} %")
        if len(sols) == 3:
            for rd in ("eq_deg", "skin_deg"):
                m = zg >= 90
                d1 = np.sqrt(np.mean((res[(15, rd)][m] - res[(20, rd)][m]) ** 2))
                d2 = np.sqrt(np.mean((res[(20, rd)][m] - res[(30, rd)][m]) ** 2))
                print(f"  {rd[:4]:4s} successive differences rms: N15-N20 {d1:.3f}, N20-N30 {d2:.3f} deg")
    for n, d in sols.items():
        sk = d.get("skin_weight_check_max_diff_m")
        print(f"N{n}: skin weights full-mesh vs coupling-mesh max diff {sk}")


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "twist":
        report_twist(sys.argv[2] if len(sys.argv) > 2 else P / "bd_main.json")
    elif mode == "axis":
        report_axis()
    else:
        report_weights()
