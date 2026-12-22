"""T7 long parts: independent re-verification (stdlib only, read-only, does NOT import the T7 tool nor the T38 tool): the six validity checks of PENDING_long.md section 1 from the files, and the six
table_fc rows recomputed from means_style0.json, the stored style-2 means (t38/means.json) and the stored style-2 rows (t38/coupled.json) with the README 14.4 rule written out here.
usage (repo root): python3 -I logs/sonata_style0/t7/long_read/verify_long.py > logs/sonata_style0/t7/long_read/verify_long.out"""
import hashlib
import json
import os
import subprocess
from pathlib import Path

S = Path(os.environ.get("SCRATCH", "/scratch/leahk/eduardo.donestevez"))
W, T = S / "tmp/sonata_style0/t7", Path("logs/sonata_style0/t7")
J = lambda p: json.loads(Path(p).read_text())  # noqa: E731
ok = True


def check(name, cond, detail=""):
    global ok
    ok &= bool(cond)
    print(("PASS " if cond else "FAIL ") + name + (" | " + detail if detail else ""))


# ---------------- six validity checks, from the files
out = subprocess.run(["sacct", "-D", "-X", "-P", "-j", "11794930,11794932,11795418", "-o", "JobID,State,ExitCode,Start,End,Elapsed"], capture_output=True, text=True).stdout.strip().splitlines()[1:]
rows = [r.split("|") for r in out]
check("1 sacct: one row per job (-D), COMPLETED 0:0", len(rows) == 3 and all(r[1] == "COMPLETED" and r[2] == "0:0" for r in rows), "; ".join(f"{r[0]} {r[5]}" for r in rows))
check("1 both long jobs started 2026-12-21T11:21:26 (no later restart start)", all(r[3] == "2026-12-21T11:21:26" for r in rows[:2]))
for case, jid in (("flex_w8", 11794930), ("flex_w8z", 11794932)):
    jl = (T / f"job-s0t7_{case}-{jid}.out").read_text().splitlines()
    n_start, n_rest = sum(ln.startswith("start from t = 0") for ln in jl), sum(ln.startswith("restart run") for ln in jl)
    check(f"2 {case}: start-from-0 lines 1, restart lines 0", (n_start, n_rest) == (1, 0), f"{n_start} / {n_rest}")
    endl = [ln for ln in jl if ln.startswith("end ")]
    check(f"3 {case}: end line rc 0 and last time 318.0000", len(endl) == 1 and " rc 0 " in endl[0] and endl[0].split("last time")[1].split()[0] == "318.0000", endl[0][:100] if endl else "")
    fst = (W / case / "run.fst").read_text().splitlines()
    tmax = float([ln for ln in fst if "TMax" in ln][0].split()[0])
    with open(W / case / "run.out", "rb") as f:
        f.seek(-200000, 2)  # one printed row is about 30 kB (1786 channels)
        last = f.read().decode(errors="replace").strip().splitlines()[-1].split()
    check(f"3 {case}: TMax 318.00 and last printed time >= TMax - 0.2", tmax == 318.0 and float(last[0]) >= tmax - 0.2, f"TMax {tmax}, last {last[0]}")
    log = (W / case / "run.log").read_text(errors="replace").replace("\r", "\n")
    check(f"4 {case}: 'OpenFAST terminated normally' exactly once", log.count("OpenFAST terminated normally") == 1)
    ok_lines = [ln for ln in jl if ln.endswith(": OK")]
    check(f"5 {case}: README + 6 deck lines OK and G-C1 pass true", len(ok_lines) == 7 and any(ln.startswith("G-C1 gate_prefix.json pass true") for ln in jl), f"{len(ok_lines)} OK lines")
    om = [ln for ln in jl if "OpenMP:" in ln]
    print("INFO " + case + ": " + next(ln for ln in jl if ln.startswith("job ")).split(" start ")[0][:110] + " | " + (om[0].strip() if om else "no OpenMP line") + " | " + next(ln.strip() for ln in jl if "Total Real Time" in ln))
rd = hashlib.sha256((T / "README.md").read_bytes()).hexdigest()
check("6 README sha256", rd == "e1ad333bf86a7fc6c3f4d92336cfa1cd4007118d8e7b733838d87277ca11ef22")
rj = (T / "job-s0t7_read-11795418.out").read_text()
check("read job log: README OK, both sacct COMPLETED, read rc 0", "README.md: OK" in rj and rj.count("COMPLETED|0:0") == 2 and "read rc 0" in rj)

# ---------------- six rows
new, old, oldrows = J(T / "means_style0.json"), J("logs/l5_twoway/t38/means.json"), J("logs/l5_twoway/t38/coupled.json")["rows"]
pre = J(T / "short_read/pre_long/means_style0.json")
check("short records unchanged by the read (flex_bem_lc, rigid_bem_lc)", all(new[k] == pre[k] for k in pre))
for c in ("flex_w8", "flex_w8z"):
    check(f"means {c}: complete, terminated normally, t_end 318", new[c]["complete"] and new[c]["terminated_normally"] and abs(new[c]["t_end"] - 318.0) < 0.01, f"t_end {new[c]['t_end']}")
EPS, PZ = 1e-12, 14.76


def D(m, f, r, k):
    return 100 * (m[f]["last"][k] / m[r]["last"][k] - 1)


def terms(m_bem, m_olaf, row, w):
    """m_bem: means holding flex_bem_lc / rigid_bem_lc; m_olaf: means holding flex_<w>; rigid_ed_<w> always from the stored style-2 means (blade independent)."""
    f, r = f"flex_{w}", f"rigid_ed_{w}"
    if row.startswith("delta"):
        k = "thrust_MN" if row.endswith("thrust") else "power_MW"
        return D(m_bem, "flex_bem_lc", "rigid_bem_lc", k) - (100 * (m_olaf[f]["last"][k] / old[r]["last"][k] - 1))
    if row == "flex_power":
        return 100 * (m_bem["flex_bem_lc"]["last"]["power_MW"] - m_olaf[f]["last"]["power_MW"]) / PZ
    k = {"tip_flap": "tip_flap_m", "tip_edge": "tip_edge_m", "tip_twist": "tip_twist_deg"}[row]
    b, o = m_bem["flex_bem_lc"]["last"][k], m_olaf[f]["last"][k]
    return b - o if row == "tip_flap" else o - b


def verdict(gap, t):
    reach = [w for w, v in t.items() if v >= gap - EPS]
    return "DOES" if len(reach) == len(t) else ("NOT DECIDED" if reach else "DOES NOT")


tfc = J(T / "table_fc.json")["new"]
res = {}
for row in ("delta_thrust", "delta_power", "flex_power", "tip_flap", "tip_edge", "tip_twist"):
    gap = oldrows[row]["gap"]
    t_old = {w: terms(old, old, row, w) for w in ("w8", "w8z")}
    t_new = {w: terms(new, new, row, w) for w in ("w8", "w8z")}
    check(f"{row}: style-2 terms recomputed equal the stored coupled.json (1e-9)", all(abs(t_old[w] - oldrows[row]["terms"][w]) < 1e-9 for w in t_old), f"{t_old['w8']:+.4f} / {t_old['w8z']:+.4f}")
    check(f"{row}: style-0 terms recomputed equal table_fc.json (1e-9)", all(abs(t_new[w] - tfc[row]["terms"][w]) < 1e-9 for w in t_new), f"{t_new['w8']:+.4f} / {t_new['w8z']:+.4f}")
    v_old, v_new = verdict(gap, t_old), verdict(gap, t_new)
    check(f"{row}: verdicts recomputed equal the stored / printed ones", v_old == oldrows[row]["verdict"] and v_new == tfc[row]["verdict"], f"{v_old} -> {v_new}")
    res[row] = (gap, t_old, t_new, v_old, v_new)
    print(f"ROW {row:13s} gap {gap:+.4f} | w8 {t_old['w8']:+.4f} -> {t_new['w8']:+.4f} (d {t_new['w8'] - t_old['w8']:+.4f}, share {100 * t_new['w8'] / gap:+.1f} %) | w8z {t_old['w8z']:+.4f} -> {t_new['w8z']:+.4f} (d {t_new['w8z'] - t_old['w8z']:+.4f}, share {100 * t_new['w8z'] / gap:+.1f} %) | {v_old} -> {v_new}")
g, to, tn, _, _ = res["tip_flap"]
print(f"INFO tip_flap: w8z term - gap = {tn['w8z'] - g:+.5f} m ({100 * (tn['w8z'] - g) / g:+.1f} % of the gap); w8 term - gap = {tn['w8'] - g:+.5f} m; style 2 w8z term - gap = {to['w8z'] - g:+.5f} m; rule slack EPS {EPS}")
# ---------------- decomposition (D): term = D_bem - D_olaf; rigid_ed stored (blade independent) so the change of D_olaf is the flexible OLAF change
for row, k in (("delta_thrust", "thrust_MN"), ("delta_power", "power_MW")):
    dbem_o, dbem_n = D(old, "flex_bem_lc", "rigid_bem_lc", k), D(new, "flex_bem_lc", "rigid_bem_lc", k)
    for w in ("w8", "w8z"):
        f, r = f"flex_{w}", f"rigid_ed_{w}"
        do_o, do_n = 100 * (old[f]["last"][k] / old[r]["last"][k] - 1), 100 * (new[f]["last"][k] / old[r]["last"][k] - 1)
        print(f"DECOMP {row} {w}: D_bem {dbem_o:+.4f} -> {dbem_n:+.4f} (d {dbem_n - dbem_o:+.4f}); D_olaf {do_o:+.4f} -> {do_n:+.4f} (d {do_n - do_o:+.4f}); term d = {(dbem_n - do_n) - (dbem_o - do_o):+.4f}")
for w in ("w8", "w8z"):
    f = f"flex_{w}"
    for k, nm in (("thrust_MN", "thrust"), ("power_MW", "power")):
        print(f"INFO OLAF {f} {nm}: {old[f]['last'][k]:.6f} -> {new[f]['last'][k]:.6f} ({100 * (new[f]['last'][k] / old[f]['last'][k] - 1):+.3f} %); BEM {old['flex_bem_lc']['last'][k]:.6f} -> {new['flex_bem_lc']['last'][k]:.6f} ({100 * (new['flex_bem_lc']['last'][k] / old['flex_bem_lc']['last'][k] - 1):+.3f} %)")
    for k in ("tip_flap_m", "tip_edge_m", "tip_twist_deg"):
        print(f"INFO OLAF {f} {k}: {old[f]['last'][k]:+.4f} -> {new[f]['last'][k]:+.4f} (d {new[f]['last'][k] - old[f]['last'][k]:+.4f}); BEM {old['flex_bem_lc']['last'][k]:+.4f} -> {new['flex_bem_lc']['last'][k]:+.4f} (d {new['flex_bem_lc']['last'][k] - old['flex_bem_lc']['last'][k]:+.4f})")
    p, l = new[f]["prev"], new[f]["last"]
    print(f"INFO drift of the last revolution {f} (style 0, % per rev thrust / power): {100 * (l['thrust_MN'] / p['thrust_MN'] - 1):+.4f} / {100 * (l['power_MW'] / p['power_MW'] - 1):+.4f}; style 2: {100 * (old[f]['last']['thrust_MN'] / old[f]['prev']['thrust_MN'] - 1):+.4f} / {100 * (old[f]['last']['power_MW'] / old[f]['prev']['power_MW'] - 1):+.4f}")
print("ALL PASS" if ok else "SOME FAIL")
