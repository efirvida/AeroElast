"""T7 short parts: independent re-computation (stdlib only, read-only) of the stored short-part products from their raw inputs.
usage (repo root): python3 -I logs/sonata_style0/t7/short_read/verify_short.py > logs/sonata_style0/t7/short_read/verify_short.out
Nothing is written by this script; it does not import the T7 tool, so the tool is not the checker of itself."""
import hashlib
import json
from pathlib import Path

R = Path("logs")
T7 = R / "sonata_style0/t7"
J = lambda p: json.loads(Path(p).read_text())  # noqa: E731
ok = True


def check(name, cond, detail=""):
    global ok
    ok &= bool(cond)
    print(("PASS " if cond else "FAIL ") + name + (" | " + detail if detail else ""))


def cls(o, n, lim):
    if (o >= 0) == (n >= 0):
        return "unchanged" if abs(n - o) <= lim + 1e-12 else "moved"
    return "sign changed" if abs(o) > lim and abs(n) > lim else "crosses the resolution"


# --- Z5 / Z6 from the raw means and the stored Zhou rows
new, old = J(T7 / "means_style0.json"), J(R / "l5_twoway/t38/means.json")
zr = {r["q"]: r for r in J(R / "l5_twoway/t71/zhou.json")["rows"]}
ours = {"thrust": zr["flex-minus-rigid thrust % of rigid"]["ours"], "power": zr["flex-minus-rigid power % of rigid"]["ours"]}
zhou = {"thrust": zr["flex-minus-rigid thrust % of rigid"]["zhou"], "power": zr["flex-minus-rigid power % of rigid"]["zhou"]}
key = {"thrust": "thrust_MN", "power": "power_MW"}
tz = J(T7 / "table_z.json")
for row in ("thrust", "power"):
    for tag, m in (("style2", old), ("style0", new)):
        f, r = m["flex_bem_lc"]["last"][key[row]], m["rigid_bem_lc"]["last"][key[row]]
        D = 100 * (f / r - 1)
        A, B = ours[row] - D, D - zhou[row]
        t = tz["old" if tag == "style2" else "new"][row]
        check(f"Z {row} {tag}: D, A, B equal the stored table_z.json", all(abs(x - t[k]) < 1e-9 for x, k in ((D, "of"), (A, "part_a"), (B, "part_b"))), f"D {D:+.4f} A {A:+.4f} B {B:+.4f}")
        check(f"Z {row} {tag}: A + B = ours - Zhou (independent of the OpenFAST numbers, by construction)", abs(A + B - (ours[row] - zhou[row])) < 1e-9, f"{A + B:+.4f}")
for row in ("thrust", "power"):
    o = old["flex_bem_lc"]["last"][key[row]]
    n = new["flex_bem_lc"]["last"][key[row]]
    print(f"INFO flexible {row}: {o:.6f} -> {n:.6f} ({100 * (n / o - 1):+.4f} %); rigid {old['rigid_bem_lc']['last'][key[row]]:.6f} -> {new['rigid_bem_lc']['last'][key[row]]:.6f} ({100 * (new['rigid_bem_lc']['last'][key[row]] / old['rigid_bem_lc']['last'][key[row]] - 1):+.5f} %)")
for t in ("tip_flap_m", "tip_edge_m", "tip_twist_deg"):
    print(f"INFO OpenFAST {t}: {old['flex_bem_lc']['last'][t]:+.5f} -> {new['flex_bem_lc']['last'][t]:+.5f}")
for c in ("flex_bem_lc", "rigid_bem_lc"):
    check(f"means {c}: complete, terminated normally, t_end >= TMax - 0.2", new[c]["complete"] and new[c]["terminated_normally"] and new[c]["t_end"] >= new[c]["tmax"] - 0.2, f"t_end {new[c]['t_end']} TMax {new[c]['tmax']}")

# --- C07 / C06 tables from the raw tables, against the .md the tool wrote
def md_rows(p):
    return {tuple(c.strip() for c in ln.strip("|\n").split("|")) for ln in Path(p).read_text().splitlines() if ln.startswith("| ") and not ln.startswith("| row") and not ln.startswith("|---")}


def fmt(x):
    return f"{x:+.4f}"


want = set()
t_old, t_new = J(R / "l5_twoway/t86/table.json"), J(T7 / "c07/table.json")
bo = {r["id"]: r for r in t_old["rows"]}
for r in t_new["rows"]:
    for k in ("D3", "D1"):
        o, n = bo[r["id"]]["effect"][k], r["effect"][k]
        want.add((r["id"], k, fmt(o), fmt(n), fmt(n - o), cls(o, n, 0.05)))
check("C07 table_c07.md equals the table recomputed from t86/table.json and c07/table.json", want == md_rows(T7 / "table_c07.md"), f"{len(want)} rows")
want = set()
t_old, t_new = J(R / "l5_twoway/t73/table.json"), J(T7 / "c06/table.json")
bo = {r["id"]: r for r in t_old["rows"]}
for r in t_new["rows"]:
    for d in ("nodal", "ccb"):
        for k in ("D3", "D1"):
            o, n = bo[r["id"]]["effect"][d][k], r["effect"][d][k]
            want.add((r["id"], d, k, fmt(o), fmt(n), fmt(n - o), cls(o, n, 0.05)))
check("C06 table_c06.md equals the table recomputed from t73/table.json and c06/table.json", want == md_rows(T7 / "table_c06.md"), f"{len(want)} rows")

# --- gates stored with the products
gp = J(T7 / "gate_prefix.json")
check("G-C1 gate_prefix.json: 4 cases, every row equal as text", gp["pass"] and len(gp["cases"]) == 4 and all(c["n_diff_rows"] == 0 and c["max_rel"] == 0.0 for c in gp["cases"].values()), str({k: v["n_rows"] for k, v in gp["cases"].items()}))
dk = J(T7 / "decks.json")
check("decks.json: G-K, G-S, G-T2-sha pass and G-C2 passes for 8 decks", dk["pass"] and len(dk["decks"]) == 8 and all(g["pass"] for g in dk["gates"].values()))
g7 = J(T7 / "c07/table.json")["gates"]
fail7 = [k for k, v in g7.items() if v is False]
check("C07 gates: only the quoted-split gate fails (guards the OLD numbers, README 6)", fail7 == ["G-R split arithmetic (-13.477 / -7.058, +1.934 / +0.211)"], str(fail7))
check("C07 carrier read-back G-R passes (794 samples, diffs 0.0)", J(T7 / "c07/carrier.json")["gate"]["pass"] and J(T7 / "c07/carrier.json")["n_samples"] == 794)
g6 = J(T7 / "c06/table.json")["gates"]
fail6 = [k for k, v in g6.items() if v is False or (isinstance(v, dict) and v.get("pass") is False)]
check("C06 gates: only the L178 (f) reproduction fails (guards the OLD carrier, README 6)", fail6 == ["G-T73 reproduction (nodal, L178 f)"], str(fail6))
check("C06 G-B0c' (carrier_fo D1-D3 within 0.05 pp of the corrected q0)", J(T7 / "c06/gate_b0c.json")["pass"], str(J(T7 / "c06/gate_b0c.json")["diff_pp"]))
# --- README predates the jobs
rd = T7 / "README.md"
check("README.md sha256 equals README.sha256 and the value embedded in the sbatch files", hashlib.sha256(rd.read_bytes()).hexdigest() == (T7 / "README.sha256").read_text().split()[0] == "e1ad333bf86a7fc6c3f4d92336cfa1cd4007118d8e7b733838d87277ca11ef22")
print("ALL PASS" if ok else "SOME FAIL")
