"""T142 item 1: proof that the regenerated T131 table differs from the 2026-12-26 one only where it must.

    python3 logs/l5_twoway/t142/diff_t131.py > logs/l5_twoway/t142/diff_t131.txt

Old = `git show HEAD:` of table.md / result.json (and the kept `*_2026-12-26_wrong_sign.*` must equal it below their note).
Exit 0 only when every check holds."""

import json
import re
import subprocess
import sys
from pathlib import Path

B = Path("logs/l5_twoway/t131")
NEG = ["Z5", "Z6", "Z8", "Z8d", "Z9a", "Z9b", "Z9c"]  # rows with a negative reference
PRINTED = ["Z8", "Z8d", "Z9a", "Z9b", "Z9c"]  # of those, the rows whose rel % the table prints (Z5 / Z6 print pp)
STATION = ["Z9b", "Z9c"]
bad = []


def git(path):
    return subprocess.run(["git", "show", f"HEAD:{path}"], capture_output=True, text=True, check=True).stdout


def check(name, ok, detail=""):
    print(("OK   " if ok else "FAIL ") + name + (f": {detail}" if detail else ""))
    if not ok:
        bad.append(name)


old_md, old_js = git(B / "table.md"), git(B / "result.json")
new_md, new = (B / "table.md").read_text(), json.loads((B / "result.json").read_text())
old = json.loads(old_js)
kept_md = (B / "table_2026-12-26_wrong_sign.md").read_text()
kept_js = (B / "result_2026-12-26_wrong_sign.json").read_text()
check("kept old table = HEAD below its one-line note", kept_md.split("\n", 2)[2] == old_md and kept_md.startswith("> SUPERSEDED"))
check("kept old result = HEAD below its one-line note", "{\n" + kept_js.split("\n", 2)[2] == old_js and '"_note"' in kept_js.split("\n")[1])

# ---- result.json: everything outside rows / prediction / the new rule key is equal
for k in sorted(set(old) | set(new)):
    if k in ("rows", "prediction", "relative_difference_rule"):
        continue
    check(f"result.json[{k}] equal", old.get(k) == new.get(k))
check("result.json new top-level keys", sorted(set(new) - set(old)) == ["relative_difference_rule"] and not set(old) - set(new))

flipped, same = [], []
for eo, en in zip(old["rows"], new["rows"], strict=True):
    z = eo["id"]
    assert z == en["id"]
    for k in ("row", "zhou", "zhou_alm_gebt", "diagnostic"):
        check(f"{z} {k} equal", eo[k] == en[k])
    for where, o, n in [("t71", eo["t71"], en["t71"])] + [(c, eo["columns"][c], en["columns"][c]) for c in eo["columns"]]:
        for k in o:
            if k != "rel_pct":
                check(f"{z} {where} {k} equal", o[k] == n[k])
        check(f"{z} {where} |rel_pct| equal bit for bit", abs(o["rel_pct"]) == abs(n["rel_pct"]))
        check(f"{z} {where} reader's value kept", n["rel_pct_t71_reader"] == o["rel_pct"])
        (flipped if o["rel_pct"] != n["rel_pct"] else same).append((z, where))
        extra = set(n) - set(o) - {"rel_pct_t71_reader"}
        check(f"{z} {where} new keys", extra == ({"station_z_m"} if z in STATION else set()), str(sorted(extra)))
        rule = 100.0 * (n["ours"] - en["zhou"]) / abs(en["zhou"])
        check(f"{z} {where} rel_pct = (ours - Zhou) / |Zhou|", abs(n["rel_pct"] - rule) < 1e-9 * max(1.0, abs(rule)), f"{n['rel_pct']:+.6f}")
    mo, mn = eo["mesh"], en["mesh"]
    if z in STATION:
        check(f"{z} mesh: no S6 statement, the old number kept under its own name",
              mn["s6"] is None and mn["s6_inside"] is None and mn["difference_of_the_two_reads"] == mo["s6"]
              and all(mo[k] == mn[k] for k in ("n30_minus_n20", "s6_unit", "s6_limit", "class_differs_between_meshes")),
              f"stations {mn['stations_z_m']}")
    else:
        check(f"{z} mesh equal", mo == mn)
check("rows whose sign flipped = the rows with a negative reference, in every column",
      sorted(set(flipped)) == sorted((z, w) for z in NEG for w in ("t71", "zhou_n20", "zhou_n30")), str(sorted({z for z, _ in flipped})))

for c in old["prediction"]:
    po, pn = old["prediction"][c], new["prediction"][c]
    check(f"prediction {c} word / misses equal", (po["word"], po["hit"], po["misses"]) == (pn["word"], pn["hit"], pn["misses"]), pn["word"])
    for io, i_n in zip(po["items"], pn["items"], strict=True):
        d = {k for k in io if io[k] != i_n[k]}
        want = {"rel_pct"} if io["row"] == "Z8" else set()
        check(f"prediction {c} {io['row']}", d == want and abs(io.get("rel_pct", 0)) == abs(i_n.get("rel_pct", 0)), str(sorted(d)))

# ---- table.md: line by line, cell by cell
num = re.compile(r"[-+]?\d+\.?\d*(?:e[-+]?\d+)?")
ol, nl = old_md.splitlines(), new_md.splitlines()
rule_lines = [i for i, x in enumerate(nl) if x.startswith("Relative difference = ")]
check("table.md: one added paragraph (the rule), nothing removed", len(rule_lines) == 1 and len(nl) == len(ol) + 2)
nl = nl[: rule_lines[0]] + nl[rule_lines[0] + 2 :]
cells_changed = []
for i, (a, b) in enumerate(zip(ol, nl, strict=True)):
    if a == b:
        continue
    if a.startswith("| row |"):
        check("header: only the reference column", [x for x, y in zip(a.split("|"), b.split("|"), strict=True) if x != y] == [" Zhou (ALM-GEBT) "], b.split("|")[2].strip())
    elif a.startswith("| Z"):
        z = a.split()[1]
        for j, (x, y) in enumerate(zip(a.split("|"), b.split("|"), strict=True)):
            if x == y:
                continue
            cells_changed.append((z, j))
            ax, ay = [s.lstrip("+-") for s in num.findall(x)], [s.lstrip("+-") for s in num.findall(y)]
            if z in STATION and j == 13:
                check(f"table {z} S6 cell: flag instead of a statement, the number kept", "DIFFERENT STATIONS" in y and "no S6 statement" in y and "OUTSIDE" not in y
                      and x.split()[0] in y and "CLASS DIFFERS between meshes" in x and "CLASS DIFFERS between meshes" in y)
            elif z in STATION and j in (3, 4, 8):
                check(f"table {z} cell {j}: station added, value kept", re.sub(r" \(last slab z \d+\.\d+\)", "", y).replace("(+", "(-", 1) == x if j == 3 else re.sub(r" \(last slab z \d+\.\d+\)", "", y) == x, y.strip()[:60])
            else:
                check(f"table {z} cell {j}: sign only", ax == ay and z in PRINTED and j in (3, 5, 9) and re.sub(r"[-+]", "", x) == re.sub(r"[-+]", "", y), f"{x.strip()[:28]} -> {y.strip()[:28]}")
    elif a.startswith("- zhou_n"):
        d = [(x, y) for x, y in zip(a.split("; "), b.split("; "), strict=True) if x != y]
        check(f"prediction line {a.split(':')[0][2:]}: only the Z8 sign", len(d) == 1 and d[0][0].startswith("Z8 ") and d[0][0].replace("rel +", "rel -") == d[0][1], d[0][1])
    else:
        check(f"table line {i} unexpectedly differs", False, b[:80])
want = sorted([(z, j) for z in PRINTED for j in (3, 5, 9)] + [(z, j) for z in STATION for j in (4, 8, 13)])
check("table cells that differ = rel % of Z8, Z8d, Z9a, Z9b, Z9c (T71, N20, N30) + station / S6 cells of Z9b, Z9c", sorted(cells_changed) == want, f"{len(cells_changed)} cells")
classes = lambda md: [[c.strip().replace(" [differs from T71]", "") for k, c in enumerate(x.split("|")) if k in (6, 10)] for x in md.splitlines() if x.startswith("| Z")]
check("every class cell equal", classes(old_md) == classes(new_md) and [x.split("|")[6] for x in ol if x.startswith("| Z")] == [x.split("|")[6] for x in nl if x.startswith("| Z")])
print(f"\n{'ALL CHECKS HOLD' if not bad else 'FAILED: ' + '; '.join(bad)}; sign flipped in result.json: {sorted({z for z, _ in flipped})}; unchanged sign: {sorted({z for z, _ in same})}")
sys.exit(1 if bad else 0)
