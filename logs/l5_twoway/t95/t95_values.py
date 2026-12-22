"""T95 one-off: read the stored closing_table.json of T92 and print, per row, the values the closing table
cites (ours N20 / N30, q0 of the three tables, relative error, gap, class, S6 change). No arithmetic is done
here except where a line is tagged D; the line numbers refer to the pretty-printed json (key of the first
row block / of the value). Test-first does not apply (reads stored json, prints a table, no reusable logic).
Run: python3 -I logs/l5_twoway/t95/t95_values.py > logs/l5_twoway/t95/t95_values.out
"""
import json
import re
import sys

PATH = "logs/l5_twoway/t92/closing_table.json"
with open(PATH) as fh:
    text = fh.read()
data = json.loads(text)
lines = text.splitlines()

# line number of the "id" of every row block in "rows" (rows come first in the file)
row_line = {}
for n, ln in enumerate(lines, 1):
    m = re.match(r'\s+"id": "([A-Z0-9]+)"', ln)
    if m and n < 1126:
        # (id, definition) pairs: key by order
        row_line.setdefault(m.group(1), []).append(n)

print("# T95 values read from", PATH)
print("# columns: id | definition | ours N20 | ours N30 | S6 change (unit, inside) | style | q0 | rel N20 | gap N20 | class N20 | rel N30 | gap N30 | class N30 | json line of the row block")
cnt = {}
for r in data["rows"]:
    i = r["id"]
    k = cnt.get(i, 0)
    cnt[i] = k + 1
    ln = row_line[i][k]
    for st in ("style2", "style0", "style0R"):
        a, b = r["reads"][st]["n20"], r["reads"][st]["n30"]
        print(
            f'{i} | {r["definition"]} | {r["ours_n20"]:.6g} | {r["ours_n30"]:.6g} | '
            f'{r["s6_change"]:+.4g} {r["s6_unit"]} inside={r["s6_inside"]} | {st} | {r["q0"][st]:.6g} | '
            f'{a["rel"]:+.2f} | {a["gap"]:+.5g} | {a["class"]} | {b["rel"]:+.2f} | {b["gap"]:+.5g} | {b["class"]} | '
            f"closing_table.json:{ln}"
        )
sys.exit(0)
