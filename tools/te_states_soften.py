"""Multiply every modulus of the adhesive in a CalculiX mesh file by 0.01 (state B of logs/te_states/PRESET.md)."""
import re
import sys

path, factor = sys.argv[1], 0.01
lines = open(path).read().split("\n")
start = [i for i, s in enumerate(lines) if re.match(r"\*MATERIAL.*NAME=\s*\S*adhesive", s, re.I)]
assert len(start) == 1, start
i = start[0] + 1
while not lines[i].upper().startswith("*ELASTIC"):
    i += 1
kind, i, done = lines[i].upper().replace(" ", ""), i + 1, 0
values = []
while not lines[i].startswith("*"):
    values += [(i, j, v) for j, v in enumerate(lines[i].split(",")) if v.strip()]
    i += 1
poisson = {1} if "ENGINEERINGCONSTANTS" not in kind and "ORTHO" not in kind else {3, 4, 5} if "ENGINEERING" in kind else set()
rows = {}
for n, (row, _, v) in enumerate(values):
    x = float(v)
    is_modulus = n not in poisson and x > 1.0e3
    done += is_modulus
    rows.setdefault(row, []).append(f"{x * factor:.8g}" if is_modulus else v.strip())
for row, v in rows.items():
    lines[row] = ", ".join(v)
assert done, "no modulus found"
open(path, "w").write("\n".join(lines))
print(kind, "moduli scaled:", done)
