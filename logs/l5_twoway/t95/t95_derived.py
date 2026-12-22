"""T95 one-off, tier D: re-expression of stored numbers only (a product of two stored numbers).
Inputs (all stored): the style-0R N20 gap of W1-W3 in logs/l5_twoway/t92/closing_table.json (key "gap" of
"style0R" -> "n20" of the W rows) and the chain sensitivities S_c of logs/l5_twoway/t93/TERMS.md lines 166-168
(pp of D per deg of the row's twist term, T73 band swaps of the style-2 blade, tier D there too).
Check: the same product for W1 / W2 must reproduce the stored derived effects of TERMS.md section 6 column (b)
(+0.2622 / +0.9428 and +0.2303 / +0.8182); the W3 product is the one value no source prints.
Run: python3 -I logs/l5_twoway/t95/t95_derived.py > logs/l5_twoway/t95/t95_derived.out
"""
import json
import re

ct = json.load(open("logs/l5_twoway/t92/closing_table.json"))
gap = {r["id"]: r["reads"]["style0R"]["n20"]["gap"] for r in ct["rows"] if r["id"] in ("W1", "W2", "W3")}
S = {}
terms = open("logs/l5_twoway/t93/TERMS.md").read().splitlines()
for n in (166, 167, 168):
    m = re.match(r"\| (W\d) \| ([+-][\d.]+) \| ([+-][\d.]+) \|", terms[n - 1])
    S[m.group(1)] = (float(m.group(2)), float(m.group(3)), n)
stored_b = {"W1": (0.2622, 0.9428), "W2": (0.2303, 0.8182)}  # TERMS.md section 6 table, column (b)
print("# tier D: g (deg, 0R, N20, closing_table.json) x S_c (pp / deg, TERMS.md:166-168)")
for w in ("W1", "W2", "W3"):
    d1, d3 = gap[w] * S[w][0], gap[w] * S[w][1]
    tag = f"stored (b) {stored_b[w]}" if w in stored_b else "NOT in any source"
    print(f"{w}: g {gap[w]:+.5f} deg; S D1 {S[w][0]:+.4f} D3 {S[w][1]:+.4f} (TERMS.md:{S[w][2]}); "
          f"D1 = D2 {d1:+.4f} pp, D3 {d3:+.4f} pp; {tag}")
# linear terms of the three W rows on D3 (TERMS.md lines 180, 184, 188, column D3 contribution A)
lin = []
for n in (180, 184, 188):
    cells = [c.strip() for c in terms[n - 1].split("|")]
    lin.append(float(cells[4]))
print(f"sum of the D3 contributions of the three linear terms (TERMS.md:180,184,188): {sum(lin):+.4f} pp; "
      f"parts {lin}; T96 RESULT.md section 6 prints +0.437 + 0.740 + 0.291 = +1.467")
