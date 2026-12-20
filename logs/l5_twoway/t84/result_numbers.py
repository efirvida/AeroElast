"""T84 RESULT helper (stored products only, json): the gap decomposition against the CORRECTED OpenFAST q0 and the S5 verdicts old -> new. Run: python3 result_numbers.py (cwd = this directory)."""
import json

t = json.load(open("terms_style0/terms.json"))["terms"]
q = json.load(open("of_style0/q0_table.json"))
q0n = {"flap": q["table"]["tip_flap_m/flex"]["richardson"]["q0_last"], "edge": q["table"]["tip_edge_m/flex"]["richardson"]["q0_last"]}
out = {}
for row in ("flap", "edge"):
    x = t[row]
    gap_old_q0 = x["shell"] - x["q0_old"]
    clo_new = x["BDnl"] - q0n[row]
    gap_new = x["shell"] - q0n[row]
    out[row] = {
        "q0_old": x["q0_old"], "q0_new": q0n[row], "shell": x["shell"], "BDlin": x["BDlin"], "BDnl": x["BDnl"],
        "lin_m": x["lin"], "nl_m": x["nl"], "clo_new_m": clo_new, "gap_new_m": gap_new, "sum_check_m": x["lin"] + x["nl"] + clo_new - gap_new,
        "lin_pct_q0old": 100 * x["lin"] / x["q0_old"], "nl_pct_q0old": 100 * x["nl"] / x["q0_old"], "clo_new_pct_q0old": 100 * clo_new / x["q0_old"], "gap_new_pct_q0old": 100 * gap_new / x["q0_old"],
        "lin_pct_q0new": 100 * x["lin"] / q0n[row], "nl_pct_q0new": 100 * x["nl"] / q0n[row], "clo_new_pct_q0new": 100 * clo_new / q0n[row], "gap_new_pct_q0new": 100 * gap_new / q0n[row],
    }
out["verdicts"] = {f"{r['id']}|{r['definition']}": {v: f"{d['rel_old']:+.2f} {d['verdict_old']} -> {d['rel_new']:+.2f} {d['verdict_new']}" for v, d in r["variants"].items()} for r in q["rows"]}
json.dump(out, open("result_numbers.json", "w"), indent=1)
for r in ("flap", "edge"):
    print(r, {k: round(v, 4) for k, v in out[r].items()})
for k, v in out["verdicts"].items():
    if k.split("|")[0] in ("F1", "E1", "W1", "W2", "W3", "P3"):
        print(k, v)
