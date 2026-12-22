"""T90b: tally of G-2' (offsets within 0.02 m, EI_flap within 2 %) and G-1' (areas within 1.5 %) from post_b2.json; arithmetic on stored products only."""
import json
from pathlib import Path
d = json.load(open(Path(__file__).with_name("post_b2.json")))
for tag in ("A", "B"):
    fa = fd = 0; tot = 0; fails_a = []; fails_d = []
    for eta in ("0.25", "0.40", "0.50", "0.60"):
        r = d[f"{tag}_{eta}"]
        for q, (s, va, vb) in r["offs"].items():
            tot += 1
            if abs(va - s) > 0.02: fails_a.append((eta, q, round(abs(va - s), 4)))
            if abs(vb - s) > 0.02: fails_d.append((eta, q, round(abs(vb - s), 4)))
        print(tag, eta, "flap T79(real outline)/SONATA", round(r["a"]["flap"] / r["sonata"]["flap"], 4), "edge a/DBw", round(r["a"]["edge"] / r["sonata"]["edge"], 4), round(r["DBw"]["edge"] / r["sonata"]["edge"], 4), "Hausdorff", round(r["haus"], 5))
    print(tag, f"offsets beyond 0.02 m: variant a {len(fails_a)}/{tot} {fails_a}; variant DBw {len(fails_d)}/{tot} {fails_d}")
