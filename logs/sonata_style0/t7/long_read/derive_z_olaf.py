"""T7 long parts, label D (arithmetic, NOT a pre-set row, no class, no verdict): the Z5 / Z6 split of README 4 with the OLAF 8 D flexible / rigid pair in place of the loose-BEM pair.
D_olaf = 100 (flex_<w> / rigid_ed_<w> - 1) (style 0 flexible from means_style0.json, stored blade-independent rigid_ed_* from t38/means.json); A = ours (T71) - D_olaf; B = D_olaf - Zhou.
usage (repo root): python3 -I logs/sonata_style0/t7/long_read/derive_z_olaf.py > logs/sonata_style0/t7/long_read/derive_z_olaf.out"""
import json
from pathlib import Path

J = lambda p: json.loads(Path(p).read_text())  # noqa: E731
new, old = J("logs/sonata_style0/t7/means_style0.json"), J("logs/l5_twoway/t38/means.json")
zr = {r["q"]: r for r in J("logs/l5_twoway/t71/zhou.json")["rows"]}
for row, k, q in (("Z5 thrust", "thrust_MN", "flex-minus-rigid thrust % of rigid"), ("Z6 power", "power_MW", "flex-minus-rigid power % of rigid")):
    ours, zhou = zr[q]["ours"], zr[q]["zhou"]
    print(f"{row}: ours (T71) {ours:+.4f}, Zhou {zhou:+.4f}, gap {ours - zhou:+.4f}")
    cols = {"BEM loose style 2": 100 * (old["flex_bem_lc"]["last"][k] / old["rigid_bem_lc"]["last"][k] - 1), "BEM loose style 0": 100 * (new["flex_bem_lc"]["last"][k] / new["rigid_bem_lc"]["last"][k] - 1)}
    for w in ("w8", "w8z"):
        r = old[f"rigid_ed_{w}"]["last"][k]
        cols[f"OLAF {w} style 2"] = 100 * (old[f"flex_{w}"]["last"][k] / r - 1)
        cols[f"OLAF {w} style 0"] = 100 * (new[f"flex_{w}"]["last"][k] / r - 1)
    for n, d in cols.items():
        print(f"  {n:20s} D {d:+.4f}  A = ours - D {ours - d:+.4f}  B = D - Zhou {d - zhou:+.4f}")
