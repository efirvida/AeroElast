"""T7 short parts: independent re-check of gate G-C1 (stdlib only, read-only, does not import the T7 tool): the data rows of each old-blade run of the new decks equal, as text, the
first rows of the stored run.out (the preamble with the dates is skipped; channel names and units lines must be equal too).  Reads the stored 965 MB runs only as far as the prefix needs.
usage: python3 -I logs/sonata_style0/t7/short_read/verify_gate_rows.py"""
import os
from pathlib import Path

S = Path(os.environ.get("SCRATCH", "/scratch/leahk/eduardo.donestevez"))
W, T38 = S / "tmp/sonata_style0/t7", S / "l5_twoway/t38"
ok = True


def rows(p, limit=None):
    out, head = [], None
    with open(p) as f:
        for ln in f:
            if ln.startswith("Time"):
                head = (ln.split(), next(f).split())
                break
        for ln in f:
            if ln.strip():
                out.append(ln.split())
            if limit is not None and len(out) >= limit:
                break
    return head, out


for new, stored in (("pre_flex_w8", "flex_w8"), ("pre_flex_w8z", "flex_w8z"), ("old_flex_bem_lc", "flex_bem_lc"), ("old_rigid_bem_lc", "rigid_bem_lc")):
    hn, rn = rows(W / new / "run.out")
    hs, rs = rows(T38 / stored / "run.out", limit=len(rn))
    same = hn == hs and rn == rs and len(rn) > 0
    ok &= same
    print(f"{'PASS' if same else 'FAIL'} {new} vs stored {stored}: {len(rn)} rows, {len(rn[0])} channels, last time {rn[-1][0]}, header equal {hn == hs}")
print("ALL PASS" if ok else "SOME FAIL")
