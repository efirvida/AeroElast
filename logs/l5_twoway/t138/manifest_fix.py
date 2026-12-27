"""T138 item 2: bring cases/l5_twoway_rated/openfast_deck_manifest.json to the generation the reference decks use.

The committed file (commit 9e27d312, 2026-11-16) is the manifest of the FIRST generation of the decks
(generator sha256 82b531fa..., UA_Mod 0).  The generator was changed to UA_Mod 3 the same day (commit
68ed452e) and the decks regenerated ($SCRATCH/l5_twoway/openfast/manifest.json, 2026-11-16 12:58), but the
committed copy was never refreshed.  This script replaces the four values that differ by those of the
regenerated manifest and keeps the old ones under `superseded_first_generation_2026-11-16`.
Refuses to run unless the two manifests differ in exactly those four leaves.
Run: python3 logs/l5_twoway/t138/manifest_fix.py   (repo root; SCRATCH set)
"""
import json
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
TRACKED = ROOT / "cases/l5_twoway_rated/openfast_deck_manifest.json"
REGEN = Path(os.environ["SCRATCH"]) / "l5_twoway/openfast/manifest.json"
KEY = "superseded_first_generation_2026-11-16"
EXPECT = {("generated", "flex/AeroDyn15.dat"), ("generated", "rigid/AeroDyn15.dat"), ("generator_sha256",),
          ("options", "aerodyn_overrides", "UA_Mod")}


def leaves(d, p=()):
    if isinstance(d, dict):
        for k, v in d.items():
            yield from leaves(v, p + (k,))
    else:
        yield p, d


old = json.loads(TRACKED.read_text())
new = json.loads(REGEN.read_text())
assert KEY not in old, "already corrected"
lo, ln = dict(leaves(old)), dict(leaves(new))
assert set(lo) == set(ln), "key sets differ"
diff = {p for p in lo if lo[p] != ln[p]}
assert diff == EXPECT, diff
out = json.loads(json.dumps(new))
out[KEY] = {
    "what": "values of this file as committed in 9e27d312 (first generation of the decks, UA_Mod 0); no reference "
            "run of the L5 closing table used that generation",
    "replaced_on": "2026-12-27",
    "replaced_by": "T138 (odd/tasks/l5-two-way.md), from the regenerated manifest $SCRATCH/l5_twoway/openfast/manifest.json "
                   "(written 2026-11-16 12:58 by the generator of commit 68ed452e)",
    "reason": "commit 68ed452e changed the generator to UA_Mod 3 (quasi-steady aero made the flexible deck self-excite) "
              "and the decks were regenerated, but the committed copy of the manifest was not refreshed",
    "generator_sha256": old["generator_sha256"],
    "options.aerodyn_overrides.UA_Mod": old["options"]["aerodyn_overrides"]["UA_Mod"],
    "generated.flex/AeroDyn15.dat": old["generated"]["flex/AeroDyn15.dat"],
    "generated.rigid/AeroDyn15.dat": old["generated"]["rigid/AeroDyn15.dat"],
}
out["reference_decks_note_2026-12-27"] = (
    "This manifest describes the output of tools/l5_twoway_openfast_deck.py. The decks of the closing-table reference "
    "(style 0R: $SCRATCH/l5_twoway/t92/runs/*, copies of t44/ref_dt*) share AeroDyn15.dat (sha256 0a4aeb81...), BeamDyn.dat "
    "and ElastoDyn.dat with it and differ in run.fst (DT of the ladder rung; OutFmt ES14.6E3 instead of ES10.3E2) and in "
    "IEA-15-240-RWT_BeamDyn_blade.dat (the SONATA style-0R blade). Record: logs/l5_twoway/t138/RESULT.md section 2.")
TRACKED.write_text(json.dumps(out, indent=1, sort_keys=True))
print("corrected:", sorted(".".join(p) for p in diff))
