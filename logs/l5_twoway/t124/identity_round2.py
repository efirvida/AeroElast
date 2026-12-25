"""Rebuild N20_S20, N30_S30 (scratch cache) and element size 0.25 (shared cache) with the final source and compare every array and laminate with the first measurement of T124."""
import json, os, sys, time
import numpy as np
sys.path[:0] = [".", "tools"]
import l5tw_t124 as T
import tests.support.v2_blade as V
W = os.environ["SCRATCH"] + "/tmp/t124"
for name, kw, old in (("es025", {}, f"{W}/cache/v2blade-01ca085b1763d61cf2f8cea1.npz"), ("N20_S20", {"chord_divisions": 20.0, "span_aspect": 1.0}, f"{T.OUT}/fields/raw_N20_S20_after.npz"), ("N30_S30", {"chord_divisions": 30.0, "span_aspect": 1.0}, f"{T.OUT}/fields/raw_N30_S30_after.npz")):
    t = time.time()
    os.environ.pop("V2_BLADE_CACHE_DIR", None)
    if name != "es025":
        os.environ["V2_BLADE_CACHE_DIR"] = f"{W}/cache"
    new = V.load_raw(0.25, **kw)
    ref = dict(np.load(old))
    arr = {k: bool(np.array_equal(ref[k], new[k], equal_nan=ref[k].dtype.kind == "f")) for k in ref if k not in ("key", "tables_json")}
    a, b = T.element_layups(ref), T.element_layups(new)
    out = {"mesh": name, "key": new["key"][:24], "file": str(V.cache_path(new["key"])), "elements": len(b), "elements_with_a_different_laminate": sum(x != y for x, y in zip(a, b, strict=True)), "tables_identical": bytes(ref["tables_json"]) == bytes(new["tables_json"]), "arrays_identical": all(arr.values()), "arrays": arr}
    p = f"{T.OUT}/fields/raw_{name}_before.npz"
    if os.path.exists(p):
        c = T.changed_elements(dict(np.load(p)), new)
        out |= {"changed_vs_prefix": c["n_changed"], "same_changed_set": c["ids"] == T.changed_elements(dict(np.load(p)), ref)["ids"]}
    print("RESULT", json.dumps(out), round(time.time() - t), "s", flush=True)
