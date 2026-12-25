"""Why the rehearsal's node gate stops: run 11790528's solid nodes (vtu points - U) against the stored N20_S20 shell nodes of T125 (corrected mesher) and of T125's control (pre-fix mesher)."""
import sys
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
R = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(R / "tools"), str(R)]
import l5tw_t5f_core as F5
run = Path(sys.argv[1])
one = F5.snapshot_mean_fields(run, [60.0])["X"]; X = F5.snapshot_mean_fields(run, F5.snapshot_times(60.0, 2.0))["X"]
print("NODE run X, one snapshot against the four-snapshot mean: max", np.abs(one - X).max(), "dtype", X.dtype)
for tag in ("fields", "control/fields"):
    g = np.load(R / f"logs/l5_twoway/t125/{tag}/geo_N20_S20_base.npz")
    c = g["conn"]; skin = np.unique(c[~g["is_web"]]); skin = skin[skin >= 0]
    d, j = cKDTree(X).query(g["X"][skin]); far = d > 1e-5
    z = g["X"][skin] @ g["span"]
    print("NODE", tag, "skin nodes", len(skin), "max", d.max(), "over 1e-5 m:", int(far.sum()), "median", np.median(d), "span range of the far ones", (z[far].min(), z[far].max()) if far.any() else None, "one to one", len(np.unique(j)) == len(j))
