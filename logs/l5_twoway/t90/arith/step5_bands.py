"""T90 step 5: band means (arithmetic mean of the station ratios, T79 convention) over eta 0.25-0.65 of the stored style-0 / a and of the replicas (stations 0.25 ... 0.65 step 0.05)."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import t90_common as C
from t90_common import TB
S0 = TB.load(C.STYLE0)
E9 = [0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65]
R = {e: C.load_json(Path(__file__).resolve().parent / f"step1_{e:.2f}.json") for e in E9}
def stored(e, q):
    i = C.idx(S0, e); K = S0["K"][i]
    return K[4, 4] if q == "flap" else K[3, 3]
for q in ("flap", "edge"):
    s = np.array([stored(e, q) / R[e]["a"]["K"][q] for e in E9])
    d = np.array([R[e]["D"]["K"][q] / R[e]["a"]["K"][q] for e in E9])
    print(q, "band 0.25-0.65 mean: stored S0 / a", round(s.mean(), 4), " D / a", round(d.mean(), 4), " mean residual (S0/D - 1) %", round(100 * (s / d - 1).mean(), 2), " max |residual| %", round(100 * np.abs(s / d - 1).max(), 2))
