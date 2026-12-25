"""Rev 1: is a large gain a small section or a grazing cut?  gain x contour length and contour length over the mean cut segment, every strip, at the participant's heights (check_t125_equality.json)."""
import json, sys
from pathlib import Path
import numpy as np
R = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(R / "tools"), str(R)]
import l5tw_t123 as T
from aeroelast.solvers.bem.section_contour import flat_cut_rotation_operator as F
for f in sys.argv[1:]:
    for w, p in json.loads(Path(f).read_text())["b"]["participants"].items():
        g = np.load(R / f"logs/l5_twoway/t125/fields/geo_{p['mesh']}_base.npz"); skin = g["conn"][~g["is_web"]]
        rows = []
        for s in p["strips"]:
            o = F(g["X"], skin, g["span"], s["centre_m"])
            if o is None: continue
            c = T.cut_operator(g["X"], skin, g["span"], s["centre_m"])
            rows.append((s["k"], s["centre_m"], float(np.abs(o[1]).max()), c["perimeter"], len(c["el"]) // 2, float(np.linalg.norm(o[1], axis=1).sum())))
        a = np.array(rows); q = a[:, 2] * a[:, 3]; l1 = a[:, 5] * a[:, 3]
        print("GAIN", w, f"gain x contour: median {np.median(q):.3f}, max {q.max():.3f} (strip {int(a[q.argmax(),0])}); sum|gain| x contour: median {np.median(l1):.2f}, max {l1.max():.2f} (strip {int(a[l1.argmax(),0])})")
        for k in (1, 26, 46, 47, 48, 49, 50, 51, 52):
            i = int(np.flatnonzero(a[:, 0] == k)[0]); print(f"GAIN   strip {k} centre {a[i,1]:.3f} m max gain {a[i,2]:.3e} contour {a[i,3]:.3f} m, {int(a[i,4])} elements, gain x contour {q[i]:.3f}, sum|gain| x contour {l1[i]:.2f}")
