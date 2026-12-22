"""T90 step 4: why is SONATA's blend thinner than the yaml's rthick?  Per master airfoil: number of points, LE index, and the index-pairing misalignment of neighbouring masters (what `normalize_points` + `interpolate_shapes` pair)."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import t90_common as C
blade = C.load_blade()
spec = blade.raw["components"]["blade"]["outer_shape"]["airfoils"]
names = [s["name"] for s in spec]; pos = [s["spanwise_position"] for s in spec]
rows = {}
for n in dict.fromkeys(names):
    xy = C._yaml_airfoil(blade, n)
    rows[n] = {"n": len(xy), "i_LE": int(np.argmin(xy[:, 0])), "t_c": C.thickness(xy), "x_of_tmax": None, "first_y_sign": float(np.sign(xy[: len(xy) // 2, 1].mean()))}
    k = int(np.argmin(xy[:, 0])); up, lo = xy[: k + 1][::-1], xy[k:]
    xs = np.linspace(0, 1, 4001); th = np.interp(xs, up[:, 0], up[:, 1]) - np.interp(xs, lo[:, 0], lo[:, 1])
    rows[n]["x_of_tmax"] = float(xs[np.argmax(np.abs(th))])
    print(n, rows[n])
print("pairs (the neighbouring masters SONATA blends between):")
for i in range(len(names) - 1):
    if names[i] == names[i + 1]:
        continue
    a, b = C._yaml_airfoil(blade, names[i]), C._yaml_airfoil(blade, names[i + 1])
    m = max(len(a), len(b))
    an, bn = C._normalize_points(a, m), C._normalize_points(b, m)
    dx = np.abs(an[:, 0] - bn[:, 0])
    # thickness of the 50 % blend by SONATA's rule vs the mean of the two thicknesses, and vs a blend paired by chordwise position
    bl = C.sonata_interpolate_shapes(a, b, 0.5)
    print(f"{names[i]:>16s} -> {names[i + 1]:<16s} LE index {rows[names[i]]['i_LE']} / {rows[names[i + 1]]['i_LE']}  max |dx| of paired points {dx.max():.4f}  t/c a {rows[names[i]]['t_c']:.4f} b {rows[names[i + 1]]['t_c']:.4f} mean {(rows[names[i]]['t_c'] + rows[names[i + 1]]['t_c']) / 2:.4f}  SONATA 50 % blend {C.thickness(bl):.4f}")
