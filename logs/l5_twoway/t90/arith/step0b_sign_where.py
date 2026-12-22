"""T90 step 0b: where are the skin elements whose normal tests 'toward the section centre' (860 of 33119 in step0)?  Reads the same cached raw arrays; no mesher."""
import glob, os, json
import numpy as np
p = glob.glob(os.environ["SCRATCH"] + "/tmp/v2_blade_cache/v2blade-6a32ea37*.npz")[0]
z = np.load(p, allow_pickle=True)
nodes, elements, surfaces, normals, offsets, params = (z[k] for k in ("nodes", "elements", "surfaces", "normals", "offsets", "params"))
skin = np.nonzero(surfaces == "skin")[0]
cen = np.array([nodes[e[e >= 0]].mean(0) for e in elements[skin]])
zb = np.round(nodes[:, 2] / 0.05).astype(int)
bins = np.unique(zb)
bz = np.array([nodes[zb == b, 2].mean() for b in bins])
bc = np.array([nodes[zb == b, :2].mean(0) for b in bins])
cx = np.interp(cen[:, 2], bz, bc[:, 0]); cy = np.interp(cen[:, 2], bz, bc[:, 1])
rad = np.stack([cen[:, 0] - cx, cen[:, 1] - cy], 1)  # from the section centre to the element
dot = np.einsum("ij,ij->i", normals[skin][:, :2], rad)
cos = dot / np.maximum(np.linalg.norm(rad, axis=1) * np.linalg.norm(normals[skin][:, :2], axis=1), 1e-12)
bad = dot < 0
eta = np.nanmean(params[skin][:, :, 0], axis=1)
q = np.nanmean(params[skin][:, :, 1], axis=1)
print("bad", int(bad.sum()), "of", len(skin))
print("bad eta quantiles", np.round(np.quantile(eta[bad], [0, .1, .5, .9, 1]), 3))
print("all eta quantiles ", np.round(np.quantile(eta, [0, .1, .5, .9, 1]), 3))
print("q (chart arc coordinate) of the bad ones: quantiles", np.round(np.quantile(q[bad], [0, .1, .5, .9, 1]), 3), " q of all", np.round(np.quantile(q, [0, .1, .5, .9, 1]), 3))
print("worst cosines of the bad ones", np.round(np.sort(cos[bad])[:5], 3), " median", round(float(np.median(cos[bad])), 3))
print("share of the bad ones with |cos| < 0.2 (normal nearly perpendicular to the centre direction, ill-conditioned test):", round(float((np.abs(cos[bad]) < 0.2).mean()), 3))
print("bad ones at eta > 0.95 or q within 0.03 of an end of the chart or |cos|<0.2:", int((bad & ((eta > 0.95) | (np.abs(cos) < 0.2))).sum()))
print("well-conditioned bad ones (|cos| >= 0.2, eta <= 0.95):", int((bad & (np.abs(cos) >= 0.2) & (eta <= 0.95)).sum()))
