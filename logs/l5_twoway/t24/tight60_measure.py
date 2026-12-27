"""L5 T24 L80: the 1e-6 / 60 s key pair, read only (health, iterations, K_G rebuilds, post-rebuild growth proxy, key-true-minus-key-false time history).
usage: scripts/aeroenv.sh python -I logs/l5_twoway/t24/tight60_measure.py <run key true> <run key false>
Config (limit, max-iterations, key) is read from case/precice-config.xml and case/solid.yaml of each run and asserted."""
import csv, re, sys, os
import numpy as np
RT, RF = sys.argv[1], sys.argv[2]
REV = 794   # last whole revolution = 794 windows (T23)

def cfg(p):
    x = open(os.path.join(p, "case/precice-config.xml")).read()
    lim = re.findall(r'<relative-convergence-measure limit="([^"]+)" data="(\w+)"', x)
    mx = re.findall(r'<max-iterations value="(\d+)"', x)
    key = re.findall(r"kg_use_deformed_coords:\s*(\w+)", open(os.path.join(p, "case/solid.yaml")).read())
    return lim, mx, key

def bem(p):
    with open(os.path.join(p, "bem_fsi_results", "bem_report.csv")) as f:
        r = csv.reader(f); h = next(r); a = np.array([[float(x) for x in q] for q in r])
    return {c: a[:, i] for i, c in enumerate(h)}, a

def its(p):
    rows = []
    with open(os.path.join(p, "precice-Solid-iterations.log")) as f:
        next(f)
        for ln in f:
            q = ln.split()
            if len(q) >= 4: rows.append((int(q[0]), int(q[2]), int(q[3])))
    return np.array(rows)

def solidlog(p):
    reb, nan, lines = [], 0, []
    for ln in open(os.path.join(p, "solid.log"), errors="replace"):
        if "K_G rebuilt at step" in ln:
            reb.append(int(re.search(r"step (\d+)", ln).group(1))); lines.append(ln.strip())
        if re.search(r"\bnan\b|\binf\b", ln, re.I): nan += 1
    return reb, nan, lines

def fluidnan(p):
    return sum(1 for ln in open(os.path.join(p, "fluid.log"), errors="replace") if re.search(r"\bnan\b|\binf\b", ln, re.I))

R = {"true": RT, "false": RF}
D, I = {}, {}
for k, p in R.items():
    lim, mx, key = cfg(p)
    assert key == [k] and mx == ["30"] and sorted(lim) == [("1e-6", "Displacement"), ("1e-6", "Force")], (k, lim, mx, key)
    print(f"[{k}] config: relative-convergence-measure {lim}, max-iterations {mx}, kg_use_deformed_coords {key}")
    D[k], a = bem(p); I[k] = its(p)
    fin = int((~np.isfinite(a)).sum()); rb, ns, ln = solidlog(p)
    print(f"[{k}] bem_report rows {len(a)}, last t {D[k]['Time [s]'][-1]:.2f} s, non-finite cells {fin}; solid.log nan/inf lines {ns}; fluid.log nan/inf lines {fluidnan(p)}")
    it = I[k]; n = it[:, 1]; conv = it[:, 2]
    print(f"[{k}] iterations: windows {len(it)}, mean {n.mean():.3f}, max {n.max()} at window {int(it[n.argmax(), 0])}, min {n.min()}, total {n.sum()}; "
          f"mean first 10 s {n[:1000].mean():.3f}, mean last rev {n[-REV:].mean():.3f}, max last rev {n[-REV:].max()}, windows after 10 s max {n[1000:].max()}")
    nc = [int(w) for w, i, c in it if c != 1]; m30 = [int(w) for w, i, c in it if i >= 30]
    print(f"[{k}] windows with Convergence flag != 1: {len(nc)} {nc[:20]}; windows at max-iterations (30): {len(m30)} {m30[:20]}")
    print(f"[{k}] windows with >= 9 iterations: {int((n >= 9).sum())}; after window 100: {int((n[100:] >= 9).sum())}; histogram {np.bincount(n).tolist()}")
    print(f"[{k}] K_G rebuild lines ({len(rb)}):"); [print("    " + l[:230]) for l in ln]
    if len(rb) > 1:
        s = rb[1]; print(f"[{k}] iterations around rebuild step {s} (windows {s-4}..{s+6}): {n[s-5:s+6].tolist()}")

def seg(k, a, b):  # windows a..b inclusive (1-based)
    return slice(a - 1, b)

print("\n== growth / blow-up proxy (L56: Max Disp / Tip Disp Mag; Max Disp and tip Y envelope around the rebuild) ==")
for k in R:
    d = D[k]; t = d["Time [s]"]; md = d["Max Disp [m]"]; tm = d["Tip Disp Mag [m]"]; ty = d["Tip Disp Y [m]"]
    ratio = md / tm; late = t > 1.0
    print(f"[{k}] Max Disp / Tip Disp Mag after 1 s: max {ratio[late].max():.5f} (window {int(d['Step'][late][ratio[late].argmax()])}); whole run max Max Disp {md.max():.4f} m at {t[md.argmax()]:.2f} s; after 1 s max {md[late].max():.4f} m")
    for lab, a, b in (("w101-662 (before rebuild)", 101, 662), ("w663-1000 (after rebuild)", 663, 1000), ("w1001-2000", 1001, 2000), ("w5207-6000 (last rev)", 5207, 6000)):
        s = seg(k, a, b); print(f"    {lab}: Max Disp max {md[s].max():.4f}  ratio max {ratio[s].max():.5f}  tip Y min..max {ty[s].min():.4f}..{ty[s].max():.4f} (pk-pk {ty[s].max()-ty[s].min():.4f} m)")
    u5 = md[(t > t[-1] - 5)].max() / md[(t > t[-1] - 10) & (t <= t[-1] - 5)].max()
    print(f"    Max Disp growth last 5 s / previous 5 s: {u5:.5f}; tip Y pk-pk per 5 s block (windows of 500): " + " ".join(f"{(ty[i:i+500].max()-ty[i:i+500].min()):.3f}" for i in range(1000, 6000, 500)))

print("\n== key true minus key false, relative to key false, block means of the per-window series ==")
cols = ("Tip Disp Y [m]", "Tip Disp X [m]", "Thrust [N]", "Torque [N.m]", "Power [W]")
BL = [(1, 10), (11, 100), (101, 300), (301, 662), (663, 700), (701, 1000), (1001, 2000), (2001, 3000), (3001, 4000), (4001, 5000), (5001, 5206), (5207, 6000)]
print("block         " + " ".join(c.split(" [")[0].rjust(11) for c in cols))
for a, b in BL:
    s = seg("", a, b)
    print(f"w{a}-{b}".ljust(13) + " " + " ".join(f"{float(((D['true'][c][s]-D['false'][c][s])/np.abs(D['false'][c][s])).mean()):+11.3e}" for c in cols))
print("max |per-window relative diff| in windows 1-10 / 11-662 / 663-6000 (tip Y): " + " / ".join(f"{float(np.abs((D['true'][cols[0]][seg('',a,b)]-D['false'][cols[0]][seg('',a,b)])/D['false'][cols[0]][seg('',a,b)]).max()):.2e}" for a, b in ((1, 10), (11, 662), (663, 6000))))
print("\n== last whole revolution (794 windows) means, true / false / (true-false)/false ==")
for c in cols + ("Mb [N.m]",):
    x, y = D["true"][c][-REV:].mean(), D["false"][c][-REV:].mean()
    print(f"{c:16s} {x:.6e} {y:.6e} {100*(x-y)/abs(y):+.4f} %")
print("revolution drift last vs previous (true / false):")
for k in R:
    for c in ("Power [W]", "Thrust [N]", "Torque [N.m]"):
        m1, m0 = D[k][c][-REV:].mean(), D[k][c][-2*REV:-REV].mean(); print(f"  [{k}] {c}: {(m1-m0)/abs(m0):+.2e}")
