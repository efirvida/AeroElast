"""T24 L82 kgdiag step 3 follow-up: strip-wise BEM channels of the two tight60 runs (last-revolution means in tight60_{true,false}_means.npz, bem_sectional.csv columns).

Is the load difference F_true - F_false (the carrier of the static delta, kgdiag.md) the BEM response to the twist the structure feeds it?  Prints per r/R: d twist (BEM twist
column, true - false), d alpha, d W, d cl/cl, d Np/Np.  numpy only.
"""
import sys
import numpy as np

mt, mf = sys.argv[1], sys.argv[2]
with np.load(mt) as z:
    cols = [str(c) for c in z["strip_cols"]]
    St = np.asarray(z["strips"], float)
    Ft = np.asarray(z["F"], float)
with np.load(mf) as z:
    Sf = np.asarray(z["strips"], float)
    Ff = np.asarray(z["F"], float)
c = {k: i for i, k in enumerate(cols)}
r = St[:, c["r[m]"]]
dr = St[:, c["dr[m]"]]
print("sum Np*dr true/false [N]", float((St[:, c["Np[N/m]"]] * dr).sum()), float((Sf[:, c["Np[N/m]"]] * dr).sum()), "->", 100 * ((St[:, c["Np[N/m]"]] * dr).sum() / (Sf[:, c["Np[N/m]"]] * dr).sum() - 1), "%")
print("  r/R   dtwist[deg]  dalpha[deg]  dW/W[%]   dcl/cl[%]   dNp/Np[%]   alpha_false  Np_false[N/m]  dNp*dr share of total dNp")
tot = float(((St[:, c["Np[N/m]"]] - Sf[:, c["Np[N/m]"]]) * dr).sum())
for i in range(0, len(r), 3):
    print(f"{r[i]/120.97:6.3f} {St[i, c['twist[deg]']] - Sf[i, c['twist[deg]']]:+11.5f} {St[i, c['alpha[deg]']] - Sf[i, c['alpha[deg]']]:+11.5f} "
          f"{100*(St[i, c['W[m/s]']]/Sf[i, c['W[m/s]']]-1):+9.4f} {100*(St[i, c['cl']]/Sf[i, c['cl']]-1):+9.4f} {100*(St[i, c['Np[N/m]']]/Sf[i, c['Np[N/m]']]-1):+9.4f} "
          f"{Sf[i, c['alpha[deg]']]:10.3f} {Sf[i, c['Np[N/m]']]:12.1f} {((St[i, c['Np[N/m]']] - Sf[i, c['Np[N/m]']]) * dr[i]) / tot:8.4f}")
# integrated: share of the thrust change from the dalpha channel vs the W channel (first order, cl slope from the strips of the false run)
dalpha = St[:, c["alpha[deg]"]] - Sf[:, c["alpha[deg]"]]
dtw = St[:, c["twist[deg]"]] - Sf[:, c["twist[deg]"]]
print("corr(dtwist, dalpha) =", float(np.corrcoef(dtw, dalpha)[0, 1]), "; RMS dtwist", float(np.sqrt((dtw**2).mean())), "deg; RMS dalpha", float(np.sqrt((dalpha**2).mean())), "deg")
print("thrust-like integral of Np: d = ", tot, "N (", 100 * tot / float((Sf[:, c['Np[N/m]']] * dr).sum()), "% of the false run)")
# shares of the integrated load change (thrust-like) and of its root bending moment (flap-like) by r/R band
Np_t, Np_f = St[:, c["Np[N/m]"]], Sf[:, c["Np[N/m]"]]
d_ = (Np_t - Np_f) * dr
m_ = d_ * r
for lo, hi in ((0.0, 0.6), (0.6, 0.8), (0.8, 0.95), (0.8, 1.01), (0.95, 1.01)):
    s_ = (r / 120.97 >= lo) & (r / 120.97 < hi)
    print(f"r/R {lo:.2f}-{hi:.2f}: share of dNp*dr {d_[s_].sum() / d_.sum():+.3f}; share of root flap-moment change dNp*dr*r {m_[s_].sum() / m_.sum():+.3f}")
print(f"root flap moment sum Np dr r: true {float((Np_t * dr * r).sum()):.5e} false {float((Np_f * dr * r).sum()):.5e} -> {100 * ((Np_t * dr * r).sum() / (Np_f * dr * r).sum() - 1):+.3f} %")
