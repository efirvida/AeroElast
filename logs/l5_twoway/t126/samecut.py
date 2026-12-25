import sys, json, numpy as np
R="/scratch/leahk/eduardo.donestevez/fem-shell"; sys.path[:0]=[R+"/tools",R]
import l5tw_t123 as T
d=json.load(open(sys.argv[1]))
for w,p in d["b"]["participants"].items():
    n=p["mesh"]; g=np.load(f"{R}/logs/l5_twoway/t125/fields/geo_{n}_base.npz"); U=np.load(f"{R}/logs/l5_twoway/t125/fields/u6_{n}_base_L0_Keff.npz")["u6"][:,:3]
    fb=[f["strip"] for f in p["fallback"]]; skin=g["conn"][~g["is_web"]]
    e=[abs(T.cut_read(T.cut_operator(g["X"],skin,g["span"],s["centre_m"]),U)-s["flat_cut_deg"]) for s in p["strips"] if s["k"] not in fb]
    dc=[s["d_centre_m"] for s in p["strips"] if s["k"] not in fb]
    print("SAMECUT",w,n,"max |participant - T123 cut_operator at the participant's own height| over",len(e),"strips:",f"{max(e):.2e} deg; centre offset min {min(dc):.6f} max {max(dc):.6f} m")
from aeroelast.solvers.bem.section_contour import flat_cut_rotation_operator as F
g=np.load(f"{R}/logs/l5_twoway/t125/fields/geo_N20_S20_base.npz"); skin=g["conn"][~g["is_web"]]
for k in (0,1):
    c=d["b"]["participants"]["cut_n20"]["strips"][k]["centre_m"]; o=F(g["X"],skin,g["span"],c); q=T.cut_operator(g["X"],skin,g["span"],c)
    print("STRIP",k,"N20 centre",repr(c),"min skin span",repr((g["X"]@g["span"])[np.unique(skin[skin>=0])].min()),"nodes",len(o[0]),"cut elements",len(q["el"])//2,"cut wall length m",round(q["perimeter"],6),"max |gain| 1/m",f"{np.abs(o[1]).max():.3e}")
