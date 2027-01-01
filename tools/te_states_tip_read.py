"""Print the straight-segment stiffness and the tip reads of tools/te_states_prism.py and te_states_tip.py (odd L55, L56)."""
import json,glob,numpy as np,sys
D={}
for f in glob.glob("logs/te_states/prism/*.json"):
    d=json.load(open(f)); D[d["z"],d["state"],d["chord_divisions"],d["chords"]]=d
T={float(k):v for k,v in json.load(open("logs/te_states/table.json")).items()}
for (z,s,n,L),d in sorted(D.items()):
    if L==8 and (z,s,n,16.0) in D:
        e=D[z,s,n,16.0]; g=8*d["chord"]/(e["end_rotation"]-d["end_rotation"]); r=T[z]["solid_"+{"base":"B","glue":"C"}[s]]; print(f"prism {z} {s} N{n:g} {g:.4e} vs solid {100*(g/r-1):+.1f} % vs SONATA {100*(g/T[z]['sonata_C']-1):+.1f} %")
import sys; sys.path[:0]=[".","tools"]
from l5tw_t133_split import BLADE_0R; from twist_p1 import parse_blade
_eta,_K,_=parse_blade(BLADE_0R.resolve()); e=_eta*117; gs=np.array([1/np.linalg.inv((k+k.T)/2)[5,5] for k in _K])
for n in (20,30):
    try: r=json.load(open(f"logs/te_states/shell/tip_n{n}.txt"))
    except FileNotFoundError: continue
    z=np.array(r["z"]); print("N",n,"box at",r["box_z"],"nodes",r["box_nodes"]); print("  z    "+" ".join(f"{k+'/'+q:>12s}" for k in("spread","rigid","webs") for q in("skin","webs")),"  ratio to SONATA")
    for z0 in (81.9,93.6,97,99,101,103,105.3,107,109):
        o=[]
        for k in("spread","rigid","webs"):
            for q in("skin","webs"):
                t=np.array([np.nan if x is None else x for x in r[k][q]]); m=(abs(z-z0)<=3)&np.isfinite(t); o.append(1/np.polyfit(z[m],t[m],1)[0]/np.exp(np.interp(z0,e,np.log(gs))))
        print(f"{z0:6.1f} "+" ".join(f"{x:12.3f}" for x in o))
