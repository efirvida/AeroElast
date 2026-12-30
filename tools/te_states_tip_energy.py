"""Print the torsional stiffness from the strain energy stored by tools/te_states_tip.py (odd L55, L56)."""
import json,numpy as np
s0=json.load(open("logs/sonata_style0/t2/products/sonata_style0_base_r1.json")); e=np.array(s0["eta"])*117; gs=np.array([1/np.linalg.inv((np.array(k)+np.array(k).T)/2)[5,5] for k in s0["K"]])
import os
for n in (20,30):
    p=f"logs/te_states/shell/tip_n{n}.txt"
    if not os.path.exists(p): continue
    r=json.load(open(p))
    if "energy" not in r["spread"]: continue
    print("N",n,"work/energy",[round(r[k]["work"]/r[k]["energy_total"],6) for k in("spread","rigid","webs")]); print("  z    energy GJ / SONATA: spread rigid | web share")
    for z0 in (75,81.9,85,90,93.6,97,99,101,103,105.3,107,109,111):
        o=[]
        for k in("spread","rigid"):
            z=np.array(r[k]["energy_z"]); E=np.array(r[k]["energy"]); m=abs(z-z0)<=2; o.append(1/(2*E[m].mean())/np.exp(np.interp(z0,e,np.log(gs))))
        w=np.array(r["spread"]["energy_webs"])[m].sum()/np.array(r["spread"]["energy"])[m].sum()
        print(f"{z0:6.1f} "+" ".join(f"{x:8.3f}" for x in o)+f"   {w:.3f}")
