import numpy as np, itertools, json
from scipy.optimize import brentq, least_squares
lam=np.array([1.525046730149584,1.4720945255204925,1.4012646798897175])
tip=np.array([1.3101654756566583,1.24446697004746,1.1891522634784792])
hc=np.array([0.13597280841181433,0.08905207461948869,0.06467710856346694])
hs=np.array([0.12521909384801858,0.09047577409801459,0.03373368348440798])
N=np.array([20,30,40.])
print("hc",hc,"hs",hs,"hs/hc",hs/hc)
print("refine factors vs N20: chord",hc[0]/hc,"span",hs[0]/hs)
print("steps %",100*(lam[1:]/lam[:-1]-1))
d=-np.diff(lam)
# Model 1: lam = L + a*hc^p fixed p
for p in (1,2):
  for name,h in (("chord",hc),("span",hs),("c/N",2.7/N)):
    x=h**p; sl=d/(-np.diff(x))
    print(f"p={p} single-dir {name}: slopes dlam/dh^p = {sl} ratio {sl[1]/sl[0]:.2f}")
# exact 3x3: lam = L + a hc^2 + b hs^2
for p in (1,2):
    M=np.c_[np.ones(3),hc**p,hs**p]; sol=np.linalg.solve(M,lam); print(f"joint p={p}: L={sol[0]:.4f} a={sol[1]:.3f} b={sol[2]:.3f}; cond {np.linalg.cond(M):.1f}")
# free exponent single direction exact 3 unknowns (L,a,p)
for name,h in (("chord",hc),("span",hs)):
    f=lambda p: (lam[0]-lam[1])*(h[1]**p-h[2]**p)-(lam[1]-lam[2])*(h[0]**p-h[1]**p)
    ps=np.linspace(-1,12,1300); fv=[f(p) for p in ps]
    roots=[ps[i] for i in range(len(ps)-1) if fv[i]*fv[i+1]<0]
    print(name,"exponent roots",roots)
    for r in roots:
        r=brentq(f,r-0.011,r+0.011); a=(lam[0]-lam[1])/(h[0]**r-h[1]**r); L=lam[0]-a*h[0]**r; print("   p",round(r,3),"a",round(a,3),"L",round(L,4))
# geometric-mean effective refinement s_eff and p fixed 2.1 ; two unknowns (L,C)
s=np.sqrt((hc[0]/hc)*(hs[0]/hs)); print("s_eff gm",s)
for p in (2.0,2.1):
    x=s**(-p); A=np.c_[np.ones(3),x]; sol,res,rk,sv=np.linalg.lstsq(A,lam,rcond=None); r=lam-A@sol
    print(f"gm s_eff p={p}: L={sol[0]:.4f} a={sol[1]:.4f} resid {r} (rel {r/lam*100})")
# uniform-N law fit (s=N/20) with p fixed
s=N/20
for p in (2.0,2.1):
    x=s**(-p); A=np.c_[np.ones(3),x]; sol=np.linalg.lstsq(A,lam,rcond=None)[0]; r=lam-A@sol
    print(f"N/20 p={p}: L={sol[0]:.4f} a={sol[1]:.4f} resid {r}")
# Richardson-like order on N alone
def order(v,ns):
    f=lambda p: (v[0]-v[1])/(v[1]-v[2])-((ns[0]**-p-ns[1]**-p)/(ns[1]**-p-ns[2]**-p))
    ps=np.linspace(-3,10,1301); fv=[f(p) for p in ps]; return [ps[i] for i in range(1200) if fv[i]*fv[i+1]<0]
print("order vs 1/N  (needs d1/d2>... ) roots",order(lam,N), "ratio d1/d2",d[0]/d[1])
# plate law
err={1:10.82,2:2.49,4:0.595,8:0.130}
print("plate-law implied L from lam/(1+e(s)) at s=1,2 (N20,N40 uniform): ", lam[0]/1.1082, lam[2]/1.0249, lam[1]/(1+0.0249*(2/1.5)**2.1/1) )
# tip skin same
for nm,v in (("tip_skin",tip),):
    print(nm,"steps",100*(v[1:]/v[:-1]-1), "d1/d2",(v[0]-v[1])/(v[1]-v[2]))
# other families steps
fam={"2nd tip 1.3471/1.2753/1.2159":[1.3471,1.2753,1.2159],"pair other 1.699/1.5913/1.5181":[1.699,1.5913,1.5181],"pair other2 1.7030/1.5947/1.5211":[1.703,1.5947,1.5211]}
for k,v in fam.items(): print(k,100*(np.array(v[1:])/np.array(v[:-1])-1))
# amplifier
amp=lambda l:1/(1-1/l)
print("amplifier",[amp(l) for l in lam],[amp(l) for l in tip])
# amplifier at web_end N30 
print(amp(1.2238),amp(1.0555))
