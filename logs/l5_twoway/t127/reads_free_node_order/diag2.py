import numpy as np,os
from scipy.spatial import cKDTree
T=os.path.expandvars("$SCRATCH/tmp/l5_t127/")
L=lambda s,c: dict(np.load(f"{T}reads_{s}/{c}_n20.npz"))
nr,nc,orr,oc=L("new","ring"),L("new","cut"),L("old","ring"),L("old","cut")
def cmp(x,px,y,py):
    a,c=x[px+".ref_coords"],y[py+".ref_coords"]; d,i=cKDTree(a).query(c)
    ok=np.array_equal(a[i],c); g=0.; same=True; n=0
    for k in range(53):
        if f"{px}.nodes.{k}" in x:
            na,ga=x[f"{px}.nodes.{k}"],x[f"{px}.gains.{k}"]; m=i[y[f"{py}.nodes.{k}"]]; gc=y[f"{py}.gains.{k}"]; o=np.argsort(m); q=np.argsort(na)
            same&=np.array_equal(na[q],m[o]); g=max(g,np.abs(ga[q]-gc[o]).max()); n+=1
    r=max(np.nanmax(np.abs(x[f"{px}.read.{t}"]-y[f"{py}.read.{t}"])) for t in ("stored","unrotated"))
    print(px,py,"coords equal after permutation",ok,"identical order",np.array_equal(a,c),"| strips",n,"node sets",same,"max gain diff",g,"| max read diff rad",r)
cmp(nr,"absent",nc,"cut"); cmp(nc,"cut",oc,"cut"); cmp(nr,"ring",orr,"ring"); cmp(nr,"ring",orr,"absent")
