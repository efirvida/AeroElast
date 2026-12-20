import numpy as np
R="logs/l5_twoway/"
s=np.load(R+"t35/structure_n40.npz"); X=np.load(R+"t35/proxy_n40s.npz")["X"]; sp=s["span_dir"]
e=s["skin_edges"]; d=X[e[:,1]]-X[e[:,0]]; a=d@sp; c=np.linalg.norm(d-np.outer(a,sp),axis=1); L=np.linalg.norm(d,axis=1)
z=X@sp; zm=0.5*(z[e[:,0]]+z[e[:,1]])
tiny=(c>2*np.abs(a))&(L<0.012)
zt=zm[tiny]; print("tiny edges: count",tiny.sum(),"z min",zt.min(),"z max",zt.max(), "first 5 z",np.sort(zt)[:5])
for lo in np.arange(93.5,98,0.5):
    m=(zm>=lo)&(zm<lo+0.5)
    sd=(np.abs(a)>2*c)&m
    print(f"z {lo:.1f}-{lo+0.5:.1f}: tiny {int((tiny&m).sum()):4d}  span-edge median {np.median(np.abs(a[sd]))*1e3:.1f} mm  n {sd.sum()}")
# widths of tiny
print("tiny length stats mm", np.percentile(L[tiny]*1e3,[0,25,50,75,100]))
# where are tiny edges in chord? (distance of mid from TE?) report nd side by position relative to section centroid: skip
# per-section: tiny edges per distinct row at z=100-101
m=tiny&(zm>=100)&(zm<101); print("tiny edges in z 100-101:",m.sum(), " rows there ~", (np.abs(a)>2*c)[(zm>=100)&(zm<101)].sum()/ (1 if True else 1))
print("---- fine")
m=tiny&(zm>90)&(zm<100); zz=np.sort(zm[m]); print("first tiny edges z>90:",np.round(zz[:6],3))
sd=(np.abs(a)>2*c)&(zm>94.5)&(zm<96.2)
# row z values: use span edges mid z sorted spacing
zs=np.sort(np.unique(np.round(zm[sd],3))); 
import collections
print("span-edge lengths vs z (bins 0.1 m) around onset:")
for lo in np.arange(94.9,96.0,0.1):
    mm=sd&(zm>=lo)&(zm<lo+0.1)
    if mm.sum(): print(f"  {lo:.1f}: median {np.median(np.abs(a[mm]))*1e3:.1f} mm n={mm.sum()}")
