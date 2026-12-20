import numpy as np
R="logs/l5_twoway/"
src={20:(R+"t33/structure_n20.npz",R+"t35/proxy_n20s.npz"),30:(R+"t33/structure_n30.npz",R+"t35/proxy_n30s.npz"),40:(R+"t35/structure_n40.npz",R+"t35/proxy_n40s.npz")}
for N,(sf,pf) in src.items():
    s=np.load(sf); X=np.load(pf)["X"]; sp=s["span_dir"]
    e=s["skin_edges"]; d=X[e[:,1]]-X[e[:,0]]; a=d@sp; c=np.linalg.norm(d-np.outer(a,sp),axis=1); L=np.linalg.norm(d,axis=1)
    z=X@sp; zm=0.5*(z[e[:,0]]+z[e[:,1]])
    print("N",N)
    for z0,z1 in [(88,93),(93,95),(95,97),(97,100),(100,105),(105,110),(110,115)]:
        m=(zm>=z0)&(zm<z1)
        cd=m&(c>2*np.abs(a))
        small=cd&(L<0.02)
        tiny=cd&(L<0.012)
        print(f"  z {z0}-{z1}: chord-like edges {cd.sum():6d}  <20 mm: {small.sum():5d} ({100*small.sum()/max(cd.sum(),1):.1f}%)  <12 mm: {tiny.sum():5d}  min {L[cd].min()*1e3:.1f} mm  p1 {np.percentile(L[cd],1)*1e3:.1f} mm")
    # AR proxy per node in TE-ish region: nodes within 95-97 window; incident edge max/min
    n=len(X); mx=np.zeros(n); mn=np.full(n,1e9)
    for col in (0,1):
        np.maximum.at(mx,e[:,col],L); np.minimum.at(mn,e[:,col],L)
    for z0,z1 in [(94,97),(97,100),(100,110)]:
        m=(z>=z0)&(z<z1); r=mx[m]/mn[m]
        print(f"  node edge-ratio z {z0}-{z1}: p50 {np.median(r):.2f} p95 {np.percentile(r,95):.2f} p99 {np.percentile(r,99):.2f} max {r.max():.2f}; n>5: {(r>5).sum()}  n>8: {(r>8).sum()}")
