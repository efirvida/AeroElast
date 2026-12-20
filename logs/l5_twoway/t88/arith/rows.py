import numpy as np
R="logs/l5_twoway/"
src={20:(R+"t33/structure_n20.npz",R+"t35/proxy_n20s.npz",95.342,4.398),30:(R+"t33/structure_n30.npz",R+"t35/proxy_n30s.npz",95.343,4.192),40:(R+"t35/structure_n40.npz",R+"t35/proxy_n40s.npz",95.439,4.138)}
out={}
for N,(sf,pf,zp,ext) in src.items():
    s=np.load(sf); X=np.load(pf)["X"]; sp=s["span_dir"]
    e=s["skin_edges"]; d=X[e[:,1]]-X[e[:,0]]; a=d@sp; c=np.linalg.norm(d-np.outer(a,sp),axis=1)
    z=X@sp; zm=0.5*(z[e[:,0]]+z[e[:,1]])
    sd=np.abs(a)>2*c
    lo,hi=zp-ext/2,zp+ext/2
    edges=np.linspace(lo,hi,int(round((hi-lo)/0.4))+1); tot=0.0; first=0.0; second=0.0
    for b0,b1 in zip(edges[:-1],edges[1:]):
        m=sd&(zm>=b0)&(zm<b1)
        h=np.median(np.abs(a[m])) if m.sum()>=3 else np.nan
        tot+=(b1-b0)/h
        if b1<=zp: first+=(b1-b0)/h
        else: second+=(b1-b0)/h
    print(f"N{N}: lobe z [{lo:.2f},{hi:.2f}] rows across lobe (integral dz/h_span) {tot:.1f}; below peak {first:.1f}, above peak {second:.1f}; extent/median-edge convention {ext/{20:0.12522,30:0.090476,40:0.033734}[N]:.1f}")
