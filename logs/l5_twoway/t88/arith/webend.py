import numpy as np
R="logs/l5_twoway/"
src={20:(R+"t33/structure_n20.npz",R+"t35/proxy_n20s.npz"),30:(R+"t33/structure_n30.npz",R+"t35/proxy_n30s.npz"),40:(R+"t35/structure_n40.npz",R+"t35/proxy_n40s.npz")}
for N,(sf,pf) in src.items():
    s=np.load(sf); X=np.load(pf)["X"]; sp=s["span_dir"]
    for lab,key in (("all","all_edges"),("web","web_edges")):
        e=s[key]; d=X[e[:,1]]-X[e[:,0]]; L=np.linalg.norm(d,axis=1)
        z=X@sp
        n=len(X); mx=np.zeros(n); mn=np.full(n,1e9); np.maximum.at(mx,e[:,0],L); np.maximum.at(mx,e[:,1],L); np.minimum.at(mn,e[:,0],L); np.minimum.at(mn,e[:,1],L)
        has=mn<1e8
        for z0,z1 in ((111.0,112.0),(112.0,112.5),(112.5,113.5),(100,111)):
            m=has&(z>=z0)&(z<z1); r=mx[m]/mn[m]
            if not m.any(): continue
            print(f"N{N} {lab} z {z0}-{z1}: nodes {m.sum():5d} edge min {mn[m].min()*1e3:6.1f} mm  median len {np.median(L[(z[e[:,0]]>=z0)&(z[e[:,0]]<z1)])*1e3:6.1f} mm  ratio p50 {np.median(r):.2f} p99 {np.percentile(r,99):.2f} max {r.max():.2f}")
    # web last node z
    ew=s["web_edges"]; zw=np.unique(ew.ravel()); print(f"N{N} web nodes z max {z[zw].max():.3f}")
