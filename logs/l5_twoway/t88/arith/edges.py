import numpy as np, yaml
from scipy.interpolate import PchipInterpolator
R="logs/l5_twoway/"
y=yaml.safe_load(open("tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"))
ch=y["components"]["blade"]["outer_shape"]["chord"]; cf=PchipInterpolator(ch["grid"],ch["values"])
src={20:(R+"t33/structure_n20.npz",R+"t35/proxy_n20s.npz"),30:(R+"t33/structure_n30.npz",R+"t35/proxy_n30s.npz"),40:(R+"t35/structure_n40.npz",R+"t35/proxy_n40s.npz")}
out={}
for N,(sf,pf) in src.items():
    s=np.load(sf); X=np.load(pf)["X"]; sp=s["span_dir"]
    e=s["skin_edges"]; d=X[e[:,1]]-X[e[:,0]]; a=d@sp; c=np.linalg.norm(d-np.outer(a,sp),axis=1)
    z=X@sp; zm=0.5*(z[e[:,0]]+z[e[:,1]])
    # chord frame per node: slab-wise TE = farthest point along section principal axis ... use simple: section-plane coordinates
    P=X-np.outer(z,sp)
    print("N",N,"edges",len(e))
    for z0,z1 in [(90,93),(93,94),(94,95),(95,96),(96,97),(97,100),(100,105),(105,110),(110,112),(112,115)]:
        m=(zm>=z0)&(zm<z1)
        sd=np.abs(a[m])>2*c[m]   # span-like edges
        cd=c[m]>2*np.abs(a[m])  # chord-like
        zc=0.5*(z0+z1); cc=float(cf(zc/117.01))/N
        print(f"  z {z0}-{z1} c/N {cc:.4f}  span-edge med {np.median(np.abs(a[m][sd])):.4f} ({np.median(np.abs(a[m][sd]))/cc:.2f}) n={sd.sum()}  chord-edge med {np.median(c[m][cd]):.4f} ({np.median(c[m][cd])/cc:.2f}) p10 {np.percentile(c[m][cd],10):.4f} p90 {np.percentile(c[m][cd],90):.4f} n={cd.sum()}  span p10 {np.percentile(np.abs(a[m][sd]),10):.4f} p90 {np.percentile(np.abs(a[m][sd]),90):.4f}")
