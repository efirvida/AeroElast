import numpy as np, yaml
from scipy.interpolate import PchipInterpolator
R="logs/l5_twoway/"
y=yaml.safe_load(open("tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"))
ch=y["components"]["blade"]["outer_shape"]["chord"]; cf=PchipInterpolator(ch["grid"],ch["values"])
A={a["name"]:a for a in y["components"]["blade"]["structure"]["anchors"]}
v=A["TE_reinforcement_SS"]["end_nd_arc"]; ndf=lambda e: float(np.interp(e,v["grid"],v["values"]))
v2=A["TE_reinforcement_PS"]["start_nd_arc"]; ndp=lambda e: 1-float(np.interp(e,v2["grid"],v2["values"]))
src={20:(R+"t33/structure_n20.npz",R+"t35/proxy_n20s.npz"),30:(R+"t33/structure_n30.npz",R+"t35/proxy_n30s.npz"),40:(R+"t35/structure_n40.npz",R+"t35/proxy_n40s.npz")}
s=np.load(src[40][0]); X=np.load(src[40][1])["X"]; sp=s["span_dir"]
ptr,idx=s["ring_ptr"],s["ring_idx"]
print("n strips",len(ptr)-1)
print("z  eta  c   P(ring)  c/P  ndSS  ndPS gSS_mm gPS_mm  5g  0.5c/N(20,30,40,50)   Ncrit=0.1c/g  tau*c/N(40)")
for k in range(len(ptr)-1):
    ids=idx[ptr[k]:ptr[k+1]]; z=(X[ids]@sp).mean()
    if z<90 or z>116: continue
    P_=X[ids]-np.outer(X[ids]@sp,sp); c0=P_.mean(0)
    # in-plane 2D basis
    u=np.linalg.svd(P_-c0,full_matrices=False)[2]; q=(P_-c0)@u[:2].T
    ang=np.arctan2(q[:,1],q[:,0]); o=np.argsort(ang); qq=q[o]
    per=np.linalg.norm(np.roll(qq,-1,0)-qq,axis=1).sum()
    eta=z/117.01; c=float(cf(eta)); g1=ndf(eta)*per*1e3; g2=ndp(eta)*per*1e3
    g=min(g1,g2)
    print(f"{z:6.2f} {eta:.3f} {c:.3f} {per:.3f} {c/per:.3f} {ndf(eta):.5f} {ndp(eta):.5f} {g1:5.2f} {g2:5.2f} {5*g/1e3:.4f}  "+" ".join(f"{0.5*c/N:.4f}" for N in (20,30,40,50))+f"  {0.1*c/(g/1e3):6.1f}  {0.25*c/40:.4f}")
