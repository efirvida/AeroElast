"""Trailing panel of the outer blade (N20): width, laminate, compressive strain of the saved nonlinear state and the buckling load of a flat, simply supported orthotropic plate."""
import os,sys
os.environ.setdefault("V2_BLADE_MESHER","gmsh"); sys.path[:0]=[os.getcwd(),os.getcwd()+"/tools"]
import numpy as np
from te_states_shell import SIZING
from l7l_rings import mesh_rings, skin_wall_edges
from tests.support import v2_blade as V
mesh,props=V.build_v2_blade(0.25,skin_reference="mid",chord_divisions=20,**SIZING)
X=np.asarray(mesh.coords_array,float); ix=mesh.node_id_to_index
print("props",type(props), (list(props.items())[:1] if isinstance(props,dict) else [a for a in dir(props[0]) if not a.startswith('_')][:40]))
sk=set(np.unique(skin_wall_edges(mesh)).tolist()); web=set(ix[i] for i in mesh.get_node_set("allWebNods").node_ids)
z=lambda l: np.load(f"{os.environ['SCRATCH']}/shear_sign_shell/n20_{l}.npz")["x"]
S={l:z(l) for l in ("0.0250","0.0563")}
els=list(mesh.elements); els=list(mesh.elements_map.values()) if hasattr(mesh,"elements_map") else els
E4=np.array([[ix[q] for q in e.node_ids] for e in els if len(e.node_ids)==4])
c=X[E4].mean(1)

name={}
els4=[e for e in els if len(e.node_ids)==4]
allskin=np.array([all(int(i) in sk for i in q) for q in E4])
sets={k:set(v.node_ids if hasattr(v,'node_ids') else []) for k,v in mesh.node_sets.items()}
es={k:v for k,v in getattr(mesh,'element_sets',{}).items()}
sec={}
for k,v in es.items():
    if k in props:
        for e in (getattr(v,'element_ids',None) or [getattr(q,'id',q) for q in getattr(v,'elements',v)]): sec[e]=k
print("sections mapped",len(sec)); lam0=props[next(iter(props))]; print([a for a in dir(lam0) if not a.startswith('_')])
for z0 in (95,100,103,106,110,113):
    r=min((r for r in mesh_rings(mesh) if sum(int(i) in sk for i in r)>=8),key=lambda r:abs(X[r,2].mean()-z0)); zz=X[r,2].mean()
    s_=np.array([i for i in r if int(i) in sk]); w=np.array([i for i in s_ if int(i) in web]); xt=X[s_,0].min()
    xa=X[w,0].min() if len(w) else -0.35
    x3=S["0.0563"]
    m=np.flatnonzero((abs(c[:,2]-zz)<0.3)&allskin&(c[:,0]<xa-0.05)&(c[:,0]>xt+0.05))
    st=[]
    for k in m:
        q=E4[k]; v=[]
        for a in range(4):
            i,j=q[a],q[(a+1)%4]; d=X[j]-X[i]
            if abs(d[2])>0.9*np.linalg.norm(d): v.append(np.linalg.norm(x3[j]-x3[i])/np.linalg.norm(d)-1)
        st.append(np.mean(v) if v else 0)
    st=np.array(st); mid=np.median(X[s_,1]); lo=st<0
    k=m[np.argmin(st)]; L=props.get(sec.get(els4[k].id if hasattr(els4[k],'id') else None))
    print(f"z {zz:.1f} panel width {xa-xt:.2f} m; compressed-side strain at 0.0563: median {np.median(st[lo]):.2e} min {st.min():.2e}; section {sec.get(getattr(els4[k],'id',None))} {L}")
    if L is not None:
        M=np.asarray(L.d_matrix() if callable(L.d_matrix) else L.d_matrix); A=np.asarray(L.a_matrix() if callable(L.a_matrix) else L.a_matrix)
        if M is not None:
            h=L.thickness if hasattr(L,'thickness') else np.nan
            a11=1/np.linalg.inv(A)[0,0]; a22=1/np.linalg.inv(A)[1,1]; b=xa-xt
            N=2*np.pi**2/b**2*(np.sqrt(M[0,0]*M[1,1])+M[0,1]+2*M[2,2])
            print(f"    D11 {M[0,0]:.1f} D22 {M[1,1]:.1f} D12 {M[0,1]:.1f} D66 {M[2,2]:.1f}  N_cr(simply supported, flat) {N:.0f} N/m  strain {N/max(a11,a22):.2e}..{N/min(a11,a22):.2e}; load fraction at buckling {0.0563*N/max(a11,a22)/-np.median(st[lo]):.3f}..{0.0563*N/min(a11,a22)/-np.median(st[lo]):.3f}")
