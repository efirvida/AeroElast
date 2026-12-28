"""Does an enhanced (incompatible) membrane reproduce the published 1.048 / 1.005 / 0.9973? Drill off, exact directors."""
from quadlib import *
import quadlib as q
def eas_reduction(x,E,nu,h):
    """membrane EAS-4 / EAS-5-free condensation on a flat rectangle: returns K_reduction 24x24 (to be subtracted)."""
    xr,xs=XI@x/4,ET@x/4; a,b=np.linalg.norm(xr),np.linalg.norm(xs); e1,e2=xr/a,xs/b
    C=E*h/(1-nu**2)*np.array([[1,nu,0],[nu,1,0],[0,0,(1-nu)/2]]); H=np.zeros((4,4)); L=np.zeros((4,24))
    for r in (-G,G):
        for s in (-G,G):
            p,t=dN(r,s); B=np.zeros((3,24)); 
            for i in range(4): B[0,6*i:6*i+3]=p[i]/a*e1; B[1,6*i:6*i+3]=t[i]/b*e2; B[2,6*i:6*i+3]=t[i]/b*e1+p[i]/a*e2
            M=np.array([[r,0,0,0],[0,s,0,0],[0,0,r,s]]); w=a*b; H+=w*M.T@C@M; L+=w*M.T@C@B
    return L.T@np.linalg.solve(H,L)
for p in ('roof','cyl'):
    out=[]
    for n in (4,8,16):
        c=case(p,n); K=port_K(c,vb='exact',vs='exact',drill='off').tolil()
        for e in c['conn']:
            d=(6*e[:,None]+np.arange(6)).ravel(); K[np.ix_(d,d)]-=eas_reduction(c['X'][e],c['mat'].E,c['mat'].nu,c['t'])
        out.append(solve(c,K.tocsr()))
    print(p,'MITC4, drill off, EAS-4 membrane:',*['%.4f'%v for v in out])
