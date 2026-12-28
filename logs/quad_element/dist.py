import re
from quadlib import *
src=open('logs/quad_element/folds.py').read(); i=src.index("VAR={"); ns=globals(); exec(src[i:src.index("print('1.")],ns); exec(src[src.index("def dcase"):src.index("for n,kw in [('plain")],ns)
def d2(n,mode):
    c=case('roof',n); X=c['X']; r=np.cumsum(np.arange(n+1))/(n*(n+1)/2); th=np.arctan2(X[:,1],X[:,0])/np.radians(40); s=X[:,2]/25; j=np.rint(s*n).astype(int); i=np.rint(th*n).astype(int); f=1-r[::-1]
    if mode=='axial mirrored': X[:,2]=25*(f[j]*(1-th)+r[j]*th)
    if mode in('both','both mirrored'):
        a,b=(r,f) if mode=='both' else (f,r); S,T=s,th    # lines: s from a (th=0) to b (th=1); th from a (s=0) to b (s=1); intersect
        for q in range(len(X)):
            A=np.array([[1,-(b[j[q]]-a[j[q]])],[-(b[i[q]]-a[i[q]]),1]]); v=np.linalg.solve(A,[a[j[q]],a[i[q]]]); X[q]=[25*np.cos(v[1]*np.radians(40)),25*np.sin(v[1]*np.radians(40)),25*v[0]]
    X[np.abs(X)<1e-12]=0; F=np.zeros(len(c['F']))
    for e in c['conn']:
        x=X[e]; F[6*e]-=90/4*(.5*np.linalg.norm(np.cross(x[1]-x[0],x[2]-x[0]))+.5*np.linalg.norm(np.cross(x[2]-x[0],x[3]-x[0])))
    c['F']=F; return c
for m in ('axial mirrored','both','both mirrored'):
    for n,kw in [('plain MITC4',dict(mem='bil',drill='off',vs='avg'))]+[(k_,VAR[k_]) for k_ in ('code','new membrane + V^D','new membrane + (b)','new membrane, off')]: print(m,'| %-22s'%n,*['%.4f'%solve(c,port_K(c,**kw)) for c in (d2(q,m) for q in (4,8,16))],flush=True)
