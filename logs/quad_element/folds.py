from quadlib import *
import tests.test_box_torsion_bending_benchmark as bx
VAR={'code':{},'old + (b)':dict(dmode='b'),'new membrane + V^D':dict(mem='plus25'),'new membrane + (a)':dict(mem='plus25',dmode='a'),'new membrane + (b)':dict(mem='plus25',dmode='b'),'new membrane + (d)':dict(mem='plus25',dmode='edge'),'new membrane, off':dict(mem='plus25',drill='off',vs='avg')}
print('1. distorted roof with the pattern of Fig. 17(b): axial ratios 1:2:..:N, opposite on crown and free edge. Published MITC4 0.9389 0.9607 0.9831, MITC4+ 1.040 0.9973 0.9942')
def dcase(n):
    c=case('roof',n); X=c['X']; r=np.cumsum(np.arange(n+1))/ (n*(n+1)/2); th=np.arctan2(X[:,1],X[:,0])/np.radians(40); j=np.rint((25-X[:,2])/25*n).astype(int)
    d=(1-r[::-1])[j]*(1-th)+r[j]*th; X[:,2]=25*(1-d); X[np.abs(X)<1e-12]=0
    m=type('N',(),{}); F=np.zeros(len(c['F']))
    for e in c['conn']:
        x=X[e]; A=.5*np.linalg.norm(np.cross(x[1]-x[0],x[2]-x[0]))+.5*np.linalg.norm(np.cross(x[2]-x[0],x[3]-x[0])); F[6*e]-=90*A/4
    c['F']=F; return c
for n,kw in [('plain MITC4',dict(mem='bil',drill='off',vs='avg'))]+list(VAR.items()): print('  %-24s'%n,*['%.4f'%solve(c,port_K(c,**kw)) for c in map(dcase,(4,8,16))],flush=True)
print('2. closed box of tests/test_box_torsion_bending_benchmark.py (nx 8, ny 80): GJ/exact, EI/exact, and K against the code')
mesh=bx._box_mesh(8,80); Kr,m=bx._assemble(mesh); nodes=sorted(mesh.nodes,key=lambda a:a.id); X=np.array([a.coords[:3] for a in nodes],float)
c=dict(X=X,conn=np.array([[m[a.id] for a in e.nodes] for e in mesh.elements]),mat=type('M',(),dict(E=bx.E,nu=bx.NU)),t=bx.T)
fix=np.array([6*i+d for i in np.nonzero(X[:,2]<1e-9)[0] for d in range(6)]); at=lambda x,y,z:int(np.argmin(np.linalg.norm(X-[x,y,z],axis=1))); zs=np.linspace(2,8,13)
def box(K):
    F=np.zeros(K.shape[0])
    for x,y in ((-.5,-.5),(.5,-.5),(.5,.5),(-.5,.5)): r=np.hypot(x,y); i=at(x,y,10); F[6*i]+=-y/r*1e6/4/r; F[6*i+1]+=x/r*1e6/4/r
    u=bx._solve(K,F,fix); th=[]
    for z in zs:
        z=X[np.argmin(abs(X[:,2]-z)),2]; s=np.nonzero(abs(X[:,2]-z)<1e-9)[0]; th.append((z,(X[s,0]*u[6*s+1]-X[s,1]*u[6*s]).sum()/(X[s,:2]**2).sum()))
    gj=1e6/np.polyfit(*zip(*th),1)[0]/bx.GJ_EXACT; F[:]=0
    for y in (-.5,.5):
        for x in np.linspace(-.5,.5,5): F[6*at(x,y,10)+1]+=1e5
    u=bx._solve(K,F,fix); q=[(X[np.argmin(abs(X[:,2]-z)),2]) for z in zs]; p=np.polyfit(q,[u[6*at(0,.5,z)+1] for z in q],3); zm=np.mean(q)
    return gj,1e6*(10-zm)/abs(np.polyval(np.polyder(p,2),zm))/(bx.E*bx.I_X_EXACT)
print('  rust',*['%.4f'%v for v in box(Kr)])
K0=port_K(c)
for n,kw in VAR.items(): K=port_K(c,**kw); print('  %-24s'%n,*['%.4f'%v for v in box(K)],'  |K-K_code|/|K| %.0e'%(abs(K-K0).max()/abs(K0).max()),flush=True)
print('3. folded plate cantilever (two 1 m wide strips, length 4, h 0.02, end moment about the span axis-normal of strip 1): tip rotation, coarse / fine')
def fc(th,n):   # bend strip 2 out of plane: edge moment along its free edge; read the rotation of strip 1 about its normal (drill) and the tip deflection
    t=np.radians(th); xs=np.linspace(0,4,4*n+1); P=[(-1+j/n,0) for j in range(n)]+[(j/n*np.cos(t),j/n*np.sin(t)) for j in range(n+1)]; w=len(P)
    X=np.array([[x,*p] for x in xs for p in P]); cn=[[i*w+j,(i+1)*w+j,(i+1)*w+j+1,i*w+j+1] for i in range(4*n) for j in range(w-1)]
    return dict(X=X,conn=np.array(cn),mat=type('M',(),dict(E=1.,nu=.3)),t=.02),w
for th in (15,45,90):
    ref=None
    for n in (12,2,4):
        c,w=fc(th,n); X=c['X']; F=np.zeros(6*len(X)); tip=np.arange(len(X)-w,len(X)); nn=np.array([0,-np.sin(np.radians(th)),np.cos(np.radians(th))]); e=len(X)-1; F[6*e:6*e+3]=nn; fr=np.arange(6*w,6*len(X))
        o=[]
        for nme,kw in ([('ref',dict(mem='plus25',drill='off',vs='avg'))] if n==12 else VAR.items()):
            K=port_K(c,**kw); u=np.zeros(len(F)); u[fr]=spsolve(K[fr][:,fr].tocsc(),F[fr]); o.append((nme,F@u))
        if n==12: ref=o[0][1]
        else: print('  fold %d deg, n=%d:'%(th,n),'; '.join('%s %.3f'%(a,b/ref) for a,b in o),flush=True)
