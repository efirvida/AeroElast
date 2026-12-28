"""What the drill strain buys on a flat membrane: cantilever 10x1 in-plane tip shear, 1 element deep; and rigid-body / zero modes of scaled drill."""
from quadlib import *
def beam(nx,ny,dist,**kw):
    L,H,E,nu,h=10.,1.,1.,0.,.1; xs=[(i*L/nx+(dist*L/nx*(.5-j/ny) if 0<i<nx else 0)*(-1)**i,j*H/ny,0.) for i in range(nx+1) for j in range(ny+1)]
    X=np.array(xs); nd=6*len(X); K=np.zeros((nd,nd)); g=lambda i,j:i*(ny+1)+j
    for i in range(nx):
        for j in range(ny):
            c=[g(i,j),g(i+1,j),g(i+1,j+1),g(i,j+1)]; v=local_directors(X[c]); d=(6*np.array(c)[:,None]+np.arange(6)).ravel(); K[np.ix_(d,d)]+=element(X[c],v,v,E,nu,h,**kw)
    F=np.zeros(nd); t=[g(nx,j) for j in range(ny+1)]
    for q in t: F[6*q+1]=1/len(t)
    fx=[6*g(0,j)+k_ for j in range(ny+1) for k_ in range(6)]+[6*i+k_ for i in range(len(X)) for k_ in (2,3,4)]; fr=np.setdiff1d(np.arange(nd),fx)
    u=np.zeros(nd); u[fr]=np.linalg.solve(K[np.ix_(fr,fr)],F[fr]); I=h*H**3/12; ref=L**3/3/E/I+1.2*L/(E/2*h*H); return u[[6*q+1 for q in t]].mean()/ref
for m in ((10,1,0),(10,1,.5),(20,2,0),(40,4,0)):
    print('flat cantilever',m,{n:'%.4f'%beam(*m,**kw) for n,kw in {'code':{},'x0.1':dict(dscale=.1),'x0.01':dict(dscale=.01),'off':dict(drill='off')}.items()})
for ds in (1,.1,.01):
    c=case('roof',4); x=c['X'][c['conn'][0]].copy(); x[2]+=[.3,.2,.4]; v=local_directors(x); K=element(x,v,v,c['mat'].E,0.,c['t'],dscale=ds); w=np.linalg.eigvalsh(K); print('warped single element, scale',ds,'eigs/max',['%.0e'%a for a in w[:10]/w[-1]])
