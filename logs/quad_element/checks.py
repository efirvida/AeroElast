from quadlib import *
D={'V^D, Eq. 6f (code)':'VD','a  th.n_i':'a','b  (th-W).n_i':'b','nonorth th.n_i/(n_i.V^D)':'nonorth','d  dth.n_edge':'edge'}
print('port of code still 0.7724:',round(solve(*(lambda c:(c,port_K(c)))(case('roof',4))),4))
print('\n1. improved membrane (2025 Eq. 24b), drill off, against published MITC4+ 1.048 1.005 0.9973 0.9958 / 0.3904 0.7548 0.9313 0.9878')
for p in ('roof','cyl'):
    print(p,*['%.4f'%solve(c,port_K(c,mem='plus25',drill='off',vs='avg')) for c in (case(p,n) for n in (4,8,16,32))])
print('\n2. roof and cylinder, N=4 8 16')
for mem in ('plus','plus25'):
    for n,d in D.items(): print(mem,'%-26s'%n,*[' '.join('%.4f'%solve(c,port_K(c,mem=mem,dmode=d)) for c in (case(p,m) for m in (4,8,16)))+'  |' for p in ('roof','cyl')],flush=True)
# free-body checks
def assemble_free(X,conn,mem,d,nu=.3,h=.02,**kw):
    c=dict(X=X,conn=np.array(conn),mat=type('M',(),dict(E=1.,nu=nu)),t=h); return port_K(c,mem=mem,dmode=d,**kw).toarray()
def rigid(X):
    R=np.zeros((6*len(X),6))
    for i,x in enumerate(X):
        for k_ in range(3): R[6*i+k_,k_]=1; w=np.eye(3)[k_]; R[6*i:6*i+3,3+k_]=np.cross(w,x); R[6*i+3+k_,3+k_]=1
    return R
flat=np.array([[0,0,0],[1,0,0],[1,1,0],[0,1,0.]]); dist=np.array([[0,0,0],[1.2,.1,0],[1,1.1,0],[-.1,.8,0.]]); warp=dist+np.array([[0,0,.1],[0,0,-.1],[0,0,.1],[0,0,-.1]])
def fold(th): t=np.radians(th); return np.array([[x,y,0] for y in (-1.,0) for x in (0,1,2.)]+[[x,np.cos(t),np.sin(t)] for x in (0,1,2.)]),[[0,1,4,3],[1,2,5,4],[3,4,7,6],[4,5,8,7]]
cy=case('roof',4); geo={'flat':(flat,[[0,1,2,3]]),'distorted':(dist,[[0,1,2,3]]),'warped':(warp,[[0,1,2,3]]),'fold 15':fold(15),'fold 90':fold(90),'cylinder 4x4':(cy['X']/25,cy['conn'])}
print('\n3. zero modes (eig < 1e-10 max) [and smallest nonzero/max]; rigid residual |K R|/|K|; asymmetry')
for mem in ('plus25',):
    for n,d in list(D.items())+[('drill x0.1','VD')]:
        o=[]
        for g,(X,cn) in geo.items():
            kw=dict(dscale=.1) if n=='drill x0.1' else {}
            K=assemble_free(X,cn,mem,d,**kw); w=np.abs(np.linalg.eigvalsh((K+K.T)/2)); w.sort(); z=(w<1e-10*w[-1]).sum(); R=rigid(X)
            o.append('%s %d[%.0e] rb %.0e'%(g,z,w[z]/w[-1],abs(K@R).max()/abs(K).max())); a=abs(K-K.T).max()/abs(K).max()
        print('%-26s'%n,'; '.join(o),'; asym %.0e'%a)
# patch tests on the 10x10 star patch
P=np.array([[0,0,0],[10,0,0],[10,10,0],[0,10,0],[2,2,0],[8,3,0],[8,7,0],[4,7,0.]]); C=[[0,1,5,4],[1,2,6,5],[2,3,7,6],[3,0,4,7],[4,5,6,7]]
def patch(mem,d,**kw):
    K=assemble_free(P,C,mem,d,h=.1,**kw); err=[]; x,y=P[:,0],P[:,1]
    for f in ('exx','eyy','exy','kxx','kyy','kxy'):
        U=np.zeros((8,6))
        if f=='exx': U[:,0]=x
        if f=='eyy': U[:,1]=y
        if f=='exy': U[:,0]=y/2; U[:,1]=x/2
        if f=='kxx': U[:,2]=x*x/2; U[:,4]=-x          # thx=w,y  thy=-w,x
        if f=='kyy': U[:,2]=y*y/2; U[:,3]=y
        if f=='kxy': U[:,2]=x*y; U[:,3]=x; U[:,4]=-y
        U=U.ravel(); fx=np.r_[0:24]; fr=np.r_[24:48]; u=np.linalg.solve(K[np.ix_(fr,fr)],-K[np.ix_(fr,fx)]@U[fx]); err.append(abs(u-U[fr]).max()/abs(U).max())
    return err
print('\n4. patch tests, max interior error: exx eyy exy kxx kyy kxy')
for mem in ('plus','plus25'):
    for n,d in D.items(): print(mem,'%-26s'%n,*['%.0e'%e for e in patch(mem,d)])
print('\n5. flat cantilever 10x1 in-plane tip shear / exact: rectangular, trapezoidal')
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): from membrane import beam
for mem in ('plus','plus25'):
    for n,d in D.items(): print(mem,'%-26s'%n,'%.4f %.4f'%(beam(10,1,0,mem=mem,dmode=d),beam(10,1,.5,mem=mem,dmode=d)))
    print(mem,'%-26s'%'drill off','%.4f %.4f'%(beam(10,1,0,mem=mem,drill='off'),beam(10,1,.5,mem=mem,drill='off')))
