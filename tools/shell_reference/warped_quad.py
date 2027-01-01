"""Warped quadrilaterals, independent of the package: membrane 'bilinear' | '2017' (Eq. 27); directors 'own' (normal of each element at its node) | 'node' (surface normal);
drill 'none' | 'element' (Eq. 18 about the element normal) | 'node' (about the surface normal at the node). Hemisphere with cut-out and hyperbolic paraboloid, distorted meshes as drawn."""
import sys,os; sys.path[:0]=['.']
import numpy as np
from multiprocessing import Pool
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
import tests.validation.benchmarks.test_ko2017_performance as k
XI=np.array([-1,1,1,-1.]);ET=np.array([-1,-1,1,1.]);g=1/np.sqrt(3);I3=np.eye(3)
def dN(r,s): return .25*(1+r*XI)*(1+s*ET),.25*XI*(1+s*ET),.25*ET*(1+r*XI)
skew=lambda v: np.array([[0,v[2],-v[1]],[-v[2],0,v[0]],[v[1],-v[0],0]])
def ke(X,V,Nn,h,E,nu,mem,drill):
    def cov(r,s,t):
        N,a,b=dN(r,s);gr=a@X+t*h/2*(a@V);gs=b@X+t*h/2*(b@V);gt=h/2*(N@V);U=np.zeros((3,3,24))
        for i in range(4):
            S=h/2*skew(V[i]);U[0][:,6*i:6*i+3]=a[i]*I3;U[1][:,6*i:6*i+3]=b[i]*I3;U[0][:,6*i+3:6*i+6]=t*a[i]*S;U[1][:,6*i+3:6*i+6]=t*b[i]*S;U[2][:,6*i+3:6*i+6]=N[i]*S
        return gr,gs,gt,U
    sh=lambda r,s,t:(lambda c:(.5*(c[0]@c[3][2]+c[2]@c[3][0]),.5*(c[1]@c[3][2]+c[2]@c[3][1])))(cov(r,s,t))
    def mid(r,s):
        gr,gs,_,U=cov(r,s,0);return np.array([gr@U[0],gs@U[1],.5*(gr@U[1]+gs@U[0])])
    xr,xs,xd=.25*XI@X,.25*ET@X,.25*(XI*ET)@X;n=np.cross(xr,xs);A0=np.linalg.norm(n);n=n/A0;mr=np.cross(xs,n)/(xr@np.cross(xs,n));ms=np.cross(xr,n)/(xs@np.cross(xr,n))
    cr,cs=xd@mr,xd@ms;d=cr*cr+cs*cs-1;aA,aB,aC,aD,aE=cr*(cr-1)/2/d,cr*(cr+1)/2/d,cs*(cs-1)/2/d,cs*(cs+1)/2/d,2*cr*cs/d
    TA,TB,TC,TD,TE=mid(0,1)[0],mid(0,-1)[0],mid(1,0)[1],mid(-1,0)[1],mid(0,0)[2]
    def new(r,s): return np.array([.5*(1-2*aA+s+2*aA*s*s)*TA+.5*(1-2*aB-s+2*aB*s*s)*TB+(s*s-1)*(aC*TC+aD*TD+aE*TE),
        (r*r-1)*(aA*TA+aB*TB+aE*TE)+.5*(1-2*aC+r+2*aC*r*r)*TC+.5*(1-2*aD-r+2*aD*r*r)*TD,
        .25*(r+4*aA*r*s)*TA+.25*(-r+4*aB*r*s)*TB+.25*(s+4*aC*r*s)*TC+.25*(-s+4*aD*r*s)*TD+(1+aE*r*s)*TE])
    OM=np.zeros((3,24))  # rotation vector of the element at its centre, from the displacements
    for i in range(4): OM[:,6*i:6*i+3]=.25*XI[i]*skew(mr).T+.25*ET[i]*skew(ms).T
    OM=OM-.5*np.outer(n,n@OM)
    edges=[(1,2,1,0),(2,3,0,1),(3,0,-1,0),(0,1,0,-1)]
    def dr(r,s):
        e=np.zeros((3,24))
        for (i,j,rm,sm),(hr,hs) in zip(edges,[(0,-s*(1+r)),(-r*(1+s),0),(0,-s*(1-r)),(-r*(1-s),0)]):
            xm=.125*(X[i]-X[j]);_,p,q=dN(rm,sm);c1=xm@(-np.cross(p@X,n));c2=xm@np.cross(q@X,n)
            ne=Nn[i]+Nn[j] if drill=='edge' else np.cross(.25*(XI*(1+sm*ET))@X,.25*(ET*(1+rm*XI))@X);ne=ne/np.linalg.norm(ne)
            for a,sg in ((i,-1),(j,1)):
                w=n if drill=='element' else ne if drill in ('edge','edgeown') else Nn[a];c=slice(6*a+3,6*a+6);e[0,c]+=sg*hr*c1*w;e[1,c]-=sg*hs*c2*w;e[2,c]+=.5*sg*(hs*c1-hr*c2)*w
                if drill=='corrected':  # minus the rigid rotation of the element seen along (normal at the node - element normal)
                    q=(n-Nn[a])@OM;e[0]+=sg*hr*c1*q;e[1]-=sg*hs*c2*q;e[2]+=.5*sg*(hs*c1-hr*c2)*q
        _,a,b=dN(r,s);return e*A0/abs(np.cross(a@X,b@X)@n)
    def loc(e,gr,gs,gt):
        L0=np.linalg.inv(np.array([gr,gs,gt])).T;e3=np.cross(gr,gs);e3/=np.linalg.norm(e3);e1=gr/np.linalg.norm(gr);L=L0@np.array([e1,np.cross(e3,e1),e3]).T
        l=np.einsum('ia,jb,ijk->abk',L,L,e);return np.array([l[0,0],l[1,1],2*l[0,1],2*l[0,2],2*l[1,2]])
    C=np.zeros((5,5));C[:2,:2]=E/(1-nu**2)*np.array([[1,nu],[nu,1]]);G=E/2/(1+nu);C[2,2]=C[3,3]=C[4,4]=G;K=np.zeros((24,24))
    for t in (-g,g):
        A,B,Cc,D=sh(0,1,t),sh(0,-1,t),sh(1,0,t),sh(-1,0,t)
        for r in (-g,g):
            for s in (-g,g):
                gr,gs,gt,U=cov(r,s,t);m=np.array([gr@U[0],gs@U[1],.5*(gr@U[1]+gs@U[0])])
                if mem=='2017': m=m-mid(r,s)+new(r,s)
                e=np.zeros((3,3,24));e[0,0],e[1,1]=m[0],m[1];e[0,1]=e[1,0]=m[2];e[0,2]=e[2,0]=.5*((1+s)*A[0]+(1-s)*B[0]);e[1,2]=e[2,1]=.5*((1+r)*Cc[1]+(1-r)*D[1]);Bm=loc(e,gr,gs,gt)
                if drill!='none':
                    q=dr(r,s);e=np.zeros((3,3,24));e[0,0],e[1,1]=q[0],q[1];e[0,1]=e[1,0]=q[2];Bm=Bm+loc(e,xr,xs,n*h/2)
                K+=Bm.T@C@Bm*abs(np.linalg.det(np.array([gr,gs,gt])))
    for i in range(4): K[6*i+3:6*i+6,6*i+3:6*i+6]+=1e-7*E*h**3*np.outer(Nn[i],Nn[i])
    return K
def run(a):
    prob,n,thin,dist,mem,dire,drill=a
    if prob=='hemisphere':
        R=10.;t=R*(4e-4 if thin else 4e-3);P=2e-3 if thin else 2.;mesh=k._build_sphere_patch(radius=R,theta_min_deg=18,theta_max_deg=90,phi_max_deg=90,n=n,triangular=False);mat=k.MAT_SPH
        if dist: k._distort_sphere_patch(mesh,radius=R,theta_min_deg=18,theta_max_deg=90,phi_max_deg=90,n=n)
    else:
        t=1e-4 if thin else 1e-3;mat=k.MAT_HP;mesh=k._build_structured_mesh_xy(x0=-.5,x1=.5,y0=0,y1=.5,nx=2*n,ny=n,triangular=False,surface_z=k._hp_surface)
        if dist:
            def st(q,u,v): q.coords[0],q.coords[1]=u-.5,.5*v;q.coords[2]=k._hp_surface(u-.5,.5*v)
            k._remap_nodes(mesh,k._oblique_grid(2*n,n,bottom=-1,top=1),lambda q:(q.coords[0]+.5,2*q.coords[1]),st)
    nd=sorted(mesh.nodes,key=lambda q:q.id);ix={q.id:i for i,q in enumerate(nd)};X=np.array([q.coords[:3] for q in nd],float);sz=6*len(nd);F=np.zeros(sz)
    if prob=='hemisphere':
        nor=X/R;fx=k._sphere_symmetry_fixed(mesh,ix,fix_z_at_radius=R);i0,i1=[ix[k._find_node_by_xyz(mesh,*p).id] for p in ((R,0,0),(0,R,0))];F[6*i0]=P/2;F[6*i1+1]=-P/2
    else:
        nor=np.c_[2*X[:,0],-2*X[:,1],np.ones(len(X))];nor/=np.linalg.norm(nor,axis=1)[:,None];F=k._gravity_load(mesh,ix,rho=3.6 if thin else 360.,g=1.,thickness=t)
        fx=[6*i+j for i in range(len(X)) if abs(X[i,0]+.5)<1e-9 for j in range(6)]+[6*i+j for i in range(len(X)) if abs(X[i,1])<1e-9 for j in (1,3,5)]
    I=[];J=[];W=[]
    for e in mesh.elements:
        c=[ix[q.id] for q in e.nodes];P4=X[c];N0=nor[c];f=np.cross(P4[2]-P4[0],P4[3]-P4[1]);N0=N0*np.sign(N0[0]@f)
        if dire=='own':
            V=[]
            for a_ in range(4):
                v=np.cross(P4[(a_+1)%4]-P4[a_],P4[(a_+3)%4]-P4[a_]);V.append(v/np.linalg.norm(v))
            V=np.array(V)
        else: V=N0
        Ke=ke(P4,V,N0,t,mat.E,mat.nu,mem,drill);d=np.array([6*i+j for i in c for j in range(6)]);I.append(np.repeat(d,24));J.append(np.tile(d,24));W.append(Ke.ravel())
    K=coo_matrix((np.concatenate(W),(np.concatenate(I),np.concatenate(J))),shape=(sz,sz)).tocsr();fr=np.setdiff1d(np.arange(sz),fx);u=np.zeros(sz);u[fr]=splu(K[fr][:,fr].tocsc()).solve(F[fr])
    if prob=='hemisphere': v=.5*(abs(u[6*i0])+abs(u[6*i1+1]))/9.3e-2
    else: v=abs(u[6*ix[k._find_node_by_xyz(mesh,.5,0.,k._hp_surface(.5,0.)).id]+2])/(2.3856e-4 if thin else 2.878e-4)
    return round(float(v),4)
if __name__=='__main__':
    # rigid rotation of one warped element: strain energy relative to a bending-size scale
    th=np.array([.3,-.5,.8]);P4=np.array([[0,0,0],[1,0,.1],[1.1,1,-.05],[0,.9,.1]]);NN=np.array([[.1,0,1],[-.1,.1,1],[0,.15,1],[.05,-.1,1.]]);NN/=np.linalg.norm(NN,axis=1)[:,None]
    u=np.concatenate([np.r_[np.cross(th,p),th] for p in P4])
    for dr in ('element','node','edge','edgeown'):
        K=ke(P4,NN,NN,.01,1e7,.3,'2017',dr);w=np.sort(np.linalg.eigvalsh(.5*(K+K.T)));print('rigid',dr,'energy/|K||u|2 %.1e'%(u@K@u/np.abs(K).max()/(u@u)),'zero modes (<1e-9 max)',int((w<1e-9*w[-1]).sum()),'largest small %.1e'%w[6])
    V=[('2017','node','edge'),('2017','own','edge'),('2017','own','edgeown')]
    jobs=[(p,n,th,True,*v) for p in ('hemisphere','paraboloid') for th in (True,False) for v in V for n in (4,8,16)]
    with Pool(12) as P: R=P.map(run,jobs,chunksize=1)
    for i in range(0,len(jobs),3): print(jobs[i][0],'thin' if jobs[i][2] else 'thick',jobs[i][4:],R[i:i+3],flush=True)
