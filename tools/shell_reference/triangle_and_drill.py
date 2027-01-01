"""Independent MITC3+ (Lee, Lee & Bathe 2014) with the director at the node ('node': surface normal shared by the elements; 'facet': normal of each triangle), on the two curved
benchmarks; and the drilling term of Ko, Bathe & Zhang 2025 (Eq. 18) added to the independent MITC4, measured about the facet normal or about the normal at the node."""
import sys,os; sys.path[:0]=['.','docs/validation-report',os.environ['SCRATCH']+'/tmp/ssb']
import numpy as np, ind
from multiprocessing import Pool
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
k=ind.k; g=1/np.sqrt(3)
skew=lambda v: np.array([[0,v[2],-v[1]],[-v[2],0,v[0]],[v[1],-v[0],0]])
def shape(r,s):
    h=np.array([1-r-s,r,s]);b=27*r*s*(1-r-s);br=27*s*(1-2*r-s);bs=27*r*(1-r-2*s)
    f=np.append(h-b/3,b);fr=np.append(np.array([-1,1,0])-br/3,br);fs=np.append(np.array([-1,0,1])-bs/3,bs)
    return h,np.array([-1,1,0.]),np.array([-1,0,1.]),f,fr,fs
def ke3(X,V,h,E,nu):
    V4=V.mean(0);n=21;K=np.zeros((n,n)); VV=np.vstack([V,V4/np.linalg.norm(V4)])
    def cov(r,s,t):
        N,a,b,f,fr,fs=shape(r,s)
        gr=a@X+t*h/2*(a@V);gs=b@X+t*h/2*(b@V);gt=h/2*(N@V);Ur=np.zeros((3,n));Us=np.zeros((3,n));Ut=np.zeros((3,n))
        for i in range(3): Ur[:,6*i:6*i+3]=a[i]*np.eye(3);Us[:,6*i:6*i+3]=b[i]*np.eye(3)
        for i in range(4):
            S=h/2*skew(VV[i] if i<3 else V4);c=slice(6*i+3,6*i+6) if i<3 else slice(18,21)
            Ur[:,c]=t*fr[i]*S;Us[:,c]=t*fs[i]*S;Ut[:,c]=f[i]*S
        return gr,gs,gt,Ur,Us,Ut
    sh=lambda r,s,t:(lambda c:(.5*(c[0]@c[5]+c[2]@c[3]),.5*(c[1]@c[5]+c[2]@c[4])))(cov(r,s,t))
    C=np.zeros((5,5));C[:2,:2]=E/(1-nu**2)*np.array([[1,nu],[nu,1]]);G=E/2/(1+nu);C[2,2]=C[3,3]=C[4,4]=G;d=1e-4
    for t in (-g,g):
        A,B,Cc,D,Ee,F=[sh(r,s,t) for r,s in ((1/6,2/3),(2/3,1/6),(1/6,1/6),(1/3+d,1/3-2*d),(1/3-2*d,1/3+d),(1/3+d,1/3+d))]
        rc=2/3*(B[0]-.5*B[1])+1/3*(Cc[0]+Cc[1]);sc=2/3*(A[1]-.5*A[0])+1/3*(Cc[0]+Cc[1]);ch=(F[0]-D[0])-(F[1]-Ee[1])
        for r,s in ((1/6,1/6),(2/3,1/6),(1/6,2/3)):
            gr,gs,gt,Ur,Us,Ut=cov(r,s,t);J=np.array([gr,gs,gt]);dJ=np.linalg.det(J);inv=np.linalg.inv(J)
            e3=np.cross(gr,gs);e3/=np.linalg.norm(e3);e1=gr/np.linalg.norm(gr);L=inv.T@np.array([e1,np.cross(e3,e1),e3]).T
            e=np.zeros((3,3,n));e[0,0]=gr@Ur;e[1,1]=gs@Us;e[0,1]=e[1,0]=.5*(gr@Us+gs@Ur);e[0,2]=e[2,0]=rc+ch*(3*s-1)/3;e[1,2]=e[2,1]=sc+ch*(1-3*r)/3
            l=np.einsum('ia,jb,ijk->abk',L,L,e);Bm=np.array([l[0,0],l[1,1],2*l[0,1],2*l[0,2],2*l[1,2]]);K+=Bm.T@C@Bm*dJ/6
    for i in range(3): K[6*i+3:6*i+6,6*i+3:6*i+6]+=1e-6*E*h**3*np.outer(V[i],V[i])
    K[18:,18:]+=1e-6*E*h**3*np.outer(VV[3],VV[3])
    return K[:18,:18]-K[:18,18:]@np.linalg.solve(K[18:,18:],K[18:,:18])
def ke4d(X,V,N,h,E,nu,how):
    """bilinear MITC4 + Eq. 18: strains added inside the membrane row (cross terms kept), flat element with facet director V, nodal normals N"""
    K=ind.ke(X,V,h,E,nu,1e-6*E*h**3); C=E*h/(1-nu**2)*np.array([[1,nu,0],[nu,1,0],[0,0,(1-nu)/2]]); vd=V[0]
    edges=[(1,2,1,0),(2,3,0,1),(3,0,-1,0),(0,1,0,-1)]
    _,a0,b0=ind.dN(0,0);A0=np.linalg.norm(np.cross(a0@X,b0@X))
    for r in (-g,g):
        for s in (-g,g):
            _,a,b=ind.dN(r,s);gr=a@X;gs=b@X;J=np.linalg.norm(np.cross(gr,gs));e1=gr/np.linalg.norm(gr);e2=np.cross(vd,e1);e=np.zeros((3,24));m=np.zeros((3,24))
            for i in range(4):
                c=slice(6*i,6*i+3);m[0,c]=a[i]*gr;m[1,c]=b[i]*gs;m[2,c]=a[i]*gs+b[i]*gr
            hh=[(0,-s*(1+r)),(-r*(1+s),0),(0,-s*(1-r)),(-r*(1-s),0)]
            for (i,j,rm,sm),(hr,hs) in zip(edges,hh):
                xm=.125*(X[i]-X[j]);_,p,q=ind.dN(rm,sm);cr=xm@(-np.cross(p@X,vd));cs=xm@np.cross(q@X,vd)
                for nd,sg in ((i,-1),(j,1)):
                    w=vd if how=='facet' else (N[i]+N[j])/np.linalg.norm(N[i]+N[j]) if how=='edge' else N[nd];c=slice(6*nd+3,6*nd+6)
                    e[0,c]+=sg*hr*cr*w;e[1,c]-=sg*hs*cs*w;e[2,c]+=sg*(hs*cr-hr*cs)*w
            e*=A0/J;M=np.array([[gr@e1,gr@e2],[gs@e1,gs@e2]]);I=np.linalg.inv(M)
            T=np.array([[I[0,0]**2,I[0,1]**2,I[0,0]*I[0,1]],[I[1,0]**2,I[1,1]**2,I[1,0]*I[1,1]],[2*I[0,0]*I[1,0],2*I[0,1]*I[1,1],I[0,0]*I[1,1]+I[0,1]*I[1,0]]])
            e=T@e;m=T@m;K+=((m+e).T@C@(m+e)-m.T@C@m)*J
    return K
def flip(mesh):
    E=mesh.elements
    for a,b in zip(E[::2],E[1::2]):
        n00,n10,n11=a.nodes;n01=b.nodes[2];a.nodes[:]=[n00,n10,n01];b.nodes[:]=[n10,n11,n01]
def run(a):
    roof,n,el,how=a;radius,angle,t,mat,ref=(25.,40.,.25,k.MAT_SC,.3024) if roof else (300.,90.,3.,k.MAT_CYL,1.8248e-5)
    mesh=k._build_cylindrical_patch(radius=radius,length=radius,angle_deg=angle,nx=n,ny=n,triangular=el=='tri')
    if el=='tri' and not roof: flip(mesh)
    nd=sorted(mesh.nodes,key=lambda q:q.id);ix={q.id:i for i,q in enumerate(nd)};X=np.array([q.coords[:3] for q in nd],float);nor=np.c_[X[:,0]/radius,X[:,1]/radius,0*X[:,0]];size=6*len(nd);I=[];J=[];W=[]
    for e in mesh.elements:
        c=[ix[q.id] for q in e.nodes];P=X[c];f=np.cross(P[1]-P[0],P[2]-P[0]);f/=np.linalg.norm(f);sg=np.sign(nor[c[0]]@f);Nn=nor[c]*sg
        if el=='tri': Ke=ke3(P,Nn if how=='node' else np.tile(f,(3,1)),t,mat.E,mat.nu)
        else: Ke=ke4d(P,np.tile(f,(4,1)),Nn,t,mat.E,mat.nu,how)
        d=np.array([6*i+j for i in c for j in range(6)]);I.append(np.repeat(d,len(d)));J.append(np.tile(d,len(d)));W.append(Ke.ravel())
    K=coo_matrix((np.concatenate(W),(np.concatenate(I),np.concatenate(J))),shape=(size,size)).tocsr()
    if roof: F=k._gravity_load(mesh,ix,rho=360.0,g=1.0,thickness=t,dof=0);fx=k._scordelis_fixed(mesh,ix,length=radius);p=(radius*np.cos(np.radians(angle)),radius*np.sin(np.radians(angle)),0.)
    else: F=k._pinched_cylinder_load(mesh,ix,radius=radius);fx=k._pinched_cylinder_fixed(mesh,ix,length=radius);p=(radius,0.,0.)
    fr=np.setdiff1d(np.arange(size),fx);u=np.zeros(size);u[fr]=spsolve(K[fr][:,fr].tocsc(),F[fr]);return round(float(abs(u[ix[k._find_node_by_xyz(mesh,*p).id]*6])/ref),4)
if __name__=='__main__':
    jobs=[(rf,n,el,h) for el in ('quad+drill',) for rf in (True,False) for h in ('facet','node','edge') for n in (4,8,16)]
    with Pool(8) as P: R=P.map(run,jobs,chunksize=1)
    pub={('tri',True):'MITC3+ .6695 .8577 .9550; ours .6664 .8561 .9545',('tri',False):'MITC3+ .4074 .7681 .9308; ours .3795 .7418 .9241',('quad+drill',True):'ours .7724 .9077 .9701',('quad+drill',False):'ours .3314 .7143 .9182'}
    for i in range(0,len(jobs),3): print(jobs[i][2],'roof' if jobs[i][0] else 'cylinder',jobs[i][3],R[i:i+3],'|',pub[(jobs[i][2],jobs[i][0])])
