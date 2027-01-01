"""Independent MITC4 (Dvorkin & Bathe 1984): degenerated shell, 5 dofs per node, bilinear membrane, on the roof and the pinched cylinder.
director: 'node' = true surface normal shared by the elements; 'facet' = normal of each flat element, 6 dofs, no drilling stiffness (tiny spring)."""
import sys; sys.path[:0]=['.','docs/validation-report']
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
import tests.validation.benchmarks.test_ko2017_performance as k
XI=np.array([-1,1,1,-1.]);ET=np.array([-1,-1,1,1.]); g=1/np.sqrt(3)
def dN(r,s): return .25*(1+r*XI)*(1+s*ET), .25*XI*(1+s*ET), .25*ET*(1+r*XI)
def ke(X,V,h,E,nu,drill):
    K=np.zeros((24,24)); skew=lambda v: np.array([[0,v[2],-v[1]],[-v[2],0,v[0]],[v[1],-v[0],0]])  # theta x v = skew(v) theta
    def cov(r,s,t):
        N,a,b=dN(r,s)
        gr=a@X+t*h/2*(a@V); gs=b@X+t*h/2*(b@V); gt=h/2*(N@V)
        Ur=np.zeros((3,24));Us=np.zeros((3,24));Ut=np.zeros((3,24))
        for i in range(4):
            S=h/2*skew(V[i]); Ur[:,6*i:6*i+3]=a[i]*np.eye(3);Us[:,6*i:6*i+3]=b[i]*np.eye(3)
            Ur[:,6*i+3:6*i+6]=t*a[i]*S;Us[:,6*i+3:6*i+6]=t*b[i]*S;Ut[:,6*i+3:6*i+6]=N[i]*S
        return gr,gs,gt,Ur,Us,Ut
    srt=lambda r,s,t:(lambda c:(c[0]@c[5]+c[2]@c[3],c[1]@c[5]+c[2]@c[4]))(cov(r,s,t))  # 2e_rt, 2e_st
    C=np.zeros((5,5)); C[:2,:2]=E/(1-nu**2)*np.array([[1,nu],[nu,1]]); G=E/2/(1+nu); C[2,2]=G; C[3,3]=C[4,4]=G*KS
    for t in (-g,g):
        A,_=srt(0,1,t);B,_=srt(0,-1,t);_,Cc=srt(1,0,t);_,D=srt(-1,0,t)
        for r in (-g,g):
            for s in (-g,g):
                gr,gs,gt,Ur,Us,Ut=cov(r,s,t); J=np.array([gr,gs,gt]); dJ=np.linalg.det(J); inv=np.linalg.inv(J) # columns: contravariant
                e3=np.cross(gr,gs);e3/=np.linalg.norm(e3);e1=gr/np.linalg.norm(gr);e1=e1;e2=np.cross(e3,e1); L=inv.T@np.array([e1,e2,e3]).T  # L[i,a]=g^i.e_a
                err=gr@Ur;ess=gs@Us;ers=.5*(gr@Us+gs@Ur);ert=.25*((1+s)*A+(1-s)*B);est=.25*((1+r)*Cc+(1-r)*D)
                e=np.zeros((3,3,24)); e[0,0]=err;e[1,1]=ess;e[0,1]=e[1,0]=ers;e[0,2]=e[2,0]=ert;e[1,2]=e[2,1]=est
                l=np.einsum('ia,jb,ijk->abk',L,L,e)
                Bm=np.array([l[0,0],l[1,1],2*l[0,1],2*l[0,2],2*l[1,2]]); K+=Bm.T@C@Bm*dJ
    if drill:
        for i in range(4): K[6*i+3:6*i+6,6*i+3:6*i+6]+=drill*np.outer(V[i],V[i])
    return K
KS=1.0
def run(roof,n,director,drill=None):
    radius,angle,t,mat,ref=(25.0,40.0,0.25,k.MAT_SC,0.3024) if roof else (300.0,90.0,3.0,k.MAT_CYL,1.8248e-5)
    mesh=k._build_cylindrical_patch(radius=radius,length=radius,angle_deg=angle,nx=n,ny=n,triangular=False)
    nd=sorted(mesh.nodes,key=lambda a:a.id); ix={a.id:i for i,a in enumerate(nd)}; X=np.array([a.coords[:3] for a in nd],float); I=[];Jj=[];Vv=[]
    nor=np.c_[X[:,0]/radius,X[:,1]/radius,0*X[:,0]]; size=6*len(nd)
    for e in mesh.elements:
        c=[ix[a.id] for a in e.nodes]; P=X[c]; f=np.cross(P[2]-P[0],P[3]-P[1]); f/=np.linalg.norm(f)
        V=nor[c]*np.sign(nor[c[0]]@f) if director=='node' else np.tile(f,(4,1))
        K=ke(P,V,t,mat.E,mat.nu,(1e-6*mat.E*t**3 if drill is None else drill*mat.E*t*(P.max(0)-P.min(0)).max()**2))
        d=np.array([6*i+j for i in c for j in range(6)]); I.append(np.repeat(d,24));Jj.append(np.tile(d,24));Vv.append(K.ravel())
    K=coo_matrix((np.concatenate(Vv),(np.concatenate(I),np.concatenate(Jj))),shape=(size,size)).tocsr()
    if roof: F=k._gravity_load(mesh,ix,rho=360.0,g=1.0,thickness=t,dof=0);fx=k._scordelis_fixed(mesh,ix,length=radius);p=(radius*np.cos(np.radians(angle)),radius*np.sin(np.radians(angle)),0.)
    else: F=k._pinched_cylinder_load(mesh,ix,radius=radius);fx=k._pinched_cylinder_fixed(mesh,ix,length=radius);p=(radius,0.,0.)
    fr=np.setdiff1d(np.arange(size),fx);u=np.zeros(size);u[fr]=spsolve(K[fr][:,fr].tocsc(),F[fr])
    return abs(u[ix[k._find_node_by_xyz(mesh,*p).id]*6])/ref
if __name__=='__main__':
    if not hasattr(np.ndarray,'ptp'):
        ke_=None
    for roof,pub in ((True,"0.9432 0.9726 0.9886"),(False,"0.3788 0.7469 0.9286")):
        for d in ('node','facet'): print('roof' if roof else 'cyl ',d,[round(run(roof,n,d),4) for n in (4,8,16)],'published MITC4',pub,flush=True)
