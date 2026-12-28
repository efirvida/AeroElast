"""Numpy port of crates/aeroelast-core/src/elements/mitc4.rs with switches, and the two curved benchmarks.
Switches: vb / vs = director used by bending / by the transverse-shear tying rows: elem | avg | exact
          drill = full (Ko 2025, code) | off (tiny penalty about the nodal director) ; dscale multiplies the drill strain
          mem = plus (MITC4+ Eq. 27) | bil (displacement-based = plain MITC4)
"""
import sys, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
import tests.validation.benchmarks.test_ko2017_performance as k
XI=np.array([-1.,1,1,-1]); ET=np.array([-1.,-1,1,1]); G=1/np.sqrt(3)
unit=lambda v: v/np.linalg.norm(v)
def N(r,s): return .25*(1+XI*r)*(1+ET*s)
def dN(r,s): return .25*XI*(1+ET*s), .25*ET*(1+XI*r)
def skew_cross(v):   # (th x v)[k] = M[k,b] th[b]
    return np.array([[0,v[2],-v[1]],[-v[2],0,v[0]],[v[1],-v[0],0]])
def local_directors(x):
    n=np.cross(x[1]-x[0]+x[2]-x[3], x[2]-x[1]+x[3]-x[0]); c=x.mean(0)
    t=[np.cross(x[i]-c,x[(i+1)%4]-c) for i in range(4)]; t=[a if a@n>0 else -a for a in t]
    return np.array([unit(t[i-1]+t[i]) for i in range(4)])
def c2l(J):
    a=np.linalg.inv(J); a11,a12,a21,a22=a[0,0],a[0,1],a[1,0],a[1,1]
    return np.array([[a11**2,a21**2,a11*a21],[a12**2,a22**2,a12*a22],[2*a11*a12,2*a21*a22,a11*a22+a12*a21]])
def element(x,vb,vs,E,nu,h,drill='full',dscale=1.,mem='plus',shear_k=1.,pen=1e-6,vpen=None,abd=None,dmode='VD'):
    """24x24 stiffness in GLOBAL dofs. All vectors stay in global components (frame only enters the strain map)."""
    xr,xs,xd=XI@x/4,ET@x/4,(XI*ET)@x/4
    e3=unit(np.cross(xr,xs)); e1=x[1]-x[0]; e1=unit(e1-e1@e3*e3); e2=np.cross(e3,e1); e12=np.array([e1,e2])
    C=E*h/(1-nu**2)*np.array([[1,nu,0],[nu,1,0],[0,0,(1-nu)/2]]); D=C*h*h/12; Gs=shear_k*E*h/2/(1+nu)*np.eye(2)
    W=np.zeros((9,9)); W[:3,:3]=C; W[:3,6:]=W[6:,:3]=W[3:6,3:6]=D; W[6:,6:]=C*h**4/144
    if abd is not None:
        C,Bc,D,Gs=abd; W[:3,:3]=C; W[:3,3:6]=Bc; W[3:6,:3]=Bc.T; W[:3,6:]=W[6:,:3]=W[3:6,3:6]=D; W[6:,6:]=C*h**4/144
    gr=lambda s: xr+s*xd; gs=lambda r: xs+r*xd
    jl=lambda r,s: np.array([[gr(s)@e1,gs(r)@e1],[gr(s)@e2,gs(r)@e2]])
    def cov(r,s):   # displacement-based e_rr,e_ss,e_rs
        a,b=dN(r,s); B=np.zeros((3,24))
        for i in range(4):
            B[0,6*i:6*i+3]=a[i]*gr(s); B[1,6*i:6*i+3]=b[i]*gs(r); B[2,6*i:6*i+3]=.5*(b[i]*gr(s)+a[i]*gs(r))
        return B
    A,Bq,Cc,Dd,Ee=cov(0,1)[0],cov(0,-1)[0],cov(1,0)[1],cov(-1,0)[1],cov(0,0)[2]
    M=np.linalg.inv(np.array([xr,xs,e3])).T; cr,cs=xd@M[0],xd@M[1]; d=cr*cr+cs*cs-1
    a=[cr*(cr-1)/2/d,cr*(cr+1)/2/d,cs*(cs-1)/2/d,cs*(cs+1)/2/d,2*cr*cs/d]
    def membrane(r,s):
        if mem=='plus25':
            bil=a[0]*A+a[1]*Bq+a[2]*Cc+a[3]*Dd+a[4]*Ee
            rc,sc,ql,sl=.5*(A+Bq)-bil,.5*(Cc+Dd)-bil,.5*(A-Bq),.5*(Cc-Dd)
            def bar(p,q):   # strain at (p,q) in the constant centre basis, [rr,ss,rs]
                e=np.array([rc+ql*q+bil*q*q,sc+sl*p+bil*p*p,Ee+.5*ql*p+.5*sl*q+bil*p*q])
                P=np.linalg.inv(np.array([[1+cr*q,cs*q],[cr*p,1+cs*p]]))
                return np.array([P[0,0]**2*e[0]+P[0,1]**2*e[1]+2*P[0,0]*P[0,1]*e[2],P[1,0]**2*e[0]+P[1,1]**2*e[1]+2*P[1,0]*P[1,1]*e[2]])
            lam=j0/(np.cross(gr(s),gs(r))@(h/2*N(r,s)@vb)); f=np.sqrt(3)/2*lam
            B=np.array([rc+f*s*(bar(0,G)[0]-bar(0,-G)[0]),sc+f*r*(bar(G,0)[1]-bar(-G,0)[1]),2*Ee])
            return c2l(jl(0,0))@B
        if mem=='bil': B=cov(r,s)
        else: B=np.array([
          .5*(1-2*a[0]+s+2*a[0]*s*s)*A+.5*(1-2*a[1]-s+2*a[1]*s*s)*Bq+(s*s-1)*(a[2]*Cc+a[3]*Dd+a[4]*Ee),
          (r*r-1)*(a[0]*A+a[1]*Bq+a[4]*Ee)+.5*(1-2*a[2]+r+2*a[2]*r*r)*Cc+.5*(1-2*a[3]-r+2*a[3]*r*r)*Dd,
          .25*(r+4*a[0]*r*s)*A+.25*(-r+4*a[1]*r*s)*Bq+.25*(s+4*a[2]*r*s)*Cc+.25*(-s+4*a[3]*r*s)*Dd+(1+a[4]*r*s)*Ee])
        B=B.copy(); B[2]*=2; return c2l(jl(r,s))@B
    def bending(r,s):
        p,q=dN(r,s); xbr,xbs=h/2*p@vb,h/2*q@vb; b1=np.zeros((3,24)); b2=np.zeros((3,24))
        for i in range(4):
            K=skew_cross(vb[i]); T=slice(6*i,6*i+3); R=slice(6*i+3,6*i+6); ur,us=h/2*p[i],h/2*q[i]
            b1[0,T]=xbr*p[i]; b1[1,T]=xbs*q[i]; b1[2,T]=xbr*q[i]+xbs*p[i]
            b1[0,R]=gr(s)@K*ur; b1[1,R]=gs(r)@K*us; b1[2,R]=gr(s)@K*us+gs(r)@K*ur
            b2[0,R]=xbr@K*ur; b2[1,R]=xbs@K*us; b2[2,R]=xbr@K*us+xbs@K*ur
        t=c2l(jl(r,s)); return t@b1,t@b2
    def tie(r,s):
        p,q=dN(r,s); n=N(r,s); gt=h/2*n@vs; B=np.zeros((2,24))
        for i in range(4):
            B[0,6*i:6*i+3]=.5*gt*p[i]; B[1,6*i:6*i+3]=.5*gt*q[i]
            B[0,6*i+3:6*i+6]=.25*h*n[i]*np.cross(vs[i],gr(s)); B[1,6*i+3:6*i+6]=.25*h*n[i]*np.cross(vs[i],gs(r))
        return B
    ta,tb,tc,td=tie(0,1),tie(0,-1),tie(1,0),tie(-1,0)
    def shear(r,s):
        c=np.array([.5*(1+s)*ta[0]+.5*(1-s)*tb[0],.5*(1+r)*tc[1]+.5*(1-r)*td[1]])
        g1,g2,g3=gr(s),gs(r),h/2*N(r,s)@vb; j=np.cross(g1,g2)@g3
        dr,ds,dt=np.cross(g2,g3)/j,np.cross(g3,g1)/j,np.cross(g1,g2)/j
        return 2*(dt@e3)*np.array([[dr@e1,ds@e1],[dr@e2,ds@e2]])@c
    j0=np.cross(xr,xs)@(h/2*vs.mean(0))
    def drillB(r,s):
        j=np.cross(gr(s),gs(r))@(h/2*N(r,s)@vb); B=np.zeros((3,24))
        ei=np.linalg.inv(jl(0,0)); p,q=dN(0,0); Wm=np.zeros((3,24))   # element rotation from displacements at the centre
        if dmode=='b':
            for i in range(4):
                d1,d2=p[i]*ei[0,0]+q[i]*ei[1,0],p[i]*ei[0,1]+q[i]*ei[1,1]
                Wm[:,6*i:6*i+3]=np.outer(e1,d2*e3)-np.outer(e2,d1*e3)+.5*np.outer(e3,d1*e2-d2*e1)
        def rot(i):         # scalar drill rotation of node i (row over the 24 dofs)
            v={'VD':e3,'a':vb[i],'b':vb[i],'nonorth':vb[i]/(vb[i]@e3)}[dmode]; R=-(v@Wm) if dmode=='b' else np.zeros(24)
            R[6*i+3:6*i+6]+=v; return R
        def diff(i,m):
            if dmode!='edge': return rot(m)-rot(i)
            v=unit(vb[i]+vb[m]); R=np.zeros(24); R[6*m+3:6*m+6]=v; R[6*i+3:6*i+6]=-v; return R
        for (i,m),(rm,sm),(hr,hs) in zip([(1,2),(2,3),(3,0),(0,1)],[(1,0),(0,1),(-1,0),(0,-1)],
              [(0,-s*(1+r)),(-r*(1+s),0),(0,-s*(1-r)),(-r*(1-s),0)]):
            xm=(x[i]-x[m])/8; c1=xm@-np.cross(gr(sm),e3); c2=xm@np.cross(gs(rm),e3)
            co=j0/j*np.array([hr*c1,-hs*c2,hs*c1-hr*c2])
            B+=np.outer(co,diff(i,m))
        return c2l(jl(0,0))@B
    Kt=np.zeros((24,24)); area=0
    for r in (-G,G):
        for s in (-G,G):
            w=np.linalg.norm(np.cross(gr(s),gs(r))); area+=w
            bm=membrane(r,s)
            if drill=='full': bm=bm+dscale*drillB(r,s)
            b1,b2=bending(r,s); B=np.vstack([bm,2/h*b1,4/h/h*b2]); bg=shear(r,s)
            Kt+=w*(B.T@W@B+bg.T@Gs@bg)
    if drill=='off' and pen:
        v=vb if vpen is None else vpen
        for i in range(4): Kt[6*i+3:6*i+6,6*i+3:6*i+6]+=pen*E*h*area/4*np.outer(v[i],v[i])
    return Kt
def case(problem='roof',n=4,distorted=False,tri=False):
    roof=problem=='roof'
    R,ang,t,mat,ref=(25.,40.,.25,k.MAT_SC,.3024) if roof else (300.,90.,3.,k.MAT_CYL,1.8248e-5)
    g=dict(radius=R,length=R,angle_deg=ang,nx=n,ny=n); m=k._build_cylindrical_patch(**g,triangular=tri)
    if distorted: k._distort_cylindrical_patch(m,**g)
    nodes=sorted(m.nodes,key=lambda a:a.id); ix={a.id:i for i,a in enumerate(nodes)}
    X=np.array([a.coords[:3] for a in nodes],float); conn=np.array([[ix[a.id] for a in e.nodes] for e in m.elements])
    if roof:
        F=k._gravity_load(m,ix,rho=360.,g=1.,thickness=t,dof=0); fix=k._scordelis_fixed(m,ix,length=R)
        p=(R*np.cos(np.radians(ang)),R*np.sin(np.radians(ang)),0.)
    else:
        F=k._pinched_cylinder_load(m,ix,radius=R); fix=k._pinched_cylinder_fixed(m,ix,length=R); p=(R,0.,0.)
    return dict(X=X,conn=conn,F=F,fix=fix,out=ix[k._find_node_by_xyz(m,*p).id]*6,ref=ref,t=t,mat=mat,n=n,problem=problem)
def solve(c,K,F=None,fix=None,full=False):
    F=c['F'] if F is None else F; nd=len(F); free=np.setdiff1d(np.arange(nd),c['fix'] if fix is None else fix); u=np.zeros(nd)
    u[free]=spsolve(K[free][:,free].tocsc(),F[free]); val=abs(u[c['out']])/c['ref']
    return (val,u) if full else val
def rust_K(c):
    a=k.PyMeshAssembler(node_coords=c['X'],connectivity=c['conn'].tolist(),elem_types=[c['conn'].shape[1]]*len(c['conn']),
        materials=[k._material_dict(c['mat'],c['t'])]*len(c['conn']))
    i,j,v=a.assemble_k(); nd=6*len(c['X']); return coo_matrix((v,(i,j)),shape=(nd,nd)).tocsr()
def directors(c,kind,fold=20.):
    X,conn=c['X'],c['conn']; loc=np.array([local_directors(X[e]) for e in conn])
    if kind=='elem': return loc
    if kind=='exact':
        n=X*[1,1,0]; n/=np.linalg.norm(n,axis=1)[:,None]; return np.array([[n[i]*np.sign(n[i]@l[a]) for a,i in enumerate(e)] for e,l in zip(conn,loc)])
    out=loc.copy(); ar=[np.linalg.norm(np.cross(X[e[2]]-X[e[0]],X[e[3]]-X[e[1]]))/2 for e in conn]; at={}
    for e,q in enumerate(conn):
        for a,i in enumerate(q): at.setdefault(i,[]).append((e,a))
    for mm in at.values():
        v=np.array([loc[q] for q in mm])
        if (v@v.T).min()<np.cos(np.radians(fold)): continue   # simplified: cylinder meshes only have one fold angle
        s=unit(sum(ar[e]*loc[e,a] for e,a in mm)) 
        for q in mm: out[q]=s
    return out
def port_K(c,vb='avg',vs='elem',fold=20.,**kw):
    db,ds=directors(c,vb,fold),directors(c,vs,fold); nd=6*len(c['X']); I,J,V=[],[],[]
    for e,q in enumerate(c['conn']):
        Ke=element(c['X'][q],db[e],ds[e],c['mat'].E,c['mat'].nu,c['t'],**kw)
        d=(6*q[:,None]+np.arange(6)).ravel(); I.append(np.repeat(d,24)); J.append(np.tile(d,24)); V.append(Ke.ravel())
    return coo_matrix((np.concatenate(V),(np.concatenate(I),np.concatenate(J))),shape=(nd,nd)).tocsr()
