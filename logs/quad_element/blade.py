"""Blade IEA-15 (production sizing, chord N): stiffness with the drill-membrane strain scaled by d. K(d)=K_rust+sum(Ke(d)-Ke(1))."""
from quadlib import *
import os, time
from multiprocessing import Pool
sys.path[:0]=[str(Path('tools').resolve()),str(Path('tests/support').resolve())]
from scipy.sparse.linalg import splu, eigsh, LinearOperator
from _aeroelast import Laminate, OrthotropicMaterial, Ply
from tests.support.v2_blade import build_v2_blade, mesh_identity
from run_s2_static_cases import ring_arc_weights, nodal_areas
N_=int(sys.argv[1]); t0=time.time(); log=lambda *a: print('[%4.0fs]'%(time.time()-t0),*a,flush=True)
mesh,props=build_v2_blade(chord_divisions=N_); log(mesh_identity(mesh))
from aeroelast.core.assembler import MeshAssembler
from aeroelast.elements import ElementFamily
asm=MeshAssembler(mesh,{"elements":{"element_family":ElementFamily.SHELL,"span_direction":(0.,0.,1.),"properties":props}})
X=mesh.coords_array; ix=mesh.node_id_to_index; conn=[[ix[n.id] for n in e.nodes] for e in mesh.elements]
quads=[i for i,c in enumerate(conn) if len(c)==4]; nd=6*len(X)
eset={}
for name in props:
    for e in mesh.get_element_set(name).elements: eset[e.id]=name
ids=[e.id for e in mesh.elements]
def coo(t): return coo_matrix((np.asarray(t[2]),(np.asarray(t[0]),np.asarray(t[1]))),shape=(nd,nd)).tocsr()
Kr,M=coo(asm._rust.assemble_k()),coo(asm._rust.assemble_m()); log('rust K, M; quads',len(quads),'tri',len(conn)-len(quads))
# directors with the assembler's transitive 20 deg rule
loc={e:local_directors(X[conn[e]]) for e in quads}; vb={e:v.copy() for e,v in loc.items()}; at={}
qa={e:.5*np.linalg.norm(np.cross(X[c[1]]-X[c[0]],X[c[2]]-X[c[0]]))+.5*np.linalg.norm(np.cross(X[c[2]]-X[c[0]],X[c[3]]-X[c[0]])) for e in quads for c in [conn[e]]}
for e in quads:
    for a,i in enumerate(conn[e]): at.setdefault(i,[]).append((e,a))
for mm in at.values():
    if len(mm)>30: continue
    v=np.array([loc[e][a] for e,a in mm]); ok=v@v.T>=np.cos(np.radians(20)); left=set(range(len(mm)))
    while left:
        g=[left.pop()]
        for i in g:
            new=[j for j in left if ok[i,j]]; left-=set(new); g+=new
        if ok[np.ix_(g,g)].all():
            s=unit(sum(qa[mm[j][0]]*v[j] for j in g))
            for j in g: vb[mm[j][0]][mm[j][1]]=s
cache={}
def abd(e):
    x=X[conn[e]]; p=props[eset[ids[e]]]
    if isinstance(p,dict):
        E,nu,h=p['e'],p['nu'],p['thickness']; C=E*h/(1-nu**2)*np.array([[1,nu,0],[nu,1,0],[0,0,(1-nu)/2]])
        return (C,np.zeros((3,3)),C*h*h/12,E*h/2/(1+nu)*np.eye(2)),h
    n=unit(unit(np.cross(x[1]-x[0],x[2]-x[0]))+unit(np.cross(x[2]-x[0],x[3]-x[0]))); e1=x[1]-x[0]; e1=unit(e1-e1@n*n); e2=np.cross(n,e1)
    b=round(np.degrees(np.arctan2(e2[2],e1[2]))*10); key=(eset[ids[e]],b)
    if key not in cache:
        m=lambda q: OrthotropicMaterial(*[q['material'][w] for w in 'e1 e2 e3 g12 g23 g13 nu12 nu23 nu31 rho'.split()])
        L=Laminate([Ply(m(q),q['thickness'],q['angle']+b/10) for q in p.plies],p.shear_correction_factor)
        cache[key]=(L.a_matrix(),L.b_matrix(),L.d_matrix(),L.cs_matrix()),L.total_thickness
    return cache[key]
MAT={e:abd(e) for e in quads}
def ke3(e):
    A,h=MAT[e]; f=lambda d: element(X[conn[e]],vb[e],loc[e],1.,.3,h,dscale=d,abd=A)
    a,b,c=f(1.),f(-1.),f(0.); return c.ravel(),((a-b)/2).ravel(),((a+b)/2-c).ravel()
with Pool(int(os.environ.get('SLURM_NTASKS','4'))) as P: R=P.map(ke3,quads,chunksize=100)
log('element matrices')
dof=np.array([(6*np.array(conn[e])[:,None]+np.arange(6)).ravel() for e in quads]); I=np.repeat(dof,24,1).ravel(); J=np.tile(dof,(1,24)).ravel()
S=[coo_matrix((np.concatenate([r[i] for r in R]),(I,J)),shape=(nd,nd)).tocsr() for i in range(3)]
tri=np.unique([i for c in conn if len(c)==3 for i in c]).astype(int); clean=np.setdiff1d(np.arange(len(X)),tri); rows=(6*clean[:,None]+np.arange(6)).ravel()
log('port against rust, rows without triangles: max|dK|/max|K| = %.1e'%(abs((S[0]+S[1]+S[2]-Kr)[rows]).max()/abs(Kr).max()))
root=np.array([ix[n] if not hasattr(n,'id') else ix[n.id] for n in mesh.get_node_set('RootNodes').nodes]); tip=np.array([ix[n] if not hasattr(n,'id') else ix[n.id] for n in mesh.get_node_set('TipNodes').nodes])
free=np.setdiff1d(np.arange(nd),(6*root[:,None]+np.arange(6)).ravel()); z=X[:,2]
ti,w=ring_arc_weights(mesh,tip); w=w/w.sum(); F=np.zeros((nd,4))
F[6*ti,0]=0; F[6*ti+1,0]=1e5*w; F[6*ti,1]=1e5*w
c=(w[:,None]*X[ti]).sum(0); d=X[ti]-c; q=1e5*w/(w*(d[:,0]**2+d[:,1]**2)).sum(); F[6*ti,2]=-q*d[:,1]; F[6*ti+1,2]=q*d[:,0]
ar=nodal_areas(mesh); ed=np.linspace(z.min(),z.max(),61)
for a,b in zip(ed[:-1],ed[1:]):
    k_=np.nonzero((z>=a)&((z<b)|(b==ed[-1])))[0]; F[6*k_+1,3]+=5e3*(b-a)*ar[k_]/ar[k_].sum()
skin=np.unique([i for e in mesh.get_element_set('allOuterShellEls').elements for i in [ix[n.id] for n in e.nodes]])
rings=[skin[abs(z[skin]-r*z.max())<.3] for r in (.5,.7,.9)]
def twist(u,r):
    x=X[r,:2]-X[r,:2].mean(0); v=np.array([u[6*r],u[6*r+1]]).T; v=v-v.mean(0); return np.degrees((x[:,0]*v[:,1]-x[:,1]*v[:,0]).sum()/(x**2).sum())
base=None
for ds in (1.,.1,.01,.001):
    K=(Kr+(ds-1)*S[1]+(ds*ds-1)*S[2])[free][:,free].tocsc(); lu=splu(K,permc_spec='MMD_AT_PLUS_A',options=dict(SymmetricMode=True),diag_pivot_thresh=0.)
    U=np.zeros((nd,4)); U[free]=lu.solve(F[free]); Mf=M[free][:,free]
    lam=eigsh(K,k=8,M=Mf,sigma=0.,OPinv=LinearOperator(K.shape,lu.solve),which='LM')[0]
    v=dict(flap_tip=w@U[6*ti+1,0],edge_tip=w@U[6*ti,1],distr_tip=w@U[6*ti+1,3])
    for r,n in zip(rings,(50,70,90)): v['torque_twist%d'%n]=twist(U[:,2],r); v['distr_twist%d'%n]=twist(U[:,3],r)
    v['work_flap'],v['work_edge'],v['work_torque'],v['work_distr']=[.5*F[:,j]@U[:,j] for j in range(4)]
    for j,f in enumerate(np.sqrt(np.sort(lam))/2/np.pi): v['f%d'%(j+1)]=f
    base=base or v; log('drill scale',ds,'| residual %.1e'%(abs(K@U[free][:,0]-F[free][:,0]).max()/1e5)); print('   ',{a:'%.6g (%+.3f %%)'%(b,100*(b/base[a]-1)) for a,b in v.items()},flush=True)
# turning angle between skin neighbours and the size/thickness of the elements
nrm={e:unit(np.cross(X[conn[e][2]]-X[conn[e][0]],X[conn[e][3]]-X[conn[e][1]])) for e in quads}; sk={e.id for e in mesh.get_element_set('allOuterShellEls').elements}; ed={}
for e in quads:
    if ids[e] in sk:
        for a in range(4): ed.setdefault(tuple(sorted((conn[e][a],conn[e][(a+1)%4]))),[]).append(e)
T=[]
for (i,j),l in ed.items():
    t=X[j]-X[i]
    if len(l)==2 and abs(t[2])>.7*np.linalg.norm(t):
        an=np.degrees(np.arccos(np.clip(nrm[l[0]]@nrm[l[1]],-1,1))); h=min(MAT[l[0]][1],MAT[l[1]][1])
        T.append((an,np.linalg.norm(t),h,(z[i]+z[j])/2,qa[l[0]]+qa[l[1]]))
T=np.array(T); s=T[:,0]<=20; print('turning angle across span-wise edges [deg]: median %.2f p90 %.2f p99 %.2f; share of edges > 20 deg (fold rule) %.3f'%(*np.percentile(T[:,0],(50,90,99)),1-s.mean()))
for a,b in ((0,.2),(.2,.4),(.4,.6),(.6,.8),(.8,1)):
    m=(T[:,3]/z.max()>=a)&(T[:,3]/z.max()<b); q=T[m]; g=np.radians(q[:,0])*q[:,1]/q[:,2]
    print('  span %.1f-%.1f: angle median %.2f p90 %.2f p99 %.2f | angle*L/h median %.2f p90 %.2f p99 %.2f | area share with angle >2.5/5/10 deg: %.2f %.2f %.2f'%(a,b,*np.percentile(q[:,0],(50,90,99)),*np.percentile(g,(50,90,99)),*[q[q[:,0]>x,4].sum()/q[:,4].sum() for x in (2.5,5,10)]))
np.save(Path(__file__).parent/('turning_N%d.npy'%N_),T)
