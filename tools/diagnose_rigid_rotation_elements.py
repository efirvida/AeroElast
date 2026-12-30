"""False internal force of the nonlinear path under an exact rigid rotation, by element type and shape (relative to the force of a 0.1 % stretch). Result: only the triangle has it."""
import sys; sys.path[:0]=['.','tools/tests','tools']
import numpy as np
from scipy.spatial.transform import Rotation as Ro
from test_corotational_shell import *
mesh=build_cantilever_mesh(L=1.,b=.5,nx=6,ny=3)
asm=MeshAssembler(mesh,{"elements":{"element_family":ElementFamily.SHELL,"span_direction":(1.,0.,0.),"properties":{"plate":ShellProperty(material=STEEL,thickness=.01)}}})
X=np.array([n.coords for n in mesh.nodes],float); F=lambda w: np.asarray(asm._rust.assemble_fint(w.ravel(),True))
st=np.zeros((len(X),6)); st[:,:3]=1e-3*X; ref=np.linalg.norm(F(st))
for nm,ax in (('in plane axis x',(1,0,0)),('in plane axis y',(0,1,0)),('normal axis z',(0,0,1)),('x and z',(1,0,1)),('y and z',(0,1,1))):
    ax=np.array(ax,float)/np.linalg.norm(ax); o=[]
    for t in (.05,.1,.2):
        w=np.zeros((len(X),6)); w[:,:3]=X@Ro.from_rotvec(t*ax).as_matrix().T-X; w[:,3:]=t*ax; o.append(np.linalg.norm(F(w))/ref)
    print(f'{nm:16s}',' '.join(f'{v:.2e}' for v in o))
from aeroelast.core.mesh.entities import ElementSet, ElementType, MeshElement
def asm_of(mesh): return MeshAssembler(mesh,{"elements":{"element_family":ElementFamily.SHELL,"span_direction":(1.,0.,0.),"properties":{"plate":ShellProperty(material=STEEL,thickness=.01)}}})
def run(nm,mesh):
    a=asm_of(mesh); X=np.array([n.coords for n in mesh.nodes],float); F=lambda w: np.asarray(a._rust.assemble_fint(w.ravel(),True))
    st=np.zeros((len(X),6)); st[:,:3]=1e-3*X; ref=np.linalg.norm(F(st))
    for ax in ((1,0,0),(0,1,0),(0,0,1),(1,2,-1)):
        u=np.array(ax,float)/np.linalg.norm(ax); o=[]
        for t in (.05,.1,.2):
            w=np.zeros((len(X),6)); w[:,:3]=X@Ro.from_rotvec(t*u).as_matrix().T-X; w[:,3:]=t*u; o.append(np.linalg.norm(F(w))/ref)
        print('case',f'{nm:22s}',ax,' '.join(f'{v:.2e}' for v in o))
def tri(mesh):
    m2=type(mesh)(); 
    for n in mesh.nodes: m2.add_node(n)
    for e in list(mesh.elements):
        q=list(e.nodes)
        for s in ((0,1,2),(0,2,3)): m2.add_element(MeshElement(nodes=[q[i] for i in s],element_type=ElementType.triangle))
    m2.add_element_set(ElementSet("plate",set(m2.elements))); return m2
def bend(mesh,fn):
    for n in mesh.nodes: n.coords[1],n.coords[2]=fn(n.x,n.y)
    return mesh
flat=lambda: build_cantilever_mesh(L=1.,b=.5,nx=6,ny=3)
cyl=lambda x,y:(.3*math.sin(y/.3),.3*(1-math.cos(y/.3))); hyp=lambda x,y:(y*math.cos(x),y*math.sin(x))
run('flat triangles',tri(flat())); run('cylinder quads',bend(flat(),cyl)); run('cylinder triangles',tri(bend(flat(),cyl))); run('twisted quads',bend(flat(),hyp))
