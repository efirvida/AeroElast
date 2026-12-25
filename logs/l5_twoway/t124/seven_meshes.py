"""old and new fill rule on the literal cells of the seven cached (pre-fix) meshes: no meshing"""
import sys,os,json,time,importlib.util,hashlib,numpy as np
sys.path[:0]=['.','tools']
import tests.support.v2_blade as V
from aeroelast.models.blade.numad.objects.blade import Blade
import aeroelast.models.blade.numad.mesh_gen.gmsh_skin as new
S=os.environ['SCRATCH']+'/tmp/t124/gmsh_skin_before.py'
n='aeroelast.models.blade.numad.mesh_gen.gmsh_skin_before'; sp=importlib.util.spec_from_file_location(n,S); old=importlib.util.module_from_spec(sp); sys.modules[n]=old; sp.loader.exec_module(old)
b=Blade(); b.read_yaml(str(V.DEFAULT_YAML)); top=b.windio2_topology
L=None
dig=V.source_digest
V.source_digest.__code__  # keys of the pre-fix source: digest with the old bytes
def olddig():
    h=hashlib.sha256(); files=[V.MESH_GEN_DIR/"gmsh_skin.py",V.MESH_GEN_DIR/"gmsh_raw.py",V.MESH_GEN_DIR/"windio2_basis.py",V.GMSH_BLADE,*V.OBJECTS_DIR.glob("windio2_*.py"),V.GEOMETRY]
    for p in sorted(files): h.update(p.name.encode()); h.update(open(S,'rb').read() if p.name=='gmsh_skin.py' else p.read_bytes())
    return h.hexdigest()
V.source_digest=olddig
out={}
for N,s in((15,30),(20,15),(20,20),(20,25),(20,30),(30,30),(40,30)):
    t0=time.time()
    p=V.cache_path(V.cache_key(.25,None,(0.,1.),V.DEFAULT_YAML,V.MIN_STRIP_M,'gmsh',chord_divisions=float(N),span_aspect=N/s))
    if not p.exists(): print(N,s,'no cache',p.name); continue
    r=dict(np.load(p)); sk=np.flatnonzero(r['surfaces']=='skin'); el=r['elements'][sk]; par=r['params'][sk].copy()
    ok=el>=0
    for k in np.flatnonzero(~ok.all(1)): par[k][~ok[k]]=par[k][0]
    live=ok[:,:,None]; ce,cn=((np.where(live,par,0)).sum(1)/live.sum(1)).T
    cells=new.lookup_cells(top,'skin',ce,cn)
    o,no=old.fill_te_coating_cells(el,cells,par[:,:,1]); w,nw=new.fill_te_coating_cells(el,cells,par[:,:,1])
    lay=json.loads(bytes(r['tables_json']).decode())['layups']
    agree=sum(abs(sum(x.thickness_m for x in c.layers)-sum(q[1] for q in lay[i]))<1e-9 for c,i in zip(o,r['layup_id'][sk]))
    coat=[i for i,c in enumerate(cells) if c.layers and all(new._isotropic(x.material) for x in c.layers)]
    diff=[i for i in range(len(o)) if o[i] is not w[i]]
    ex=[i for i in coat if o[i] is not w[i]]
    e=ce[diff]; hb=np.array([o[i].thickness_m for i in diff])*1e3; ha=np.array([w[i].thickness_m for i in diff])*1e3
    out[f'N{N}_S{s}']=dict(skin=len(sk),old_rule_reproduces_cached_thickness=agree,coating_only=len(coat),filled_old=no,changed_from_literal_new=nw,differ_old_new=len(diff),eta=[float(e.min()),float(e.max())],h_before=[float(hb.min()),float(hb.max())],h_after=[float(ha.min()),float(ha.max())],coating_only_differ=len(ex),ex=[(round(float(ce[i]),5),round(1e3*o[i].thickness_m,3),round(1e3*w[i].thickness_m,3)) for i in ex],unfilled_bare=sum(1 for i in range(len(w)) if ce[i]>.757 and w[i].thickness_m<1.9e-3))
    print(f'N{N}_S{s}',json.dumps(out[f'N{N}_S{s}']),round(time.time()-t0),'s',flush=True)
json.dump(out,open('logs/l5_twoway/t124/seven_meshes.json','w'),indent=1)
