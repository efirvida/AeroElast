"""old and new fill rule on the literal cells of the es 0.25 mesh (argument: raw npz)"""
import sys,os,importlib.util,numpy as np
sys.path[:0]=['.']
import tests.support.v2_blade as V
from aeroelast.models.blade.numad.objects.blade import Blade
import aeroelast.models.blade.numad.mesh_gen.gmsh_skin as new
n='aeroelast.models.blade.numad.mesh_gen.gmsh_skin_before'; sp=importlib.util.spec_from_file_location(n,os.environ['SCRATCH']+'/tmp/t124/gmsh_skin_before.py'); old=importlib.util.module_from_spec(sp); sys.modules[n]=old; sp.loader.exec_module(old)
b=Blade(); b.read_yaml(str(V.DEFAULT_YAML)); r=dict(np.load(sys.argv[1])); sk=np.flatnonzero(r['surfaces']=='skin'); el=r['elements'][sk]; par=r['params'][sk].copy(); ok=el>=0
for k in np.flatnonzero(~ok.all(1)): par[k][~ok[k]]=par[k][0]
live=ok[:,:,None]; ce,cn=((np.where(live,par,0)).sum(1)/live.sum(1)).T
c=new.lookup_cells(b.windio2_topology,'skin',ce,cn); o,no=old.fill_te_coating_cells(el,c,par[:,:,1]); w,nw=new.fill_te_coating_cells(el,c,par[:,:,1])
d=[i for i in range(len(o)) if o[i] is not w[i]]
print('es025 skin',len(sk),'filled old',no,'changed new',nw,'differ',len(d),[(round(float(ce[i]),4),round(float(cn[i]),4),round(1e3*o[i].thickness_m,3),round(1e3*w[i].thickness_m,3)) for i in d][:60])
