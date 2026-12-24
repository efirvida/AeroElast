"""POST HOC (not in the pre-set): seven-mesh spread of the BOX part of the flat cut (rigid rotation of the wall between the webs), 0.5 m grid up to the web end, increment from eta 0.25."""
import sys,json
sys.path.insert(0,'tools')
import numpy as np
import l5tw_t112 as T112, l5tw_t123_read as R, l5tw_t123 as T
M={n:R.Mesh(n) for n in T.MESHES}
zz=np.arange(85.,112.01,.5); out={}
for ld in R.LOADS:
    for op in R.OPS:
        v={}
        for n,m in M.items():
            U=m.field('base',ld,op)[:,:3]
            v[n]=np.array([m.split(U,z)['box'] for z in (T112.z_of_eta(.25),*zz)]); v[n]=v[n][1:]-v[n][0]
        s7=np.ptp([v[n] for n in T.MESHES],axis=0); s4=np.ptp([v[n] for n in T.FINEST],axis=0); q=np.abs(v['N40_S30'])
        out[f'{ld}_{op}']={'z':zz.tolist(),'spread':s7.tolist(),'finest':s4.tolist(),'N40':v['N40_S30'].tolist()}
        print(ld,op,'max7 %.3f at %.1f; max4 %.3f at %.1f; within 0.05: all %d finest %d of %d; strict finest %d; parts eng'%(s7.max(),zz[s7.argmax()],s4.max(),zz[s4.argmax()],(s7<=.05).sum(),(s4<=.05).sum(),len(zz),(s4<=np.maximum(.01*q,.01)).sum()),T.contiguous(zz,(s4<=.05).tolist()))
json.dump(out,open(T.OUT/'posthoc_box.json','w'))
r=json.load(open(T.OUT/'result.json'))
for k,c in r['cells'].items():
    n=[h['name'] for h in c['heights']]
    print(k,'strict part',c['strict']['converged_part_m'],'| eng labels .6/.8/.95',c['engineering']['labels'][-3:],'strict',c['strict']['labels'][-3:],'strips failing eng',[x for x in c['engineering']['fails_at'] if 'strip' in x])
