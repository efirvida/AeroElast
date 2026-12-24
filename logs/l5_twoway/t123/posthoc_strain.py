import sys,json
sys.path.insert(0,'tools')
import numpy as np
import l5tw_t123_read as R, l5tw_t123 as T
out={}
for n in R.PAIR:
    m=R.Mesh(n)
    for op in ('K','Keff'):
        U=m.field('base','L1',op)[:,:3]
        for z in (80.,90.,95.,100.,105.,110.):
            q=[]
            for zz in (z-1,z+1):
                c=T.cut_operator(m.X,m.skin,m.span,zz+m.off); fr=T.cut_regions(c,m.X,m.web,m.span,zz+m.off)
                u=(1-c['t'])[:,None]*U[c['a']]+c['t'][:,None]*U[c['b']]
                s=fr['region']=='cap'; my=np.average(c['y'][s],weights=c['w'][s])
                q.append([(np.average(c['P'][g],axis=0,weights=c['w'][g]),np.average(u[g],axis=0,weights=c['w'][g])) for g in (s&(c['y']>my),s&(c['y']<my))])
            e=[]
            for a,b in zip(*q):
                dP,dU=b[0]-a[0],b[1]-a[1]; e.append(1e6*float(dP@dU/(dP@dP)))
            out[f'{n} L1 {op} {z}']=e; print(n,op,z,np.round(e))
# control: rigid rotation must give zero
    th=np.array([0.1,-0.05,0.02]); V=np.cross(th,m.X)
    print('rigid control',abs((q[0][0][0]-q[1][0][0])@np.cross(th,q[0][0][0]-q[1][0][0])))
d=json.load(open(T.OUT/'posthoc.json')); d['strain']=out; json.dump(d,open(T.OUT/'posthoc.json','w'),indent=1)
