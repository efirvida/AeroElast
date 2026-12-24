"""POST HOC: where the nonlinear state departs fastest from proportional growth just below the barrier (largest d2u over the last three accepted states), and the residual of the failing iterate."""
import sys,json
sys.path.insert(0,'tools')
import numpy as np
import l5tw_t123_read as R, l5tw_t123 as T
g=np.load(T.OUT/'fields/geo_N20_S20_F1.npz')
for c in ('L0','L1','L0_cf','L1_cf'):
    x=np.load(T.OUT/f'fields/nl_N20_S20_F1_{c}.npz'); j=T.match(x['X'],g['X'])
    ks=sorted((k for k in x.files if k.startswith('lam_')),key=lambda k:float(k[4:])); l=[float(k[4:]) for k in ks]
    a,b=x[ks[-2]][j][:,:3],x[ks[-1]][j][:,:3]
    rate=(b-a)/(l[-1]-l[-2]); r=np.linalg.norm(rate-x['lin_K'][j][:,:3],axis=1)
    out=[]
    z=g['z']
    for lo,hi in ((93,97),(97,101),(101,104.5),(104.5,108),(108,112.2),(112.2,113.6),(113.6,117.1)):
        m=(z>=lo)&(z<hi)&(g['region']!='web'); i=np.flatnonzero(m)[r[m].argmax()]; out.append((round(float(z[i]),1),str(g['region'][i]),round(float(r[i]),2)))
    print(c,'lambda',l,'\n   largest excess rate per zone [m per unit load]:',out)
    p=T.OUT/f'nl_N20_S20_F1_{c}.json'
    if p.exists(): print('   ',json.loads(p.read_text())['failing_iterate'])
