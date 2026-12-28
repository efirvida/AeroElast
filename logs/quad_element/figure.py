import sys; sys.path.insert(0,'logs/quad_element')
from quadlib import *
import csv, json, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
Ns=(4,8,16,32); V={'this code (drill strain x1)':({},'C3-o'),'drill strain x0.1':(dict(dscale=.1),'C1-s'),'drill strain x0.01':(dict(dscale=.01),'C2-^'),
 'drill strain off':(dict(drill='off'),'C0-v')}
rows=list(csv.DictReader(open('docs/validation-report/data/elements_convergence.csv'))); fig,ax=plt.subplots(1,2,figsize=(12,5)); out={}
for a,(p,t) in zip(ax,(('roof','Scordelis-Lo roof'),('cyl','Pinched cylinder'))):
    for n,(kw,st) in V.items():
        y=[solve(c,port_K(c,**kw)) for c in (case(p,m) for m in Ns)]; out[p+' '+n]=[round(float(v),4) for v in y]; a.plot(Ns,y,st,label=n,ms=5)
    for e,st in (('MITC4','k--'),('MITC4+','k:'),('MITC3+','0.6')):
        q=[(int(r['elements_per_side']),float(r['published'])) for r in rows if r['problem']==t and r['mesh']=='regular' and r['element']==e and int(r['elements_per_side'])<=32]
        out[p+' published '+e]=q; a.plot(*zip(*q),st if st[0]=='k' else '-.',color=None if st[0]=='k' else st,label='published '+e+' (Ko et al. 2017)')
    a.set_xscale('log',base=2); a.set_xticks(Ns,Ns); a.set_title(t+', regular mesh'); a.set_xlabel('elements per side N'); a.set_ylabel('displacement / reference'); a.grid(alpha=.3)
ax[0].legend(fontsize=8,loc='lower right'); plt.tight_layout(); plt.savefig('logs/quad_element/convergence.png',dpi=130)
open('logs/quad_element/figure.txt','w').write('\n'.join('%s: %s'%q for q in out.items())); print(open('logs/quad_element/figure.txt').read())
