import sys; sys.path.insert(0,'logs/quad_element')
from quadlib import *
import csv, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
Ns=(4,8,16,32); new=dict(mem='plus25')
V={'code: Eq. 27 membrane + drill about V$^D$':({},'C3-o'),'old membrane, drill (b)':(dict(dmode='b'),'C1-s'),'old membrane, drill (a) [not rigid-invariant]':(dict(dmode='a'),'C5-x'),
 '2025 Eq. 24b membrane + drill about V$^D$':(new,'C2-^'),'2025 membrane, drill (b)':(dict(new,dmode='b'),'C4-D'),'2025 membrane, drill off':(dict(new,drill='off',vs='avg'),'C0-v')}
rows=list(csv.DictReader(open('docs/validation-report/data/elements_convergence.csv'))); fig,ax=plt.subplots(1,3,figsize=(17,5.2))
for a,(p,t) in zip(ax,(('roof','Scordelis-Lo roof'),('cyl','Pinched cylinder'))):
    for n,(kw,st) in V.items(): a.plot(Ns,[solve(c,port_K(c,**kw)) for c in (case(p,m) for m in Ns)],st,label=n,ms=5)
    for e,st in (('MITC4','k--'),('MITC4+','k:')):
        q=[(int(r['elements_per_side']),float(r['published'])) for r in rows if r['problem']==t and r['mesh']=='regular' and r['element']==e and int(r['elements_per_side'])<=32]
        a.plot(*zip(*q),st,lw=2,label='published '+e+' (2017, no drill)')
    a.set_xscale('log',base=2); a.set_xticks(Ns,Ns); a.set_title(t+', regular mesh'); a.set_xlabel('elements per side N'); a.set_ylabel('displacement / reference'); a.grid(alpha=.3)
ax[1].legend(fontsize=7.5,loc='lower right')
S=open('logs/quad_element/fig18.txt').read(); S=S[S.index('t/L = 0.01'):S.index('t/L = 0.001 ')]
g=lambda k_:[float(v) for v in next(l for l in S.splitlines() if l.strip().startswith(k_))[len('   ')+ (32 if not k_.startswith('pub') else 32):].split()[:4]]
for k_,st in (('published MITC4 ','k--'),('published MITC4/D','C7--s'),('bil, drill off','C0-v'),('bil + V^D','C3-o'),('bil + (a)','C5-x'),('bil + (b)','C1-s')): ax[2].plot(Ns,g(k_),st,label=k_,ms=5)
ax[2].set_xscale('log',base=2); ax[2].set_xticks(Ns,Ns); ax[2].set_title('Roof t/L=1/100: effect of the drill on plain MITC4\n(published: s-norm, Fig. 18a read by eye; ours: energy)',fontsize=10); ax[2].set_ylabel('log10 relative error'); ax[2].set_xlabel('N'); ax[2].grid(alpha=.3); ax[2].legend(fontsize=7.5)
plt.tight_layout(); plt.savefig('logs/quad_element/convergence_variants.png',dpi=110)
