"""Energy error of the roof, log10|1-W_h/W_ref|, against curves read from Fig. 18(a) of Ko, Bathe & Zhang 2025 (regular mesh; read by eye, +-0.03)."""
from quadlib import *
from multiprocessing import Pool
PUB={('MITC4',.25):(-.84,-1.36,-1.90,-2.42),('MITC4/D',.25):(-.87,-1.40,-1.94,-2.46),('MITC4+/D',.25):(-1.62,-2.24,-2.65,-2.95),
 ('MITC4',.025):(-.28,-.86,-1.38,-1.96),('MITC4/D',.025):(-.28,-.87,-1.40,-1.97),('MITC4+/D',.025):(-.46,-1.62,-2.40,-3.05),
 ('MITC4',.0025):(-.14,-.49,-.92,-1.47),('MITC4/D',.0025):(-.14,-.50,-.93,-1.48),('MITC4+/D',.0025):(-.42,-1.40,-2.12,-2.77)}
V={'bil, drill off [MITC4]':dict(mem='bil',drill='off',vs='avg'),'bil + V^D [our MITC4/D]':dict(mem='bil'),'bil + (a)':dict(mem='bil',dmode='a'),'bil + (b)':dict(mem='bil',dmode='b'),'bil + (d)':dict(mem='bil',dmode='edge'),
 'new membrane + V^D':dict(mem='plus25'),'new membrane + (a)':dict(mem='plus25',dmode='a'),'new membrane + (b)':dict(mem='plus25',dmode='b'),'new membrane + (d)':dict(mem='plus25',dmode='edge'),'new membrane, off':dict(mem='plus25',drill='off',vs='avg')}
def W(q):
    t,n,kw=q; c=case('roof',n); c['F']=c['F']*(t/.25)**1; c['t']=t; _,u=solve(c,port_K(c,**kw),full=True); return c['F']@u
if __name__=='__main__':
    T=(.25,.025,.0025); jobs=[(t,64,V['new membrane, off']) for t in T]+[(t,48,V['new membrane, off']) for t in T]+[(t,n,kw) for t in T for kw in V.values() for n in (4,8,16,32)]
    with Pool(6) as P: r=P.map(W,jobs,chunksize=1)
    for i,t in enumerate(T):
        ref=r[i]; print('t/L = %g   (reference N=64; N=48 differs %.1e)'%(t/25,r[3+i]/ref-1)); k0=6+i*len(V)*4
        for a in ('MITC4','MITC4/D','MITC4+/D'): print('   published %-22s'%a,*['%6.2f'%v for v in PUB[a,t]])
        for j,n in enumerate(V): print('   %-32s'%n,*['%6.2f'%np.log10(abs(1-r[k0+4*j+m]/ref)) for m in range(4)],'  W/Wref',*['%.3f'%(r[k0+4*j+m]/ref) for m in range(4)])
