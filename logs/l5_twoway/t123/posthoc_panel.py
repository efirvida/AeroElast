import sys,json
sys.path.insert(0,'tools')
import numpy as np
import l5tw_t123_read as R, l5tw_t123 as T
out={'panel':{},'strain':{},'modes':{}}
for n in T.MESHES:
    m=R.Mesh(n)
    for z in (94.,95.,95.5,96.5,R.Z95R,112.):
        c=T.cut_operator(m.X,m.skin,m.span,z+m.off); fr=T.cut_regions(c,m.X,m.web,m.span,z+m.off)
        for p in ('te_suction','te_pressure'):
            s=fr['region']==p; h=1e3*m.g['h'][m.skin_el[c['el'][s]]]; f=1e3*m.g['foam'][m.skin_el[c['el'][s]]]; w=c['w'][s]
            out['panel'][f'{n} {z:.2f} {p}']=[float(w.sum()),float((w*h).sum()/w.sum()),float(((w*h**3).sum()/w.sum())**(1/3)),float((w*f).sum()/w.sum()),int(s.sum()//2)]
    if n in R.PAIR:
        for ld,op in (('L1','K'),):
            U=m.field('base',ld,op)[:,:3]
            for z in (80.,90.,95.,100.,105.,110.,112.):
                e=[]
                for q in (z-1,z+1):
                    c=T.cut_operator(m.X,m.skin,m.span,q+m.off); fr=T.cut_regions(c,m.X,m.web,m.span,q+m.off)
                    if fr is None: e=None;break
                    u=((1-c['t'])[:,None]*U[c['a']]+c['t'][:,None]*U[c['b']])@m.span
                    s=fr['region']=='cap'; y=c['y']; my=np.average(y[s],weights=c['w'][s])
                    e.append([np.average(u[s&g],weights=c['w'][s&g]) for g in (y>my,y<my)])
                if e: out['strain'][f'{n} {z}']=[float(v)*1e6 for v in (np.array(e[1])-np.array(e[0]))/2.0]
for n in R.PAIR:
  for v in ('base','F1'):
    d=json.load(open(T.OUT/f'eig_{n}_{v}_aero.json'))
    x=np.load(T.OUT/f'fields/modes_{n}_{v}_aero.npz')
    g=np.load(T.OUT/f'fields/geo_{n}_{v}.npz')
    j=T.match(x['X'],g['X'])
    y=g['X'][:,1]
    for tag,ms in d['sets'].items():
        L=[]
        for i,q in enumerate(ms):
            if q['nu']>=0: continue
            t=(x[tag][i][j]**2).sum(1); k=int(np.argmax(t)); near=(abs(g['z']-g['z'][k])<.3)&~np.isin(g['region'],['web'])
            L.append((round(-1/q['nu'],4),round(float(g['z'][k]),1),q['region'],'suction' if y[k]>np.median(y[near]) else 'pressure',round(float(g['pos'][k]),2)))
        out['modes'][f'{n} {v} {tag}']=L
json.dump(out,open(T.OUT/'posthoc.json','w'),indent=1)
for k,v in out['panel'].items():
    if 'suction' in k: print(k,np.round(v,3).tolist())
for k,v in out['strain'].items(): print(k,np.round(v).tolist())
for k,v in out['modes'].items(): print(k,v)
