"""Summary of logs/l3v2/p7f/read.json: read-ring node count and twist deviation per strip, skipped rings (S38 step 2)."""
import json, numpy as np
d=json.load(open('logs/l3v2/p7f/read.json'))
mn,wf=d['realisations']['min_norm']['strips'],d['realisations']['wall_flow']['strips']
print("strip nrings n_read n_med | g_read | dev_read_WF dev_read_MN (read ring minus median twist of rings with n==n_med) | skipped (g:n:cond) | wmax/wmed_WF")
for k in list(range(36,53))+[24,30]:
    R=wf[k]['rings']; M=mn[k]['rings']
    ns=np.array([r['n_nodes'] for r in R]); nm=int(np.median(ns))
    ok=[i for i,r in enumerate(R) if r['n_nodes']==nm and not r['skipped'] and r['twist_deg'] is not None]
    mw=np.median([R[i]['twist_deg'] for i in ok]); mm=np.median([M[i]['twist_deg'] for i in ok])
    gr=[i for i,r in enumerate(R) if r['is_read_ring']][0]
    sk=[f"{r['g']}:{r['n_nodes']}:{r['cond'][:3]}" for r in R if r['skipped']]
    wa=[r.get('w_realisable',0) for r in R]; 
    print(f"{k:3d} {len(R):2d} {R[gr]['n_nodes']:3d} {nm:3d} | {gr:2d} | {R[gr]['twist_deg']-mw:+7.3f} {M[gr]['twist_deg']-mm:+7.3f} | {sk} | {max(wa)/np.median([w for w in wa if w>0]):.2f}")
# all-strip count: read ring n != median n
c=0; tot=0
for k in range(53):
    R=wf[k]['rings']
    if not R: continue
    ns=[r['n_nodes'] for r in R]; nm=int(np.median(ns)); gr=[r for r in R if r['is_read_ring']]
    if gr and gr[0]['n_nodes']!=nm: c+=1
    tot+=1
print("strips whose read ring node count != strip median:",c,"of",tot)
