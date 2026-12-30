import json,os,re,numpy as np
from pathlib import Path
from PIL import Image
S=Path(os.environ['SCRATCH']); run=S/'task47/flex'
m=re.search(r'"([^"]+)"\s+ADBlFile\(1\)',(run/'AeroDyn15.dat').read_text()); rows=[]
for l in (run/m.group(1)).read_text(errors='ignore').splitlines():
    v=l.split()
    try: rows.append([float(x) for x in v[:7]])
    except ValueError: continue
rows=np.array([x for x in rows if len(x)==7]); print('stations',len(rows),rows[-1,0])
r=rows[:,0]+3.97; f=json.loads(Path('logs/task47/openfast.json').read_text())['cases']['flex']; tw=np.array(f['elastic_twist_deg']); assert len(tw)==len(r)
a=np.asarray(Image.open(S/'tmp/lit/zen/f35_2.png').convert('RGB')).astype(int)
def curve(c,x):
    px=224.5+x*(1962.5-224.5)/125; P=[]
    for k in range(int(px)-30,int(px)+31):
        ys=np.where(abs(a[215:1790,k]-c).max(1)<40)[0]+215
        if len(ys): P.append((k,ys.mean()))
    P=np.array(P); return -1+(696.5-np.polyval(np.polyfit(P[:,0]-px,P[:,1],1),0))/494
print('r  OpenFAST(ours) IWES NREL | ours-IWES ours-NREL'); out=[]
for x in (60,65,70,80,90,100,110,115,118):
    t,i,n=float(np.interp(x,r,tw)),curve((205,11,188),x),curve((255,165,0),x); out.append([x,t,i,n]); print(x,*(round(float(v),3) for v in (t,i,n)),'|',round(float(t-i),3),round(float(t-n),3))
Path('logs/task47/gate.json').write_text(json.dumps({'columns':['r_m','openfast_0R','IWES_BeamDyn','NREL_BeamDyn'],'deg':[[float(v) for v in q] for q in out]},indent=1)+'\n')
