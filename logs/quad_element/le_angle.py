from quadlib import *
from tests.support.v2_blade import build_v2_blade, load_raw, _inset
r=load_raw(chord_divisions=20,generate=False); x=_inset(r); sk=[k for k,el in enumerate(r['elements']) if r['surfaces'][k]=='skin' and (el>=0).all()]
s1=r['params'][sk][:,:,1]; print('chordwise parameter range',np.nanmin(s1),np.nanmax(s1))
lay=json=None; ed={}
for k in sk:
    el=r['elements'][k]; n=unit(np.cross(x[el[2]]-x[el[0]],x[el[3]]-x[el[1]]))
    for a in range(4):
        b=(a+1)%4; p=r['params'][k]; ed.setdefault(tuple(sorted((el[a],el[b]))),[]).append((n,.5*(p[a,1]+p[b,1]),.5*(p[a,0]+p[b,0]),abs(p[a,0]-p[b,0]),np.linalg.norm(x[el[a]]-x[el[b]]),abs(x[el[a],2]-x[el[b],2]),abs(2*r['offsets'][k])))
T=np.array([(np.degrees(np.arccos(np.clip(l[0][0]@l[1][0],-1,1))),l[0][1],l[0][2],l[0][4],min(l[0][6],l[1][6])) for l in ed.values() if len(l)==2 and l[0][5]>.7*l[0][4]])
# LE = largest-curvature region away from the TE: search the parameter bin with the largest angle in the middle half
for a,b in ((.05,.2),(.2,.4),(.4,.6),(.6,.8),(.8,.99)):
    m=(T[:,2]>=a)&(T[:,2]<b); q=T[m]; mid=q[(q[:,1]>.45)&(q[:,1]<.55)]; g=np.radians(mid[:,0])*mid[:,3]/mid[:,4]; 
    print('eta %.2f-%.2f  LE band s 0.45-0.55: angle median %.1f p90 %.1f max %.1f  angle*L/h median %.2f p90 %.2f (n %d); s 0.1-0.4 and 0.6-0.9: median %.1f'%(a,b,*np.percentile(mid[:,0],(50,90,100)),*np.percentile(g,(50,90)),len(mid),np.median(q[((q[:,1]>.1)&(q[:,1]<.4))|((q[:,1]>.6)&(q[:,1]<.9)),0])))
for n in (4,8,16,32): print('roof N',n,'angle',40/n,'angle*L/h %.2f'%(np.radians(40/n)*25/n/.25))
