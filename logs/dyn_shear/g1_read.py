import sys,os,json; sys.path.insert(0,'.')
import numpy as np
from tools import dynshear_read as rd
S=os.environ['SCRATCH']+'/dyn_shear/of/'
R={}
for n in ('rig_u','rig_s','rig_u_ua0','rig_s_ua0','flex_u','flex_s','flex_u_dt005','flex_s_dt005','flex_u_mu6','flex_s_mu6'):
    t,p,s,d=rd.read_openfast(S+n+'/deck/run.out')
    if n=='rig_u':
        for k in('thrust','thrust_z_plus'): 
            pass
        # frame check: sum of three blades' coned resultants vs hub
        import itertools
        print('mean 3*blade thrust minus/plus vs rotor:',3*s['thrust'][-300:].mean(),3*s['thrust_z_plus'][-300:].mean(),s['rotor_thrust'][-300:].mean(),' torque 3x',3*s['torque'][-300:].mean(),s['rotor_torque'][-300:].mean())
        print('azimuth start',np.degrees(p[0]),'psi-omega t',np.degrees(p[-1]-p[0]-rd.OMEGA*(t[-1]-t[0])))
    R[n]=rd.reading(t,p,s)
f=lambda z:f"{abs(z):.5g} @ {np.degrees(np.angle(z)):.2f}"
for n,r in R.items(): print(n,{k:(f"{r[k]['mean']:.5g}",f(r[k]['h'][0]),f"{r[k]['drift']:.0e}") for k in('torque','thrust','flap','edge')})
def D(a,b,q): return R[b][q]['h'][0]-R[a][q]['h'][0]
o=json.load(open('logs/dyn_shear/rigid_ours.json'))
od=lambda q:(complex(o['shear'][q]['re'][0],o['shear'][q]['im'][0])-complex(o['uniform'][q]['re'][0],o['uniform'][q]['im'][0]))
for q in('torque','thrust'):
    for lab,a,b in(('UA3','rig_u','rig_s'),('UA0','rig_u_ua0','rig_s_ua0')):
        c=rd.compare(od(q),D(a,b,q)); print('G1',q,lab,'ours',f(od(q)),'OF',f(D(a,b,q)),c)
    u=complex(o['uniform'][q]['re'][0],o['uniform'][q]['im'][0]); print('   tilt 1P alone ours',f(u),'OF UA3',f(R['rig_u'][q]['h'][0]),'UA0',f(R['rig_u_ua0'][q]['h'][0]))
    print('   mean ours/OF uniform',o['uniform'][q]['mean']/R['rig_u'][q]['mean']-1,'shear',o['shear'][q]['mean']/R['rig_s'][q]['mean']-1)
for q in('torque','thrust','flap','edge'):
    print('flex',q,f(D('flex_u','flex_s',q)),'| dt005',rd.compare(D('flex_u_dt005','flex_s_dt005',q),D('flex_u','flex_s',q)),'| mu6',rd.compare(D('flex_u_mu6','flex_s_mu6',q),D('flex_u','flex_s',q)))
