import sys,os,json,numpy as np
sys.path[:0]=['.','tools']
from tools import dynshear_read as rd
S=os.environ['SCRATCH'];L={k:rd.read_openfast(f'{S}/dyn_shear/of/flex_{k}_ua0_mu6/deck/run.out') for k in 'us'}
h={}
for k,(t,p,l,d) in L.items(): m=rd.window(t,2); h[k]=rd.harmonics(p[m],l['edge'][m],4)[1][0]
e=h['s']-h['u'];print('of tip edge',abs(e),np.degrees(np.angle(e)))
# our edge at .986R, amplitude 0.3057, phase = OpenFAST (same place) - 8.907 deg
json.dump({'flap':[1.8732,-37.28],'edge':[0.3057,float(np.degrees(np.angle(e)))-8.907]},open('logs/dyn_shear/replay_tip.json','w'))
