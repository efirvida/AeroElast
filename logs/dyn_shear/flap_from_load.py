import re,numpy as np,io,contextlib,runpy,sys
sys.argv=['x','n20']
with contextlib.redirect_stdout(io.StringIO()): g=runpy.run_path('logs/dyn_shear/strip_gap.py')
O,F,r,w=g['O'],g['F'],g['rg'],g['w']; R=120.97
import json; b=json.load(open('logs/beam_increment/result.json'))
# influence of a unit flap load at r on the tip flap: uniform cantilever, and one with stiffness falling outboard (EI ~ (1-x)^3+.01)
x=(r-3.97)/(R-3.97); infl={'uniform':x**2*(3-x)}
s=np.linspace(0,1,2001); EI=(1-s)**3+.01; infl['tapered']=np.array([np.trapezoid(np.where(s<a,(1-s)*(a-s)/EI,0),s) for a in x])
for k,i in infl.items():
    a,c=[np.sum(X['Np'][1]*i*w) for X in (O,F)]; print(k,'tip flap ours/OpenFAST from the load alone',abs(a/c),np.degrees(np.angle(a/c)))
z=np.array(b['z']); print('linear/nonlinear flap at .986R same load',np.interp(115.36,z,b['linear']['flap'])/np.interp(115.36,z,b['nonlinear']['flap']))
