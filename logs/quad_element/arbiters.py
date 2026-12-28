from quadlib import *
import quadlib as q, subprocess, tempfile, shutil
from tests.support.ccx_io import run_ccx
from tests.conftest import ccx_bin_or_skip
from tests.support.ccx_surface import read_dat_displacements
OUT=Path(__file__).parent/'ccx'; OUT.mkdir(exist_ok=True); CCX=ccx_bin_or_skip()
def ccx(c,etype,drop_drill):
    """same nodes, nodal load, BCs. drop_drill: remove the rotation about the shell normal-ish axis (S8R test docstring)"""
    X=c['X']; fix=set(c['fix'])
    if drop_drill:   # z=0: rz-plane sym keep only ry?  keep one bending rotation: rows as in test_scordelis_lo_calculix (dof 4 at z=0, 6 at y=0)
        for i,x in enumerate(X):
            if abs(x[2])<1e-6: fix.discard(6*i+4)
            if abs(x[1])<1e-6: fix.discard(6*i+3)
            if abs(x[2]-X[:,2].max())<1e-6: fix.discard(6*i+5)
    L=['*NODE']+['%d, %.12e, %.12e, %.12e'%(i+1,*x) for i,x in enumerate(X)]+['*ELEMENT, TYPE=%s, ELSET=S'%etype]
    L+=['%d, '%(e+1)+', '.join(str(i+1) for i in w) for e,w in enumerate(c['conn'])]
    L+=['*MATERIAL, NAME=M','*ELASTIC','%g, %g'%(c['mat'].E,c['mat'].nu),'*SHELL SECTION, ELSET=S, MATERIAL=M','%g'%c['t'],'*BOUNDARY']
    L+=['%d, %d, %d'%(d//6+1,d%6+1,d%6+1) for d in sorted(fix)]+['*STEP','*STATIC','*CLOAD']
    L+=['%d, %d, %.12e'%(d//6+1,d%6+1,f) for d,f in enumerate(c['F']) if f]
    L+=['*NSET, NSET=P',str(c['out']//6+1),'*NODE PRINT, NSET=P','U','*END STEP']
    p=OUT/('%s_%s_%d_%d.inp'%(c['problem'],etype,c['n'],drop_drill)); p.write_text('\n'.join(L)+'\n'); r=run_ccx(p,CCX)
    try: return abs(read_dat_displacements(p.with_suffix('.dat'))[c['out']//6+1][0])/c['ref']
    except Exception as e: return float('nan')
for p in ('roof','cyl'):
    for et in ('S4','S4R'):
        for dd in (True,False): print(p,'ccx',et,'one rotation per symmetry plane' if dd else 'all listed BC',*['%.4f'%ccx(case(p,n),et,dd) for n in (4,8,16,32)],flush=True)
    print(p,'quad split into our triangles',*['%.4f'%solve(c,rust_K(c)) for c in (case(p,n,tri=True) for n in (4,8,16))])
# roof: BC and load variants on code element and on drill-off element
for nme,kw in {'code':{},'drill off':dict(drill='off',vs='avg')}.items():
    for n in (4,8):
        c=case('roof',n); K=port_K(c,**kw); X=c['X']; row={}
        f=set(c['fix']); row['base']=solve(c,K)
        row['no rz at diaphragm']=solve(c,K,fix=sorted(f-{6*i+5 for i,x in enumerate(X) if abs(x[2]-25)<1e-6 and x[1]>1e-6}))
        g=f-{6*i+3 for i,x in enumerate(X) if abs(x[2])<1e-6 and x[1]>1e-6}; row['no rx at z=0']=solve(c,K,fix=sorted(g))
        A=25*np.radians(40)*25*.25*360; row['true-area load']=solve(c,K,F=c['F']*A/-c['F'].sum())
        print('roof',nme,n,{a:round(b,4) for a,b in row.items()})
# drill strain energy share and thickness dependence of the loss (code / drill off)
print('\nroof geometry, ratio code / drill-off against thickness and N')
import copy
for t in (2.5,.25,.025):
    r=[]
    for n in (4,8,16):
        c=case('roof',n); c['t']=t; r.append(solve(c,port_K(c))/solve(c,port_K(c,drill='off',vs='avg')))
    print(' t',t,*['%.4f'%a for a in r])
