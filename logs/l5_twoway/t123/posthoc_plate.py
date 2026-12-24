import yaml,sys
sys.path.insert(0,'tools')
import l5tw_t123 as T
d=yaml.load(open('tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml'),Loader=yaml.CLoader)
for m in d['materials']:
    if 'triax' in m['name'].lower(): print(m['name'],m['E'],m.get('nu')); E=m['E'][1]; n12=m['nu'][0]; n21=n12*E/m['E'][0]
for h,b in ((4.8e-3,1.47),(3e-3,.95)):
    A=E*h/(1-n12*n21); D=A*h*h/12
    for c in (False,True): print(h,b,'clamped' if c else 'simply supported',T.strip_deflection(1200.,b,D,A,c))
