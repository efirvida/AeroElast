from quadlib import *
V={'port of code (avg bending, elem shear)':{},
 'consistent avg directors in shear':dict(vs='avg'),
 'elem directors':dict(vb='elem'),
 'exact directors':dict(vb='exact',vs='exact'),
 'drill strain x0.1':dict(dscale=.1),'drill strain x0.01':dict(dscale=.01),'drill x10':dict(dscale=10.),
 'drill off':dict(drill='off'),
 'drill off, avg everywhere':dict(vs='avg',drill='off'),
 'drill off, exact':dict(vb='exact',vs='exact',drill='off'),
 'drill off, elem':dict(vb='elem',drill='off'),
 'bilinear membrane':dict(mem='bil'),
 'plain MITC4: bil, drill off, exact':dict(vb='exact',vs='exact',drill='off',mem='bil'),
 'plain MITC4, avg':dict(vs='avg',drill='off',mem='bil')}
for p in ('roof','cyl'):
  for dist in (False,True):
    cs=[case(p,n,dist) for n in (4,8,16)]
    print(p,'distorted' if dist else 'regular','  rust:',*['%.4f'%solve(c,rust_K(c)) for c in cs],
      ' port K diff %.1e'%(abs(port_K(cs[0])-rust_K(cs[0])).max()/abs(rust_K(cs[0])).max()))
    for nme,kw in V.items(): print('  %-42s'%nme,*['%.4f'%solve(c,port_K(c,**kw)) for c in cs],flush=True)
