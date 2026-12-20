import numpy as np
lam=np.array([1.525046730149584,1.4720945255204925,1.4012646798897175])
nc=np.array([9.739950659981687,15.343145312127675,20.463219998248817])
ns=np.array([33.8,47.1,94.3])
ns_conv=np.array([35.121,46.329,122.680])
for tag,n_s in (("effective rows",ns),("stored convention",ns_conv)):
    print("==",tag,"refinement vs N20: chord",nc/nc[0],"span",n_s/n_s[0])
    for p in (1.0,2.0):
        M=np.c_[np.ones(3),nc**-p,n_s**-p]; sol=np.linalg.solve(M,lam)
        print(f" joint exact p={p}: L={sol[0]:.4f} a_c={sol[1]:.3f} b_s={sol[2]:.3f} (a h_c-term at N20 {sol[1]*nc[0]**-p:.4f}, b h_s-term at N20 {sol[2]*n_s[0]**-p:.4f})")
        # predicted N40 contribution split
    # geometric mean s and p=2 least squares (1 dof)
    s=np.sqrt((nc/nc[0])*(n_s/n_s[0]))
    for p in (2.0,):
        A=np.c_[np.ones(3),s**-p]; sol=np.linalg.lstsq(A,lam,rcond=None)[0]; r=lam-A@sol
        print(f" gm s_eff {s.round(3)} p={p}: L={sol[0]:.4f} resid%={(r/lam*100).round(2)}")
    # single direction free p exact
    for nm,n in (("chord",nc),("span",n_s)):
        from scipy.optimize import brentq
        f=lambda p:(lam[0]-lam[1])*(n[1]**-p-n[2]**-p)-(lam[1]-lam[2])*(n[0]**-p-n[1]**-p)
        ps=np.linspace(0.05,8,800); fv=[f(p) for p in ps]
        roots=[brentq(f,ps[i],ps[i+1]) for i in range(len(ps)-1) if fv[i]*fv[i+1]<0]
        for r in roots:
            a=(lam[0]-lam[1])/(n[0]**-r-n[1]**-r); L=lam[0]-a*n[0]**-r; print(f"  {nm}-only exact: p={r:.2f} L={L:.4f}")
        if not roots: print(f"  {nm}-only: no p in (0.05,8) fits (steps ratio d1/d2={(lam[0]-lam[1])/(lam[1]-lam[2]):.3f}; chord-only n-ratios imply ratio {(n[0]**-2-n[1]**-2)/(n[1]**-2-n[2]**-2):.3f} at p=2)")
    # what d2/d1 would p=2 predict for several weightings
    for w in (0,0.25,0.5,0.75,1):
        s=(nc/nc[0])**w*(n_s/n_s[0])**(1-w); x=s**-2.0
        print(f"  weight on chord w={w}: predicted d2/d1 at p=2 = {(x[1]-x[2])/(x[0]-x[1]):.3f}   (measured {(lam[1]-lam[2])/(lam[0]-lam[1]):.3f})")
