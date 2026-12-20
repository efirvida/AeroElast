# T88: plate-law (T60 README R.2 tension+shear errors at s=1,2,4,8) applied to the effective refinement of the te_95 lobe; K-only amplitudes per load; pre-stress N_sc medians (t39 buckling_n*.json). Stored numbers typed from result.json / patch_*.json / t39.
import numpy as np
err={1:10.82,2:2.49,4:0.595,8:0.130}
ks=np.array(sorted(err)); es=np.array([err[k] for k in ks])
print("observed orders of the plate error",[round(float(np.log(es[i]/es[i+1])/np.log(2)),3) for i in range(3)])
p=2.12; e=lambda s: 10.82*s**-p
lam=np.array([1.525046730149584,1.4720945255204925,1.4012646798897175])
for tag,s in (("gm effective rows",np.array([1,1.482,2.421])),("gm stored convention",np.array([1,1.442,2.709])),("N/20 uniform",np.array([1,1.5,2.0])),("chord only",np.array([1,1.575,2.101])),("span effective only",np.array([1,1.393,2.790]))):
    l=(1+e(s)/100); r=l/l[0]*lam[0]
    print(tag,"law series scaled to N20:",r.round(4),"steps %",(100*(r[1:]/r[:-1]-1)).round(2),"total",round(100*(r[2]/r[0]-1),2),"| measured steps -3.47 -4.81 total",round(100*(lam[2]/lam[0]-1),2),"| implied limit per point",(lam/l).round(4))
print("N_sc = sigma_sc*h kN/m, te region z 92-96, N20/N30/N40:",0.37744014125404024*5.36706490742,0.3476389742111733*5.64165975895,0.36825438256824766*5.308010504485001)
F=np.array([7389.672,7410.971,7497.478]); A=np.array([166.5137,169.7511,175.6005]); Ae=np.array([384.623,413.612,470.402])
print("load resultant N",F,"steps %",(100*np.diff(F)/F[:-1]).round(2))
print("A_K/F mm/kN",(A/F*1e3).round(3),"steps %",(100*np.diff(A/F)/(A/F)[:-1]).round(2),"A_Keff/F",(Ae/F*1e3).round(3),(100*np.diff(Ae/F)/(Ae/F)[:-1]).round(2))
amp=lambda l:1/(1-1/l); a=np.array([amp(l) for l in lam]); print("A_Keff/A_K",(Ae/A).round(3),"amplifier",a.round(3),"ratio",((Ae/A)/a).round(3))
print("tip_skin amplifier N20,N30,N40",[round(amp(l),3) for l in (1.3101654756566583,1.24446697004746,1.1891522634784792)])
print("sqrt(lambda_web_end N40)",np.sqrt(0.5992459199442687))
