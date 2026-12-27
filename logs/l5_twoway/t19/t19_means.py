import csv,os,sys
import numpy as np
S=os.path.expandvars("$SCRATCH/l5_twoway/")
for tag,run,t0,t1 in [("r0","t18/r0-11777893",6.0,29.6),("r2","t18/r2-11777904",6.0,29.4),("s_05","t19/s_05-11778162",6.0,28.3),("s_05 full 6-30","t19/s_05-11778162",6.0,30.0),("r0 6-28.3","t18/r0-11777893",6.0,28.3),("s_m1","t19/s_m1-11778160",2.0,12.6)]:
    rows=list(csv.DictReader(open(S+run+"/bem_fsi_results/bem_report.csv")))
    t=np.array([float(r["Time [s]"]) for r in rows]);sel=(t>=t0)&(t<=t1)
    out=[]
    for c in ["Tip Disp Y [m]","Torque [N.m]","Thrust [N]","Power [W]"]:
        y=np.array([float(r[c]) for r in rows])[sel]; ok=np.isfinite(y)
        out.append(f"{c.split()[0]} {y[ok].mean():.4g} (n={ok.sum()}/{len(y)}, sd {y[ok].std():.3g})")
    print(tag,t0,t1,"|"," | ".join(out))
