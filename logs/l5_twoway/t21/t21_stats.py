import csv,os,sys
import numpy as np
p=sys.argv[1]
rows=list(csv.DictReader(open(p)))
t=np.array([float(r["Time [s]"]) for r in rows]);m=np.array([float(r["Max Disp [m]"]) for r in rows]);tp=np.array([float(r["Tip Disp Y [m]"]) for r in rows]);tm=np.array([float(r["Tip Disp Mag [m]"]) for r in rows])
print(len(rows),t[-1],"max Max Disp",m.max(),"at",t[m.argmax()],"max |tipY|",abs(tp).max(),"min tipY",tp.min(),"max tipmag",tm.max(),"ratio Max/TipMag max",(m/tm)[t>1].max(), "nonfinite",(~np.isfinite(m)).sum())
for a in [0,5,10,15,20,25,29]:
    s=(t>=a)&(t<a+1); print(a,"tipY min/max",round(tp[s].min(),3),round(tp[s].max(),3),"maxdisp",round(m[s].max(),3))
