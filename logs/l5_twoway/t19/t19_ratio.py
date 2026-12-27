import csv,sys
import numpy as np
rows=list(csv.DictReader(open(sys.argv[1])))
st=np.array([int(r["Step"]) for r in rows]);t=np.array([float(r["Time [s]"]) for r in rows]);m=np.array([float(r["Max Disp [m]"]) for r in rows]);tm=np.array([float(r["Tip Disp Mag [m]"]) for r in rows])
r=m/tm; i=np.argsort(-r*(t>1))[:3]; print([(int(st[k]),round(r[k],4),round(tm[k],3)) for k in i])
for c in (456,1934): s=(st>=c-3)&(st<=c+40); print(c,"max ratio",r[s].max().round(4),"max Maxdisp",m[s].max().round(2))
for k in range(1930,2200,15):
    j=np.where(st==k)[0][0]; print(k,round(r[j],4),round(m[j],2))
print("after 2200: max ratio",r[st>2200].max().round(4), "after 2500", r[st>2500].max().round(4))
