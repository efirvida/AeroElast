import csv,sys
import numpy as np
rows=list(csv.DictReader(open(sys.argv[1])))
st=np.array([int(r["Step"]) for r in rows]);m=np.array([float(r["Max Disp [m]"]) for r in rows]);tm=np.array([float(r["Tip Disp Mag [m]"]) for r in rows]);r=m/tm
for a,b in [(10,449),(451,1390),(1392,2170),(2171,2176),(2177,2181)]:
    s=(st>=a)&(st<=b); print(a,b,"max Max/TipMag",r[s].max().round(4),"max MaxDisp",m[s].max().round(2))
