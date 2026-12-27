import csv,os,sys
import numpy as np
p=sys.argv[1]
rows=list(csv.DictReader(open(p)))
st=np.array([int(r["Step"]) for r in rows]);m=np.array([float(r["Max Disp [m]"]) for r in rows]);tp=np.array([float(r["Tip Disp Mag [m]"]) for r in rows])
for a,b in[(1262,1285),(1285,1300),(1300,1308)]:
    s=(st>=a)&(st<=b); k=np.polyfit(st[s]*0.01,np.log(m[s]),1)[0]; print(a,b,"Max Disp growth /s",round(k,2))
for i in [100,300,449,451,453,455,460,480,600,900,1100,1240,1248,1250,1252,1255,1258,1260,1262,1265,1270]:
    print(st[i],round(m[i],2),round(tp[i],2),round(m[i]/tp[i],4))
