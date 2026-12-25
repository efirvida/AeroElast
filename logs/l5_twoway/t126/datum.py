import sys, numpy as np
R="/scratch/leahk/eduardo.donestevez/fem-shell"; sys.path[:0]=[R+"/tools",R]
import l5tw_t112 as T112
for n in ("N20_S20","N30_S30"):
    g=np.load(f"{R}/logs/l5_twoway/t125/fields/geo_{n}_base.npz"); X,s,z=g["X"],g["span"],g["z"]
    c=g["conn"][~g["is_web"]]; skin=np.unique(c[c>=0]); h=X@s; off=(h-z).mean()
    k=skin[np.argmin(h[skin])]; root=skin[z[skin]<0.2]
    print(n,"off",off,"HUB(1-cos4)",T112.HUB*(1-np.cos(np.radians(4))),"skin span min",h[skin].min(),"blade z of that node",z[k],"X",X[k],"root nodes z range",z[root].min(),z[root].max(),"predicted offset",h[skin].min()-off)
    sel=np.argsort(z[skin])[:8]; print("  lowest skin nodes, blade z:",np.round(z[skin][sel],5),"n skin nodes z<0:",(z[skin]<0).sum())
