import yaml, numpy as np
y=yaml.safe_load(open("tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"))
A=y["components"]["blade"]["structure"]["anchors"]
print(type(A), len(A))
rows={}
etas=[0.70,0.74,0.78,0.80,0.82,0.85,0.9,0.95]
for a in A:
    nm=a["name"]
    for h in ("start_nd_arc","end_nd_arc","width","offset_y_pa","midpoint_nd_arc"):
        v=a.get(h)
        if v is None: continue
        if isinstance(v,dict) and "grid" in v:
            vals=[float(np.interp(e,v["grid"],v["values"])) for e in etas]
            rows[(nm,h)]=vals
        else:
            rows[(nm,h)]=("ref",v)
for k,v in rows.items():
    print(k, [round(x,5) for x in v] if isinstance(v,list) else v)
