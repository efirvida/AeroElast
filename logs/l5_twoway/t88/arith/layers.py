import yaml, numpy as np
y=yaml.safe_load(open("tests/IEA15MW/reference/upstream/IEA-15-240-RWT.yaml"))
b=y["components"]["blade"]["structure"]
print(b.keys())
for L in b["layers"]:
    nm=L["name"]
    def at(key,eta):
        v=L.get(key)
        if v is None: return None
        if "grid" in v: return float(np.interp(eta,v["grid"],v["values"]))
        return v
    s=L.get("start_nd_arc"); e=L.get("end_nd_arc"); w=L.get("width")
    def f(v,eta):
        if v is None: return None
        if isinstance(v,dict) and "grid" in v: return round(float(np.interp(eta,v["grid"],v["values"])),5)
        return v
    th=L.get("thickness")
    print(nm, "web" if "web" in L else "", "start",f(s,0.82),"end",f(e,0.82),"w",f(w,0.82), "th",f(th,0.82), "anch" , {k:L[k] for k in L if "anchor" in k or "fixed" in k or "rotation" in k and False})
