import subprocess, re, sys
files = ["docs/validation_cross_model.md","odd/tasks/l3-outboard-section-stiffness.md","odd/tasks/l3-v2-closure.md","odd/tasks/l3-closure.md","odd/tasks/l5-causal-study.md","odd/tasks/l5-two-way.md","docs/validation/contract.yaml","docs/validation/rows/34-blade_s7_torsion.yaml","logs/sonata_style0/t8/REPORT.md"]
for f in files:
    d = subprocess.check_output(["git","diff","-U0","--",f]).decode()
    old, new = [], []
    res = []
    for l in d.split("\n"):
        if l.startswith("---") or l.startswith("+++") or l.startswith("@@"):
            if l.startswith("@@") and (old or new):
                res.append((old,new)); old,new=[],[]
            continue
        if l.startswith("-"): old.append(l[1:])
        elif l.startswith("+"): new.append(l[1:])
    res.append((old,new))
    status=[]
    for o,n in res:
        if not o: status.append(f"pure-add({len(n)})"); continue
        ok = len(o)==len(n) and all(any(b.startswith(a[:k]) and b.endswith(a[k:]) and len(b)>=len(a) for k in range(len(a)+1)) for a,b in zip(o,n))
        status.append("old-kept-insertion" if ok else f"CHECK({len(o)}old/{len(n)}new)")
    print(f, status)
