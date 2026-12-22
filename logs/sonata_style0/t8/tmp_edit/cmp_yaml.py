import subprocess, yaml, sys
def walk(a, b, path, out):
    if type(a) != type(b): out.append(path); return
    if isinstance(a, dict):
        for k in set(a) | set(b):
            if k not in a or k not in b: out.append(path + "/" + str(k)); continue
            walk(a[k], b[k], path + "/" + str(k), out)
    elif isinstance(a, list):
        if len(a) != len(b): out.append(path + "[len]"); return
        for i, (x, y) in enumerate(zip(a, b)): walk(x, y, f"{path}[{i}]", out)
    elif a != b: out.append(path)
for f in sys.argv[1:]:
    old = yaml.safe_load(subprocess.check_output(["git", "show", "HEAD:" + f]))
    new = yaml.safe_load(open(f))
    out = []; walk(old, new, "", out); print(f, "differs at:", out)
    # the old note must be a prefix-preserved substring
