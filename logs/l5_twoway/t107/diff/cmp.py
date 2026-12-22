import numpy as np, os
d=os.environ['SCRATCH']+'/tmp/l5_t107/diff/'
a=np.load(d+'head.npz'); b=np.load(d+'work.npz')
assert set(a.files)==set(b.files)
bad=[k for k in a.files if not np.array_equal(a[k],b[k])]
print("arrays compared", len(a.files), "differing", bad)
