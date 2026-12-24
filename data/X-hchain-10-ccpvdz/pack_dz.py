"""pack_dz.py STATE.npz OUT.msgpack: parameter file of hdz_mps.py from export_so.py's state."""
import sys, numpy as np, flax
z = np.load(sys.argv[1]); meta, data, n, Ne = z['meta'], z['data'], int(z['n']), int(z['N'])
z0 = int(abs(meta[:, 3]).max()); D = int(meta[:, 5:].max())
at = np.zeros((2*n, 2, Ne+1, 2*z0+1, 4, 3), np.int32); o = 0
for m in meta: at[m[0], m[1], m[2], m[3]+z0, m[4]] = o, m[5], m[6]; o += int(m[5])*int(m[6])
assert o == len(data)
V = z['eri']; p, q = np.tril_indices(n); W = V[p, q][:, p, q]; a, b = np.tril_indices(len(p))
tree = dict(A=data, at=at, D=np.zeros(D, np.int8), sym=z['sym'].astype(np.int32), h=z['h'], V=W[a, b], e0=np.array(float(z['e0'])))
open(sys.argv[2], 'wb').write(flax.serialization.msgpack_serialize({'params': tree}))
print('largest block', D, 'numbers', len(data), 'MB', sum(v.nbytes for v in tree.values())/1e6)
