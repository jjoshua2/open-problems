"""test_cpp.py INSTANCE SUM.npz SUM.msgpack CONFIGS.npy k: C++ sum against the flax sum: log psi, sign, energy, groups; also far from the state's weight"""
import sys, json, numpy as np, jax, flax; jax.config.update('jax_enable_x64', True); sys.path[:0] = ['.', '..', '/home/claude/verifier']
from tj import Hub; import tj_sym as H; from qrec_verify import tj as VT
I = json.load(open(sys.argv[1])); S = Hub(sys.argv[2], I['params']['J']); n = S.n; v = flax.serialization.msgpack_restore(open(sys.argv[3], 'rb').read()); k = int(sys.argv[5]); x = np.load(sys.argv[4])[:k].astype(np.int8)
r = np.random.default_rng(1); y = x.copy()
for c in y[k//2:]: g = r.permutation(n); c[:n], c[n:] = c[:n][g], c[n:][g]                                   # half the rows at random
m = H.build_model(I); a = np.asarray(jax.jit(m.apply)(v, y)); l, s = S.logpsi(y); print('log psi', abs(a.real-l).max(), 'sign', abs(np.cos(a.imag)-s).max(), 'lowest', l.min(), flush=True)
xp, mel = (np.asarray(q) for q in VT.build(I)[1].get_conn_padded(y)); q = xp.shape[1]; lg, sg = S.groups(xp.reshape(-1, 2*n), np.arange(0, k*q+1, q)); lp, sp = S.logpsi(xp.reshape(-1, 2*n)); ok = lp > -600; print('groups', abs(lg-lp)[ok].max(), abs(sg-sp)[ok].max(), flush=True)
z = (mel*sg.reshape(k, q)*np.where(ok, np.exp(np.maximum(lg, -600)), 0).reshape(k, q)).sum(1)/(s*np.exp(l)); e = S.eloc(y); good = l > -600; print('energy of C++ against the operator', (abs(z-e)/np.maximum(1, abs(e)))[good].max(), flush=True)
e2 = np.asarray(jax.jit(H.make_kernel(m, I))(v, y)); print('energy of C++ against flax', (abs(e2-e)/np.maximum(1, abs(e)))[good].max(), 'rows', good.sum())
