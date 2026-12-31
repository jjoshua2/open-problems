"""test_cpp.py U SUM.npz CONFIGS.npy k INSTANCE.json SUM.msgpack: C++ sum against the flax sum and the verifier's operator; half the rows at random"""
import sys, json, numpy as np, jax, flax; jax.config.update('jax_enable_x64', True); sys.path[:0] = ['.', '/home/claude/verifier-2.10.0']
from hubsum import Hub; import hub_sym as H; from qrec_verify import hamiltonians as VH
S = Hub(sys.argv[2], float(sys.argv[1])); n = S.n; k = int(sys.argv[4]); y = np.load(sys.argv[3])[:k].astype(np.int8).copy(); I = json.load(open(sys.argv[5])); v = flax.serialization.msgpack_restore(open(sys.argv[6], 'rb').read()); r = np.random.default_rng(1)
for c in y[k//2:]: g = r.permutation(n); c[:n], c[n:] = c[:n][g], c[n:][g]
m = H.build_model(I); a = np.asarray(jax.jit(m.apply)(v, y)); l, s = S.logpsi(y); print('log psi', abs(a.real-l).max(), 'sign', abs(np.cos(a.imag)-s).max(), 'lowest', l.min(), flush=True)
sys_ = VH.build(I) if hasattr(VH, 'build') else None; op = sys_.hamiltonian if hasattr(sys_, 'hamiltonian') else sys_[1]
xp, mel = (np.asarray(q) for q in op.get_conn_padded(y)); q = xp.shape[1]; lg, sg = S.groups(xp.reshape(-1, 2*n), np.arange(0, k*q+1, q)); lp, sp = S.logpsi(xp.reshape(-1, 2*n)); ok = lp > -600; print('groups', abs(lg-lp)[ok].max(), abs(sg-sp)[ok].max(), flush=True)
z = (mel*sg.reshape(k, q)*np.where(ok, np.exp(np.maximum(lg, -600)), 0).reshape(k, q)).sum(1)/(s*np.exp(l)); e = S.eloc(y); print('energy of C++ against the operator', (abs(z-e)/np.maximum(1, abs(e))).max(), flush=True)
e2 = np.asarray(jax.jit(H.make_kernel(m, I))(v, y)); print('energy of C++ against flax', (abs(e2-e)/np.maximum(1, abs(e))).max())
if len(sys.argv) > 7:
    import itertools as it; Nf = I['params']['Nf']; C = np.array(list(it.combinations(range(n), Nf))); Z = np.zeros((len(C), n), np.int8); Z[np.arange(len(C))[:, None], C] = 1; r = np.random.default_rng(2); A = B = 0   # estimate only: random rows of the full space
