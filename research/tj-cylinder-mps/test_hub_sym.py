"""test_hub_sym.py L W NF U STATE.npz SUM.msgpack CONFIGS.npy k: the flax sum against C++ images put together by hand, and the verifier's own operator"""
import sys, numpy as np, jax, flax; jax.config.update('jax_enable_x64', True); sys.path.insert(0, '/home/claude/verifier')
import hub_sym as H; from hub import Hub
L, W, Nf, U = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]); S = Hub(sys.argv[5], U); n = S.n; v = flax.serialization.msgpack_restore(open(sys.argv[6], 'rb').read()); P = v['params']; x = np.load(sys.argv[7])[:int(sys.argv[8])].astype(np.int8)
def total(x, energy=False):
    a = np.zeros(len(x)); h = np.zeros(len(x))
    for g, c in zip(P['perm'], P['chi']):
        y = np.concatenate([x[:, :n][:, g], x[:, n:][:, g]], 1); inv = np.argsort(g); s = np.ones(len(x))
        for k, q in enumerate(x):
            for part in (q[:n], q[n:]): p = inv[np.flatnonzero(part)]; s[k] *= 1-2*(int(np.triu(p[:, None] > p[None], 1).sum()) % 2)
        l, sg = S.logpsi(y); t = c*s*sg*np.where(l > -600, np.exp(l), 0); a += t; h += t*S.eloc(y) if energy else 0
    return a, h
I = dict(lattice=f'rectangular-{W}x{L}', boundary='PO', params=dict(U=U, Nf=Nf)); m = H.build_model(I); a, h = total(x, True)
y = np.asarray(jax.jit(m.apply)(v, x)); print('log psi', abs(y.real-np.log(abs(a))).max(), 'sign', abs(np.cos(y.imag)-np.sign(a)).max(), flush=True)
e = np.asarray(jax.jit(H.make_kernel(m, I))(v, x)); print('energy', e[:3], 'against C++ images', abs(e-h/a).max(), flush=True)
s = np.arange(n).reshape(W, L); bonds = [(s[i, j], s[(i+1) % W, j]) for i in range(W) for j in range(L)]+[(s[i, j], s[i, j+1]) for i in range(W) for j in range(L-1)]
for k in range(min(len(x), 4)):                              # the Hamiltonian written out by hand
    Y, C, E = [], [], U*(x[k, :n] & x[k, n:]).sum()
    for q in (0, n):
        for i, j in bonds:
            for b, c in ((i, j), (j, i)):
                if x[k, q+b] and not x[k, q+c]: z = x[k].copy(); z[q+b], z[q+c] = 0, 1; lo, hi = sorted((b, c)); Y.append(z); C.append(-(1-2*(int(x[k, q+lo+1:q+hi].sum()) % 2)))
    f, _ = total(np.array(Y)); print('   by hand', E+(np.array(C)*f).sum()/a[k]-e[k], flush=True)
