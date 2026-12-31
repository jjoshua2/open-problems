"""flax symmetry sum against the C++ amplitudes put together by hand, the verifier's own operator, and (4x4) the sum over all configurations"""
import sys, json, time, numpy as np, jax, flax; jax.config.update('jax_enable_x64', True); sys.path.insert(0, '/home/claude/verifier')
import tj_sym as H; from tj import Hub; from qrec_verify import tj as VT
I = json.load(open(sys.argv[1])); S = Hub(sys.argv[2], I['params']['J']); n = S.n; v = flax.serialization.msgpack_restore(open(sys.argv[3], 'rb').read()); P = v['params']; perm, chi = P['perm'], P['chi']; x = np.load(sys.argv[4])[:int(sys.argv[5])]
def total(x, energy=False):
    a = np.zeros(len(x)); h = np.zeros(len(x))
    for g, c in zip(perm, chi):
        y = np.concatenate([x[:, :n][:, g], x[:, n:][:, g]], 1); inv = np.argsort(g); s = np.ones(len(x))
        for k, q in enumerate(x):
            for part in (q[:n], q[n:]): p = inv[np.flatnonzero(part)]; s[k] *= 1-2*(int(np.triu(p[:, None] > p[None], 1).sum()) % 2)
        l, sg = S.logpsi(y); t = c*s*sg*np.where(l > -600, np.exp(l), 0); a += t; h += t*S.eloc(y) if energy else 0
    return a, h
m = H.build_model(I); f = jax.jit(m.apply); t = time.time(); y = np.asarray(f(v, x)); a, h = total(x, True); print('log psi', abs(y.real-np.log(abs(a))).max(), 'sign', abs(np.cos(y.imag)-np.sign(a)).max(), f'{time.time()-t:.0f}s', flush=True)
k = jax.jit(H.make_kernel(m, I)); e = np.asarray(k(v, x)); print('energy', e[:3], 'against C++ images', abs(e-h/a).max(), flush=True)
hi, op = VT.build(I)[:2]; xp, mel = (np.asarray(q) for q in op.get_conn_padded(x)); q = xp.shape[1]; b, _ = total(xp.reshape(-1, 2*n).astype(np.int8)); z = (mel*b.reshape(-1, q)).sum(1)/a; print('against the verifier operator', abs(z-e).max(), abs(z-h/a).max(), flush=True)
if len(sys.argv) > 6:
    import itertools as it; nu, nd = I['params']['N_up'], I['params']['N_dn']; sp = np.array(list(it.combinations(range(nu+nd), nu))); X = []
    for hh in it.combinations(range(n), n-nu-nd):
        o = np.setdiff1d(np.arange(n), hh); w = np.zeros((len(sp), 2*n), np.int8); w[:, o] = 1; r = np.arange(len(sp))[:, None]; w[r, o[sp]] = 0; w[r, n+o[sp]] = 1; X.append(w)
    X = np.concatenate(X); l, sg = S.logpsi(X); p = np.where(l > -600, np.exp(2*l), 0); print('plain', (p*S.eloc(X)).sum()/p.sum(), 'share without weight', (l < -600).mean()); a, h = total(X, True); print('sum over all configurations', (a*h).sum()/(a*a).sum(), 'norm', (a*a).sum())
