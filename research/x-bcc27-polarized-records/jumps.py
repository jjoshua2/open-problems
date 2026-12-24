import sys, numpy as np, jax, jax.numpy as jnp, itertools
import bcc27 as b
s = np.load(sys.argv[1]); X = s['X'][:int(sys.argv[3])]; rs = float(s['rs'])
z = np.load(sys.argv[2]); C = b.Cell(rs); P0 = b.init(C); P = {k: jnp.asarray(z[k] if k in z.files else P0[k], float) for k in P0}
L = jax.jit(jax.vmap(lambda x: b.logpsi(C, P, x.reshape(b.N, 3) / rs)))
latt = [i*C.A[0]+j*C.A[1]+k*C.A[2] for i,j,k in itertools.product((-1,0,1),repeat=3)]
latt = [T*rs for T in latt if np.linalg.norm(T) > 1e-9]
rng = np.random.default_rng(0)
res = []
A_ = [] ; B_ = []
meta = []
for x in X:
    x = x.reshape(27, 3)
    for rep in range(6):
        i, j = rng.choice(27, 2, replace=False); T = latt[rng.integers(len(latt))]
        u = T/np.linalg.norm(T); eps = 1e-6
        mid = x[i] + T/2
        xa = x.copy(); xa[j] = mid - eps*u; xb = x.copy(); xb[j] = mid + eps*u
        A_.append(xa.reshape(-1)); B_.append(xb.reshape(-1))
        # reference: same displacement size elsewhere (shift j by 2 eps along u at original pos)
        xc = x.copy(); xd = x.copy(); xd[j] = x[j] + 2*eps*u
        meta.append((len(A_)-1,))
A_ = np.array(A_); B_ = np.array(B_)
la = np.asarray(L(jnp.asarray(A_))); lb = np.asarray(L(jnp.asarray(B_)))
dl = np.abs(la.real - lb.real); dph = np.abs((la.imag - lb.imag + np.pi) % (2*np.pi) - np.pi)
print('pairs', len(dl), 'jump |dlog|psi|| quantiles', np.round(np.quantile(dl, [0.5, .9, .99, 1]), 6))
print('fraction with phase flip', np.mean(dph > 1.0), ' (node crossings)')
ok = dph < 1.0
print('excluding phase flips: quantiles', np.round(np.quantile(dl[ok], [0.5, .9, .99, 1]), 6), 'frac > 1e-4', np.mean(dl[ok] > 1e-4), 'frac > 1e-3', np.mean(dl[ok] > 1e-3))
