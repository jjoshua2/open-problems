"""<S^2> = m - sum_{i up, j down} psi(swap i,j)/psi  (s2.py identity), all m*m swaps, with chain-level errors,
median, trimmed mean and tail diagnostics. Optionally reports per-config values and swap ratios."""
import sys, glob, os, json, numpy as np, core, jax, jax.numpy as jnp
from functools import partial

def make_s2(f, par, n, rs, chunk=None):
    m = n // 2
    I, J = [a.ravel() for a in np.meshgrid(np.arange(m), np.arange(m, n), indexing='ij')]
    I = jnp.asarray(I); J = jnp.asarray(J)
    def one(x):
        y = jnp.repeat(x[None], len(I), 0); r = jnp.arange(len(I))
        y = y.at[r, I].set(x[J]).at[r, J].set(x[I])
        s0, l0 = f(par, (x * rs).reshape(1, -1))
        s, l = f(par, (y * rs).reshape(len(I), -1))
        rat = s * s0[0] * jnp.exp(l - l0[0])
        return m - jnp.sum(rat), rat
    return jax.jit(one)

def stats(v, chains):
    v = np.asarray(v); c = np.asarray(chains)
    uc = np.unique(c); cm = np.array([v[c == k].mean() for k in uc])
    err = cm.std(ddof=1) / np.sqrt(len(uc))
    lo, hi = np.percentile(v, [1, 99])
    return dict(mean=float(v.mean()), err_chains=float(err), err_naive=float(v.std(ddof=1) / np.sqrt(len(v))),
                median=float(np.median(v)), trim99=float(np.clip(v, lo, hi).mean()), sd=float(v.std()),
                q=[float(q) for q in np.percentile(v, [0, 1, 5, 50, 95, 99, 100])], n=int(len(v)), nchains=int(len(uc)))

if __name__ == '__main__':
    name = sys.argv[1]; per = int(sys.argv[2])
    kw = dict(a.split('=') for a in sys.argv[3:])
    bank = kw.get('bank', f'../banks/{name}.npz')
    z = np.load(bank); inst, f, par = core.load(name, kw.get('pfile'), kw.get('sfile'))
    X = z['x'].astype(float); B, T, n, d = X.shape; m = n // 2; rs = float(inst['params']['rs'])
    rng = np.random.default_rng(int(kw.get('seed', 0)))
    cb = rng.choice(B, per, replace=per > B); ct = rng.integers(0, T, per)
    x = X[cb, ct]
    g = make_s2(f, par, n, rs)
    V = []; R = []
    for a in x:
        v, rat = g(jnp.asarray(a)); V.append(float(v)); R.append(np.asarray(rat))
    V = np.array(V); R = np.array(R)
    st = stats(V, cb)
    print(name, json.dumps(st), flush=True)
    if 'out' in kw:
        np.savez_compressed(kw['out'], v=V, rat=R.astype(np.float32), chains=cb, times=ct, x=x)
