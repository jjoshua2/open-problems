"""Paired reweighting of the spin pair-factor correction on a bank of |psi_0|^2 samples.
Saves per-config base quantities (log|psi_0|, E0, grad, features, feature gradients, feature Laplacians, swap ratios,
features of swapped configs) so any theta can be evaluated afterwards. Checkpoints every chunk."""
import sys, os, time, numpy as np, jax, jax.numpy as jnp, core, feats as FT
from eloc import make_eloc

def main():
    name = sys.argv[1]; kw = dict(a.split('=') for a in sys.argv[2:])
    out = kw.get('out', f'../out/rw_{name}.npz'); nconf = int(kw.get('nconf', 1024)); seed = int(kw.get('seed', 0))
    nsw = int(kw.get('nsw', 0))   # 0 = all m*m swaps
    inst, f, par = core.load(name); n = inst['n_sites']; m = n // 2; rs = float(inst['params']['rs'])
    z = np.load(kw.get('bank', f'../banks/{name}.npz')); X = z['x'].astype(float); B, T = X.shape[:2]
    rng = np.random.default_rng(seed)
    allidx = rng.permutation(B * T); idx = allidx[:nconf]; cb = idx // T; ct = idx % T
    Xf = X.reshape(B * T, n, 2)[idx] * rs
    feats, fnames = FT.make_feats(n, rs)
    gfeat = jax.jit(jax.vmap(feats))
    def fder(x):
        F = feats(x); Gm = jax.jacfwd(feats)(x); H = jax.hessian(feats)(x)
        return F, Gm, jnp.trace(H, axis1=1, axis2=2)
    fder = jax.jit(fder)
    def base(x):
        def lp(y): return f(par, y[None])[1][0]
        return lp(x), jax.grad(lp)(x)
    base = jax.jit(base)
    el = make_eloc(f, par, inst)
    I, J = [a.ravel() for a in np.meshgrid(np.arange(m), np.arange(m, n), indexing='ij')]
    if nsw and nsw < len(I):
        pick = np.sort(rng.choice(len(I), nsw, replace=False)); I, J = I[pick], J[pick]
    nsw_eff = len(I)
    def swapped(x):
        y = jnp.repeat(x.reshape(1, n, 2), nsw_eff, 0); r = jnp.arange(nsw_eff)
        xr = x.reshape(n, 2); return y.at[r, I].set(xr[J]).at[r, J].set(xr[I])
    swf = jax.jit(lambda x: (lambda y: (f(par, y.reshape(nsw_eff, -1)), gfeat(y)))(swapped(x)))
    s0f = jax.jit(lambda x: f(par, x[None])[0][0])
    keys = ['l0', 'E0', 'G0', 'F', 'GF', 'LF', 's0', 'ssw', 'lsw', 'Fsw']
    data = {k: [] for k in keys}; done = 0
    if os.path.exists(out):
        old = np.load(out); done = int(old['done'])
        if np.array_equal(old['idx'][:done], idx[:done]):
            for k in keys: data[k] = [old[k][:done]]
            print('resume from', done, flush=True)
        else: done = 0
    t0 = time.time()
    CH = int(kw.get('chunk', 16))
    for a in range(done, nconf, CH):
        buf = {k: [] for k in keys}
        for x in Xf[a:min(a + CH, nconf)]:
            xj = jnp.asarray(x.reshape(-1))
            l0, G0 = base(xj); E0 = el(xj)[0]
            F, GF, LF = fder(xj)
            (ssw, lsw), Fsw = swf(xj)
            vals = dict(l0=np.asarray(l0), E0=np.asarray(E0), G0=np.asarray(G0), F=np.asarray(F), GF=np.asarray(GF),
                        LF=np.asarray(LF), s0=np.asarray(s0f(xj)), ssw=np.asarray(ssw), lsw=np.asarray(lsw), Fsw=np.asarray(Fsw))
            for k in keys: buf[k].append(vals[k])
        for k in keys: data[k].append(np.stack(buf[k], 0))
        d = min(a + CH, nconf)
        cat = {k: np.concatenate(data[k], 0) for k in keys}
        np.savez(out + '.tmp.npz', done=d, idx=idx, chains=cb, times=ct, x=Xf, I=I, J=J, fnames=np.array(fnames), nsw_all=m * m, **cat)
        os.replace(out + '.tmp.npz', out)
        print(f'{name} {d}/{nconf} t={time.time() - t0:.0f}s', flush=True)
    print('done', flush=True)

if __name__ == '__main__':
    main()
