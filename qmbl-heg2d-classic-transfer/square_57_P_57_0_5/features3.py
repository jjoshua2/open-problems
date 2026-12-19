# Apache-2.0. Explicit, node-safe, O(N^2) three-body Jastrow features for the 2D electron gas (periodic square cell).
#   g_w(r)   = exp(-r^2/(2 w^2)) * (1 - r^2/Lc^2)^3 for r < Lc = L/2, else 0   (function of r^2: analytic at r=0,
#              C2 at r=Lc, so the minimum-image construction is exactly periodic and the Laplacian is continuous)
#   Z_i^{m,w} = sum_{j!=i} g_w(r_ij) ((dx_ij + i dy_ij)/w)^m            (O(N^2); analytic in d_ij, so no cusp change)
#   S_{m,w}  = -(1/N) sum_i [ |Z_i^{m,w}|^2 - sum_{j!=i} g_w(r_ij)^2 (r_ij/w)^{2m} ]
#            = -(1/N) sum_i sum_{j!=k, j,k!=i} g_ij g_ik (r_ij r_ik / w^2)^m cos(m (theta_ij - theta_ik))   (pure 3-body)
#   m=0: scalar coordination term; m=1: squared vector sum sum_i|sum_j g d_ij|^2 (minus its 2-body diagonal);
#   m=2,3,4,6: angular (nematic / triangular / square / hexatic) order of each electron's neighbour shell.
import numpy as np, jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
MS = (0, 1, 2, 3, 4, 6)
WS = (1.2, 2.0, 3.0)      # widths in units of r_s
def names(): return [f'S_m{m}_w{w}' for w in WS for m in MS]
def make(n, L, rs, ms=MS, ws=WS):
    Lc = L / 2; off = ~np.eye(n, dtype=bool); OFF = jnp.asarray(off)
    wv = [w * rs for w in ws]
    def F(x):
        r = x.reshape(n, 2); d = r[:, None, :] - r[None, :, :]; d = d - L * jnp.round(d / L)
        r2 = jnp.sum(d ** 2, -1)
        cut = jnp.where(OFF & (r2 < Lc ** 2), (1 - r2 / Lc ** 2) ** 3, 0.0)
        z = (d[..., 0] + 1j * d[..., 1])
        out = []
        for w in wv:
            g = jnp.exp(-r2 / (2 * w * w)) * cut
            zw = z / w; p = jnp.ones_like(zw)
            pw = {0: p}
            for m in range(1, max(ms) + 1): p = p * zw; pw[m] = p
            for m in ms:
                t = g * pw[m]
                Zi = jnp.sum(t, 1)
                out.append(-(jnp.sum(jnp.abs(Zi) ** 2) - jnp.sum(jnp.abs(t) ** 2)) / n)
        return jnp.stack(out)
    def per(x):
        f = F(x); df = jax.jacrev(F)(x)
        def hd(i):
            e = jnp.zeros_like(x).at[i].set(1.0)
            return jax.jvp(lambda y: jax.jvp(F, (y,), (e,))[1], (x,), (e,))[1]
        lap = jnp.sum(jax.lax.map(hd, jnp.arange(x.shape[0])), 0)
        return f, df, lap
    return F, per
if __name__ == '__main__':
    import sys, json, time, resource
    src, out = sys.argv[1], sys.argv[2]
    z = np.load(src); X = z['X']; info = json.load(open(src.replace('.npz', '.json')))
    n, L, rs = info['n'], info['L'], info['rs']
    F, per = make(n, L, rs); per_b = jax.jit(jax.vmap(per))
    t0 = time.time(); fs, dfs, laps = [], [], []; print('start', flush=True)
    for i in range(0, len(X), 64):
        f, df, lap = per_b(jnp.asarray(X[i:i + 64])); fs.append(np.asarray(f)); print(i, round(time.time() - t0, 1), flush=True) if i % 1024 == 0 else None; dfs.append(np.asarray(df)); laps.append(np.asarray(lap))
    f, df, lap = np.concatenate(fs), np.concatenate(dfs), np.concatenate(laps)
    # checks: FD laplacian, translation invariance, periodicity (shift one electron by L)
    Fj = jax.jit(F); x0 = jnp.asarray(X[0]); h = 1e-3 * rs; f0 = np.asarray(Fj(x0)); fdl = np.zeros_like(f0)
    for i in range(2 * n):
        e = np.zeros(2 * n); e[i] = h; fdl += (np.asarray(Fj(x0 + e)) + np.asarray(Fj(x0 - e)) - 2 * f0) / h ** 2
    lap_err = float(np.max(np.abs(fdl - lap[0]) / (np.abs(lap[0]) + 1e-3 * np.abs(lap).max(0))))
    sh = np.zeros(2 * n); sh[0] = L; sh[3] = -L; per_err = float(np.max(np.abs(np.asarray(Fj(x0 + sh)) - f0)))
    tr = np.tile([0.37 * L, -0.11 * L], n); tr_err = float(np.max(np.abs(np.asarray(Fj(x0 + tr)) - f0)))
    perm = np.random.default_rng(0).permutation(n); xp = np.asarray(X[0]).reshape(n, 2)[perm].ravel()
    perm_err = float(np.max(np.abs(np.asarray(Fj(jnp.asarray(xp))) - f0)))
    meta = dict(src=src, names=names(), n=n, L=L, rs=rs, secs=time.time() - t0, lap_fd_relerr=lap_err, periodic_err=per_err,
                translation_err=tr_err, permutation_err=perm_err, rss_gb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6)
    np.savez(out, f=f, df=df, lap=lap); json.dump(meta, open(out.replace('.npz', '.json'), 'w'), indent=1); print(json.dumps(meta))
