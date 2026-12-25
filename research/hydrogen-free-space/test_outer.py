"""Long single-electron moves against exact answers: four independent Gaussians, one of them wide."""
import jax, jax.numpy as jnp, numpy as np, swap
n, W = 4, 4096; c = jnp.array([[0, 0, 0.], [0, .3, 2.8], [0, 0, 1.4], [.4, 0, 4.2]]); s = jnp.array([.7, 1., 4., .9])
f = lambda x: -jnp.sum(((x.reshape(-1, n, 3)-c)/s[:, None])**2, (1, 2))/4
ex = np.r_[np.asarray(c).ravel(), np.repeat(np.asarray(s)**2, 3)]/np.r_[np.repeat(np.asarray(s), 3), np.repeat(np.asarray(s)**2, 3)]
sc = np.r_[np.repeat(np.asarray(s), 3), np.repeat(np.asarray(s)**2, 3)]
for mode in ("long moves and small steps", "small steps only"):
    @jax.jit
    def run(key):
        def body(st, k):
            def one(st, k):
                x, lp = st; a, b = jax.random.split(k); x, lp, q = swap.step(f, n, 1., x, lp, a, .8, False); q2 = 0.
                if mode[0] == "l": x, lp, q2 = swap.outer(f, n, x, lp, b)
                return (x, lp), q2
            st, q = jax.lax.scan(one, st, jax.random.split(k, 10)); z = st[0].reshape(W, n, 3)
            return st, (jnp.r_[z.mean(0).ravel(), ((z-c)**2).mean(0).ravel()], jnp.mean(q))
        x = jnp.broadcast_to(c.ravel(), (W, 12)); _, (o, q) = jax.lax.scan(body, (x, f(x)), jax.random.split(key, 850)); return o[50:], q.mean()
    o, q = run(jax.random.PRNGKey(3)); o = np.asarray(o, float)/sc; bl = o.reshape(20, -1, 24).mean(1); m, e = bl.mean(0), bl.std(0, ddof=1)/20**.5
    z = (m-ex)/e; print(f"{mode}: acceptance {float(q):.3f} largest error {np.abs(m-ex).max():.5f} (in widths) rms z {np.sqrt((z**2).mean()):.2f} max |z| {np.abs(z).max():.1f}", flush=True)
