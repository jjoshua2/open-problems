"""Exchange moves against exact answers: four independent Gaussians with different centres and widths."""
import jax, jax.numpy as jnp, numpy as np, swap
n, W = 4, 4096; c = jnp.array([[0, 0, 0.], [0, .3, 2.8], [0, 0, 1.4], [.4, 0, 4.2]]); s = jnp.array([.7, 1., 1.3, .9])
f = lambda x: -jnp.sum(((x.reshape(-1, n, 3)-c)/s[:, None])**2, (1, 2))/4   # |psi|^2 is a normal density
ex = np.r_[np.asarray(c[:, 2]), np.asarray(s)**2]
@jax.jit
def run(r0, key):
    x = (c[None]+0*jax.random.normal(key, (W, n, 3))).reshape(W, -1)
    def body(st, k):
        def one(st, k):
            x, lp = st; a, b = jax.random.split(k); x, lp, q = swap.step(f, n, r0, x, lp, a, .8, False); x, lp, q2 = swap.step(f, n, r0, x, lp, b, .8, True); return (x, lp), q2
        st, q = jax.lax.scan(one, st, jax.random.split(k, 10)); z = st[0].reshape(W, n, 3)[..., 2]
        return st, (jnp.r_[z.mean(0), ((z-c[:, 2])**2).mean(0)], q.mean())
    _, (o, q) = jax.lax.scan(body, (x, f(x)), jax.random.split(key, 1050)); return o[50:], q.mean()
for r0 in (.7, 1.4, 3., 1e3):
    o, q = run(r0, jax.random.PRNGKey(3)); o = np.asarray(o, float).reshape(20, -1, 8).mean(1); m, e = o.mean(0), o.std(0, ddof=1)/20**.5
    print(f"r0 {r0:6.1f} exchange acceptance {float(q):.3f} largest error {np.abs(m-ex).max():.5f} z", ((m-ex)/e).round(1), flush=True)
