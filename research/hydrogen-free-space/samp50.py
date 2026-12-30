"""Settled samples of a trained state on another chain length, stored as a checkpoint for pack_cell.py, gate.py and mklp.py."""
import sys, pickle, time, jax, jax.numpy as jnp, numpy as np, wf, swap
ck, n, Rs, out = sys.argv[1], int(sys.argv[2]), [float(r) for r in sys.argv[3].split(",")], sys.argv[4]; W = 128
s = pickle.load(open(ck, "rb")); p = jax.tree.map(lambda v: jnp.asarray(v, jnp.float32), s["p"]); X = []
@jax.jit
def run(R, x, key, step):
    g = wf.geometry(p, R); f = jax.vmap(lambda z: wf.logpsi(p, g, z)[1])
    def body(i, c):
        x, lp, key, a = c; key, k = jax.random.split(key); x, lp, u = swap.step(f, n, R[1, 2]-R[0, 2], x, lp, k, step, i % 2 == 1); return x, lp, key, a+jnp.where(i % 2 == 0, u, 0.)
    x, _, key, a = jax.lax.fori_loop(0, 100, body, (x, f(x), key, 0.)); return x, key, a/50
for R in Rs:
    t = time.time(); at = wf.chain(n, R); rng = np.random.default_rng(12); o = np.r_[0:n:2, 1:n:2]; o2 = np.r_[1:n:2, 0:n:2]; key = jax.random.PRNGKey(12); st = .1
    x = jnp.asarray((np.where(rng.random(W)[:, None, None] < .5, at[o][None], at[o2][None])+.5*rng.normal(size=(W, n, 3))).reshape(W, -1), jnp.float32)
    for b in range(30): x, key, a = run(jnp.asarray(at, jnp.float32), x, key, st); st *= float(np.exp(.5*(a-.5)))
    X.append(np.asarray(x)); print(R, "step %.3f %.0fs" % (st, time.time()-t), flush=True)
pickle.dump(dict(p=s["p"], x=np.array(X), R=np.array(Rs), n=n), open(out, "wb"))
