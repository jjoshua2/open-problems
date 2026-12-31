"""make.py INSTANCE OUT [steps] [walkers]: weights of the Jastrow factor by stochastic reconfiguration."""
import json, sys, time
import jax, jax.numpy as jnp, numpy as np
jax.config.update("jax_enable_x64", True)
import state
inst = json.load(open(sys.argv[1])); N = inst["n_sites"]; L = int(round(N ** .5)); U = inst["params"]["U"]
steps, nw = int(sys.argv[3]), int(sys.argv[4])
feat = state.features_fn(L); nf = jax.eval_shape(feat, jnp.zeros((1, N), int))[0:].shape[1] if False else feat(jnp.ones((1, N), int)).shape[1]
lp = lambda w, n: jnp.where(jnp.any((n > state.TOP) | (n < 0), 1), -jnp.inf, feat(jnp.clip(n, 0, state.TOP)) @ w)
i = np.arange(N); x, y = i // L, i % L
bonds = np.concatenate([np.stack([i, ((x + 1) % L) * L + y], 1), np.stack([i, x * L + (y + 1) % L], 1)])
D = np.concatenate([bonds, bonds[:, ::-1]])                      # from, to
Dm = np.zeros((len(D), N), int); Dm[np.arange(len(D)), D[:, 0]] -= 1; Dm[np.arange(len(D)), D[:, 1]] += 1
D, Dm = jnp.asarray(D), jnp.asarray(Dm)
@jax.jit
def eloc(w, n):
    l0 = lp(w, n)
    amp = jnp.sqrt(n[:, D[:, 0]] * (n[:, D[:, 1]] + 1.0))
    def hop(d): return lp(w, n + d[None])
    l = jax.lax.map(hop, Dm).T
    return 0.5 * U * jnp.sum(n * (n - 1.0), 1) - jnp.sum(amp * jnp.exp(l - l0[:, None]), 1)
@jax.jit
def run(key, w, n):
    def body(c, k):
        n, l = c; a, b, u = jax.random.split(k, 3); B = n.shape[0]
        e = jax.random.randint(a, (B,), 0, len(D)); r = jnp.arange(B)
        m = n + Dm[e]
        lm = lp(w, m)
        ok = jnp.log(jax.random.uniform(u, (B,))) < 2 * (lm - l)
        return (jnp.where(ok[:, None], m, n), jnp.where(ok, lm, l)), jnp.mean(ok)
    (n, l), a = jax.lax.scan(body, (n, lp(w, n)), jax.random.split(key, 12 * N))
    return n, a.mean()
o = jax.jit(feat)
w = np.zeros(nf); w[:6] = [-1.3, 0, -1.3, -4, -8, -12]; w[6:8] = -1.0; w = jnp.asarray(w)
n = jnp.ones((nw, N), int); key = jax.random.PRNGKey(0); hist = []; t0 = time.time()
for t in range(steps):
    for _ in range(10 if t == 0 else 1):
        key, k = jax.random.split(key); n, a = run(k, w, n)
    e, O = np.asarray(eloc(w, n)), np.asarray(o(n))
    d = O - O.mean(0); S = d.T @ d / nw; g = d.T @ (e - e.mean()) / nw
    dw = -np.linalg.solve(S + np.diag(.01 * np.diag(S) + .01), g)
    lr = .1 / (1 + t / 40); s = np.sqrt(np.var(d @ dw)) * lr
    w = w + jnp.asarray(dw * lr * min(1, .3 / s)); hist.append(np.asarray(w))
    if t % 10 == 9 or t < 2: print(t + 1, f"E/site {e.mean() / N:.5f} +- {e.std() / nw ** .5 / N:.5f} sd {e.std():.3f} acc {float(a):.2f} {time.time() - t0:.0f} s", flush=True)
np.savez(sys.argv[2], w=np.mean(hist[-15:], 0))
