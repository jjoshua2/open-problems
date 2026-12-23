"""Learn chi = log(better smooth factor / present one) at fixed zeros by minimising the exact energy of psi e^chi on stored samples:
E = <w (E_L + K |grad chi|^2)> / <w>,  w = e^{2 chi}.  Only first derivatives of chi are needed.
A quarter of the chains is never trained on and gives the reported gain (jackknife over those chains).
usage: learn.py class seconds [seed] [bank]
classes: charge (pairs), pair (pairs by spin), three (adds squared one-electron sums), threecharge (same, spin blind), net1..net3 (message passing)"""
import os, pickle, sys, time
import jax, jax.numpy as jnp, numpy as np
B = os.environ.get("BANKS", "/home/user/banks"); kind, secs = sys.argv[1], float(sys.argv[2])
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 0; bank = sys.argv[4] if len(sys.argv) > 4 else "bankA"
N = 26; L = np.sqrt(N * np.pi); k = 2 * np.pi / L; K = 5e5 / N / 900; nh = 24; spin = "charge" not in kind
sp = np.arange(N) < 13; same = (sp[:, None] == sp).astype(np.float32); off = jnp.asarray(1 - np.eye(N), jnp.float32); eye = jnp.eye(N)
split = jnp.asarray(np.stack([same, 1 - same] if spin else [np.ones_like(same)], -1), jnp.float32); ns = split.shape[-1]
cen = jnp.asarray(np.linspace(.6, 3.6, 11), jnp.float32); wid = .42; nb = len(cen); layers = dict(charge=0, pair=0).get(kind, int(kind[-1]) if kind.startswith("net") else 1)
def feats(X):
    d = X[:, None] - X[None]; v = 1 - jnp.cos(k * d); t = 2 * (v * (1 + v / 6 + 2 * v * v / 45)).sum(-1) / k**2; s = jnp.sin(k * d) * (1 + v / 3 + 2 * v * v / 15) / k
    r = jnp.sqrt(t + eye); u = s / jnp.sqrt(t + .05 + eye)[..., None]
    rb = (jnp.exp(-((r[..., None] - cen) / wid)**2)[..., None] * split[:, :, None]).reshape(N, N, -1) * off[..., None]
    a, b = u[..., 0], u[..., 1]; return rb, jnp.stack([jnp.ones_like(a), a, b, a * a - b * b, 2 * a * b], -1)
def init(key):
    it = iter(jax.random.split(key, 40)); W = lambda a, b: jax.random.normal(next(it), (a, b)) / np.sqrt(a); nf = nb * ns; p = dict(pair=jnp.zeros(nf))
    for l in range(layers):
        p[f"q{l}"] = jnp.zeros(3 * nh)
        for m in range(3): p[f"r{l}{m}"] = W(nf, nh)
        if kind.startswith("net"):
            if l: p[f"h{l}"] = W(nh, nh)
            p[f"a{l}"] = W(4 * nh if l else 3 * nh, nh); p[f"b{l}"] = .3 * jax.random.normal(next(it), (nh,)); p[f"o{l}"] = jnp.zeros(nh)
    return p
def chi(p, X):
    rb, ang = feats(X); out = .5 * (rb.sum((0, 1)) @ p["pair"]); h = None
    for l in range(layers):
        if l == 0: M = jnp.einsum("ijf,ijc->icf", rb, ang); s0, v1, t2 = M[:, 0] @ p["r00"], M[:, 1:3] @ p["r01"], M[:, 3:] @ p["r02"]
        else:
            g = h @ p[f"h{l}"]; s0 = jnp.einsum("ijc,jc->ic", rb @ p[f"r{l}0"], g); v1 = jnp.einsum("ijc,ija,jc->iac", rb @ p[f"r{l}1"], ang[..., 1:3], g); t2 = jnp.einsum("ijc,ija,jc->iac", rb @ p[f"r{l}2"], ang[..., 3:], g)
        q = jnp.concatenate([s0, (v1**2).sum(1), (t2**2).sum(1)], -1); out += (jnp.concatenate([s0**2, q[:, nh:]], -1) @ p[f"q{l}"]).sum()
        if not kind.startswith("net"): break
        h = jnp.tanh((q if l == 0 else jnp.concatenate([q, h], -1)) @ p[f"a{l}"] + p[f"b{l}"]); out += (h @ p[f"o{l}"]).sum()
    return out
def vg(p, X): c, d = jax.value_and_grad(chi, 1)(p, X); return c, (d * d).sum()
bvg = jax.vmap(vg, (None, 0))
if __name__ == "__main__":
    z = np.load(f"{B}/{bank}.npz"); x, e = z["x"], z["e"]; tr = np.arange(len(x)) % 4 != 0
    xt, et = jnp.asarray(x[tr].reshape(-1, N, 2)), jnp.asarray(e[tr].ravel()); xv, ev = x[~tr].reshape(-1, x.shape[1], N, 2), e[~tr].astype(float); e0 = float(et.mean())
    def loss(p, X, E):
        c, q = bvg(p, X); w = jax.nn.softmax(2 * c); return (w * (E - e0 + K * q)).sum() + 200 * jnp.maximum(jnp.var(c) - .4, 0)**2
    @jax.jit
    def step(p, m, v, i, X, E, lr):
        l, g = jax.value_and_grad(loss)(p, X, E); m = jax.tree.map(lambda a, b: .9 * a + .1 * b, m, g); v = jax.tree.map(lambda a, b: .999 * a + .001 * b * b, v, g)
        return jax.tree.map(lambda q, a, b: q - lr * (a / (1 - .9**i)) / (jnp.sqrt(b / (1 - .999**i)) + 1e-6), p, m, v), m, v, l
    ej = jax.jit(bvg)
    def test(p, sub=1):
        o = [ej(p, jnp.asarray(a[::sub])) for a in xv]; c, q = (np.array([np.asarray(a[i], float) for a in o]) for i in (0, 1)); E = ev[:, ::sub]; w = np.exp(2 * (c - c.mean()))
        f = lambda i: (w[i] * (E[i] + K * q[i])).sum() / w[i].sum() - E[i].mean(); al = np.arange(len(c)); n = len(al); j = np.array([f(np.delete(al, i)) for i in al])
        return f(al), np.sqrt((n - 1) / n * ((j - j.mean())**2).sum()), w.sum()**2 / (w * w).sum() / w.size, c.std()
    p = init(jax.random.PRNGKey(seed)); m = v = jax.tree.map(jnp.zeros_like, p); rng = np.random.default_rng(seed); i = 0; lr0 = 1e-2 if layers == 0 else 4e-3
    j = jnp.zeros(512, int); step(p, m, v, 1, xt[j], et[j], 0.); n = sum(a.size for a in jax.tree.leaves(p)); t0 = time.time(); mark = secs / 2
    while (f := (time.time() - t0) / secs) < 1:
        j = jnp.asarray(rng.integers(0, len(xt), 512)); i += 1; p, m, v, l = step(p, m, v, i, xt[j], et[j], lr0 * min(1, i / 50) * (1 - f)); l.block_until_ready()
        if time.time() - t0 > mark: print(kind, seed, "half way, step", i, "held-out %.2f +- %.2f ESS %.2f sd %.2f" % test(p, 4), flush=True); mark = 1e9
    print(kind, seed, "params", n, "steps", i, "held-out dE %.2f +- %.2f ESS %.2f sd %.2f" % test(p), flush=True); pickle.dump(jax.tree.map(np.asarray, p), open(f"{B}/chi_{kind}_{seed}.pkl", "wb"))
