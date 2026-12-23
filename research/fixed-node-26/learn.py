"""Learn log(better factor / present factor) = chi by minimising the exact energy of psi e^chi on fixed samples:
E = <w (E_L + K |grad chi|^2)> / <w>,  w = e^{2 chi}.  Only first derivatives of chi are needed.
usage: learn.py class seconds [seed]; classes: pair, charge, three, net1, net2, net3, node"""
import os, sys, time, numpy as np, jax, jax.numpy as jnp
B = os.environ.get("BANKS", "/home/user/banks"); kind, secs = sys.argv[1], float(sys.argv[2]); seed = int(sys.argv[3]) if len(sys.argv) > 3 else 0
z = np.load(B + "/bankA.npz"); x, e, g = z["x"], z["e"], z["g"]; C = len(x); tr = np.arange(C) % 4 != 0
N = 26; L = np.sqrt(N * np.pi); k = 2 * np.pi / L; K = 5e5 / N / 900
xt, et, gt = (jnp.asarray(a[tr].reshape(-1, *a.shape[2:])) for a in (x, e, g)); xv, ev, gv = (jnp.asarray(a[~tr]) for a in (x, e, g)); e0 = float(et.mean())
sp = np.arange(N) < 13; same = jnp.asarray((sp[:, None] == sp), jnp.float32); off = jnp.asarray(1 - np.eye(N), jnp.float32)
cen = jnp.asarray(np.linspace(.6, 3.6, 11), jnp.float32); wid = .42
nh = dict(net1=24, net2=24, net3=24, node=24).get(kind, 24); spin = kind != "charge"
def feats(X):
    d = X[:, None] - X[None]; v = 1 - jnp.cos(k * d); t = (v * (1 + v / 6 + 2 * v * v / 45)).sum(-1) / k**2; s = jnp.sin(k * d) * (1 + v / 3 + 2 * v * v / 15) / k
    r = jnp.sqrt(t * 2 + 1e-2 + jnp.eye(N)); rb = jnp.exp(-((r[..., None] - cen) / wid)**2) * off[..., None]
    return r, s / r[..., None], rb
def init(key):
    ks = jax.random.split(key, 40); i = iter(ks); W = lambda a, b, s=1.: jax.random.normal(next(i), (a, b)) * s / np.sqrt(a)
    nb = len(cen); p = dict(pair=jnp.zeros((nb, 2)))
    lay = dict(pair=0, charge=0, three=1, net1=1, net2=2, net3=3, node=2)[kind]
    for l in range(lay):
        p[f"r{l}"] = W(2 * nb, nh); p[f"rv{l}"] = W(2 * nb, nh); p[f"rt{l}"] = W(2 * nb, nh)
        if l: p[f"h{l}"] = W(nh, nh); p[f"hv{l}"] = W(nh, nh)
        p[f"a{l}"] = W(3 * nh + (nh if l else 0) + (1 if kind == "node" else 0), nh); p[f"b{l}"] = jnp.zeros(nh); p[f"o{l}"] = jnp.zeros((nh, 1)); p[f"q{l}"] = jnp.zeros((3 * nh, 1))
    return p
def chi(p, X, gs):
    r, u, rb = feats(X); f2 = jnp.stack([same, 1 - same], -1) if spin else jnp.stack([jnp.ones_like(same), 0 * same], -1)
    ed = (rb[..., None] * f2[:, :, None]).reshape(N, N, -1)
    out = .5 * (rb.sum(1)[..., None] * 0).sum() + .5 * ((rb @ p["pair"]) * f2).sum()
    h = None; l = 0
    while f"r{l}" in p:
        m = ed @ p[f"r{l}"]; mv = ed @ p[f"rv{l}"]; mt = ed @ p[f"rt{l}"]
        if l: m = m * (h @ p[f"h{l}"])[None]; mv = mv * (h @ p[f"hv{l}"])[None]
        s0 = m.sum(1); v1 = (mv[..., None] * u[:, :, None]).sum(1); T = u[:, :, :, None] * u[:, :, None] - .5 * jnp.eye(2); t2 = (mt[..., None, None] * T[:, :, None]).sum(1)
        q = jnp.concatenate([s0, (v1**2).sum(-1), (t2**2).sum((-1, -2))], -1)
        out += (jnp.concatenate([s0**2, q[:, nh:]], -1) @ p[f"q{l}"]).sum()
        if kind == "three": break
        inp = [q] + ([h] if l else [])
        if kind == "node": inp.append(jnp.log1p((gs.reshape(N, 2)**2).sum(-1, keepdims=True)))
        h = jnp.tanh(jnp.concatenate(inp, -1) @ p[f"a{l}"] + p[f"b{l}"]); out += (h @ p[f"o{l}"]).sum(); l += 1
    return out
def vg(p, X, gs):
    f = lambda y: chi(p, y.reshape(N, 2), gs); c, d = jax.value_and_grad(f)(X); return c, (d * d).sum()
bvg = jax.vmap(vg, (None, 0, 0))
def loss(p, X, E, G):
    c, q = bvg(p, X, G); w = jax.nn.softmax(2 * c); return (w * (E - e0 + K * q)).sum() + 200 * jnp.maximum(c.std() - .6, 0)**2
@jax.jit
def step(p, m, v, i, X, E, G, lr):
    l, g = jax.value_and_grad(loss)(p, X, E, G); m = jax.tree.map(lambda a, b: .9 * a + .1 * b, m, g); v = jax.tree.map(lambda a, b: .999 * a + .001 * b * b, v, g)
    p = jax.tree.map(lambda q, a, b: q - lr * (a / (1 - .9**i)) / (jnp.sqrt(b / (1 - .999**i)) + 1e-6), p, m, v); return p, m, v, l
ej = jax.jit(bvg)
def test(p):
    c, q = [], []
    for a in range(len(xv)): u, t = ej(p, xv[a], gv[a]); c.append(np.asarray(u, float)); q.append(np.asarray(t, float))
    c, q, E = np.array(c), np.array(q), np.asarray(ev, float); w = np.exp(2 * (c - c.mean())); f = lambda i: (w[i] * (E[i] + K * q[i])).sum() / w[i].sum() - E[i].mean()
    al = np.arange(len(c)); j = np.array([f(np.delete(al, i)) for i in al]); n = len(al); return f(al), np.sqrt((n - 1) / n * ((j - j.mean())**2).sum()), w.sum()**2 / (w * w).sum() / w.size, c.std()
p = init(jax.random.PRNGKey(seed)); m = jax.tree.map(jnp.zeros_like, p); v = m; rng = np.random.default_rng(seed); bs = 512; i = 0; t0 = time.time(); mark = secs / 4; lr0 = 3e-3
P0 = sum(a.size for a in jax.tree.leaves(p)); avg = p
while time.time() - t0 < secs:
    j = jnp.asarray(rng.integers(0, len(xt), bs)); i += 1; f = (time.time() - t0) / secs; lr = lr0 * min(1, i / 100) * (1 - f)**1.5
    p, m, v, l = step(p, m, v, i, xt[j], et[j], gt[j], lr)
    if time.time() - t0 > mark: print(kind, "params", P0, "step", i, "held-out dE %.2f +- %.2f ESS %.2f sd %.2f" % test(p), flush=True); mark += secs / 4
print(kind, "FINAL step", i, "held-out dE %.2f +- %.2f ESS %.2f sd %.2f" % test(p), flush=True)
import pickle; pickle.dump(jax.tree.map(np.asarray, p), open(f"{B}/chi_{kind}_{seed}.pkl", "wb"))
