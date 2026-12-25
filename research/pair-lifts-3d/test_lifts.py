"""The lifts of engine3.cpp against automatic differentiation of the JAX version.  python test_lifts.py electrons rs"""
import sys, time, numpy as np, jax, jax.numpy as jnp, fn3, jstate3 as js
N, rs = int(sys.argv[1]), float(sys.argv[2]); g = fn3.Gas(N, rs); C = g.C; r = np.random.default_rng(3); n = len(C.classes); k = C.k; off = 1 - np.eye(N); ch = np.stack([C.same, C.anti], -1)
P = {q: (.02 * r.normal(size=np.shape(v)) if q in ("u", "h", "p", "ps", "fv", "ft", "flow") else v) for q, v in js.init().items()}; P["lift"][:n] = .3 * r.normal(size=n) / np.sqrt(len(C.lifts))
def moved(P, x):
    d = x[:, None] - x[None]; sn, v = jnp.sin(k * d), 1 - jnp.cos(k * d); s = sn * (1 + v / 3 + 2 * v * v / 15) / k; t = ((v + v**2 / 6 + 2 * v**3 / 45) / k**2).sum(-1); h = jnp.einsum("wc,ijc,ijw->ij", P["h"], ch, jnp.exp(-t[..., None] / js.PW**2)); fl = P["flow"][0] * (C.same - C.anti) + P["flow"][1] * off; return x + ((h * off)[..., None] * s + (k * fl)[..., None] * sn).sum(1)
extra = lambda P, x: jnp.log(jnp.abs(1 + js.lift_sum(C, P["lift"], moved(P, x))))
x = g.start(4, 5); a, b = g.ev(P, x), g.ev({**P, "lift": 0 * P["lift"]}, x)
for i, y in enumerate(x):
    f = lambda z: extra(P, z.reshape(N, 3)); z = jnp.asarray(y.ravel()); G = jax.grad(f)(z).reshape(N, 3); T = jnp.trace(jax.hessian(f)(z)); S = float(js.lift_sum(C, P["lift"], moved(P, y)))
    print(f"1 + S {1 + S:8.3f}  value {abs(a['val'][i] - b['val'][i] - float(f(z))):.1e}  sign {a['sign'][i] == b['sign'][i] * np.sign(1 + S)}  gradient {np.abs(a['grad'][i] - b['grad'][i] - G).max():.1e} of {np.abs(G).max():.1e}  Laplacian {abs(a['lap'][i] - b['lap'][i] - T):.1e} of {abs(T):.1e}")
d = g.derivs(P, x); p = g.flat(P); e = np.stack([(g.ev(g.unflat(p + 1e-5 * v), x)["val"] - g.ev(g.unflat(p - 1e-5 * v), x)["val"]) / 2e-5 for v in np.eye(fn3.NP)[: 82 + n]], 1); skip = np.r_[77:80]; q = np.abs(d[:, :82 + n] - e); q[:, skip] = 0; print("parameter derivatives", q.max(), "of", np.abs(d).max(), "lifts alone", q[:, 82:].max())
x = g.start(2048 if N < 20 else 128, 1); g.ev(P, x)
for nm, Q in (("with lifts", P), ("without", {**P, "lift": 0 * P["lift"]})): t = time.time(); g.ev(Q, x); print(nm, "%.0f us per evaluation and thread" % ((time.time() - t) * 1e6 / len(x) * int(__import__("os").environ.get("OMP_NUM_THREADS", 4))))
