"""engine3.cpp against jstate3.py: log, sign, gradient, Laplacian, energy, softened contacts, factor.  python test_engine3.py electrons rs"""
import sys, time, numpy as np, jax, jax.numpy as jnp, fn3, jstate3 as js
N, rs = int(sys.argv[1]), float(sys.argv[2]); g = fn3.Gas(N, rs); r = np.random.default_rng(3); C = g.C
for nm, keys in (("pair state", ("u", "h", "p")), ("all terms", fn3.KEYS)):
    P = {k: (.02 * r.normal(size=np.shape(v)) if k in keys else v) for k, v in js.init().items()}; x = g.start(3, 5)
    for a in (0., .2):
        o = g.ev(P, x, a); q = jax.jit(jax.vmap(lambda y: js.local(C, P, y, a)))(jnp.asarray(x)); print(nm, "softening", a, {k: float(np.abs((o[k] - q[k]) / (1 if k in ("val", "sign", "grad") else np.abs(q[k]))).max()) for k in o})
    d = g.derivs(P, x); p = g.flat(P); e = np.stack([(g.ev(g.unflat(p + 1e-5 * v), x)["val"] - g.ev(g.unflat(p - 1e-5 * v), x)["val"]) / 2e-5 for v in np.eye(82)], 1); print("  parameter derivatives", np.abs(d - e).max(), "of", np.abs(d).max())
    D = (1e-3 / 10, 5e3, float(np.median(o["E"])), 2 * float(np.median(o["g2"])), js.A0); A = g.factor(P, D, x)[0]; B = np.array([js.factor(g.Ci, P, D[0], D[1:4], jnp.asarray(y)) for y in x]) if N < 20 else A; print("  factor", np.abs(A - B).max(), A)
x = g.start(4096 if N < 20 else 256, 1); t = time.time(); g.ev(P, x); print("all terms: %.1f us per evaluation and core" % ((time.time() - t) * 4e6 / len(x))); P = {k: (v if k in ("u", "h", "p") else 0 * v) for k, v in P.items()}; t = time.time(); g.ev(P, x); print("pair state: %.1f" % ((time.time() - t) * 4e6 / len(x)))
