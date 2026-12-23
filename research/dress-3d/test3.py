"""Checks of jstate3.py: derivatives against automatic differentiation, symmetries, potential, contact.  python test3.py electrons rs"""
import sys, numpy as np, jax, jax.numpy as jnp, jstate3 as js
N, rs = int(sys.argv[1]), float(sys.argv[2]); C = js.Cell(N, rs); r = np.random.default_rng(N); P = {k: .02 * r.normal(size=np.shape(v)) for k, v in js.init().items()}; x = jnp.asarray(r.random((N, 3)) * C.L); y = x.ravel(); n = 3 * N
f = lambda y, a: js.value(C, P, y.reshape(N, 3), a); G = jax.jit(jax.grad(f)); E = jax.jit(lambda z, a: js.local(C, P, z, a)); print(N, "pair potential fit error", C.verr, "Madelung * L", js.madelung(C.L) * C.L, "(-1.418649)")
for a in (0., .2):
    o = E(x, a); h = 1e-4; l = sum((G(y.at[i].add(h), a)[i] - G(y.at[i].add(-h), a)[i]) / (2 * h) for i in range(n)); print("softening", a, "gradient error", np.abs(G(y, a) - o["grad"].ravel()).max(), "Laplacian", float(o["lap"]), float(l))
    p = x.at[jnp.array([N // 2 + 1, N // 2 + 3])].set(x[jnp.array([N // 2 + 3, N // 2 + 1])]); q, s, t = E(p, a), E(x + jnp.asarray(r.integers(-2, 3, (N, 3)) * C.L), a), E(x + .3, a)
    print("  swap", float(q["val"] - o["val"]), float(q["sign"] * o["sign"]), "wrap", float(s["val"] - o["val"]), float(s["E"] - o["E"]), "shift", float(t["val"] - o["val"]))
    for nm, j in (("unlike", N // 2), ("like", 1)): print("  E_L near contact,", nm, [round(float(E(x.at[j].set(x[0] + jnp.array([.6, .48, .64]) * e), a)["E"]), 1) for e in (1e-1, -1e-1, 1e-3, -1e-3)])
D = np.array(x); i, j = np.triu_indices(N, 1); print("potential error, uHa/e", float(E(x, 0.)["V"] - 1e6 / N / rs * (js.ewald(C.L, D[i] - D[j]).sum() + N * js.madelung(C.L))))
