import sys, numpy as np
sys.path.insert(0, "/workspace/x_sc7_3d/w"); sys.path.insert(0, "/workspace/x_sc7_3d")
import pol7 as p, jax, jax.numpy as jnp, heg
C = p.Cell(10.); P = p.init()
rng = np.random.default_rng(3); X = rng.random((64, 7, 3)) * C.L
V = np.array(jax.vmap(lambda z: p.potential(C, z))(X))
print("V uHa/e", V.mean(), "heg V/7", heg.potential(X * C.rs, C.L * C.rs).mean() / 7 * 1e6, "madelung", heg.madelung(C.L*C.rs))
loc = jax.jit(jax.vmap(p.make_local(C), (None, 0)))
E, lp = loc(P, X.reshape(64, 21)); print("E uHa/e", np.mean(np.asarray(E).real), "T", np.mean(np.asarray(E).real) - V.mean())
# kinetic analytic: sum occupied k^2 /2 / N
G = 2*np.pi/(C.L*C.rs); ks = np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1]])
print("HF kinetic Ha/e", (0 + 3*G*G)/7, "uHa", (3*G*G)/7*1e6)
