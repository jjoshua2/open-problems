"""One electron on a Holstein ring: psi(j, m) = sum_a A_a prod_i <m_i | coherent f_a(i - j)>. The energy has a closed form. make.py INSTANCE OUT [terms]"""
import json, sys
import jax, jax.numpy as jnp, numpy as np
from scipy.optimize import minimize
from scipy.linalg import eigh
jax.config.update("jax_enable_x64", True)
inst = json.load(open(sys.argv[1])); K = int(sys.argv[3]) if len(sys.argv) > 3 else 6
L, w, g = inst["n_sites"], inst["params"]["w"], inst["params"]["g"]

def matrices(f):
    f = f.reshape(K, L)
    dot = f @ f.T; sq = jnp.diag(dot)
    ov = lambda G, d: jnp.exp(-0.5 * (sq[:, None] + d[None] - 2 * f @ G.T))
    S = ov(f, sq)
    H = S * (w * dot + g * (f[:, 0][:, None] + f[:, 0][None]))
    for s in (1, -1):
        H = H - ov(jnp.roll(f, s, 1), sq)
    return S, 0.5 * (H + H.T)

def energy(f):
    S, H = matrices(f)
    l = jnp.linalg.cholesky(S + 1e-10 * jnp.eye(K))
    M = jax.scipy.linalg.solve_triangular(l, jax.scipy.linalg.solve_triangular(l, H, lower=True).T, lower=True)
    return jnp.linalg.eigvalsh(0.5 * (M + M.T))[0]
vg = jax.jit(jax.value_and_grad(energy))
rng, best = np.random.default_rng(1), None
d = np.minimum(np.arange(L), L - np.arange(L))
for trial in range(4):
    f0 = np.stack([-(g / w) * rng.uniform(.2, 1.1) * np.exp(-d * rng.uniform(.5, 3)) for _ in range(K)]) + 0.02 * rng.standard_normal((K, L))
    r = minimize(lambda v: tuple(np.asarray(q, float) for q in vg(v)), f0.ravel(), jac=True, method="L-BFGS-B", options=dict(maxiter=3000, maxfun=4000))
    print(trial, r.fun / L, r.nit, flush=True)
    if best is None or r.fun < best.fun: best = r
S, H = map(np.asarray, matrices(best.x))
A = eigh(H, S + 1e-10 * np.eye(K))[1][:, 0]
E = A @ H @ A / (A @ S @ A)
print("exact energy of the state", E, "per site", E / L)
np.savez(sys.argv[2], A=A * np.sign(A.sum()), f=best.x.reshape(K, L))
json.dump(dict(energy=E, per_site=E / L), open(sys.argv[2].replace(".npz", ".json"), "w"))
