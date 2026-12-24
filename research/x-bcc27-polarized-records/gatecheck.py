"""Verifier v1.14.3 continuity/gradient/antisymmetry/twist gates + boundary-jump test on a bcc27 state (light).
usage: python gatecheck.py rs params.npz [module]"""
import os, sys, numpy as np, jax, jax.numpy as jnp, itertools, importlib, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
mod = sys.argv[3] if len(sys.argv) > 3 else "bcc27"
b = importlib.import_module(mod)
from qrec_verify import continuum as cn
rs = float(sys.argv[1]); pf = sys.argv[2]
C = b.Cell(rs); z = np.load(pf); P0 = b.init(C, "la" in z.files); P = {k: jnp.asarray(z[k] if k in z.files else P0[k], float) for k in P0}
class M:
    def apply(self, v, x):
        xs = jnp.asarray(x, jnp.float64).reshape(-1, b.N, 3) / rs
        return jax.vmap(lambda q: b.logpsi(C, P, q))(xs)
lp = cn.logpsi_fn(M(), {}); cell = cn.make_cell(3, "bcc", 27, 0, rs)
rng = np.random.default_rng(4)
X = (rng.random((16, 27, 3)) @ C.A * rs).reshape(16, 81)
gates = cn.continuity_gates(lp, X, cell.n, cell.dim, cn.heg_path_vector(cell), length=cn.spacing(cell), seed=1, what=" along a cell diagonal")
gates += cn.state_gates(lp, cell, X, seed=1)
for g in gates: print(g["name"], "PASS" if g["pass"] else "FAIL", "%.3e" % g["value"])
# jumps of psi/max|psi| across switch planes, with Richardson check: a jump keeps its size when the offset shrinks 100x
L = jax.jit(jax.vmap(lambda x: b.logpsi(C, P, x)))
latt = [np.array(t, float) @ C.A for t in itertools.product((-1, 0, 1), repeat=3)]; latt = [T for T in latt if np.linalg.norm(T) > 1e-9]
out = {}
for eps in (1e-6, 1e-8, 1e-10):
    rng = np.random.default_rng(3); vals = []
    for trial in range(100):
        x0 = rng.random((27, 3)) @ C.A
        i, j = rng.choice(27, 2, replace=False)
        f = (x0[j] - x0[i]) @ C.Ainv; k = rng.integers(3)
        tgt = x0[j] + (np.round(f[k]) + 0.5 * rng.choice([-1, 1]) - f[k]) * C.A[k]
        cases = [(tgt, C.A[k] / np.linalg.norm(C.A[k]))] + [(x0[i] + T / 2, T / np.linalg.norm(T)) for T in latt]
        A_, B_ = [], []
        for mid, u in cases:
            xa = x0.copy(); xa[j] = mid - eps * u; xb = x0.copy(); xb[j] = mid + eps * u; A_.append(xa); B_.append(xb)
        va = np.asarray(L(jnp.asarray(A_))); vb = np.asarray(L(jnp.asarray(B_)))
        ref = np.exp(va.real - va.real.max())
        dpsi = np.abs(np.exp(vb - va.real.max()) - np.exp(va - va.real.max()))
        dph = np.abs((vb.imag - va.imag + np.pi) % (2 * np.pi) - np.pi)
        vals += list(dpsi[dph < 1.0])
    vals = np.array(vals); out[eps] = float(vals.max())
    print(f"eps {eps:.0e}: max |d psi|/max|psi| across {len(vals)} switch-plane crossings: {vals.max():.3e}; median {np.median(vals):.3e}")
