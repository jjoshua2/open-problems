"""Boundary-jump test: move electron j across (a) the centred-parallelepiped faces x_j - x_i = A_k/2 (fractional 1/2)
and (b) the WS-cell faces x_j = x_i + T/2 for all lattice vectors T, by +-1e-8, and record |d log|psi||, excluding node crossings (phase flip)."""
import sys, numpy as np, jax, jax.numpy as jnp, itertools
import bcc27_old as b
rs = float(sys.argv[1]); pf = sys.argv[2]
C = b.Cell(rs); P0 = b.init(C, "la" in np.load(pf).files)
z = np.load(pf); P = {k: jnp.asarray(z[k] if k in z.files else P0[k], float) for k in P0}
L = jax.jit(jax.vmap(lambda x: b.logpsi(C, P, x)))
rng = np.random.default_rng(3)
latt = [np.array(t, float) @ C.A for t in itertools.product((-1, 0, 1), repeat=3)]
latt = [T for T in latt if np.linalg.norm(T) > 1e-9]
res = {"parallelepiped_face": [], "ws_face": []}
for trial in range(150):
    x0 = rng.random((27, 3)) @ C.A
    i, j = rng.choice(27, 2, replace=False)
    f = (x0[j] - x0[i]) @ C.Ainv; k = rng.integers(3)
    tgt = x0[j] + (np.round(f[k]) + 0.5 * rng.choice([-1, 1]) - f[k]) * C.A[k]
    cases = [("parallelepiped_face", tgt, C.A[k] / np.linalg.norm(C.A[k]))]
    for T in latt: cases.append(("ws_face", x0[i] + T / 2, T / np.linalg.norm(T)))
    A_, B_ = [], []
    for name, mid, u in cases:
        xa = x0.copy(); xa[j] = mid - 1e-8 * u; xb = x0.copy(); xb[j] = mid + 1e-8 * u
        A_.append(xa); B_.append(xb)
    va = np.asarray(L(jnp.asarray(A_))); vb = np.asarray(L(jnp.asarray(B_)))
    for n, (name, _, _) in enumerate(cases):
        dl = abs(vb[n].real - va[n].real); dph = abs((vb[n].imag - va[n].imag + np.pi) % (2 * np.pi) - np.pi)
        if dph < 1.0 and np.isfinite(dl): res[name].append(dl)
for name, v in res.items():
    v = np.array(v); print(f"{name}: n {len(v)} max jump {v.max():.3e} q99 {np.quantile(v, .99):.3e} median {np.median(v):.3e}")
