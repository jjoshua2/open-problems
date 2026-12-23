"""log psi of a cbf state in JAX, double precision: build(params) returns a function of occupations (batch, 2L), down spins first, site = x * ly + y.
The whole amplitude is one determinant; nothing is cached between calls, so asking again gives the same number."""
import numpy as np, jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
PW = np.array([1, 4, 16, 64, 256])
def build(path):
    d = np.load(path); lx, ly, lam, _, rb = map(int, d["geo"]); L = lx * ly; N = d["Phi"].shape[1]; x, y = np.divmod(np.arange(L), ly); S = lambda a, b: (a % lx) * ly + b % ly
    nn = np.stack([S(x, y + 1), S(x, y - 1), S(x + 1, y), S(x - 1, y)], 1); nb, b = _slots(lx, ly, rb), d["b"]
    B0 = np.zeros((L, L)); [np.add.at(B0, (np.arange(L), S(x + a, y + c)), b[k]) for k, (a, c) in enumerate(nb)]; near = np.stack([S(x + a, y + c) for a, c in nb[:5]], 1)
    Phi, f0, fm, hop, kap, ja, prof = [jnp.asarray(d[k]) for k in ("Phi", "f0", "fm", "hop", "kap", "ja", "prof")]; w, u, v = [jnp.asarray(d[k]) for k in "wuv"]; B0 = jnp.asarray(B0)
    def one(n):
        dn, up = n[:L].astype(jnp.int32), n[L:].astype(jnp.int32); q, s = up + dn - 1.0, (up - dn) * 1.0; p = q * q; paired = up * dn; M = []; J = 0.0
        for t, z in ((0, up + 2 * dn), (1, dn + 2 * up)):         # each spin sees the configuration with itself as "up"
            zn = z[nn]; c = z + zn @ PW[1:]; F, G = Phi[t * L:(t + 1) * L], Phi[(1 - t) * L:(2 - t) * L]
            if t == 0: J = ja[c].sum()
            W = F + (prof * fm[c])[:, None] * G + sum(hop[k, z, zn[:, k]][:, None] * F[nn[:, k]] for k in range(4)); W = jnp.exp(f0[c])[:, None] * W
            M.append(B0 @ W + sum(kap[k, paired, z[near[:, k]]][:, None] * W[near[:, k]] for k in range(5)))
        occ = jnp.nonzero(jnp.concatenate([up, dn]), size=N)[0]; sg, ld = jnp.linalg.slogdet(jnp.concatenate(M)[occ]); up_dn = 1.0      # rows: up block first; the constant sign of the block order drops out
        return ld + J + 0.5 * (q @ w @ q + s @ u @ s + p @ v @ p) + jnp.where(sg < 0, 1j * jnp.pi, 0j)
    return jax.jit(jax.vmap(one))
def _slots(lx, ly, r):
    o = {}
    for a in range(-lx // 2, lx // 2 + 1):
        for c in range(-ly // 2, ly // 2 + 1):
            k = (a % lx, c % ly); m = abs(a) + abs(c)
            if m <= r and (k not in o or m < o[k][0]): o[k] = (m, abs(a), a, c)
    return [k for k, _ in sorted(o.items(), key=lambda t: t[1])]
