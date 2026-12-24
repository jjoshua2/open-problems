"""Spin-dependent pair-factor correction features (cusp-preserving), added to log|psi|.

Radial basis (physical units, Lc = L/2):  b_k(r) = (r/rs)^2 exp(-r/(w_k rs)) (1 - r/Lc)_+^3 ,  w_k in units of rs.
b_k'(0) = 0 and b_k vanishes C^2 at Lc, so the Kato cusps of u_par (1/3) and u_anti (1) are unchanged.
Features: P_k = sum_{parallel pairs} b_k,  A_k = sum_{antiparallel pairs} b_k,
          S_s = sum_{G in shell s} sum_{i<j} s_i s_j cos(G.d_ij)  (spin plane-wave Jastrow, long wavelength first).
log|psi_theta| = log|psi| + sum_k (tp_k P_k + ta_k A_k) + sum_s ts_s S_s.
"""
import numpy as np, jax, jax.numpy as jnp

W_RS = (0.5, 1.0, 2.0, 4.0)

def g_shells(L, n_shells):
    m = np.array([(a, b) for a in range(-6, 7) for b in range(-6, 7)])
    e = np.sum(m ** 2, 1)
    shells = sorted(set(e[e > 0].tolist()))[:n_shells]
    return [m[e == s] * (2 * np.pi / L) for s in shells]

def make_feats(n, rs, n_spin_shells=4, w_rs=W_RS):
    L = np.sqrt(np.pi * n) * rs; Lc = L / 2
    iu = np.triu_indices(n, 1)
    spin = np.arange(n) < n // 2
    par = jnp.asarray(spin[iu[0]] == spin[iu[1]])
    szp = jnp.asarray(np.where(spin[iu[0]] == spin[iu[1]], 1.0, -1.0))
    I = jnp.asarray(iu[0]); J = jnp.asarray(iu[1])
    w = jnp.asarray(np.array(w_rs) * rs)
    G = [jnp.asarray(g) for g in g_shells(L, n_spin_shells)]
    names = [f'P_w{x}' for x in w_rs] + [f'A_w{x}' for x in w_rs] + [f'S_sh{s}' for s in range(n_spin_shells)]
    def feats(x):  # x (n, 2) in bohr
        r = x.reshape(n, 2)
        d = r[I] - r[J]; d = d - L * jnp.round(d / L)
        dist = jnp.sqrt(jnp.sum(d ** 2, -1))
        t = jnp.clip(1 - dist / Lc, 0.0, None)
        b = ((dist / rs) ** 2)[:, None] * jnp.exp(-dist[:, None] / w[None, :]) * t[:, None] ** 3   # (pairs, k)
        P = jnp.sum(jnp.where(par[:, None], b, 0.0), 0)
        A = jnp.sum(jnp.where(par[:, None], 0.0, b), 0)
        S = jnp.stack([jnp.sum(szp * jnp.sum(jnp.cos(d @ g.T), -1)) for g in G])
        return jnp.concatenate([P, A, S])
    return feats, names

def split_theta(theta, k=len(W_RS), ns=4):
    return dict(tp=list(map(float, theta[:k])), ta=list(map(float, theta[k:2 * k])), ts=list(map(float, theta[2 * k:2 * k + ns])))
