"""Two pairs of unlike spins that move at the same time.  The state has 1 + P, P = sum_a c_a tr(U_a) tr(V_a): the sum over single pair motions a (waves T and lifts L) with matrices U_a, V_a in the space of the occupied
orbitals of the two spins.  Two at once give P2 = 1/2 sum_ab c_a c_b [tr U_a tr U_b - tr U_a U_b] [tr V_a tr V_b - tr V_a V_b].  The energy that P2 could give is read off from its force, after the state's own numbers.

    two_pairs.py rs params.npz samples.bin [count]                                (sc cell, 7 + 7 electrons)"""
import sys, time
import numpy as np, jax, jax.numpy as jnp
from common import state, samples, forecast

jax.config.update("jax_enable_x64", True)
rs, npz, dump = float(sys.argv[1]), sys.argv[2], sys.argv[3]; M = int(sys.argv[4]) if len(sys.argv) > 4 else 6000; N, nu = 14, 7; SV = state(values=True)
r, e_loc, w = samples(dump, N, M); pr = {k: np.array(v) for k, v in np.load(npz).items()}; f = SV.build(dict(model="HEG3D", lattice="sc", params=dict(N=N, N_up=nu, N_dn=nu, rs=rs)), rule=False)
values = lambda p: [np.array(z) for z in jax.jit(lambda x: f({k: jnp.asarray(v) for k, v in p.items()}, x))(jnp.asarray(r * rs))]
sg, ln, X, Z, _ = values(pr); g = values({k: v * (k not in ("t", "l", "m")) for k, v in pr.items()}); norm = sg * g[0] * np.exp(ln - g[1])         # 1 + P
b = 2 * np.pi / (4 * np.pi * N / 3)**(1 / 3); waves, stars = SV.half("sc", SV.TOP); n_t = (stars < pr["t"].shape[1]).sum(); G = waves[:n_t] * b; along = G / np.linalg.norm(G, axis=1)[:, None]
full, empty, lift, _ = SV.lifts("sc", nu); lift = np.array(lift); lift = lift[lift[:, 4] < pr["l"].shape[0]]; full, empty = np.array(full) * b, np.array(empty) * b; i, j, K, Q, c = lift.T; use, at = np.unique(np.r_[K, Q], return_inverse=True); K, Q = at[:len(K)], at[len(K):]
s6 = np.array([[0, 0, 0, 1, 1, 2], [0, 1, 2, 1, 2, 2]]); twice = np.where(s6[0] == s6[1], 1., 2.); num = np.r_[pr["t"][1][stars[:n_t]], pr["t"][1][stars[:n_t]], pr["l"][c], pr["l"][c]] / N
label = np.r_[stars[:n_t], stars[:n_t], 100 + c, 100 + c]; names = sorted(set(label)); n_u = (stars < 12).sum()


def one(n):
    y = r[n].reshape(N, 3); out = []
    for sp in (slice(0, nu), slice(nu, N)):                                                       # per spin: kick by a wave (times momentum along it), and the orbitals of the empty waves
        x, z = X[n][sp], Z[n][sp]; phi = lambda k: np.exp(1j * x @ k.T - z @ (k[:, s6[0]] * k[:, s6[1]] * twice).T); inv = np.linalg.inv(phi(full))
        A = np.exp(1j * y[sp] @ G.T).T[:, :, None] * np.einsum("ik,gk,kj->gij", phi(full), 1j * along @ full.T, inv)
        B = -np.exp(-1j * y[sp] @ G.T).T[:, :, None] * np.einsum("ik,gk,kj->gij", phi(full), 1j * along @ full.T, inv); out.append((A, B, phi(empty[use]), inv))
    (A, Ab, pu, iu), (B, Bb, pd, id_) = out; lu, lv = np.einsum("ia,aj->aij", pu[:, K], iu[i]), np.einsum("ia,aj->aij", pd[:, Q], id_[j])
    U, V = np.concatenate([A, Ab, lu, lu.conj()]), np.concatenate([-Bb, -B, lv, lv.conj()]); tu, tv = np.einsum("aii->a", U), np.einsum("aii->a", V); flat = lambda m: (m.reshape(len(m), -1), m.transpose(0, 2, 1).reshape(len(m), -1))
    (u1, u2), (v1, v2) = flat(U), flat(V); one_way = lambda a1, a2, k: (k @ a1) @ (k @ a2)
    P1 = (num * tu * tv).sum(); P2 = .5 * (P1**2 - one_way(u1, u2, num * tv) - one_way(v1, v2, num * tu) + (((u1 * num[:, None]) @ u2.T) * (v1 @ (v2 * num[:, None]).T)).sum())
    part = (num * tu * tv).real; p, q = (np.exp(1j * y[sp] @ (waves[:n_u] * b).T).sum(0) for sp in (slice(0, nu), slice(nu, N)))
    return np.r_[P1.real, P2.real, [part[label == z].sum() for z in names], np.bincount(stars[:n_u], abs(p)**2 + abs(q)**2), np.bincount(stars[:n_u], (p * q.conj()).real)]


t0 = time.time(); R = np.array([one(n) for n in range(M)]); quant = lambda z: np.round(np.quantile(z, (.05, .25, .5, .75, .95)), 3); k = 2 + len(names); own = R[:, 2:].copy(); own[:, :len(names)] /= norm[:, None]
print("samples %d, %.0f s; 1 + P against the state without like lifts: median difference %.1e" % (M, time.time() - t0, np.median(np.abs(R[:, 0] + 1 - norm))))
print("5, 25, 50, 75, 95%% points: P %s  P2 / (1 + P) %s  P^2 / 2 / (1 + P) %s" % (quant(R[:, 0]), quant(R[:, 1] / norm), quant(R[:, 0]**2 / 2 / norm)))
print("P2: spread %.3f, left by the own numbers %.3f, gain %.2f +- %.2f e-6 Ha per electron at strength %.2f" % forecast(R[:, 1] / norm, own, e_loc, w, 2 * 10.5 / rs**2, N))
