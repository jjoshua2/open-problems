# Dense 3D electron gas (cube, Gamma, closed shells): pair functions, momentum-dependent backflow, correlated pair motion, lifts of pairs.
# Prepared by an AI system (Claude).  Apache-2.0.
#
# Contract (QMBL verifier, --state jax:state.py:build): build(instance) returns apply_fn(params, x), x float64 of shape (batch, N * 3) in
# bohr with the N_up spin-up electrons first; it returns (sign, log|psi|), both of shape (batch,).
#
#   psi = exp(U) (1 + P) det_up det_dn          lengths in rs, G: reciprocal vectors of the cube, g = G / |G|, r_ij = r_i - r_j
#   U     = contact terms (slopes 1/2 and 1/4 per bohr) + sum_pairs sum_G u(|G|) cos G.r_ij / N
#           + sum_i sum_{f <= f'} [v_ff' V_i^f . V_i^f' + a_ff' A_i^f A_i^f'],  V_i^f = sum_j sum_G g sin G.r_ij / N,  A_i^f the same with cos
#   orbital k of electron i:  exp(i alpha - beta) (cos and sin parts),
#     alpha = k.r_i + sum_j sum_G y (k.g) sin G.r_ij / N,   beta = sum_j sum_G s (k.g)^2 cos G.r_ij / N
#   P     = sum_pairs sum_G t cos G.r_ij (g.d_i)(g.d_j) / N acting on the determinants (derivative with respect to alpha's position)
#           + sum_{(k,l) -> (K,L)} l_c R_up(K <- k) R_dn(L <- l) / N,   R: ratio of the determinants with orbital k replaced by the empty orbital K,
#           K + L = k + l;  one number l_c per class c = (k^2, l^2, K^2, L^2, |K-k|^2, |L-k|^2) of lifts over the Fermi surface
# Like and unlike spins have their own numbers everywhere.  In the random-phase theory of the gas, u, y, s and t are the first terms of the
# exact pair amplitude in powers of the two particle-hole energies: constant, d + d', d^2 + d'^2 and d d'.
import itertools
import numpy as np
import jax
import jax.numpy as jnp

CONTACT = 0.4                                            # range of the contact terms, in rs


def half(qmax):
    """one of each pair +-G (integers), sorted into stars; returns the vectors and the star of each"""
    n = int(np.sqrt(qmax)); w = [a for a in itertools.product(range(-n, n + 1), repeat=3) if a > (0, 0, 0) and sum(b * b for b in a) <= qmax]
    key = lambda a: (sum(b * b for b in a), sorted(map(abs, a), reverse=True)); w.sort(key=lambda a: (key(a), a)); u = sorted({(key(a)[0], tuple(key(a)[1])) for a in w})
    return np.array(w, float), np.array([u.index((key(a)[0], tuple(key(a)[1]))) for a in w])


def lifts(n, dmax=6):
    """two unlike electrons lifted from k, l to K, L (K in the positive half, the other half gives the complex conjugate) by D = K^2 + L^2 - k^2 - l^2 <= dmax,
    in units of 2 pi / L; returns occupied and empty vectors, the lifts (k, l, K, L, class) and the classes, sorted by D"""
    sq = lambda a: sum(b * b for b in a); w = sorted(itertools.product(range(-5, 6), repeat=3), key=lambda a: (sq(a), a)); occ = w[:n]; emp = {a: i for i, a in enumerate(w[n:]) if sq(a) < dmax + sq(occ[-1])}; out = []
    for (i, k), (j, l), (a, K) in itertools.product(enumerate(occ), enumerate(occ), emp.items()):
        K, a = a, K; Q = tuple(x + y - z for x, y, z in zip(k, l, K))
        if K < (0, 0, 0) or Q not in emp or sq(K) + sq(Q) - sq(k) - sq(l) > dmax: continue
        one, two = sorted([(sq(k), sq(K)), (sq(l), sq(Q))]); c = (one[0], two[0], one[1], two[1], sq(tuple(x - y for x, y in zip(K, k))), sq(tuple(x - y for x, y in zip(Q, k)))); out.append((i, j, a, emp[Q], c))
    cls = sorted({c for *_, c in out}, key=lambda c: (c[2] + c[3] - c[0] - c[1], c)); return np.array(occ, float), np.array(list(emp), float), np.array([(*o, cls.index(c)) for *o, c in out]), cls


def build(instance):
    p = instance["params"]
    if instance["model"] != "HEG3D" or instance["lattice"] != "sc" or p.get("twist", "Gamma") != "Gamma": raise ValueError("this state is for the cube at Gamma")
    n = (int(p["N_up"]), int(p["N_dn"])); N = sum(n); rs = float(p["rs"]); L = (4 * np.pi * N / 3)**(1 / 3); b = 2 * np.pi / L; up = np.arange(N) < n[0]
    same = ((up[:, None] == up) & ~np.eye(N, dtype=bool)) * 1.; anti = (up[:, None] != up) * 1.; i, j = np.triu_indices(N, 1); cusp = rs * np.where(up[i] == up[j], .25, .5)
    occ = []
    for m in n:
        w, _ = half(16); k2 = (w**2).sum(1); o = np.argsort(k2, kind="stable")[:(m - 1) // 2]
        if m % 2 == 0 or (m > 1 and (k2 <= k2[o[-1]]).sum() != len(o)): raise ValueError("not a closed shell")
        occ.append(b * w[o])
    if n[0] == n[1]:
        full, emp, lift, _ = lifts(n[0]); h = len(occ[0]); wave = np.zeros((2, n[0], n[0]))                              # orbitals 1, cos, sin -> plane waves
        for a, k in enumerate(full):
            if not k.any(): wave[0, a, 0] = 1; continue
            m, sg = next((m, sg) for m in range(h) for sg in (1, -1) if np.allclose(occ[0][m], sg * b * k)); wave[0, a, 1 + m] = .5; wave[1, a, 1 + h + m] = -.5 * sg

    def single(q, x):
        G, st = half(40); use = st < max(q[k].shape[1] for k in "uyst"); G, st = G[use], st[use]; r = x.reshape(N, 3) / rs; g = G / np.sqrt((G**2).sum(1))[:, None]; pad = lambda a: jnp.concatenate([a, jnp.zeros((2, len(G)))], 1)[:, st]
        ph = r @ (b * G).T; c, s = jnp.cos(ph), jnp.sin(ph); C = jnp.stack([same @ c, anti @ c]); S = jnp.stack([same @ s, anti @ s])
        co = 2 / N * (c * C + s * S); si = 2 / N * (s * C - c * S)                                                    # sum over like / unlike others of cos, sin G.r_ij
        d = r[i] - r[j]; d = d - L * jnp.round(d / L); z = (d**2).sum(1); R = jnp.sqrt(z); w = 1 - z / (L / 2)**2
        U = -(jnp.where(w > 0, w, 0.)**3 * jnp.exp(-R / CONTACT) * cusp * CONTACT).sum() + .5 * (co * pad(q["u"])[:, None]).sum()
        m3 = q["v"].shape[0] // 2; one = (np.arange(m3)[:, None] == st) * 1.; A = jnp.einsum("tig,fg->itf", co, one).reshape(N, 2 * m3); V = jnp.einsum("tig,fg,ga->itfa", si, one, g).reshape(N, 2 * m3, 3)
        U = U + jnp.einsum("ifa,fh,iha->", V, q["v"], V) + jnp.einsum("if,fh,ih->", A, q["a"], A)
        sign, ln, D, rat = 1., U, [], []
        for t in (0, 1):
            if n[t] == 0: continue
            I = slice(0, n[0]) if t == 0 else slice(n[0], N); k = occ[t]; h = len(k); kk = np.concatenate([k, b * emp]) if "l" in q else k; kg = kk @ g.T
            al = r[I] @ kk.T + jnp.einsum("tig,tg,kg->ik", si[:, I], pad(q["y"]), kg); be = jnp.einsum("tig,tg,kg->ik", co[:, I], pad(q["s"]), kg**2)
            e = jnp.exp(-be); a, o = e * jnp.cos(al), e * jnp.sin(al); a, ae, o, oe = a[:, :h], a[:, h:], o[:, :h], o[:, h:]; M = jnp.concatenate([jnp.ones((n[t], 1)), a, o], 1)
            # det M may vanish while psi does not.  Everything is written with M' = M + z e_i e_k^T, z = +-1, at the largest element of the inverse:
            # M' is well conditioned, det M = v det M', and inverse(M) = B + (column a)(row o) / v.  No formula below divides by v.
            B = jnp.linalg.inv(jax.lax.stop_gradient(M)); at = jnp.argmax(jnp.abs(B)); hit = (jnp.arange(B.size) == at).reshape(B.shape) * 1.; z = jnp.where((B * hit).sum() < 0, -1., 1.)
            M = M + z * hit.T; sg, ld = jnp.linalg.slogdet(M); sign, ln = sign * sg, ln + ld; B = jnp.linalg.inv(M)
            col = z * B @ hit.sum(0); row = hit.sum(1) @ B; v = 1 - hit.sum(1) @ col; dM = jnp.stack([jnp.concatenate([jnp.zeros((n[t], 1)), -o * k[:, m], a * k[:, m]], 1) for m in range(3)])
            D.append((dM @ B, dM @ col, row, v))                                                                          # d_a of row i times the inverse
            if "l" in q:                                                                                                  # v R(K <- k), real and imaginary part
                Br, Bi, cr, ci = wave[0] @ B, wave[1] @ B, wave[0] @ col, wave[1] @ col
                rat.append((v * (Br @ ae - Bi @ oe) + jnp.outer(cr, row @ ae) - jnp.outer(ci, row @ oe), v * (Br @ oe + Bi @ ae) + jnp.outer(cr, row @ oe) + jnp.outer(ci, row @ ae)))
        tt = q["t"].shape[1]; use = st < tt; g, c, s = g[use], c[:, use], s[:, use]; t = q["t"][:, st[use]] / N; F = []
        for m, (Da, na, row, v) in enumerate(D):
            I = slice(0, n[0]) if m == 0 else slice(n[0], N); W = jnp.einsum("aij,ga->gij", Da, g); w = jnp.einsum("gii->ig", W); u = (g @ na).T * row[:, None]; X = jnp.einsum("ga,aj,i->gij", g, na, row); f, e = [], 0.
            for y in (c[I], s[I]):
                one, two = (w * y).sum(0), (u * y).sum(0); f.append(v * one + two)
                e = e + v * (one**2 - jnp.einsum("gij,gji,ig,jg->g", W, W, y, y)) + 2 * (one * two - jnp.einsum("gij,gij,ig,jg->g", W, X, y, y))
            F.append((f, e, v))
        if len(F) == 1: P = F[0][2] + t[0] @ F[0][1]
        else: P = F[0][2] * F[1][2] + t[0] @ (F[0][1] * F[1][2] + F[1][1] * F[0][2]) + 2 * t[1] @ (F[0][0][0] * F[1][0][0] + F[0][0][1] * F[1][0][1])
        if "l" in q: k, l, K, Q, c = lift[lift[:, 4] < q["l"].shape[0]].T; P = P + 2 / N * (q["l"][c] * (rat[0][0][k, K] * rat[1][0][l, Q] - rat[0][1][k, K] * rat[1][1][l, Q])).sum()
        return sign * jnp.sign(P), ln + jnp.log(jnp.abs(P))

    def apply_fn(params, x):
        q = {k: jnp.asarray(v) for k, v in params.items()}
        return jax.vmap(lambda y: single(q, y))(x)

    return apply_fn
