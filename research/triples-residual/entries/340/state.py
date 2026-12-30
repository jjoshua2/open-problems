# Dense 3D electron gas (sc, bcc or fcc cell, Gamma, closed shells): pair functions, momentum-dependent backflow, correlated pair motion, lifts of pairs.
# Prepared by an AI system (Claude).  Apache-2.0.
#
# Contract (QMBL verifier, --state jax:state.py:build): build(instance) returns apply_fn(params, x), x float64 of shape (batch, N * 3) in
# bohr with the N_up spin-up electrons first; it returns (sign, log|psi|), both of shape (batch,).
#
#   psi = exp(U) (1 + P) det_up det_dn          lengths in rs, G: reciprocal vectors of the cell, g = G / |G|, r_ij = r_i - r_j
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
import math
import numpy as np
import jax
import jax.numpy as jnp

CONTACT = 0.4                                            # range of the contact terms, in rs
TOP = 160                                                # largest |G|^2 of the wave sums, in units of (2 pi)^2 / volume^(2/3); the parameters say how many stars are used


def waves(lattice, qmax):
    """reciprocal vectors in units of 2 pi / a (a: edge of the cube that holds 1, 2 or 4 cells) up to qmax units of (2 pi)^2 / volume^(2/3), and the number of cells"""
    cn = {"sc": 1, "bcc": 2, "fcc": 4}[lattice]; top = qmax * cn**(2 / 3) * (1 + 1e-9); n = int(np.sqrt(top))
    ok = {1: lambda a: True, 2: lambda a: sum(a) % 2 == 0, 4: lambda a: len({b % 2 for b in a}) == 1}[cn]
    return [a for a in itertools.product(range(-n, n + 1), repeat=3) if ok(a) and sum(b * b for b in a) <= top], cn


def half(lattice, qmax):
    """one of each pair +-G, sorted into stars; returns the vectors and the star of each"""
    w = [a for a in waves(lattice, qmax)[0] if a > (0, 0, 0)]
    key = lambda a: (sum(b * b for b in a), sorted(map(abs, a), reverse=True)); w.sort(key=lambda a: (key(a), a)); u = sorted({(key(a)[0], tuple(key(a)[1])) for a in w})
    return np.array(w, float), np.array([u.index((key(a)[0], tuple(key(a)[1]))) for a in w])


def lifts(lattice, n, dmax=8):
    """two unlike electrons lifted from k, l to K, L (K in the positive half, the other half gives the complex conjugate) by D = K^2 + L^2 - k^2 - l^2 <= dmax,
    in units of (2 pi)^2 / volume^(2/3); returns occupied and empty vectors, the lifts (k, l, K, L, class) and the classes, sorted by D"""
    sq = lambda a: (a * a).sum(-1); w, cn = waves(lattice, 60); w = np.array(sorted(w, key=lambda a: (sum(b * b for b in a), a))); dmax = dmax * cn**(2 / 3) * (1 + 1e-9)
    occ, emp = w[:n], w[n:]; emp = emp[sq(emp) < dmax + sq(occ[-1])]; e = np.arange(len(emp)); up = e[emp[e, (emp != 0).argmax(1)] > 0]
    m = 2 * np.abs(w).max() + 2; at = -np.ones((2 * m + 1,) * 3, int); at[tuple(emp.T + m)] = e; out = []
    for i, k in enumerate(occ):
        Q = k + occ[:, None] - emp[up]; to = at[tuple(np.moveaxis(Q, -1, 0) + m)]; j, a = np.where((to >= 0) & (sq(emp[up]) + sq(Q) - sq(k) - sq(occ)[:, None] <= dmax)); K, Q = emp[up[a]], Q[j, a]
        x, y = np.stack([0 * j + sq(k), sq(K)], 1), np.stack([sq(occ[j]), sq(Q)], 1); swap = ((x[:, 0] > y[:, 0]) | ((x[:, 0] == y[:, 0]) & (x[:, 1] > y[:, 1])))[:, None]; x, y = np.where(swap, y, x), np.where(swap, x, y)
        out.append(np.stack([0 * j + i, j, up[a], to[j, a], x[:, 0], y[:, 0], x[:, 1], y[:, 1], sq(K - k), sq(Q - k)], 1))
    out = np.concatenate(out); cls, at = np.unique(out[:, 4:], axis=0, return_inverse=True); order = np.argsort(cls[:, 2] + cls[:, 3] - cls[:, 0] - cls[:, 1], kind="stable")
    return occ * 1., emp * 1., np.concatenate([out[:, :4], np.argsort(order)[at.ravel()][:, None]], 1), [tuple(map(int, c)) for c in cls[order]]


def keep(*f):
    """the arrays f, unchanged.  The product with the unit matrix makes the XLA compiler store them; without it, it computes them again for every use (14 times the cosines below)"""
    return tuple(jnp.tensordot(np.eye(len(f)), jnp.stack(f), 1))


def cossin(x):
    """cos and sin by their power series at half the angle; the XLA compiler has no vector version of its own, this is about 10 times faster"""
    h = np.pi * (x / (2 * np.pi) - jnp.round(x / (2 * np.pi))); y = h * h; c, s = 0., 0.
    for k in range(11, -1, -1): c = c * y + (-1)**k / math.factorial(2 * k); s = s * y + (-1)**k / math.factorial(2 * k + 1)
    s = s * h; return 1 - 2 * s * s, 2 * s * c


def nearest(d, a, cn):
    """nearest image of the separations d in the sc, bcc or fcc lattice with cube edge a"""
    d = d - a * jnp.round(d / a)
    if cn == 1: return d
    e = d - jnp.where(d > 0, .5, -.5) * a; c = [d, e] if cn == 2 else [d] + [jnp.where(np.arange(3) == m, d, e) for m in range(3)]; c = jnp.stack(c)
    return jnp.take_along_axis(c, jnp.argmin((c**2).sum(-1), 0)[None, :, None], 0)[0]


def _parent_build(instance, rule=True):                                                                 # rule=False: plain automatic differentiation, for tests
    p = instance["params"]
    if instance["model"] != "HEG3D" or instance["lattice"] not in ("sc", "bcc", "fcc") or p.get("twist", "Gamma") != "Gamma": raise ValueError("this state is for sc, bcc and fcc cells at Gamma")
    lat = instance["lattice"]; cn = {"sc": 1, "bcc": 2, "fcc": 4}[lat]
    n = (int(p["N_up"]), int(p["N_dn"])); N = sum(n); E = 3 * N; rs = float(p["rs"]); L = (4 * np.pi * N * cn / 3)**(1 / 3); b = 2 * np.pi / L; radius = L * {1: .5, 2: 3**.5 / 4, 4: 2**.5 / 4}[cn]
    sym = np.array([[0, 0, 0, 1, 1, 2], [0, 1, 2, 1, 2, 2]]); at6 = np.array([[0, 1, 2], [1, 3, 4], [2, 4, 5]]); third = np.array(list(itertools.combinations_with_replacement(range(3), 3))).T; at10 = np.array([[[list(map(tuple, third.T)).index(tuple(sorted((a, b, c)))) for c in range(3)] for b in range(3)] for a in range(3)]); spin = (np.arange(N) >= n[0]) * 1; mine = [slice(0, n[0]), slice(n[0], N)]
    i, j = np.triu_indices(N, 1); pairs = [(i[m], j[m]) for m in (spin[i] == spin[j], spin[i] != spin[j])]             # like pairs (first up-up, then down-down), unlike pairs
    contact = lambda R, ty: -rs * (.25, .5)[ty] * CONTACT * jnp.exp(-R / CONTACT) * jnp.where(R < radius, 1 - (R / radius)**2, 0.)**3
    occ = []
    for m in n:
        if m == 0: occ.append(np.zeros((0, 3))); continue
        w, _ = half(lat, 20); k2 = (w**2).sum(1); o = np.argsort(k2, kind="stable")[:(m - 1) // 2]
        if m % 2 == 0 or (m > 1 and (k2 <= k2[o[-1]]).sum() != len(o)): raise ValueError("not a closed shell")
        occ.append(b * w[o])
    if n[0] == n[1]:
        full, emp, lift, _ = lifts(lat, n[0]); h = len(occ[0]); wave = np.zeros((2, n[0], n[0]))                              # orbitals 1, cos, sin -> plane waves
        for a, k in enumerate(full):
            if not k.any(): wave[0, a, 0] = 1; continue
            m, sg = next((m, sg) for m in range(h) for sg in (1, -1) if np.allclose(occ[0][m], sg * b * k)); wave[0, a, 1 + m] = .5; wave[1, a, 1 + h + m] = -.5 * sg
        wave = wave.reshape(-1, n[0])
    turn = cossin if rule else lambda f: (jnp.cos(f), jnp.sin(f))

    def grid(w, v):
        """the waves G with their directions g, products of two components of g, |G|^2 and star, for the number of waves in w; how many waves and stars the three-electron terms v use"""
        G, st = half(lat, TOP); m = w["u"].shape[1]; G, st = b * G[:m], st[:m]; q2 = (G**2).sum(1); g = G / np.sqrt(q2)[:, None]; m3 = v.shape[0] // 2; low = int((st < m3).sum())
        return G, g, g[:, sym[0]] * g[:, sym[1]], q2, st, low, (np.arange(m3)[:, None] == st[:low]) * 1.

    # The sums over other electrons: U, X (backflow), Z (second order) and the pair tensors of the correlated motion, tau_ab(r_ij) = 2 / N sum_G t g_a g_b cos G.r_ij.
    # w: numbers u, y, s, t of every G for like and unlike spins; v, a: three-electron terms; r: positions in rs.
    def sums(w, v, a, r, pair_tensors=True):
        G, g, gg, q2, st, low, one = grid(w, v); m2, m4 = w["s"].shape[1], w["t"].shape[1]
        c, s = keep(*turn(r @ G.T)); tot = lambda f: jnp.stack([f[I].sum(0) for I in mine]); tc, ts = tot(c), tot(s)
        U = (w["u"][0] @ (tc**2 + ts**2 - np.array(n)[:, None]).sum(0)) / N + 2 / N * w["u"][1] @ (tc[0] * tc[1] + ts[0] * ts[1])
        # an electron meets the sums over its own spin (0) and the other one (1); its own share is 1 in a sum of cosines and 0 in one of sines
        own = lambda f, z, m: [2 / N * (z[0] * f[t, :m] + z[1] * f[1 - t, :m])[:, None] for t in (0, 1)]
        X = r + jnp.concatenate([s[I] @ (x * g) - c[I] @ (y * g) for I, x, y in zip(mine, own(tc, w["y"], None), own(ts, w["y"], None))])
        Z = jnp.concatenate([c[I, :m2] @ (x * gg[:m2]) + s[I, :m2] @ (y * gg[:m2]) for I, x, y in zip(mine, own(tc, w["s"], m2), own(ts, w["s"], m2))]) - 2 / N * w["s"][0] @ gg[:m2]
        if low:                                                                                                           # three-electron terms
            cl, sl = c[:, :low], s[:, :low]; C, S = (tc[spin, :low] - cl, tc[1 - spin, :low]), (ts[spin, :low] - sl, ts[1 - spin, :low])     # sums over the like and the unlike others
            A = jnp.concatenate([2 / N * (cl * f + sl * o) @ one.T for f, o in zip(C, S)], 1); V = jnp.concatenate([jnp.einsum("ig,fga->ifa", 2 / N * (sl * f - cl * o), one[:, :, None] * g[:low]) for f, o in zip(C, S)], 1)
            U = U + jnp.einsum("ifa,fh,iha->", V, v, V) + jnp.einsum("if,fh,ih->", A, a, A)
        U = U + sum(contact(jnp.sqrt((nearest(r[i] - r[j], L, cn)**2).sum(1)), ty).sum() for ty, (i, j) in enumerate(pairs))
        if not pair_tensors: return U, X, Z, None
        tau = tuple(((c[i, :m4] * c[j, :m4] + s[i, :m4] * s[j, :m4]) * (2 / N * t)) @ gg[:m4] for (i, j), t in zip(pairs, w["t"]))
        return U, X, Z, tau

    def slopes(w, v, a, r):
        """gradients and Laplacians of the same sums, and the pair tensors; derivatives along the 3 N coordinates are the last axis.  Every sum depends on r only through the separations r_ij"""
        G, g, g2, q2, st, low, one = grid(w, v); m2, m4, m3 = w["s"].shape[1], w["t"].shape[1], len(one); size = np.sqrt(q2)[:, None]; g3 = g[:, third[0]] * g[:, third[1]] * g[:, third[2]] * size
        c, s = keep(*turn(r @ G.T)); tot = lambda f: jnp.stack([f[I].sum(0) for I in mine]); tc, ts = tot(c), tot(s); own = lambda f, z, t: 2 / N * (z[0] * f[t, :z.shape[1]] + z[1] * f[1 - t, :z.shape[1]])[:, None]
        sines = lambda z, f: jnp.concatenate([s[I, :z.shape[1]] @ (own(tc, z, t) * f) - c[I, :z.shape[1]] @ (own(ts, z, t) * f) for t, I in enumerate(mine)])        # of every electron, sum_j sum_G z f sin G.r_ij
        cosines = lambda z, f: jnp.concatenate([c[I, :z.shape[1]] @ (own(tc, z, t) * f) + s[I, :z.shape[1]] @ (own(ts, z, t) * f) for t, I in enumerate(mine)]) - 2 / N * z[0] @ f

        def table(z, f, odd, t1, t2):                                                                                     # of every pair, sum_G z f cos or sin G.r_ij; 0 for i = j
            if 0 in (n[t1], n[t2]): return jnp.zeros((n[t1], n[t2], f.shape[1]))
            m = len(f); l = 2 / N * (z[(t1 != t2) * 1, :m, None] * f).T; one = lambda x: (x[mine[t1], None, :m] * l).reshape(-1, m); x = (one(s) @ c[mine[t2], :m].T - one(c) @ s[mine[t2], :m].T) if odd else (one(c) @ c[mine[t2], :m].T + one(s) @ s[mine[t2], :m].T)
            x = x.reshape(n[t1], -1, n[t2]).transpose(0, 2, 1); return x * (1 - np.eye(n[t1]))[:, :, None] if t1 == t2 else x

        def dense(z, f, odd, at):                                                                                         # derivative of sum_j along the coordinates: electron i, component, coordinate
            x = [[table(z, f, odd, t1, t2) if t1 <= t2 else None for t2 in (0, 1)] for t1 in (0, 1)]; x[1][0] = x[0][1].transpose(1, 0, 2) * (-1 if odd else 1); x = jnp.concatenate([jnp.concatenate(y, 1) for y in x])
            x = (jnp.eye(N)[:, :, None] * x.sum(1)[:, None] - x)[:, :, at]; return jnp.moveaxis(x, 1, -2).reshape(N, len(at), E)
        dU, lU = -sines(w["u"], G), -2 * ((w["u"][0] * q2) @ (tc**2 + ts**2 - np.array(n)[:, None]).sum(0) / N + 2 / N * (w["u"][1] * q2) @ (tc[0] * tc[1] + ts[0] * ts[1]))
        JX, LX, JZ, LZ = dense(w["y"], g2 * size, False, at6) + np.eye(E).reshape(N, 3, E), -2 * sines(w["y"], g * q2[:, None]), -dense(w["s"], g3[:m2], True, at10[sym[0], sym[1]]), -2 * cosines(w["s"], (g2 * q2[:, None])[:m2])
        T = [(table(w["t"], g2[:m4], False, *t)[:, :, at6], -table(w["t"], g3[:m4], True, *t)[:, :, at10], -2 * table(w["t"], (g2 * q2[:, None])[:m4], False, *t)[:, :, at6]) for t in ((0, 0), (1, 1), (0, 1))]
        DA, DV, A, V = [], [], [], []
        for ty, (i, j) in enumerate(pairs):
            if len(i) == 0: continue
            d = nearest(r[i] - r[j], L, cn); R = jnp.sqrt((d**2).sum(1)); h1 = jax.vmap(jax.grad(lambda R: contact(R, ty)))(R) / R; h2 = jax.vmap(jax.grad(jax.grad(lambda R: contact(R, ty))))(R); f = h1[:, None] * d
            dU, lU = dU.at[i].add(f).at[j].add(-f), lU + 2 * (h2 + 2 * h1).sum()
            if m3 == 0: continue
            cp, sp = keep(2 / N * (c[i, :low] * c[j, :low] + s[i, :low] * s[j, :low]), 2 / N * (s[i, :low] * c[j, :low] - c[i, :low] * s[j, :low])); star = lambda f: (one[:, :, None] * f[:low].reshape(low, 1, -1).transpose(1, 0, 2)).transpose(1, 0, 2).reshape(low, -1)

            def pairwise(F, odd): D = jnp.zeros((N, N) + F.shape[1:]).at[i, j].set(-F).at[j, i].set(-F if odd else F); return D.at[np.arange(N), np.arange(N)].set(-D.sum(1))
            gather = lambda F, odd: jnp.zeros((N,) + F.shape[1:]).at[i].add(F).at[j].add(-F if odd else F)
            DV.append(pairwise((cp @ star(g[:, :, None] * G[:, None])).reshape(-1, m3, 3, 3), True)); DA.append(pairwise(-(sp @ star(G)).reshape(-1, m3, 3), False)); A.append(gather(cp @ one.T, False)); V.append(gather((sp @ star(g)).reshape(-1, m3, 3), True))
        if m3:                                                                                                            # three-electron terms
            if len(A) == 1: v, a = v[:m3, :m3], a[:m3, :m3]
            k2 = np.array([q2[:low][st[:low] == f][0] for f in range(m3)] * len(A)); A, V, DA, DV = jnp.concatenate(A, 1), jnp.concatenate(V, 1), jnp.concatenate(DA, 2), jnp.concatenate(DV, 2); v, a = v + v.T, a + a.T; vV, aA = jnp.einsum("fh,iha->ifa", v, V), A @ a
            dU = dU + jnp.einsum("ifa,ikfab->kb", vV, DV) + jnp.einsum("if,ikfb->kb", aA, DA); f2, f1 = DV.transpose(0, 1, 3, 4, 2).reshape(-1, len(k2)), DA.transpose(0, 1, 3, 2).reshape(-1, len(k2))
            lU = lU + ((f2 @ v) * f2).sum() + ((f1 @ a) * f1).sum() - 2 * ((vV * V).sum(2) @ k2).sum() - 2 * ((aA * A) @ k2).sum()
        return dU.reshape(-1), lU, JX, JZ, LX, LZ, T

    def orbitals(t, X, Z, empty):
        """spin t: waves k, products of their components, number of occupied pairs of waves, phase and size of every wave at every electron, and the orbital matrix (1, cos, sin).
        det M may vanish while psi does not.  Everything is written with M' = M + z e_i e_k^T, z = +-1, at the largest element of the inverse: M' is well conditioned,
        det M = v det M', and inverse(M) = B + (column a)(row o) / v.  No formula below divides by v.  B: inverse of M' with the column a behind it."""
        m = n[t]; k = np.concatenate([occ[t], empty]); k6 = k[:, sym[0]] * k[:, sym[1]] * np.where(sym[0] == sym[1], 1., 2.); h = len(occ[t])
        al, be = X[mine[t]] @ k.T, Z[mine[t]] @ k6.T; e = jnp.exp(-be); a, o = keep(e * jnp.cos(al), e * jnp.sin(al)); M = jnp.concatenate([jnp.ones((m, 1)), a[:, :h], o[:, :h]], 1)
        B = jnp.linalg.inv(jax.lax.stop_gradient(M)); at = jnp.argmax(jnp.abs(B)); hit = (jnp.arange(B.size) == at).reshape(B.shape) * 1.; z = jnp.where((B * hit).sum() < 0, -1., 1.)
        M = M + z * hit.T; sg, ld = jnp.linalg.slogdet(M); B = jnp.linalg.inv(M); col = z * B @ hit.sum(0); return k, k6, h, a, o, sg, ld, jnp.concatenate([B, col[:, None]], 1), hit.sum(1) @ B, 1 - hit.sum(1) @ col

    def lifted(q):
        """the lifts k1, k2 -> K, Q with their numbers, and the empty waves they use"""
        if "l" not in q: return None, np.zeros((0, 3))
        k1, k2, K, Q, cls = lift[lift[:, 4] < q["l"].shape[0]].T; used, K = np.unique(np.concatenate([K, Q]), return_inverse=True); K, Q = K.reshape(2, -1); return (k1, k2, K, Q, 2 / N * q["l"][cls]), b * emp[used]

    def both(f, m):                                                                                                       # (real and imaginary rows) x (real and imaginary columns) -> complex product, real part first
        a, c = f[:m], f[m:]; k = f.shape[1] // 2; return jnp.concatenate([a[:, :k] - c[:, k:], a[:, k:] + c[:, :k]], 1)

    def value(q, w, r):
        U, X, Z, tau = sums(w, q["v"], q["a"], r); sign, ln, D, rat = 1., U, [], []; lift, empty = lifted(q)
        for t in (0, 1):
            m = n[t]
            if m == 0: continue
            k, _, h, a, o, sg, ld, B, row, v = orbitals(t, X, Z, empty); sign, ln = sign * sg, ln + ld; kc = np.concatenate([np.zeros((1, 3)), k[:h], k[:h]]); F = jnp.concatenate([jnp.zeros((m, 1)), -o[:, :h], a[:, :h]], 1)
            D.append(((F @ (kc[:, :, None] * B[:, None]).reshape(m, -1)).reshape(m, 3, m + 1), row, v))                # d_a of row i times the inverse
            if lift: f = jnp.concatenate([a[:, h:], o[:, h:]], 1); W = wave @ B; rat.append(both(v * W[:, :m] @ f + jnp.outer(W[:, m], row @ f), m))     # v R(K <- k), real and imaginary part
        P, one, first = 1., [], 0                                                                                         # correlated motion: d_a^i d_b^j acts on the determinants
        for G, row, v in D:
            m = len(row); i, j = np.triu_indices(m, 1); T = tau[0][first:first + len(i)][:, at6]; first += len(i); x = np.arange(m); dg, na = G[x, :, x], G[:, :, m]; ri, rj = row[i][:, None], row[j][:, None]
            two = lambda F, H: ((T @ F[:, :, None])[:, :, 0] * H).sum(); Dij, Dji = G[i, :, j], G[j, :, i]           # sum T_ab H_a F_b
            one.append((v * dg + na * row[:, None], v, two(v * dg[j] + na[j] * rj, dg[i]) + two(dg[j], na[i] * ri) - two(v * Dji + na[j] * ri, Dij) - two(Dji, na[i] * rj)))
        if len(D) == 1: P = D[0][2] + one[0][2]
        else:
            (e0, v0, l0), (e1, v1, l1) = one; T = tau[1].reshape(n[0], n[1], 6)[:, :, at6]; P = v0 * v1 + l0 * v1 + l1 * v0 + (jnp.einsum("ijab,ia->jb", T, e0) * e1).sum()
        if lift: k1, k2, K, Q, cl = lift; m = rat[0].shape[1] // 2; P = P + (cl * (rat[0][k1, K] * rat[1][k2, Q] - rat[0][k1, m + K] * rat[1][k2, m + Q])).sum()
        return sign * jnp.sign(P), ln + jnp.log(jnp.abs(P))

    def closed(q, w, r):
        """gradient and Laplacian of ln|psi|.  Names d. and l. are gradients (the 3 N coordinates are the last axis) and Laplacians."""
        _, X, Z, _ = sums(w, q["v"], q["a"], r, False); grad, lap, JX, JZ, LX, LZ, tables = slopes(w, q["v"], q["a"], r); lift, empty = lifted(q); S, rat = [], []; ein = jnp.einsum
        for t in (0, 1):
            m, I = n[t], mine[t]
            if m == 0: continue
            k, k6, h, a, o, _, _, B, row, v = orbitals(t, X, Z, empty); x = np.arange(m); A, O = a[..., None], o[..., None]; zero = lambda f: jnp.zeros((m, 1) + f.shape[2:])
            da, db, la, lb = k @ JX[I], k6 @ JZ[I], LX[I] @ k.T, LZ[I] @ k6.T; aa, ab, bb = ((f * g).sum(2) for f, g in ((da, da), (da, db), (db, db)))
            dA, dO = keep(-O * da - A * db, A * da - O * db); lA, lO = -o * la - a * lb + a * (bb - aa) + 2 * o * ab, a * la - o * lb + o * (bb - aa) - 2 * a * ab
            pick = lambda f, g: jnp.concatenate([zero(f), f[:, :h], g[:, :h]], 1); dM, lM = pick(dA, dO), pick(lA, lO); flat = lambda f: f.reshape(m, -1)
            W = B.T @ dM; Wm = W[:, :m]                                                                                   # W: slopes of the orbitals times B (electron i, electron j, coordinate); d B = -B W, l B = B H
            S2 = ein("ije,jle->il", Wm, W); LM = lM @ B; H = 2 * S2 - LM
            grad = grad + ein("iie->e", Wm); lap = lap + jnp.trace(LM) - jnp.trace(S2); drow, lrow, dv, lv = -(row @ flat(Wm)).reshape(m, E), row @ H[:, :m], row @ W[:, m], -row @ H[:, m]
            # derivatives of the orbitals with respect to X, times B: G (electron i, component, electron j), and its slopes
            kc = np.concatenate([np.zeros((1, 3)), k[:h], k[:h]]); KB = (kc[:, :, None] * B[:, None]).reshape(m, -1); G = (pick(-o, a) @ KB).reshape(m, 3, m + 1); Gm = G[:, :, :m].reshape(3 * m, m)
            Y = (KB.T @ pick(-dO, dA)).reshape(m, 3, m + 1, E); dG = Y - (Gm @ flat(W)).reshape(m, 3, m + 1, E); lG = (pick(-lO, lA) @ KB).reshape(m, 3, m + 1) - 2 * ein("iaje,jle->ial", Y[:, :, :m], W) + (Gm @ H).reshape(m, 3, m + 1)
            g, dg, lg, na, dna, lna = G[x, :, x], dG[x, :, x], lG[x, :, x], G[:, :, m], dG[:, :, m], lG[:, :, m]; R, dR = row[:, None], drow[:, None]
            mix = lambda s: (v * g + s * na * R, dv * g[..., None] + v * dg + s * (dna * R[..., None] + na[..., None] * dR), lv * g + v * lg + 2 * dg @ dv + s * (lna * R + na * lrow[:, None] + 2 * (dna * dR).sum(2)))
            e, de, le = mix(1.); p, dp, lp = mix(2.)
            # like pairs: l = 1/2 sum_ij T_ab (g_ia p_jb - G_iaj q_jbi)
            T, DT, LT = tables[t]; G, dG, lG = G[:, :, :m], dG[:, :, :m], lG[:, :, :m]; c = na[..., None] * row; q_, lq = v * G + 2 * c, lv * G + v * lG + 2 * dG @ dv + 2 * (lna[..., None] * row + na[..., None] * lrow + 2 * ein("jbe,ie->jbi", dna, drow))
            dq = dv * G[..., None] + v * dG + 2 * (dna[:, :, None] * R + na[:, :, None, None] * drow)
            Pt, Gt, Qt, Ht = ein("ijab,jb->ia", T, p), ein("ijab,ia->jb", T, g), ein("ijab,jbi->iaj", T, q_), ein("ijab,iaj->jbi", T, G); Om = g[:, None, :, None] * p[None, :, None] - G.transpose(0, 2, 1)[..., None] * q_.transpose(2, 0, 1)[:, :, None]
            l = .5 * ((g * Pt).sum() - (G * Qt).sum()); vec = lambda f, d: f.reshape(-1) @ d.reshape(-1, E); dl = .5 * (vec(Pt, dg) + vec(Gt, dp) - vec(Qt, dG) - vec(Ht, dq))
            ll = .5 * ((lg * Pt).sum() + (lp * Gt).sum() - (lG * Qt).sum() - (lq * Ht).sum() + (LT * Om).sum()) + ((T.transpose(0, 2, 1, 3).reshape(3 * m, 3 * m) @ dp.reshape(3 * m, E)) * dg.reshape(3 * m, E)).sum()
            swap = dq.transpose(2, 0, 1, 3); ll = ll - ((T @ swap) * dG.transpose(0, 2, 1, 3)).sum(); f = .5 * ein("ijabc,ijab->ijc", DT, Om); dl = dl.reshape(N, 3).at[I].add(f.sum(1) - f.sum(0)).reshape(-1)
            own = lambda f: f[..., 3 * I.start:3 * I.stop].reshape(f.shape[:-1] + (m, 3)); bg, bp, bG, bq = own(dg), own(dp), own(dG), own(dq)                # derivatives along the electrons of this spin only
            Dp, Dg, Dq, Dh = ein("ijabc,jb->ijac", DT, p), ein("ijabc,ia->ijbc", DT, g), ein("ijabc,jbi->ijac", DT, q_), ein("ijabc,iaj->ijbc", DT, G); i, j = x[:, None], x[None]
            ll = ll + (Dp.sum(1) * bg[x, :, x]).sum() - (Dp * bg[i, :, j]).sum() + (Dg * bp[j, :, i]).sum() - (Dg.sum(0) * bp[x, :, x]).sum()
            ll = ll - (Dq * bG[i, :, j, i]).sum() + (Dq * bG[i, :, j, j]).sum() - (Dh * bq[j, :, i, i]).sum() + (Dh * bq[j, :, i, j]).sum(); S.append((v, dv, lv, e, de, le, l, dl, ll))
            if lift:
                f, df, lf = jnp.concatenate([a[:, h:], o[:, h:]], 1), jnp.concatenate([dA[:, h:], dO[:, h:]], 1), jnp.concatenate([lA[:, h:], lO[:, h:]], 1); F = f.shape[1]; be, ga = wave @ B[:, :m], wave @ B[:, m]
                Ps = df - f.T @ Wm; La = lf - 2 * ein("ije,jfe->if", Wm, df) + H[:, :m] @ f; rf, bf = row @ f, be @ f; bP = (be @ flat(Ps)).reshape(2 * m, F, E); rP = (row @ flat(Ps)).reshape(F, E); dga = -be @ W[:, m]
                rat.append((both(v * bf + jnp.outer(ga, rf), m), both(bf[..., None] * dv + v * bP + dga[:, None] * rf[:, None] + ga[:, None, None] * rP, m),
                            both(lv * bf + v * be @ La + 2 * bP @ dv + jnp.outer(be @ H[:, m], rf) + jnp.outer(ga, row @ La) + 2 * dga @ rP.T, m)))
        if len(S) == 1: v, dv, lv, _, _, _, l, dl, ll = S[0]; P, dP, lP = v + l, dv + dl, lv + ll
        else:
            (v0, dv0, lv0, e0, de0, le0, l0, dl0, ll0), (v1, dv1, lv1, e1, de1, le1, l1, dl1, ll1) = S; T, DT, LT = tables[2]
            F0, F1 = ein("ijab,jb->ia", T, e1), ein("ijab,ia->jb", T, e0); K0, K1 = ein("ijabc,jb->ijac", DT, e1), ein("ijabc,ia->ijbc", DT, e0); f = ein("ijac,ia->ijc", K0, e0)
            P = v0 * v1 + l0 * v1 + l1 * v0 + (e0 * F0).sum(); dP = dv0 * (v1 + l1) + dv1 * (v0 + l0) + dl0 * v1 + dl1 * v0 + vec(F0, de0) + vec(F1, de1) + jnp.concatenate([f.sum(1), -f.sum(0)]).reshape(-1)
            x, y = np.arange(n[0]), np.arange(n[1]); i, j = x[:, None], y[None]; d0, d1 = de0.reshape(n[0], 3, N, 3), de1.reshape(n[1], 3, N, 3); lP = lv0 * (v1 + l1) + lv1 * (v0 + l0) + ll0 * v1 + ll1 * v0 + 2 * (dv0 @ dv1 + dl0 @ dv1 + dl1 @ dv0) + (le0 * F0).sum() + (le1 * F1).sum()
            lP = lP + 2 * (de0.reshape(-1, E) * (T.transpose(0, 2, 1, 3).reshape(3 * n[0], -1) @ de1.reshape(-1, E))).sum() + ein("ijab,ia,jb->", LT, e0, e1) + 2 * ((K0.sum(1) * d0[x, :, x]).sum() - (K0 * d0[i, :, n[0] + j]).sum() + (K1 * d1[j, :, i]).sum() - (K1.sum(0) * d1[y, :, n[0] + y]).sum())
        if lift:
            k1, k2, K, Q, cl = lift; m = rat[0][0].shape[1] // 2
            re0, im0, re1, im1 = (tuple(f[k, c] for f in s) for s, k, c in ((rat[0], k1, K), (rat[0], k1, m + K), (rat[1], k2, Q), (rat[1], k2, m + Q)))
            for sg, (f, df, lf), (g, dg, lg) in ((1., re0, re1), (-1., im0, im1)): P = P + sg * cl @ (f * g); dP = dP + sg * ((cl * g) @ df + (cl * f) @ dg); lP = lP + sg * cl @ (lf * g + f * lg + 2 * (df * dg).sum(1))
        return grad + dP / P, lap + lP / P - dP @ dP / P**2

    # The rule gives the exact gradient and the exact sum of the second derivatives (Laplacian), which is all that a kinetic energy uses; single second
    # derivatives and derivatives with respect to the parameters are not followed.  check.py compares it with plain automatic differentiation.
    @jax.custom_jvp
    def psi(q, w, r): return value(q, w, r)

    @psi.defjvp
    def follow(primals, tangents):
        (q, w, r), dr = primals, tangents[2]; q0, w0, r0 = jax.lax.stop_gradient(primals); grad, lap = closed(q0, w0, r0); sign, ln = psi(q, w, r)
        return (sign, ln), (jnp.zeros_like(sign), grad @ dr.reshape(-1) + ((r - r0) * dr).sum() / E * lap)

    def apply_fn(params, x):
        q = {k: jnp.asarray(v) for k, v in params.items()}; _, st = half(lat, TOP); st = st[st < max(q["u"].shape[1], q["y"].shape[1])]                    # numbers of every wave from those of the stars
        w = {k: jnp.concatenate([q[k], jnp.zeros((2, max(0, st[-1] + 1 - q[k].shape[1])))], 1)[:, st if k in "uy" else st[st < q[k].shape[1]]] for k in "uyst"}; q = {k: q[k] for k in q if k in "val"}

        def single(y): r = y.reshape(N, 3) / rs; return (psi if rule else value)(*jax.tree.map(lambda f: f + 0 * r[0, 0], (q, w)), r)          # the verifier's forward Laplacian wants every argument to depend on x
        return jax.vmap(single)(x)

    return apply_fn

# Constants from the selected frozen arm, parent d9927d9dc12ebdfcc9641e33451fd595c547218d
_instance = 'HEG3D/sc_14_P_7_7_1'
_offset = 0.29367691591179435
_local = [[-8.793066961264572e-05, -0.0002760893331187024, -0.003855128630857651, 0.0005754613151415023, -0.0033698469486096215, 0.0033320998117676442, 0.004076597131145892, 0.0009095556558664491], [-0.0024122605705688355, -0.0016044675550677865, -0.0004666755091674556, 0.0015660046296203426, 0.00015100069008387872, 0.001366634476529034, 0.0015365122369692741, 0.0024455083324672923], [0.00710014312625021, 0.009244386020152984, -0.000700162306765527, -0.003490911962551087, -0.0029297836555450376, -0.000533297180590641, -0.0006759247903826741, -0.0015157004489378823]]
_rs = 1.0
_dk = 1.6172394250986692
_cc = [0.0013091319813531583, 0.0013091319813531583, 0.0013091319813531583, 7.540218141564612e-05, 7.540218141564612e-05, 7.540218141564612e-05, 7.540218141564612e-05, 7.540218141564612e-05, 7.540218141564612e-05, 9.981964918126506e-06, 9.981964918126506e-06, 9.981964918126506e-06, 9.981964918126506e-06, 3.9119258798803035e-05, 3.9119258798803035e-05, 3.9119258798803035e-05, 3.770806713916799e-06, 3.770806713916799e-06, 3.770806713916799e-06, 3.770806713916799e-06, 3.770806713916799e-06, 3.770806713916799e-06, 3.770806713916799e-06, 3.770806713916799e-06, 3.770806713916799e-06, 3.770806713916799e-06, 3.770806713916799e-06, 3.770806713916799e-06, 3.878420453909113e-07, 3.878420453909113e-07, 3.878420453909113e-07, 3.878420453909113e-07, 3.878420453909113e-07, 3.878420453909113e-07, 3.878420453909113e-07, 3.878420453909113e-07, 3.878420453909113e-07, 3.878420453909113e-07, 3.878420453909113e-07, 3.878420453909113e-07, 7.513355965677971e-07, 7.513355965677971e-07, 7.513355965677971e-07, 7.513355965677971e-07, 7.513355965677971e-07, 7.513355965677971e-07]
_ss = [-0.00012050551328085486, -0.00012050551328085486, -0.00012050551328085486, -8.497379448754952e-06, -8.497379448754952e-06, -8.497379448754952e-06, -8.497379448754952e-06, -8.497379448754952e-06, -8.497379448754952e-06, 4.830861083140097e-06, 4.830861083140097e-06, 4.830861083140097e-06, 4.830861083140097e-06, -2.798972483133906e-06, -2.798972483133906e-06, -2.798972483133906e-06, -3.6794042211239253e-07, -3.6794042211239253e-07, -3.6794042211239253e-07, -3.6794042211239253e-07, -3.6794042211239253e-07, -3.6794042211239253e-07, -3.6794042211239253e-07, -3.6794042211239253e-07, -3.6794042211239253e-07, -3.6794042211239253e-07, -3.6794042211239253e-07, -3.6794042211239253e-07, 3.1653014913672773e-06, 3.1653014913672773e-06, 3.1653014913672773e-06, 3.1653014913672773e-06, 3.1653014913672773e-06, 3.1653014913672773e-06, 3.1653014913672773e-06, 3.1653014913672773e-06, 3.1653014913672773e-06, 3.1653014913672773e-06, 3.1653014913672773e-06, 3.1653014913672773e-06, -3.595977205324947e-07, -3.595977205324947e-07, -3.595977205324947e-07, -3.595977205324947e-07, -3.595977205324947e-07, -3.595977205324947e-07]
_waves = [[-1.6172394250986692, 0.0, 0.0], [0.0, -1.6172394250986692, 0.0], [0.0, 0.0, -1.6172394250986692], [-1.6172394250986692, -1.6172394250986692, 0.0], [-1.6172394250986692, 0.0, -1.6172394250986692], [-1.6172394250986692, 0.0, 1.6172394250986692], [-1.6172394250986692, 1.6172394250986692, 0.0], [0.0, -1.6172394250986692, -1.6172394250986692], [0.0, -1.6172394250986692, 1.6172394250986692], [-1.6172394250986692, -1.6172394250986692, -1.6172394250986692], [-1.6172394250986692, -1.6172394250986692, 1.6172394250986692], [-1.6172394250986692, 1.6172394250986692, -1.6172394250986692], [-1.6172394250986692, 1.6172394250986692, 1.6172394250986692], [-3.2344788501973385, 0.0, 0.0], [0.0, -3.2344788501973385, 0.0], [0.0, 0.0, -3.2344788501973385], [-3.2344788501973385, -1.6172394250986692, 0.0], [-3.2344788501973385, 0.0, -1.6172394250986692], [-3.2344788501973385, 0.0, 1.6172394250986692], [-3.2344788501973385, 1.6172394250986692, 0.0], [-1.6172394250986692, -3.2344788501973385, 0.0], [-1.6172394250986692, 0.0, -3.2344788501973385], [-1.6172394250986692, 0.0, 3.2344788501973385], [-1.6172394250986692, 3.2344788501973385, 0.0], [0.0, -3.2344788501973385, -1.6172394250986692], [0.0, -3.2344788501973385, 1.6172394250986692], [0.0, -1.6172394250986692, -3.2344788501973385], [0.0, -1.6172394250986692, 3.2344788501973385], [-3.2344788501973385, -1.6172394250986692, -1.6172394250986692], [-3.2344788501973385, -1.6172394250986692, 1.6172394250986692], [-3.2344788501973385, 1.6172394250986692, -1.6172394250986692], [-3.2344788501973385, 1.6172394250986692, 1.6172394250986692], [-1.6172394250986692, -3.2344788501973385, -1.6172394250986692], [-1.6172394250986692, -3.2344788501973385, 1.6172394250986692], [-1.6172394250986692, -1.6172394250986692, -3.2344788501973385], [-1.6172394250986692, -1.6172394250986692, 3.2344788501973385], [-1.6172394250986692, 1.6172394250986692, -3.2344788501973385], [-1.6172394250986692, 1.6172394250986692, 3.2344788501973385], [-1.6172394250986692, 3.2344788501973385, -1.6172394250986692], [-1.6172394250986692, 3.2344788501973385, 1.6172394250986692], [-3.2344788501973385, -3.2344788501973385, 0.0], [-3.2344788501973385, 0.0, -3.2344788501973385], [-3.2344788501973385, 0.0, 3.2344788501973385], [-3.2344788501973385, 3.2344788501973385, 0.0], [0.0, -3.2344788501973385, -3.2344788501973385], [0.0, -3.2344788501973385, 3.2344788501973385]]
_ks = [[-1.6172394250986692, -1.6172394250986692, 0.0], [1.6172394250986692, 1.6172394250986692, 1.6172394250986692], [0.0, 0.0, -1.6172394250986692], [1.6172394250986692, 1.6172394250986692, 0.0], [1.6172394250986692, 1.6172394250986692, -1.6172394250986692], [0.0, 0.0, 1.6172394250986692], [1.6172394250986692, 0.0, 0.0], [0.0, 1.6172394250986692, 0.0], [-1.6172394250986692, 0.0, -1.6172394250986692], [0.0, -1.6172394250986692, 0.0], [1.6172394250986692, 0.0, 1.6172394250986692], [-1.6172394250986692, 0.0, 1.6172394250986692], [1.6172394250986692, 0.0, -1.6172394250986692], [-1.6172394250986692, 1.6172394250986692, 0.0], [1.6172394250986692, -1.6172394250986692, 0.0], [1.6172394250986692, -1.6172394250986692, -1.6172394250986692], [1.6172394250986692, -1.6172394250986692, 1.6172394250986692], [0.0, -1.6172394250986692, -1.6172394250986692], [-1.6172394250986692, 0.0, 0.0], [0.0, 1.6172394250986692, 1.6172394250986692], [0.0, -1.6172394250986692, 1.6172394250986692], [0.0, 1.6172394250986692, -1.6172394250986692], [-1.6172394250986692, 1.6172394250986692, 1.6172394250986692], [-1.6172394250986692, 1.6172394250986692, -1.6172394250986692], [-1.6172394250986692, -1.6172394250986692, 1.6172394250986692], [-1.6172394250986692, -1.6172394250986692, -1.6172394250986692], [3.2344788501973385, -1.6172394250986692, 0.0], [-3.2344788501973385, 1.6172394250986692, 0.0], [3.2344788501973385, 0.0, -1.6172394250986692], [-3.2344788501973385, 0.0, 1.6172394250986692], [3.2344788501973385, 0.0, 1.6172394250986692], [-3.2344788501973385, 0.0, -1.6172394250986692], [3.2344788501973385, 1.6172394250986692, 0.0], [-3.2344788501973385, -1.6172394250986692, 0.0], [3.2344788501973385, -1.6172394250986692, -1.6172394250986692], [-3.2344788501973385, 1.6172394250986692, 1.6172394250986692], [3.2344788501973385, -1.6172394250986692, 1.6172394250986692], [-3.2344788501973385, 1.6172394250986692, -1.6172394250986692], [3.2344788501973385, 1.6172394250986692, -1.6172394250986692], [-3.2344788501973385, -1.6172394250986692, 1.6172394250986692], [3.2344788501973385, 1.6172394250986692, 1.6172394250986692], [-3.2344788501973385, -1.6172394250986692, -1.6172394250986692], [-1.6172394250986692, 3.2344788501973385, 0.0], [1.6172394250986692, -3.2344788501973385, 0.0], [0.0, 3.2344788501973385, -1.6172394250986692], [0.0, -3.2344788501973385, 1.6172394250986692], [0.0, 3.2344788501973385, 1.6172394250986692], [0.0, -3.2344788501973385, -1.6172394250986692], [1.6172394250986692, 3.2344788501973385, 0.0], [-1.6172394250986692, -3.2344788501973385, 0.0], [-1.6172394250986692, 3.2344788501973385, -1.6172394250986692], [1.6172394250986692, -3.2344788501973385, 1.6172394250986692], [-1.6172394250986692, 3.2344788501973385, 1.6172394250986692], [1.6172394250986692, -3.2344788501973385, -1.6172394250986692], [1.6172394250986692, 3.2344788501973385, -1.6172394250986692], [-1.6172394250986692, -3.2344788501973385, 1.6172394250986692], [1.6172394250986692, 3.2344788501973385, 1.6172394250986692], [-1.6172394250986692, -3.2344788501973385, -1.6172394250986692], [-1.6172394250986692, 0.0, 3.2344788501973385], [1.6172394250986692, 0.0, -3.2344788501973385], [0.0, -1.6172394250986692, 3.2344788501973385], [0.0, 1.6172394250986692, -3.2344788501973385], [0.0, 1.6172394250986692, 3.2344788501973385], [0.0, -1.6172394250986692, -3.2344788501973385], [1.6172394250986692, 0.0, 3.2344788501973385], [-1.6172394250986692, 0.0, -3.2344788501973385], [-1.6172394250986692, -1.6172394250986692, 3.2344788501973385], [1.6172394250986692, 1.6172394250986692, -3.2344788501973385], [-1.6172394250986692, 1.6172394250986692, 3.2344788501973385], [1.6172394250986692, -1.6172394250986692, -3.2344788501973385], [1.6172394250986692, -1.6172394250986692, 3.2344788501973385], [-1.6172394250986692, 1.6172394250986692, -3.2344788501973385], [1.6172394250986692, 1.6172394250986692, 3.2344788501973385], [-1.6172394250986692, -1.6172394250986692, -3.2344788501973385]]
_idx = [[0, 0, 8, 11, 13, 13, 17, 20, 21, 19, 14, 14, 12, 10, 8, 11, 12, 3, 10, 3, 17, 20, 21, 19, 9, 9, 9, 9, 2, 2, 2, 2, 5, 5, 5, 5, 7, 7, 7, 7, 9, 9, 9, 9, 2, 2, 2, 5, 5, 5, 7, 7, 2, 7, 5, 7, 18, 18, 18, 18, 18, 18, 18, 18, 6, 6, 6, 6, 6, 6, 6, 6, 0, 8, 11, 13, 17, 20, 21, 19, 14, 12, 10, 3, 15, 15, 16, 16, 4, 4, 1, 1, 15, 16, 4, 1, 26, 26, 28, 30, 28, 32, 30, 32, 23, 23, 22, 22, 42, 42, 44, 46, 23, 22, 44, 48, 46, 48, 24, 24, 58, 58, 60, 62, 24, 60, 64, 62, 64, 25, 25, 65, 65, 63, 61, 25, 63, 59, 61, 59, 49, 49, 47, 45, 47, 45, 43, 43, 33, 33, 31, 31, 29, 29, 27, 27, 26, 28, 30, 32, 34, 36, 38, 40, 42, 44, 46, 48, 50, 52, 54, 56, 58, 60, 62, 64, 66, 68, 70, 72, 65, 63, 61, 59, 73, 71, 69, 67, 49, 47, 45, 43, 57, 55, 53, 51, 33, 31, 29, 27, 41, 39, 37, 35], [1, 4, 1, 4, 15, 16, 1, 4, 16, 15, 2, 5, 9, 9, 16, 15, 7, 2, 7, 5, 6, 6, 6, 6, 19, 1, 21, 4, 19, 1, 7, 16, 21, 4, 7, 15, 2, 16, 5, 15, 3, 10, 12, 6, 10, 14, 6, 12, 14, 6, 14, 6, 3, 12, 3, 10, 3, 10, 12, 14, 15, 1, 16, 4, 9, 7, 2, 5, 20, 17, 21, 19, 6, 6, 6, 6, 7, 7, 5, 2, 7, 5, 2, 9, 5, 7, 2, 7, 9, 5, 9, 2, 19, 21, 20, 17, 23, 22, 22, 23, 13, 8, 13, 11, 10, 14, 12, 14, 15, 16, 16, 15, 6, 6, 14, 17, 14, 20, 3, 12, 15, 4, 4, 15, 6, 12, 17, 12, 21, 3, 10, 16, 1, 1, 16, 6, 10, 20, 10, 19, 4, 1, 1, 4, 3, 3, 19, 21, 4, 1, 3, 1, 3, 4, 10, 12, 13, 11, 18, 18, 22, 23, 18, 18, 14, 20, 9, 9, 16, 15, 9, 9, 12, 21, 2, 2, 4, 15, 2, 2, 10, 19, 5, 5, 1, 16, 5, 5, 3, 19, 7, 7, 1, 4, 7, 7, 3, 10, 6, 6, 1, 4, 6, 6], [2, 5, 9, 9, 5, 2, 18, 18, 18, 18, 22, 23, 22, 23, 7, 7, 24, 24, 25, 25, 22, 23, 24, 25, 2, 8, 5, 11, 9, 0, 20, 13, 9, 0, 17, 13, 20, 8, 17, 11, 18, 23, 22, 13, 18, 22, 11, 18, 23, 8, 18, 0, 24, 24, 25, 25, 9, 2, 5, 7, 19, 17, 21, 20, 13, 0, 11, 8, 23, 22, 24, 25, 7, 5, 2, 9, 5, 2, 9, 9, 18, 18, 18, 18, 13, 11, 13, 8, 11, 0, 8, 0, 18, 18, 18, 18, 11, 8, 0, 0, 24, 24, 25, 25, 9, 5, 9, 2, 20, 17, 0, 0, 20, 17, 24, 24, 25, 25, 2, 7, 21, 17, 8, 8, 21, 23, 23, 25, 25, 5, 7, 19, 20, 11, 11, 19, 22, 22, 24, 24, 19, 21, 13, 13, 22, 23, 23, 22, 10, 12, 16, 14, 15, 14, 15, 16, 18, 18, 8, 0, 18, 18, 24, 25, 9, 9, 17, 0, 9, 9, 24, 25, 2, 2, 17, 8, 2, 2, 23, 25, 5, 5, 20, 11, 5, 5, 22, 24, 7, 7, 21, 13, 7, 7, 22, 23, 6, 6, 12, 14, 6, 6, 16, 15], [3, 3, 10, 12, 14, 14, 19, 21, 20, 17, 13, 13, 11, 8, 10, 12, 11, 0, 8, 0, 19, 21, 20, 17, 7, 7, 7, 7, 5, 5, 5, 5, 2, 2, 2, 2, 9, 9, 9, 9, 7, 7, 7, 7, 5, 5, 5, 2, 2, 2, 9, 9, 5, 9, 2, 9, 6, 6, 6, 6, 6, 6, 6, 6, 18, 18, 18, 18, 18, 18, 18, 18, 3, 10, 12, 14, 19, 21, 20, 17, 13, 11, 8, 0, 22, 22, 23, 23, 24, 24, 25, 25, 22, 23, 24, 25, 27, 27, 29, 31, 29, 33, 31, 33, 16, 16, 15, 15, 43, 43, 45, 47, 16, 15, 45, 49, 47, 49, 4, 4, 59, 59, 61, 63, 4, 61, 65, 63, 65, 1, 1, 64, 64, 62, 60, 1, 62, 58, 60, 58, 48, 48, 46, 44, 46, 44, 42, 42, 32, 32, 30, 30, 28, 28, 26, 26, 27, 29, 31, 33, 35, 37, 39, 41, 43, 45, 47, 49, 51, 53, 55, 57, 59, 61, 63, 65, 67, 69, 71, 73, 64, 62, 60, 58, 72, 70, 68, 66, 48, 46, 44, 42, 56, 54, 52, 50, 32, 30, 28, 26, 40, 38, 36, 34]]
_weights = [-2.0204055775449484e-06, -2.0204055775449488e-06, -2.020405577544949e-06, -2.0204055775449496e-06, -2.0204055775449517e-06, -2.0204055775449547e-06, -2.0204055775449462e-06, -2.02040557754495e-06, -2.0204055775449484e-06, -2.020405577544953e-06, -2.020405577544941e-06, -2.020405577544952e-06, -2.0204055775449623e-06, -2.020405577544932e-06, -2.0204055775449517e-06, -2.020405577544946e-06, -2.020405577544945e-06, -2.020405577544949e-06, -2.0204055775449725e-06, -2.02040557754495e-06, -2.0204055775449437e-06, -2.020405577544948e-06, -2.0204055775449467e-06, -2.020405577544951e-06, -3.49696867539753e-06, -1.6999861381648546e-06, -3.496968675397534e-06, -1.6999861381648518e-06, -3.496968675397523e-06, -1.6999861381648607e-06, -3.4969686753975474e-06, -1.6999861381648588e-06, -3.4969686753975275e-06, -1.6999861381648508e-06, -3.4969686753975233e-06, -1.699986138164852e-06, -3.4969686753975495e-06, -1.6999861381648501e-06, -3.4969686753975127e-06, -1.6999861381648522e-06, -3.4969686753975305e-06, -1.6999861381648588e-06, -1.6999861381648554e-06, -3.4969686753975334e-06, -3.4969686753975372e-06, -1.6999861381648599e-06, -3.4969686753975334e-06, -3.4969686753975305e-06, -1.6999861381648544e-06, -3.4969686753975275e-06, -3.496968675397532e-06, -3.4969686753975313e-06, -1.699986138164855e-06, -1.6999861381648533e-06, -1.699986138164854e-06, -1.6999861381648554e-06, -3.496968675397531e-06, -3.496968675397532e-06, -3.49696867539753e-06, -3.496968675397528e-06, -1.6999861381648546e-06, -1.6999861381648546e-06, -1.6999861381648552e-06, -1.6999861381648552e-06, -3.4969686753975428e-06, -3.4969686753975512e-06, -3.496968675397515e-06, -3.4969686753975165e-06, -1.699986138164852e-06, -1.6999861381648516e-06, -1.6999861381648527e-06, -1.6999861381648535e-06, -4.321418940911266e-08, -4.3214189409112595e-08, -4.3214189409112695e-08, -4.321418940911261e-08, -4.32141894091126e-08, -4.321418940911258e-08, -4.3214189409112576e-08, -4.321418940911269e-08, -4.32141894091126e-08, -4.3214189409112695e-08, -4.321418940911272e-08, -4.321418940911264e-08, -1.9697076187610693e-08, -1.9697076187610706e-08, -1.9697076187610732e-08, -1.969707618761068e-08, -1.9697076187610703e-08, -1.969707618761069e-08, -1.9697076187610686e-08, -1.969707618761067e-08, -1.9697076187610693e-08, -1.969707618761068e-08, -1.9697076187610716e-08, -1.9697076187610676e-08, 4.841789376624872e-09, 4.841789376624918e-09, 4.841789376624895e-09, 4.841789376624944e-09, 4.84178937662502e-09, 4.841789376624934e-09, 4.841789376624918e-09, 4.841789376624918e-09, -1.9697076187610703e-08, -1.9697076187610706e-08, -1.9697076187610693e-08, -1.9697076187610683e-08, 4.841789376624924e-09, 4.841789376624872e-09, 4.841789376624931e-09, 4.84178937662482e-09, -1.9697076187610693e-08, -1.9697076187610726e-08, 4.841789376624909e-09, 4.841789376624896e-09, 4.841789376624953e-09, 4.841789376624889e-09, -1.9697076187610703e-08, -1.9697076187610706e-08, 4.8417893766249085e-09, 4.841789376624892e-09, 4.8417893766248994e-09, 4.841789376624889e-09, -1.9697076187610693e-08, 4.841789376624882e-09, 4.841789376624911e-09, 4.841789376624889e-09, 4.841789376624899e-09, -1.9697076187610706e-08, -1.9697076187610706e-08, 4.841789376624901e-09, 4.841789376624892e-09, 4.841789376624902e-09, 4.841789376624905e-09, -1.9697076187610686e-08, 4.841789376624889e-09, 4.841789376624885e-09, 4.841789376624904e-09, 4.841789376624884e-09, 4.8417893766248945e-09, 4.8417893766248945e-09, 4.8417893766248945e-09, 4.841789376624917e-09, 4.841789376624899e-09, 4.841789376624911e-09, 4.841789376624897e-09, 4.841789376624899e-09, 4.841789376624892e-09, 4.841789376624892e-09, 4.841789376624879e-09, 4.841789376624895e-09, 4.841789376624879e-09, 4.841789376624882e-09, 4.841789376624902e-09, 4.841789376624905e-09, 3.247209374507715e-07, 3.2472093745077216e-07, 3.2472093745077153e-07, 3.247209374507718e-07, -5.779786826189188e-07, -5.779786826189187e-07, -5.779786826189187e-07, -5.779786826189187e-07, 3.247209374507717e-07, 3.247209374507714e-07, 3.2472093745077163e-07, 3.247209374507719e-07, -5.779786826189187e-07, -5.779786826189188e-07, -5.779786826189187e-07, -5.779786826189188e-07, 3.2472093745077185e-07, 3.247209374507719e-07, 3.2472093745077163e-07, 3.2472093745077153e-07, -5.779786826189188e-07, -5.779786826189188e-07, -5.779786826189188e-07, -5.779786826189187e-07, 3.2472093745077185e-07, 3.2472093745077195e-07, 3.247209374507716e-07, 3.247209374507716e-07, -5.779786826189188e-07, -5.779786826189188e-07, -5.779786826189188e-07, -5.779786826189188e-07, 3.2472093745077174e-07, 3.2472093745077174e-07, 3.2472093745077174e-07, 3.247209374507719e-07, -5.779786826189188e-07, -5.779786826189188e-07, -5.779786826189188e-07, -5.779786826189187e-07, 3.247209374507719e-07, 3.247209374507718e-07, 3.247209374507717e-07, 3.2472093745077163e-07, -5.779786826189188e-07, -5.779786826189188e-07, -5.779786826189188e-07, -5.779786826189188e-07]

# Apache-2.0. Frozen projected correction on top of the original pair amplitude.
def _residual(y):
    r=y.reshape(14,3)
    phase=r@jnp.asarray(_waves).T
    co,si=jnp.cos(phase),jnp.sin(phase)
    def pair(v):
        a=v[:7].sum(0);b=v[7:].sum(0)
        return (a+b)**2,(a-b)**2
    pc,ps=pair(co);qc,qs=pair(si)
    h=_offset+(pc+qc)@jnp.asarray(_cc)+(ps+qs)@jnp.asarray(_ss)
    arg=(r[:,None]-r[None,:])*_dk
    r2=2*(1-jnp.cos(arg)).sum(-1)/_dk**2
    grp=np.arange(14)//7
    same=grp[:,None]==grp[None,:]
    for width,coeff in zip((.42,.85,1.6),_local):
        s=width*_rs
        w=jnp.exp(-.5*r2/s**2)
        a=w*(same&~np.eye(14,dtype=bool));b=w*(~same)
        h=h+coeff[0]*a.sum()+coeff[1]*b.sum()
        for off,u in [(2,1.),(5,jnp.sin(arg)/(s*_dk))]:
            m=a[...,None]*u;n=b[...,None]*u
            l=m.sum(1);o=n.sum(1)
            h=h+.5*coeff[off]*((l*l).sum()-(m*m).sum())+coeff[off+1]*(l*o).sum()+.5*coeff[off+2]*((o*o).sum()-(n*n).sum())
    phi=r@jnp.asarray(_ks).T
    real=jnp.cos(phi).reshape(2,7,-1).sum(1)
    imag=jnp.sin(phi).reshape(2,7,-1).sum(1)
    R,G,H,W=np.array(_idx,dtype=int)
    for i in (0,1):
        u,v=real[1-i],imag[1-i]
        x=u[G]*u[H]-v[G]*v[H]-u[W]
        z=v[G]*u[H]+u[G]*v[H]-v[W]
        h=h+(real[i,R]*x-imag[i,R]*z)@jnp.asarray(_weights)
    return 1+h

def build(instance,rule=True):
    if instance["instance_id"]!=_instance:raise ValueError("wrong frozen cell")
    parent=_parent_build(instance,rule=rule)
    def forward(params,x):
        sign,ln=parent(params,x)
        f=jax.vmap(_residual)(x)
        return sign*jnp.sign(f),ln+jnp.log(jnp.abs(f))
    return forward
