# Dense 3D electron gas (sc, bcc or fcc cell, Gamma, closed shells): pair functions, momentum-dependent backflow, correlated pair motion, lifts of pairs.
# Prepared by an AI system (Claude).  Apache-2.0.
#
# Contract (QMBL verifier, --state jax:state.py:build): build(instance) returns apply_fn(params, x), x float64 of shape (batch, N * 3) in
# bohr with the N_up spin-up electrons first; it returns (sign, log|psi|), both of shape (batch,).
#
#   psi = exp(U) (1 + P) det_up det_dn          lengths in rs, G: reciprocal vectors of the cell, g = G / |G|, r_ij = r_i - r_j
#   U     = contact terms (slopes 1/2 and 1/4 per bohr) + sum_pairs sum_G u(|G|) cos G.r_ij / N
#           + sum_i sum_{f <= f'} [v_ff' V_i^f . V_i^f' + a_ff' A_i^f A_i^f'],  V_i^f = sum_j sum_G g sin G.r_ij / N,  A_i^f the same with cos
#             With a cap c this three-electron sum W enters as c N tanh(W / (c N)): in a crowd it would grow faster than the repulsion of the pairs.
#   orbital k of electron i:  exp(i alpha - beta) (cos and sin parts),
#     alpha = k.r_i + sum_j sum_G y (k.g) sin G.r_ij / N,   beta = sum_j sum_G s (k.g)^2 cos G.r_ij / N
#     motion of three electrons, with H_ij^f = sum_G g g cos G.r_ij / N:
#     alpha + k.[sum_ff' r_ff' sum_j H_ij^f (V_i^f' - V_j^f') + sum_ff' d_ff' V_i^f A_i^f'],   beta + sum_ff' z_ff' (k.V_i^f)(k.V_i^f')
#   P     = sum_pairs sum_G t cos G.r_ij (g.d_i)(g.d_j) / N acting on the determinants (derivative with respect to alpha's position)
#           + sum_{(k,l) -> (K,L)} l_c R_up(K <- k) R_dn(L <- l) / N,   R: ratio of the determinants with orbital k replaced by the empty orbital K,
#           K + L = k + l;  one number l_c per class c = (k^2, l^2, K^2, L^2, |K-k|^2, |L-k|^2) of lifts over the Fermi surface
#           + sum over spins and pairs {k,l} -> {K,L} of m_c [R(K <- k) R(L <- l) - R(L <- k) R(K <- l)] / N:  lifts of two like spins
# Like and unlike spins have their own numbers everywhere.  In the random-phase theory of the gas, u, y, s and t are the first terms of the
# exact pair amplitude in powers of the two particle-hole energies: constant, d + d', d^2 + d'^2 and d d'.
import functools
import itertools
import math
import numpy as np
import jax
import jax.numpy as jnp

CONTACT = 0.4                                            # range of the contact terms, in rs
TOP = 200                                                # largest |G|^2 of the wave sums, in units of (2 pi)^2 / volume^(2/3); the parameters say how many stars are used
BLOCK = 3e5                                              # numbers in one block of slopes (closed below), for the processor cache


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


def lifts(lattice, n, dmax=20):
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


def like_lifts(lattice, n, dmax=20):
    """the same lifts for two like spins.  Their amplitude changes sign when K and L change places: the class names the order with the smallest numbers, a sixth column holds the sign of
    the lift, and a lift that is its own mirror image is left out"""
    occ, emp, out, cls = lifts(lattice, n, dmax); sq = lambda a: (a * a).sum(-1).astype(int); k, l, K, L = occ[out[:, 0]], occ[out[:, 1]], emp[out[:, 2]], emp[out[:, 3]]
    a1, a2, b1, b2, d, e = map(sq, (k, l, K, L, K - k, L - k)); code = lambda *f: sum(x * 512**(5 - i) for i, x in enumerate(f))
    plus, minus = np.minimum(code(a1, a2, d, e, b1, b2), code(a2, a1, d, e, b2, b1)), np.minimum(code(a1, a2, e, d, b2, b1), code(a2, a1, e, d, b1, b2)); on = plus != minus
    u, at = np.unique(np.minimum(plus, minus)[on], return_inverse=True); part = lambda i: (u // 512**(5 - i)) % 512; cls = np.stack([part(i) for i in (0, 1, 4, 5, 2, 3)], 1); order = np.argsort(cls[:, 2] + cls[:, 3] - cls[:, 0] - cls[:, 1], kind="stable")
    return occ, emp, np.concatenate([out[on, :4], np.argsort(order)[at.ravel()][:, None], np.where(plus < minus, 1, -1)[on, None]], 1), [tuple(map(int, c)) for c in cls[order]]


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


def build(instance, rule=True):                                                                 # rule=False: plain automatic differentiation, for tests
    p = instance["params"]
    if instance["model"] != "HEG3D" or instance["lattice"] not in ("sc", "bcc", "fcc") or p.get("twist", "Gamma") != "Gamma": raise ValueError("this state is for sc, bcc and fcc cells at Gamma")
    lat = instance["lattice"]; cn = {"sc": 1, "bcc": 2, "fcc": 4}[lat]
    n = (int(p["N_up"]), int(p["N_dn"])); N = sum(n); E = 3 * N; rs = float(p["rs"]); L = (4 * np.pi * N * cn / 3)**(1 / 3); b = 2 * np.pi / L; radius = L * {1: .5, 2: 3**.5 / 4, 4: 2**.5 / 4}[cn]
    sym = np.array([[0, 0, 0, 1, 1, 2], [0, 1, 2, 1, 2, 2]]); at6 = np.array([[0, 1, 2], [1, 3, 4], [2, 4, 5]]); twice = np.where(sym[0] == sym[1], 1., 2.)                # the 6 components of a symmetric tensor
    third = np.array(list(itertools.combinations_with_replacement(range(3), 3))).T; at10 = np.array([[[list(map(tuple, third.T)).index(tuple(sorted((a, b, c)))) for c in range(3)] for b in range(3)] for a in range(3)])
    spin = (np.arange(N) >= n[0]) * 1; mine = [slice(0, n[0]), slice(n[0], N)]; ein = jnp.einsum
    i, j = np.triu_indices(N, 1); pairs = [(i[m], j[m]) for m in (spin[i] == spin[j], spin[i] != spin[j])]             # like pairs (first up-up, then down-down), unlike pairs
    contact = lambda R, ty: -rs * (.25, .5)[ty] * CONTACT * jnp.exp(-R / CONTACT) * jnp.where(R < radius, 1 - (R / radius)**2, 0.)**3
    all_waves, stars = half(lat, TOP); occ = []
    for m in n:
        if m == 0: occ.append(np.zeros((0, 3))); continue
        k2 = (all_waves**2).sum(1); o = np.argsort(k2, kind="stable")[:(m - 1) // 2]
        if m % 2 == 0 or (m > 1 and (k2 <= k2[o[-1]]).sum() != len(o)): raise ValueError("not a closed shell")
        occ.append(b * all_waves[o])
    if n[0] == n[1] or n[1] == 0:
        full, emp, lift, _ = lifts(lat, n[0]); h = len(occ[0]); alike = functools.lru_cache(lambda: like_lifts(lat, n[0])[2]); real = np.zeros((4, n[0])); real[3] = 1.                  # every occupied plane wave k from the orbitals 1, cos, sin: place of cos, place of sin, sign, factor
        for a, k in enumerate(full):
            if k.any(): m, sg = next((m, sg) for m in range(h) for sg in (1, -1) if np.allclose(occ[0][m], sg * b * k)); real[:, a] = 1 + m, 1 + h + m, sg, .5

        @functools.lru_cache
        def transfers(classes, like=False):
            """the lifts sorted by transfer q = K - k = l - L: for every q (one of each pair +-q) the orbitals k and their empty waves k + q, up to the class number classes, and the class of k with
            the partner l = -k' in the same list (classes: no such lift).  R(-K <- -k) is the complex conjugate of R(K <- k), so both spins use the same list.
            like: lifts of two like spins, with c + classes for a class with negative sign and 2 classes for no such lift"""
            if like: i, j, K, Q, c, sg = alike()[alike()[:, 4] < classes].T; c = c + classes * (sg < 0)
            else: i, j, K, Q, c = lift[lift[:, 4] < classes].T
            none = classes * (1 + like); o, e = full.astype(int), emp.astype(int); minus = np.array([np.where((o == -a).all(1))[0][0] for a in o]); back = np.array([np.where((e == -a).all(1))[0][0] for a in e]); q = e[K] - o[i]
            first = q[np.arange(len(q)), (q != 0).argmax(1)] > 0; i, K, j, Q = np.where(first, i, minus[i]), np.where(first, K, back[K]), np.where(first, minus[j], j), np.where(first, back[Q], Q); q = np.where(first[:, None], q, -q)          # l = -k' goes to -(k' + q)
            _, q = np.unique(q, axis=0, return_inverse=True); q = q.ravel(); F = len(e); legs = np.unique(np.concatenate([q * n[0] * F + i * F + K, q * n[0] * F + j * F + Q])); s, a = legs // (n[0] * F), legs % (n[0] * F)
            place = np.arange(len(legs)) - np.searchsorted(s, s); m = place.max() + 1; orb, wav, on = np.zeros((s[-1] + 1, m), int), np.zeros((s[-1] + 1, m), int), np.zeros((s[-1] + 1, m)); orb[s, place], wav[s, place], on[s, place] = a // F, a % F, 1.
            at = lambda i, K: place[np.searchsorted(legs, q * n[0] * F + i * F + K)]; table = np.full((s[-1] + 1, m, m), none); table[q, at(i, K), at(j, Q)] = c; table[q, at(j, Q), at(i, K)] = c; used, wav = np.unique(wav, return_inverse=True)
            c, s, sg, factor = real[:, orb]; return (c.astype(int), s.astype(int), sg, factor * on, wav.reshape(orb.shape)), table, emp[used]
    turn = cossin if rule else lambda f: (jnp.cos(f), jnp.sin(f))

    # Sums over many waves: exp(i G.r) = exp(i G_x x + i G_y y) exp(i G_z z).  The waves form a table (columns of equal G_x, G_y) x (heights G_z), and the sums over them become products of small matrices.
    @functools.lru_cache
    def sheet(m):
        """the first m waves: their columns, the largest component, the place of every wave in the table and the wave at every place (m: none)"""
        w = all_waves[:m].astype(int); top = int(np.abs(w).max()); xy, col = np.unique(w[:, :2], axis=0, return_inverse=True); at = col.ravel() * (2 * top + 1) + w[:, 2] + top; back = np.full(len(xy) * (2 * top + 1), m); back[at] = np.arange(m); return xy + top, top, at, back

    def phases(r, m):
        """the two factors of exp(i G.r) for every electron"""
        xy, top, *_ = sheet(m); c, s = turn(r[:, :, None] * (b * np.arange(-top, top + 1))); e = c + 1j * s; return e[:, 0, xy[:, 0]] * e[:, 1, xy[:, 1]], e[:, 2]

    def density(e, m):
        """sum_i exp(i G.r_i) from the factors e of the electrons i"""
        return (e[0].T @ e[1]).reshape(-1)[sheet(m)[2]]

    def table(f, c, s, I, K, odd=False):
        """sum_G f_G cos G.r_ij (odd: sin) for every electron i in I and j in K; last axis: the components of f"""
        m, k = f.shape; one = lambda x: (x[I, None, :m] * f.T).reshape(len(x[I]) * k, m); x = (one(s) @ c[K, :m].T - one(c) @ s[K, :m].T) if odd else (one(c) @ c[K, :m].T + one(s) @ s[K, :m].T); return x.reshape(len(c[I]), k, x.shape[1]).transpose(0, 2, 1)

    def grid(w, v):
        """the waves G with their directions g, products of two components of g, |G|^2 and star, for the number of waves in w; how many waves and stars the three-electron terms v use"""
        m = w["u"].shape[1]; G, st = b * all_waves[:m], stars[:m]; q2 = (G**2).sum(1); g = G / np.sqrt(q2)[:, None]; m3 = v.shape[0] // 2; low = int((st < m3).sum())
        return G, g, g[:, sym[0]] * g[:, sym[1]], q2, st, low, (np.arange(m3)[:, None] == st[:low]) * 1.

    # Like pairs.  The last axis of every array is the long one (electrons or pairs): that keeps the loops of the compiler short.
    parity = {1: [(0, 0, 0, 1)], 2: [(0, 0, 0, 2), (0, 1, 1, 2), (1, 0, 1, 2), (1, 1, 0, 2)], 4: [(0, 0, 0, 2), (1, 1, 1, 2)]}[cn]                     # the waves in classes: smallest G_x, G_y, G_z / b >= 0 and their step

    @functools.lru_cache
    def octant(m):
        """for the first m waves, class by class: the numbers |G_x|, |G_y|, |G_z| / b, the wave with these sizes at every place (m: none) and its weight, the number of its signs over |G / b|^2"""
        w = np.abs(all_waves[:m].astype(int)); top = w.max(); back = np.full((top + 1,) * 3, m); back[tuple(w.T)] = np.arange(m); out = []
        for *first, step in parity:
            x = [np.arange(f, top + 1, step) for f in first]
            if min(map(len, x)): G = np.stack(np.meshgrid(*x, indexing="ij"), -1); out.append((x, back[np.ix_(*x)], np.where(G > 0, 2., 1.).prod(-1) / np.maximum((G**2).sum(-1), 1)))
        return out

    def blocks(a, b):
        """the pairs i, j in a .. b - 1 as rectangles (i from, to, j from, to, weight): every pair once, or twice with half the weight in the last small squares, which also hold i = j"""
        m = (a + b) // 2; return [(a, b, a, b, .25)] if b - a < 12 else [(a, m, m, b, .5)] + blocks(a, m) + blocks(m, b)

    def like_pairs(f, c, s, g, p, G, q):
        """1/2 sum_ij sum_ab T_ab(r_ij) (g_ia p_jb - G_iaj q_jbi) for electrons of one spin, T_ab = 2 / N sum_G f_G G_a G_b / |G|^2 cos G.r_ij, c and s: cosines and sines (axis, order, electron).
        cos G.r summed over the signs of G is a product of three factors, one for each axis; the sums over the three orders are done one after another"""
        rect = blocks(0, g.shape[1]); flat = lambda x: x.reshape(x.shape[:-2] + (-1,)); add = lambda x: x + x.swapaxes(-1, -2); W = jnp.stack([add(sum(g[a][:, None] * p[b] - G[:, a] * q[:, b].T for a, b in {(a, b), (b, a)})) for a, b in sym.T])
        W = jnp.concatenate([flat(weight * W[:, a:b, d:e]) for a, b, d, e, weight in rect], 1); C, S = [], []
        for a, b, d, e, _ in rect: x, y, u, v = c[:, :, a:b, None], s[:, :, a:b, None], c[:, :, None, d:e], s[:, :, None, d:e]; C.append(flat(x * u + y * v)); S.append(flat(y * u - x * v))
        W, C, S, f, total = W[:, None], jnp.concatenate(C, -1), jnp.concatenate(S, -1), jnp.append(f, 0.), 0.
        for (x, y, z), at, weight in octant(len(f) - 1):
            (Cx, Sx), (Cy, Sy), (Cz, Sz) = ([h[a, k[0]::k[1] - k[0]] if len(k) > 1 else h[a, k] for h in (C, S)] for a, k in enumerate((x, y, z))); F = (f[at] * weight).reshape(len(x), -1); z = z[:, None]; H = range(len(y))
            A0, A1, A2 = (((F * u[:, None]).T @ h).reshape(len(y), len(z), -1) for u, h in ((x**0, Cx), (x, Sx), (x * x, Cx))); over = lambda A, h, u: sum(u[i] * A[i] * h[i] for i in H if u[i])
            total = total + 1 / N * (jnp.vdot(Cz, W[0] * over(A2, Cy, y**0) + W[3] * over(A0, Cy, y * y) + z * z * W[5] * over(A0, Cy, y**0) - W[1] * over(A1, Sy, y)) - jnp.vdot(Sz, z * (W[2] * over(A1, Cy, y**0) + W[4] * over(A0, Sy, y))))
        return total

    @functools.lru_cache
    def lift_stars(classes, like=False):
        """the lifts of transfers by stars of the transfer q: legs (place of cos and of sin, sign, factor and wave of every leg k -> k + q) in the same order for every q of a star, and one table of classes for each star"""
        (c, s, sg, on, wav), table, used = transfers(classes, like); full_, F = full.astype(int), len(used); occ_at = {tuple(k): i for i, k in enumerate(full_)}; emp_at = {tuple(k): i for i, k in enumerate(used.astype(int))}
        turns = [np.eye(3, dtype=int)[list(o)] * np.array(e)[:, None] for o in itertools.permutations(range(3)) for e in itertools.product((1, -1), repeat=3)]; orb = {tuple(real[:3, a]): a for a in range(n[0])}; lists, q = [], []
        for t in range(len(c)): m = int((on[t] != 0).sum()); legs = [(full_[orb[(c[t, a], s[t, a], sg[t, a])]], used[wav[t, a]].astype(int)) for a in range(m)]; lists.append(legs); q.append(legs[0][1] - legs[0][0])
        done, legs, tables = {}, [], []
        for t, v in enumerate(q):
            key = tuple(sorted(np.abs(v)))
            if key not in done: done[key] = len(tables); tables.append((table[t][:len(lists[t]), :len(lists[t])], [])); first = t; done[key, "q"] = t
            t0, (tab, members) = done[key, "q"], tables[done[key]]; R = next(R for R in turns if (R @ q[t0] == v).all()); members.append([(occ_at[tuple(R @ k)], emp_at[tuple(R @ K)]) for k, K in lists[t0]])
            place = {(occ_at[tuple(k)], emp_at[tuple(K)]): a for a, (k, K) in enumerate(lists[t])}; o = [place[x] for x in members[-1]]; assert (table[t][np.ix_(o, o)] == tab).all() and len(o) == len(lists[t])
        a = np.array([x for _, members in tables for legs in np.array(members).transpose(1, 0, 2) for x in legs]); return (*real[:, a[:, 0]], a[:, 1]), [(tab, len(members)) for tab, members in tables], used

    def split(z): return jnp.concatenate([z.real, z.imag], -1)

    def column_sums(e, f):
        """sum_G f_G exp(i G.r_i), f: waves x components: first over the columns, then over the heights; returns the real and the imaginary part"""
        m, c = f.shape; xy, top, _, back = sheet(m); A, H = len(xy), 2 * top + 1; f = jnp.concatenate([f, jnp.zeros((1, c))])[back].reshape(A, H * c); x, y = split(e[0]), e[1]
        re, im = ((x @ jnp.concatenate(h)).reshape(-1, H, c) for h in ((f.real, -f.imag), (f.imag, f.real))); yr, yi = y.real[:, :, None], y.imag[:, :, None]; return (re * yr - im * yi).sum(1), (re * yi + im * yr).sum(1)

    # The sums over other electrons: U, X (backflow), Z (second order), cosines and sines of every electron along the axes (for like_pairs) and a function for the unlike pairs, sum_ij e0_i tau e1_j.
    # w: numbers u, y, s, t of every G for like and unlike spins; v, a: three-electron terms; r: positions in rs.
    def sums(w, v, a, r):
        G, g, gg, q2, st, low, one = grid(w, v); m1, m2, m4 = len(G), w["s"].shape[1], w["t"].shape[1]; far, mid = phases(r, m1), phases(r, max(m2, m4)); cut = lambda f, I: tuple(x[I] for x in f)
        rho = jnp.stack([density(cut(far, I), m1) for I in mine]); mean = lambda z, t: 2 / N * (z[0] * rho[t, :z.shape[1]].conj() + z[1] * rho[1 - t, :z.shape[1]].conj())[:, None]
        U = w["u"][0] @ ((rho.real**2 + rho.imag**2).sum(0) - N) / N + 2 / N * w["u"][1] @ (rho[0] * rho[1].conj()).real
        X = r + jnp.concatenate([column_sums(cut(far, I), mean(w["y"], t) * g)[1] for t, I in enumerate(mine)]); Z = jnp.concatenate([column_sums(cut(phases(r, m2) if m2 < m4 else mid, I), mean(w["s"], t) * gg[:m2])[0] for t, I in enumerate(mine)]) - 2 / N * w["s"][0] @ gg[:m2]
        if low:                                                                                                           # three-electron terms
            c, s = keep(*turn(r @ G[:low].T)); tc, ts = rho.real[:, :low], rho.imag[:, :low]; C, S = (tc[spin] - c, tc[1 - spin]), (ts[spin] - s, ts[1 - spin])
            A = jnp.concatenate([2 / N * (c * f + s * o) @ one.T for f, o in zip(C, S)], 1); V = jnp.concatenate([ein("ig,fga->ifa", 2 / N * (s * f - c * o), one[:, :, None] * g[:low]) for f, o in zip(C, S)], 1)
            three = ein("ifa,fh,iha->", V, v, V) + ein("if,fh,ih->", A, a, A); U = U + (three if w["cap"] is None else w["cap"] * jnp.tanh(three / w["cap"]))
            if w["three"] is not None:                                                                                    # motion of three electrons
                nr, nd, nz = w["three"]; m3 = len(one); W, Q = ein("fh,iha->ifa", nr, V), ein("fh,iha->ifa", nz, V); X = X + ein("ifa,if->ia", V, A @ nd.T); Z = Z + ein("ifa,ifb->iab", V, Q)[:, sym[0], sym[1]]
                for ty in (0, 1):
                    x = ein("iga,ga->ig", W[:, ty * m3 + st[:low]], g[:low]); xc, xs = (jnp.stack([(x * f)[I].sum(0) for I in mine]) for f in (c, s)); source = abs(spin - ty)
                    X = X + 2 / N * (x * (c * tc[source] + s * ts[source]) - c * xc[source] - s * xs[source]) @ g[:low]
        U = U + sum(contact(jnp.sqrt((nearest(r[i] - r[j], L, cn)**2).sum(1)), ty).sum() for ty, (i, j) in enumerate(pairs)); axis = keep(*turn(r.T[:, None] * (b * np.arange(np.abs(all_waves[:len(w["like"])]).max() + 1))[:, None]))

        def unlike(e0, e1):
            f, h = (sum(density(((x * e[:, a, None], y)), max(m2, m4))[:m4] * g[:m4, a] for a in range(3)) for e, (x, y) in zip((e0, e1), (cut(mid, I) for I in mine))); return 2 / N * w["t"][1] @ (f * h.conj()).real
        return U, X, Z, axis, unlike

    def slopes(w, v, a, r):
        """gradients and Laplacians of the same sums, and the pair tensors; derivatives along the 3 N coordinates are the last axis.  Every sum depends on r only through the separations r_ij"""
        G, g, g2, q2, st, low, one = grid(w, v); m2, m4, m5, m3 = w["s"].shape[1], w["t"].shape[1], len(w["like"]), len(one); size = np.sqrt(q2)[:, None]; g3 = g[:, third[0]] * g[:, third[1]] * g[:, third[2]] * size
        c, s = keep(*turn(r @ G.T)); tot = lambda f: jnp.stack([f[I].sum(0) for I in mine]); tc, ts = tot(c), tot(s); own = lambda f, z, t: 2 / N * (z[0] * f[t, :z.shape[1]] + z[1] * f[1 - t, :z.shape[1]])[:, None]
        sines = lambda z, f: jnp.concatenate([s[I, :z.shape[1]] @ (own(tc, z, t) * f) - c[I, :z.shape[1]] @ (own(ts, z, t) * f) for t, I in enumerate(mine)])        # of every electron, sum_j sum_G z f sin G.r_ij
        cosines = lambda z, f: jnp.concatenate([c[I, :z.shape[1]] @ (own(tc, z, t) * f) + s[I, :z.shape[1]] @ (own(ts, z, t) * f) for t, I in enumerate(mine)]) - 2 / N * z[0] @ f

        def two(z, f, odd, t1, t2):                                                                                       # of every pair, sum_G z f cos or sin G.r_ij; 0 for i = j
            if 0 in (n[t1], n[t2]): return jnp.zeros((n[t1], n[t2], f.shape[1]))
            x = table(2 / N * z[:, None] * f, c, s, mine[t1], mine[t2], odd); return x * (1 - np.eye(n[t1]))[:, :, None] if t1 == t2 else x

        def dense(z, f, odd, at):                                                                                         # derivative of sum_j along the coordinates: electron i, component, coordinate
            x = [[two(z[(t1 != t2) * 1], f, odd, t1, t2) if t1 <= t2 else None for t2 in (0, 1)] for t1 in (0, 1)]; x[1][0] = x[0][1].transpose(1, 0, 2) * (-1 if odd else 1); x = jnp.concatenate([jnp.concatenate(y, 1) for y in x])
            x = (jnp.eye(N)[:, :, None] * x.sum(1)[:, None] - x)[:, :, at]; return jnp.moveaxis(x, 1, -2).reshape(N, len(at), E)
        dU, lU = -sines(w["u"], G), -2 * ((w["u"][0] * q2) @ (tc**2 + ts**2 - np.array(n)[:, None]).sum(0) / N + 2 / N * (w["u"][1] * q2) @ (tc[0] * tc[1] + ts[0] * ts[1]))
        JX, LX, JZ, LZ = dense(w["y"], g2 * size, False, at6) + np.eye(E).reshape(N, 3, E), -2 * sines(w["y"], g * q2[:, None]), -dense(w["s"], g3[:m2], True, at10[sym[0], sym[1]]), -2 * cosines(w["s"], (g2 * q2[:, None])[:m2])
        T = [(two(z, g2[:m], False, *t)[:, :, at6], -two(z, g3[:m], True, *t)[:, :, at10], -2 * two(z, (g2 * q2[:, None])[:m], False, *t)[:, :, at6]) for t, z, m in (((0, 0), w["like"], m5), ((1, 1), w["like"], m5), ((0, 1), w["t"][1], m4))]
        A, V, F1, F2 = [], [], [], []
        for ty, (i, j) in enumerate(pairs):
            if len(i) == 0: continue
            d = nearest(r[i] - r[j], L, cn); R = jnp.sqrt((d**2).sum(1)); h1 = jax.vmap(jax.grad(lambda R: contact(R, ty)))(R) / R; h2 = jax.vmap(jax.grad(jax.grad(lambda R: contact(R, ty))))(R); f = h1[:, None] * d
            dU, lU = dU.at[i].add(f).at[j].add(-f), lU + 2 * (h2 + 2 * h1).sum()
            if m3 == 0: continue
            cp, sp = keep(2 / N * (c[i, :low] * c[j, :low] + s[i, :low] * s[j, :low]), 2 / N * (s[i, :low] * c[j, :low] - c[i, :low] * s[j, :low])); star = lambda f: (one[:, :, None] * f[:low]).transpose(1, 0, 2).reshape(low, -1)
            gather = lambda F, sg: jnp.zeros((N,) + F.shape[1:]).at[i].add(F).at[j].add(sg * F); A.append(gather(cp @ one.T, 1)); V.append(gather((sp @ star(g)).reshape(-1, m3, 3), -1))
            F2.append((cp @ star(g2 * size)).reshape(-1, m3, 6)); F1.append(-(sp @ star(G)).reshape(-1, m3, 3))              # slopes of V_i^f and A_i^f along r_i that come from the partner j; those along r_j are opposite
        if m3:                                                                                                            # three-electron terms
            d0, l0, dU, lU = dU, lU, jnp.zeros((N, 3)), 0.
            if len(A) == 1: v, a = v[:m3, :m3], a[:m3, :m3]
            k2 = np.array([q2[:low][st[:low] == f][0] for f in range(m3)] * len(A)); A, V = jnp.concatenate(A, 1), jnp.concatenate(V, 1); v, a = v + v.T, a + a.T; vV, aA = ein("fh,iha->ifa", v, V), A @ a
            lU = lU - 2 * ((vV * V).sum(2) @ k2).sum() - 2 * ((aA * A) @ k2).sum(); D2, D1 = [], []
            for x, (i, j) in enumerate(p for p in pairs if len(p[0])):
                f = slice(x * m3, (x + 1) * m3); f2, f1 = F2[x], F1[x]; push = ein("pfa,pfab->pb", vV[i, f] - vV[j, f], f2[:, :, at6]) + ein("pf,pfb->pb", aA[i, f] + aA[j, f], f1); dU = dU.at[i].add(push).at[j].add(-push)
                quad = lambda f, z, k: ((f.transpose(0, 2, 1).reshape(-1, len(z)) @ z).reshape(-1, k, len(z)) * f.transpose(0, 2, 1)); lU = lU + 2 * (quad(f2, v[f, f], 6).sum((0, 2)) @ twice + quad(f1, a[f, f], 3).sum())
                D2.append(jnp.zeros((N, m3, 6)).at[i].add(f2).at[j].add(f2)); D1.append(jnp.zeros((N, m3, 3)).at[i].add(f1).at[j].add(-f1))
            D2, D1 = jnp.concatenate(D2, 1), jnp.concatenate(D1, 1); lU = lU + quad(D2, v, 6).sum((0, 2)) @ twice + quad(D1, a, 3).sum()
            if w["cap"] is not None: h = jnp.tanh(((vV * V).sum() + (aA * A).sum()) / 2 / w["cap"]); dU, lU = (1 - h**2) * dU, (1 - h**2) * (lU - 2 * h / w["cap"] * (dU**2).sum())
            dU, lU = d0 + dU, l0 + lU
        if w["three"] is not None:                                                                                        # motion of three electrons; f: type and star, e: coordinate
            nf = A.shape[1]; nr, nd, nz = (x[:nf, :nf] for x in w["three"]); ks = np.sqrt(k2); cp, sp = keep(2 / N * (c[:, None, :low] * c[:, :low] + s[:, None, :low] * s[:, :low]), 2 / N * (s[:, None, :low] * c[:, :low] - c[:, None, :low] * s[:, :low]))
            star = lambda f: (one[:, :, None] * f[:low]).transpose(1, 0, 2).reshape(low, -1); same = spin[:, None] == spin; kind = np.stack([same & ~np.eye(N, dtype=bool), ~same][:nf // m3], -1)[:, :, :, None, None] * 1.
            pair = lambda x, f: ((x @ star(f)).reshape(N, N, 1, m3, -1) * kind).reshape(N, N, nf, -1); H = pair(cp, g2)[..., at6]; H1 = pair(sp, g); H3 = pair(sp, g3 / size)[..., at10]      # slopes of V and A: -k H, k H1; slope of H: -k H3
            grow = lambda x: jnp.eye(N).reshape((N, N) + (1,) * (x.ndim - 2)) * x.sum(1)[:, None] - x                                    # f(r_i - r_j) summed over j: slopes along r_i and r_j, from those of a pair
            dV = jnp.moveaxis(grow(H * ks[:, None, None]), 1, 3); dA = -jnp.moveaxis(grow(H1[..., None, :] * ks[:, None, None]), 1, 3)[:, :, 0]                                              # electron, f, (component,) electron, coordinate
            lV, lA = -2 * k2[:, None] * V, -2 * k2 * A; W, Q = ein("fh,iha->ifa", nr, V), ein("fh,iha->ifa", nz, V); Y = A @ nd.T; lW, lQ, lY = ein("fh,iha->ifa", nr, lV), ein("fh,iha->ifa", nz, lV), lA @ nd.T
            e3 = dV.reshape(N, nf, 3, E); dW, dQ = (jnp.moveaxis(jnp.tensordot(x, e3, (1, 1)), 0, 1) for x in (nr, nz)); dA = dA.reshape(N, nf, E); dY = jnp.moveaxis(jnp.tensordot(nd, dA, (1, 1)), 0, 1)
            JX = JX + ein("if,ifae->iae", Y, e3) + ein("ifa,ife->iae", V, dY); LX = LX + ein("ifa,if->ia", lV, Y) + ein("ifa,if->ia", V, lY) + 2 * ein("ifae,ife->ia", e3, dY); p, q = sym
            JZ = JZ + ein("ifue,ifu->iue", e3[:, :, p], Q[:, :, q]) + ein("ifue,ifu->iue", e3[:, :, q], Q[:, :, p]); LZ = LZ + (lV[:, :, p] * Q[:, :, q] + V[:, :, p] * lQ[:, :, q]).sum(1) + 2 * ein("ifue,ifue->iu", e3[:, :, p], dQ[:, :, q])
            D = W[:, None] - W; lD = lW[:, None] - lW; R = ein("ijfabc,ijfb->ijac", H3 * ks[:, None, None, None], D)       # sum_j H_ij (W_i - W_j)
            JX = JX + (jnp.moveaxis(-grow(R), 1, 2)).reshape(N, 3, E) + ein("ifab,ifbe->iae", H.sum(1), dW) - (H.transpose(0, 3, 1, 2, 4).reshape(3 * N, -1) @ dW.reshape(-1, E)).reshape(N, 3, E)
            at = dW.reshape(N, nf, 3, N, 3); i = np.arange(N); own_ = at[i, :, :, i]; far = at.transpose(0, 3, 1, 2, 4); slope = own_[:, None] + own_ - far - far.transpose(1, 0, 2, 3, 4)          # of W_i - W_j along r_i - r_j
            LX = LX + ein("ijfab,ijfb->ia", H, lD - 2 * k2[:, None] * D) - 2 * ein("ijfabc,ijfbc->ia", H3 * ks[:, None, None, None], slope)
        return dU.reshape(-1), lU, JX, JZ, LX, LZ, T

    def orbitals(t, X, Z, empty):
        """spin t: waves k, products of their components, number of occupied pairs of waves, phase and size of every wave at every electron, and the orbital matrix (1, cos, sin).
        det M may vanish while psi does not.  Everything is written with M' = M + z e_i e_k^T, z = +-1, at the largest element of the inverse: M' is well conditioned,
        det M = v det M', and inverse(M) = B + (column a)(row o) / v.  No formula below divides by v.  B: inverse of M' with the column a behind it."""
        m = n[t]; k = np.concatenate([occ[t], empty]); k6 = k[:, sym[0]] * k[:, sym[1]] * twice; h = len(occ[t])
        al, be = X[mine[t]] @ k.T, Z[mine[t]] @ k6.T; e = jnp.exp(-be); a, o = turn(al); a, o = keep(e * a, e * o); M = jnp.concatenate([jnp.ones((m, 1)), a[:, :h], o[:, :h]], 1)
        B = jnp.linalg.inv(jax.lax.stop_gradient(M)); at = jnp.argmax(jnp.abs(B)); hit = (jnp.arange(B.size) == at).reshape(B.shape) * 1.; z = jnp.where((B * hit).sum() < 0, -1., 1.)
        M = M + z * hit.T; sg, ld = jnp.linalg.slogdet(M); B = jnp.linalg.inv(M); col = z * B @ hit.sum(0); return k, k6, h, a, o, sg, ld, jnp.concatenate([B, col[:, None]], 1), hit.sum(1) @ B, 1 - hit.sum(1) @ col

    def lifted(q):
        """for the lifts of unlike and of like spins: the legs (see lift_stars) with a function that multiplies by their numbers 2 l / N or +-m / N; and the empty waves they use"""
        found = [lift_stars(q[k].shape[0], k == "m") if k in q else None for k in "lm"]; used = [x[2] for x in found if x is not None]; out = []
        if not used: return None, None, np.zeros((0, 3))
        used, at = np.unique(np.concatenate(used), axis=0, return_inverse=True); at = at.ravel()
        for k, x in zip("lm", found):
            if x is None: out.append(None); continue
            (*legs, wav), tables, own = x; here, at = at[:len(own)], at[len(own):]; f = q[k] * (2 / N if k == "l" else 1 / N); f = jnp.concatenate([f, -f, jnp.zeros(1)] if k == "m" else [f, jnp.zeros(1)]); ends = np.cumsum([0] + [len(t) * m for t, m in tables])
            couple = lambda R, f=f, tables=tables, ends=ends: jnp.concatenate([(f[t] @ R[a:b].reshape(len(t), -1)).reshape((b - a,) + R.shape[1:]) for (t, _), a, b in zip(tables, ends, ends[1:])]); out.append(((*legs, here[wav.astype(int)]), couple))
        return *out, b * used

    def ratios(D, legs):
        """R(K <- k) of every leg from the ratios D for the real orbitals (1, cos, sin) x (cos, sin): leg, then real and imaginary part (for every other axis of D)"""
        c, s, sg, factor, wav = legs; c, s, F = c.astype(int), s.astype(int), D.shape[1] // 2; sg, factor = (f.reshape(f.shape + (1,) * (D.ndim - 2)) for f in (sg, factor)); return jnp.stack([factor * (D[c, wav] + sg * D[s, F + wav]), factor * (D[c, F + wav] - sg * D[s, wav])], 1)

    def value(q, w, r):
        U, X, Z, axis, unlike = sums(w, q["v"], q["a"], r); sign, ln, one, R = 1., U, [], []; lift, lift2, empty = lifted(q)
        for t in (0, 1):
            m = n[t]
            if m == 0: continue
            k, _, h, a, o, sg, ld, B, row, v = orbitals(t, X, Z, empty); sign, ln = sign * sg, ln + ld; x = np.arange(m); kc = np.concatenate([np.zeros((1, 3)), k[:h], k[:h]])
            G = (jnp.concatenate([jnp.zeros((m, 1)), -o[:, :h], a[:, :h]], 1) @ (kc[:, :, None] * B[:, None]).reshape(m, -1)).reshape(m, 3, m + 1); g, na, G = G[x, :, x], G[:, :, m], G[:, :, :m]       # d_a of row i times the inverse
            c = na * row[:, None]; one.append((v * g + c, v, like_pairs(w["like"], *(f[..., mine[t]] for f in axis), g.T, (v * g + 2 * c).T, G, v * G + 2 * na[..., None] * row)))          # correlated motion: d_a^i d_b^j acts on the determinants
            if len(empty): f = jnp.concatenate([a[:, h:], o[:, h:]], 1); bf, af = B[:, :m] @ f, jnp.outer(B[:, m], row @ f)
            if lift: R.append(ratios(v * bf + af, lift[0]))
            if lift2: x, y = ratios(bf, lift2[0]), ratios(af, lift2[0]); one[-1] = (*one[-1][:2], one[-1][2] + jnp.vdot(v * x + 2 * y, lift2[1](x)))      # the terms with 1 / v cancel between K, L and L, K
        if len(one) == 1: P = one[0][1] + one[0][2]
        else: (e0, v0, l0), (e1, v1, l1) = one; P = v0 * v1 + l0 * v1 + l1 * v0 + unlike(e0, e1)
        if lift: P = P + jnp.vdot(R[0], lift[1](R[1]))
        return sign * jnp.sign(P), ln + jnp.log(jnp.abs(P))

    def closed(q, w, r):
        """gradient and Laplacian of ln|psi|.  Names d. and l. are gradients (the 3 N coordinates are the last axis) and Laplacians.
        The orbitals depend on the coordinates only through the 9 numbers (X, Z) of their electron: index u or v, J their slopes.  Sums over the coordinates go through the products of the slopes, gram;
        only two terms need every coordinate by itself (loop), and they take a few electrons at a time."""
        _, X, Z, *_ = sums(w, q["v"], q["a"], r); grad, lap, JX, JZ, LX, LZ, tensors = slopes(w, q["v"], q["a"], r); lift, lift2, empty = lifted(q); J = jnp.concatenate([JX, JZ], 1); S, loop, R = [], [], []
        size = max(1, int(BLOCK / (3 * max(n) * max(3 * max(n), 2 * len(empty))))); size = -(-N // -(-N // size)); who = np.append(np.arange(N), np.full(-N % size, N)).reshape(-1, size); Jn = jnp.concatenate([J.reshape(N, 9, N, 3), jnp.zeros((N, 9, 1, 3))], 2)      # electron N: no slopes
        part_of = lambda f, who: jnp.concatenate([f.reshape(f.shape[:-1] + (N, 3)), jnp.zeros(f.shape[:-1] + (1, 3))], -2)[..., who, :].reshape(f.shape[:-1] + (-1,)); vec_ = lambda f, d: f.reshape(-1) @ d.reshape(f.size, -1)
        for t in (0, 1):
            m, I = n[t], mine[t]
            if m == 0: continue
            x = np.arange(m); k, k6, h, a, o, _, _, B, row, v = orbitals(t, X, Z, empty); Jt = J[I]; Jf = Jt.reshape(9 * m, E); gram = (Jf @ Jf.T).reshape(m, 9, m, 9); flat = lambda f: f.reshape(9 * m, -1)
            occupied = lambda f, g: jnp.concatenate([jnp.zeros((m, 1)), f[:, :h], g[:, :h]], 1); M, D = occupied(a, o), occupied(-o, a); by = lambda f: (f.reshape(m, -1, 1) * B[:, None]).reshape(m, -1)
            kc, kc6 = (np.concatenate([np.zeros((1, f.shape[1])), f[:h], f[:h]]) for f in (k, k6)); kk = kc[:, :, None] * np.concatenate([kc, kc6], 1)[:, None]
            # slopes of the orbitals along (X, Z) of their electron i, times B: Q (i, u, column j of B).  The same for their derivatives G along X: Q2 (i, component, u, j)
            G = (D @ by(kc)).reshape(m, 3, m + 1); Q = jnp.concatenate([G, -(M @ by(kc6)).reshape(m, 6, m + 1)], 1); Q2 = jnp.concatenate([-(M @ by(kk[:, :, :3])).reshape(m, 3, 3, m + 1), -(D @ by(kk[:, :, 3:])).reshape(m, 3, 6, m + 1)], 2)
            g, na, G = G[x, :, x], G[:, :, m], G[:, :, :m]; Gm = G.reshape(3 * m, m); Qm, Q2m = Q[:, :, :m], Q2[..., :m]
            # d B = -B W, W(i, j) = sum_u Q(i, u, j) J(i, u); l B = B H
            own = gram[x, :, x]; two = lambda f, g: (f[:, :, None] * g[:, None]).reshape(len(f), -1); aa, ab, bb = (own[:, i, j].reshape(m, -1) @ two(f, g).T for i, j, f, g in ((slice(3), slice(3), k, k), (slice(3), slice(3, 9), k, k6), (slice(3, 9), slice(3, 9), k6, k6)))
            la, lb = LX[I] @ k.T, LZ[I] @ k6.T; lA, lO = -o * la - a * lb + a * (bb - aa) + 2 * o * ab, a * la - o * lb + o * (bb - aa) - 2 * a * ab
            WJ = ein("iuj,iujv->ijv", Qm, gram).reshape(m, -1); S2 = WJ @ flat(Q); LM = occupied(lA, lO) @ B; H = 2 * S2 - LM; grad = grad + Q[x, :, x].reshape(-1) @ Jf; lap = lap + jnp.trace(LM) - jnp.trace(S2)
            dv = (row[:, None] * Q[:, :, m]).reshape(-1) @ Jf; drow = -flat(row[:, None, None] * Qm).T @ Jf; lrow, lv = row @ H[:, :m], -row @ H[:, m]; dl_ = ein("iu,iue->ie", Q[:, :, m], Jt)
            dna = ein("iau,iue->iae", Q2[..., m], Jt) - (Gm @ dl_).reshape(m, 3, E); dg = ein("iau,iue->iae", Q2[x, :, :, x], Jt) - (ein("ial,lui->ialu", G, Qm).reshape(3 * m, -1) @ Jf).reshape(m, 3, E)
            YJ = ein("iauj,iujv->iajv", Q2m, gram); lG = ((occupied(-lO, lA) @ by(kc)).reshape(3 * m, m + 1) - 2 * YJ.reshape(3 * m, -1) @ flat(Q) + Gm @ H).reshape(m, 3, m + 1); lg, lna, lG = lG[x, :, x], lG[:, :, m], lG[:, :, :m]
            Ro, dR = row[:, None], drow[:, None]; mix = lambda s: (v * g + s * na * Ro, dv * g[..., None] + v * dg + s * (dna * Ro[..., None] + na[..., None] * dR), lv * g + v * lg + 2 * dg @ dv + s * (lna * Ro + na * lrow[:, None] + 2 * (dna * dR).sum(2)))
            e, de, le = mix(1.); p, dp, lp = mix(2.); vec = lambda f, d: f.reshape(-1) @ d.reshape(-1, E)
            # like pairs: l = 1/2 sum_ij T_ab (g_ia p_jb - G_iaj q_jbi)
            T, DT, LT = tensors[t]; jv = (Jf @ dv).reshape(m, 9); dGv = ein("iauj,iu->iaj", Q2m, jv) - (Gm @ ein("luj,lu->lj", Qm, jv)).reshape(m, 3, m)                                   # sum of dG dv over the coordinates
            q_, lq = v * G + 2 * na[..., None] * row, lv * G + v * lG + 2 * dGv + 2 * (lna[..., None] * row + na[..., None] * lrow + 2 * ein("jbe,ie->jbi", dna, drow))
            Pt, Gt, Qt, Ht = ein("ijab,jb->ia", T, p), ein("ijab,ia->jb", T, g), ein("ijab,jbi->iaj", T, q_), ein("ijab,iaj->jbi", T, G); Om = g[:, None, :, None] * p[None, :, None] - G.transpose(0, 2, 1)[..., None] * q_.transpose(2, 0, 1)[:, :, None]
            l = .5 * ((g * Pt).sum() - (G * Qt).sum()); f = Qt + v * Ht; f = (ein("iaj,iauj->iu", f, Q2m) - ein("lj,luj->lu", Gm.T @ f.reshape(3 * m, m), Qm)).reshape(-1) @ Jf
            dl = .5 * (vec(Pt, dg) + vec(Gt, dp) - f - (Ht * G).sum() * dv) - vec(Ht @ row, dna) - ein("jbi,jb->i", Ht, na) @ drow; f = .5 * ein("ijabc,ijab->ijc", DT, Om); dl = dl.reshape(N, 3).at[I].add(f.sum(1) - f.sum(0)).reshape(-1)
            ll = .5 * ((lg * Pt).sum() + (lp * Gt).sum() - (lG * Qt).sum() - (lq * Ht).sum() + (LT * Om).sum()) + ((T.transpose(0, 2, 1, 3).reshape(3 * m, -1) @ dp.reshape(3 * m, E)) * dg.reshape(3 * m, E)).sum()
            # minus sum over the coordinates of T_ab dG_iaj dq_jbi, dG = Y - G W; the part with twice G W is left to the loop
            f = flat((Jf @ dna.reshape(3 * m, E).T)).reshape(m, 9, m, 3); K3 = ein("iauj,iujb->iajb", Q2m, f) - (Gm @ ein("luj,lujb->ljb", Qm, f).reshape(m, -1)).reshape(m, 3, m, 3)
            f = (Jf @ drow.T).reshape(m, 9, m); K4 = ein("iauj,iu->iaj", Q2m, f[x, :, x]) - ein("ial,lji->iaj", G, ein("luj,lui->lji", Qm, f)); K0 = ein("iajv,jbvi->iajb", YJ, Q2m) - 2 * ein("iauj,iujb->iajb", Q2m, (ein("iulv,lvi->iul", gram, Qm).reshape(9 * m, m) @ Gm.T).reshape(m, 9, m, 3))
            ll = ll - (ein("ijab,jbi->iaj", T, G) * dGv).sum() - 2 * ein("ijab,i,iajb->", T, row, K3) - 2 * ein("ijab,jb,iaj->", T, na, K4) - v * ein("ijab,iajb->", T, K0)
            # slopes of T times slopes along r_i and r_j: Gi, Gj the slopes of G_iaj along r_i and r_j
            mine_ = lambda f: f.reshape(f.shape[:-1] + (N, 3))[..., I, :]; bg, bp, bna, brow, bv, Jo = (mine_(f) for f in (dg, dp, dna, drow, dv, Jt)); W = ein("luj,lunc->ljnc", Qm, Jo); i, j = x[:, None], x[None]
            Gi = ein("iauj,iuc->ijac", Q2m, Jo[x, :, x]) - ein("ial,iljc->ijac", G, W.transpose(2, 0, 1, 3)); Gj = ein("iauj,iujc->ijac", Q2m, Jo) - (Gm @ W[:, x, x].reshape(m, -1)).reshape(m, 3, m, 3).transpose(0, 2, 1, 3)
            Gn = G.transpose(2, 0, 1)[..., None]; qi = bv[:, None, None] * Gn + v * Gj.transpose(1, 0, 2, 3) + 2 * (bna[j, :, i] * row[:, None, None, None] + na[None, :, :, None] * brow[x, x][:, None, None])                 # slopes of q_jbi along r_i and r_j
            qj = bv[None, :, None] * Gn + v * Gi.transpose(1, 0, 2, 3) + 2 * (bna[x, :, x][None] * row[:, None, None, None] + na[None, :, :, None] * brow[:, :, None])
            Dp, Dg, Dq, Dh = ein("ijabc,jb->ijac", DT, p), ein("ijabc,ia->ijbc", DT, g), ein("ijabc,jbi->ijac", DT, q_), ein("ijabc,iaj->ijbc", DT, G)
            ll = ll + (Dp.sum(1) * bg[x, :, x]).sum() - (Dp * bg[i, :, j]).sum() + (Dg * bp[j, :, i]).sum() - (Dg.sum(0) * bp[x, :, x]).sum() - (Dq * (Gi - Gj)).sum() - (Dh * (qi - qj)).sum(); S.append((v, dv, lv, e, de, le, l, dl, ll))
            keep_ = [Qm.transpose(0, 2, 1), Gm, T, dv]
            if len(empty):
                f = jnp.concatenate([a[:, h:], o[:, h:]], 1); F = f.shape[1]; k, k6 = (np.concatenate([f[h:], f[h:]]).T for f in (k, k6)); fu = jnp.concatenate([jnp.concatenate([-o[:, h:], a[:, h:]], 1)[:, None] * k, -f[:, None] * k6], 1)      # slopes of the empty orbitals
                A, ga = B[:, :m], B[:, m]; Phi = fu - (flat(Qm.transpose(0, 1, 2)) @ f).reshape(m, 9, F); bf, rf = A @ f, row @ f; La = jnp.concatenate([lA[:, h:], lO[:, h:]], 1) - 2 * WJ @ flat(fu) + H[:, :m] @ f; dga = -A @ dl_; rP = flat(row[:, None, None] * Phi).T @ Jf
                af, laf = jnp.outer(ga, rf), jnp.outer(A @ H[:, m], rf) + jnp.outer(ga, row @ La) + 2 * dga @ rP.T; Phi = Phi.transpose(0, 2, 1); keep_ += [Phi, A, bf, rf, ga, v, dga, rP]
                if lift: R.append((ratios(v * bf + af, lift[0]), ratios(lv * bf + v * A @ La + 2 * A @ ein("ifu,iu->if", Phi, jv) + laf, lift[0])))
                if lift2:                                                                                                 # l = v x C x + 2 y C x, x and y: ratios from B and from (column a)(row o)
                    leg, couple = lift2; x_, y_, lx, ly = (ratios(f, leg) for f in (bf, af, A @ La, laf)); Cx, Cy = couple(x_), couple(y_); xx = jnp.vdot(x_, Cx)

                    def like_part(who):
                        dx, dy = ratios((A @ (Phi @ Jn[I][:, :, who].reshape(m, 9, -1)).reshape(m, -1)).reshape(m, F, -1), leg), ratios(part_of(dga, who)[:, None] * rf[:, None] + ga[:, None, None] * part_of(rP, who), leg)
                        return jnp.vdot(dx, couple(2 * v * dx + 4 * dy)), 2 * vec_(Cx, dx), 2 * (vec_(Cy, dx) + vec_(Cx, dy))
                    cross, dxx, rest = jax.lax.map(like_part, who); dxx, rest = dxx.reshape(-1)[:E], rest.reshape(-1)[:E]; l = l + v * xx + 2 * jnp.vdot(y_, Cx); dl = dl + dv * xx + v * dxx + rest
                    ll = ll + lv * xx + 2 * dv @ dxx + 2 * jnp.vdot(v * Cx + Cy, lx) + 2 * jnp.vdot(Cx, ly) + cross.sum(); S[-1] = (*S[-1][:6], l, dl, ll)
            loop.append(keep_)
        if len(S) == 1: v, dv, lv, _, _, _, l, dl, ll = S[0]; P, dP, lP = v + l, dv + dl, lv + ll
        else:
            (v0, dv0, lv0, e0, de0, le0, l0, dl0, ll0), (v1, dv1, lv1, e1, de1, le1, l1, dl1, ll1) = S; T, DT, LT = tensors[2]
            F0, F1 = ein("ijab,jb->ia", T, e1), ein("ijab,ia->jb", T, e0); K0, K1 = ein("ijabc,jb->ijac", DT, e1), ein("ijabc,ia->ijbc", DT, e0); f = ein("ijac,ia->ijc", K0, e0)
            P = v0 * v1 + l0 * v1 + l1 * v0 + (e0 * F0).sum(); dP = dv0 * (v1 + l1) + dv1 * (v0 + l0) + dl0 * v1 + dl1 * v0 + vec(F0, de0) + vec(F1, de1) + jnp.concatenate([f.sum(1), -f.sum(0)]).reshape(-1)
            x, y = np.arange(n[0]), np.arange(n[1]); i, j = x[:, None], y[None]; d0, d1 = de0.reshape(n[0], 3, N, 3), de1.reshape(n[1], 3, N, 3); lP = lv0 * (v1 + l1) + lv1 * (v0 + l0) + ll0 * v1 + ll1 * v0 + 2 * (dv0 @ dv1 + dl0 @ dv1 + dl1 @ dv0) + (le0 * F0).sum() + (le1 * F1).sum()
            lP = lP + 2 * (de0.reshape(-1, E) * (T.transpose(0, 2, 1, 3).reshape(3 * n[0], -1) @ de1.reshape(-1, E))).sum() + ein("ijab,ia,jb->", LT, e0, e1) + 2 * ((K0.sum(1) * d0[x, :, x]).sum() - (K0 * d0[i, :, n[0] + j]).sum() + (K1 * d1[j, :, i]).sum() - (K1.sum(0) * d1[y, :, n[0] + y]).sum())
        if lift:
            (f, lf), (g, lg) = R; Cf, Cg = lift[1](f), lift[1](g); P = P + (Cg * f).sum(); lP = lP + (Cg * lf).sum() + (Cf * lg).sum()
        def part(who):
            at = lambda f: part_of(f, who); Jb = Jn[:, :, who].reshape(N, 9, -1); twice_, dR = [], []
            for I, (Q, Gm, T, dv, *more) in zip([I for I, m in zip(mine, n) if m], loop):
                m = len(Q); K = (Gm @ (Q @ Jb[I]).reshape(m, -1)).reshape(m, 3, m, -1); twice_.append((sum(T[:, :, a, :, None] * K[:, a, :, None] for a in range(3)) * K.transpose(2, 0, 1, 3)).sum())
                if lift: Phi, A, bf, rf, ga, v, dga, rP = more; dR.append(ratios(at(dv) * bf[..., None] + v * (A @ (Phi @ Jb[I]).reshape(m, -1)).reshape(bf.shape + (-1,)) + at(dga)[:, None] * rf[:, None] + ga[:, None, None] * at(rP), lift[0]))
            if not lift: return jnp.stack(twice_), 0., 0.
            f, g = dR; return jnp.stack(twice_), 2 * jnp.vdot(f, lift[1](g)), vec_(Cg, f) + vec_(Cf, g)
        WW, cross, dL = jax.lax.map(part, who); WW = WW.sum(0)
        if len(S) == 1: lP = lP - v * WW[0]
        else: lP = lP - v0 * v1 * (WW[0] + WW[1])
        if lift: lP, dP = lP + cross.sum(), dP + dL.reshape(-1)[:E]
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
        q = {k: jnp.asarray(v) for k, v in params.items()}; st = stars[stars < max(q["u"].shape[1], q["y"].shape[1])]                    # numbers of every wave from those of the stars
        w = {k: jnp.concatenate([q[k], jnp.zeros((2, max(0, st[-1] + 1 - q[k].shape[1])))], 1)[:, st if k in "uy" else st[st < q[k].shape[1]]] for k in "uyst"}
        like = q.get("like", q["t"][0]); w["like"] = like[st[st < len(like)]]; w["cap"] = N * q["cap"] if "cap" in q else None; w["three"] = tuple(q[k] for k in "rdz") if "r" in q else None; q = {k: q[k] for k in q if k in ("v", "a", "l", "m")}                       # like: t of like spins, when it ends earlier than that of unlike spins

        def single(y): r = y.reshape(N, 3) / rs; return (psi if rule else value)(*jax.tree.map(lambda f: f + 0 * r[0, 0], (q, w)), r)          # the verifier's forward Laplacian wants every argument to depend on x
        one_by_one = isinstance(x.shape[0], int) and x.shape[0] > 1 and jax.default_backend() == "cpu"                                  # keeps a configuration in the processor cache, up to twice as fast
        return jax.lax.map(single, x) if one_by_one else jax.vmap(single)(x)

    return apply_fn
