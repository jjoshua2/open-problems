"""Three-electron terms of the state from theory, nothing trained. For derive.py.

An electron gets G and G' from two others. exp(U) and the orbitals give this triple excitation the product A A' of two pair amplitudes, second-order perturbation theory gives
T3 = A A' (1 - G.G' / E3) with E3 the energy of the three excited electrons. The missing part is the three-electron term, -v cos(G,G') + a for every pair of stars and spin types:
  Triples  fits v and a to T3 - A A' over random triples of the cell, with exchange and blocked orbitals, weight E3, at small rs
  simple   the same in the uniform limit (S for every wave, no single orbitals), at any rs; its change with rs carries the numbers from small rs to the rs of the state (screening)
  room     what the terms do to two electrons only (the third falls back to an occupied orbital): the pair terms have to make room for it"""
import numpy as np

SPINS = {True: ((0, 0, 1), (0, 0, 0)), False: ((0, 0, 0),)}


def solve(A, B, ridge):
    d = np.sqrt(np.diag(A)); d[d == 0] = 1.; return np.linalg.solve(A / d / d[:, None] + ridge * np.eye(len(A)), B / d) / d


class Legs:
    """bookkeeping: legs are f = type * n + star (type 0: like the centre, 1: unlike), numbers of a term: first all v, then all a"""
    def __init__(s, cell, n):
        s.c, s.n = cell, n; nf = n * (2 if cell.down else 1); s.table = np.zeros((nf, nf), int); s.names = [(a, b) for a in range(nf) for b in range(a, nf)]; s.m = len(s.names); s.half = len(cell.at) // 2
        for k, (a, b) in enumerate(s.names): s.table[a, b] = s.table[b, a] = k

    def star(s, v):
        """star of each vector, -1 for zero and beyond the table"""
        big = np.abs(v).max(-1) >= s.half; w = np.where(big[..., None], 0, v); i = s.c.at[w[..., 0], w[..., 1], w[..., 2]]; return np.where(big | (i < 0), -1, s.c.star[i])

    def term(s, t1, G1, t2, G2):
        """for the legs (type t1, vector G1) and (t2, G2): which number, coefficient of v, coefficient of a (0 out of range)"""
        i, j = s.star(G1), s.star(G2); ok = (i >= 0) & (j >= 0) & (i < s.n) & (j < s.n); a, b = t1 * s.n + np.where(ok, i, 0), t2 * s.n + np.where(ok, j, 0); w = ok * np.where(a == b, 2., 1.)
        return s.table[a, b], -w * (G1 * G2).sum(-1) / np.sqrt(np.maximum((G1 * G1).sum(-1) * (G2 * G2).sum(-1), 1)), w

    def value(s, x, *legs):
        k, v, a = s.term(*legs); return x[k] * v + x[s.m + k] * a


def simple(c, legs):
    """uniform limit: -G.G' u u' / E3, E3 = sum of q^2 / 2S; each of the three electrons can be the centre, the first stars stand in for all of them"""
    n, m = legs.n, legs.m; w = c.q ** 2 / 2 / c.S; u = [a[:, 0] for a in c.now if a is not None]; size = np.bincount(c.star); A = np.zeros((2 * m, 2 * m)); B = np.zeros(2 * m)
    for i in range(n):
        p2 = c.near[np.where(c.star == i)[0][0]]; p3 = c.near[(c.near != -p2).any(1)]; z = [legs.star(-p2 - p3), None, legs.star(p3)]; ok = (z[0] >= 0) & (np.maximum(z[0], z[2]) < c.nJ) & (np.minimum(z[0], z[2]) < n)
        p3 = p3[ok]; P = (-p2 - p3, np.tile(p2, (len(p3), 1)), p3); z = (z[0][ok], np.full(len(p3), i), z[2][ok]); E = sum(w[a] for a in z); W = size[i] * c.S[z[0]] * c.S[z[1]] * c.S[z[2]] * E / sum(a < n for a in z); at = np.arange(len(E))
        for spin, many in ((((0, 0, 0), 1 / 3), ((0, 0, 1), 1), ((0, 1, 0), 1), ((1, 0, 0), 1)) if c.down else (((0, 0, 0), 1),)):
            row = np.zeros((len(E), 2 * m)); need = np.zeros(len(E))
            for a in range(3):
                b, d = [x for x in range(3) if x != a]; tb, td = int(spin[a] != spin[b]), int(spin[a] != spin[d]); need -= (P[b] * P[d]).sum(1) * c.b ** 2 * u[tb][z[b]] * u[td][z[d]] / E
                k, v, o = legs.term(tb, P[b], td, P[d]); row[at, k] += v; row[at, m + k] += o
            B += row.T @ (W * many * need); A += (row * (W * many)[:, None]).T @ row
    return solve(A, B, 1e-6)


class Triples(Legs):
    """second-order triple amplitudes (times N^2) at the small rs of the cell c, whose pair terms are two = [like, unlike]"""
    ORDERS = (((0, 1, 2), 1), ((1, 0, 2), -1), ((0, 2, 1), -1), ((2, 1, 0), -1), ((1, 2, 0), 1), ((2, 0, 1), 1)); ONE = (((0, 1, 2), 1), ((0, 2, 1), -1), ((1, 2, 0), 1))

    def __init__(s, c, n, two, far):
        super().__init__(c, n); s.R = c.near[c.star < n]; s.f = np.zeros((2, len(c.stars), 4)); s.f[:, :, 0] = far
        for k, x in enumerate(two): s.f[k, :c.nJ] = x

    def inside(s, v): return (v * v).sum(-1) <= s.c.fermi

    def energy(s, v): return s.c.b ** 2 * (v * v).sum(-1) / 2

    def V(s, q): q2 = (q * q).sum(-1); return np.where(q2 > 0, s.c.N * s.c.potential(s.c.b ** 2 * np.maximum(q2, 1)), 0.)

    def pair(s, t, k, l, G):
        """amplitude of the pair terms for k -> k + G, l -> l - G"""
        i = s.star(G); q = np.sqrt(np.maximum((G * G).sum(-1), 1)); x, y = s.c.b * (k * G).sum(-1) / q, -s.c.b * (l * G).sum(-1) / q; f = s.f[t, np.maximum(i, 0)]
        return np.where((G * G).sum(-1) == 0, 0., np.where(i >= 0, f[..., 0] + f[..., 1] * (x + y) - f[..., 2] * (x * x + y * y) + f[..., 3] * x * y, -s.V(G) / np.maximum(s.c.b ** 2 * (G * G).sum(-1), 1e-9)))

    def doubles(s, a, sa, b, sb, X, sX, Y, sY):
        D = s.energy(X) + s.energy(Y) - s.energy(a) - s.energy(b); return (-(sa == sX) * (sb == sY) * s.V(X - a) + (sa == sY) * (sb == sX) * s.V(Y - a)) / np.where(np.abs(D) < 1e-9, 1., D)

    def matrix(s, p, sp, q, sq, r, sr, t, st): return (sp == sr) * (sq == st) * s.V(p - r) - (sp == st) * (sq == sr) * s.V(p - t)

    def exact(s, O, F, spin):
        """(k0, k1, k2) -> F with exchange: a pair excitation, then its electron (or its hole) is scattered by the third electron; and the energy E3"""
        E = s.energy(F).sum(-1) - s.energy(O).sum(-1); r = np.zeros(len(O))
        for (a, b, c), s1 in s.ONE:
            for (A, B, C), s2 in s.ONE:
                I = O[:, a] + O[:, b] - F[:, C]; H = F[:, A] + F[:, B] - O[:, c]; full, hole = s.inside(I), s.inside(H)
                for z in (0, 1):
                    r += np.where(full, 0., s1 * s2 * s.doubles(O[:, a], spin[a], O[:, b], spin[b], I, z, F[:, C], spin[C]) * s.matrix(F[:, A], spin[A], F[:, B], spin[B], I, z, O[:, c], spin[c]))
                    ok = hole & ~np.any([(H == O[:, x]).all(-1) & (spin[x] == z) for x in range(3)], 0)
                    r -= np.where(ok, s1 * s2 * s.doubles(H, z, O[:, c], spin[c], F[:, A], spin[A], F[:, B], spin[B]) * s.matrix(H, z, F[:, C], spin[C], O[:, a], spin[a], O[:, b], spin[b]), 0.)
        return r / E, E

    def rows(s, O, F, spin):
        """product of the pair terms, derivatives of the three-electron terms, number of ways to draw the triple"""
        r = np.zeros(len(O)); row = np.zeros((len(O), 2 * s.m)); ways = np.zeros(len(O)); at = np.arange(len(O))
        for p, g in s.ORDERS:
            if any(spin[p[x]] != spin[x] for x in range(3)): continue
            for i in range(3):
                j, n = [x for x in range(3) if x != i]; k, l, m = O[:, i], O[:, j], O[:, n]; G, H = l - F[:, p[j]], m - F[:, p[n]]; t, u = int(spin[i] != spin[j]), int(spin[i] != spin[n]); A, B = s.pair(t, k, l, G), s.pair(u, k, m, H); r += g * A * B
                for x, C, w, o, Q in ((k + G, A, u, m, H), (k + H, B, t, l, G)):    # the first kick ends in an occupied orbital, whose electron takes the second one
                    ok = s.inside(x) & ~np.any([(x == O[:, y]).all(-1) & (spin[y] == spin[i]) for y in range(3)], 0); r -= np.where(ok, g * C * s.pair(w, x, o, Q), 0.)
                x, v, a = s.term(t, G, u, H); row[at, x] += g * v; row[at, s.m + x] += g * a; ways += a > 0
        return r, row, ways

    def fit(s, count, ridge=1e-3, batch=20000):
        """numbers in units of rs^2; triples drawn from a centre with two legs in range, divided by the ways to draw them"""
        rng = np.random.default_rng(1); A = np.zeros((2 * s.m, 2 * s.m)); B = np.zeros(2 * s.m); s.total = 0.
        for spin in SPINS[bool(s.c.down)]:
            for _ in range(-(-count // batch)):
                O = s.c.sea[rng.integers(s.c.up, size=(batch, 3))]; G, H = s.R[rng.integers(len(s.R), size=(2, batch))]; F = O.copy(); i = rng.integers(3, size=batch); at = np.arange(batch); F[at, i] += G + H; F[at, (i + 1) % 3] -= G; F[at, (i + 2) % 3] -= H
                ok = ~s.inside(F).any(1)
                for x, y in ((0, 1), (0, 2), (1, 2)):
                    if spin[x] == spin[y]: ok &= (O[:, x] != O[:, y]).any(-1) & (F[:, x] != F[:, y]).any(-1)
                O, F = O[ok], F[ok]; t, E = s.exact(O, F, spin); p, r, ways = s.rows(O, F, spin); d = (t - p) / s.c.rs ** 2; W = E / ways / (2 if sum(spin) else 6); A += (r * W[:, None]).T @ r; B += r.T @ (W * d); s.total += (W * d * d).sum()
        x = solve(A, B, ridge); s.held = (2 * B @ x - x @ A @ x) / s.total; return x


def room(c, legs, x):
    """amplitude that the three-electron terms x give to two electrons k -> k + Q, l -> l - Q, for the first vector Q of every star: arrays over k and -l like c.T, for unlike and like spins.
    One leg twice on the same electron; the centre back in its orbital; an exchange with an electron p of the sea whose orbital the centre or a leg fills"""
    unlike, like = [], []; sea = c.sea; R = c.near[c.star < legs.n]; f = lambda *a: legs.value(x, *a)
    for (_, Q), k in zip(c.stars, c.k):
        Q = np.array(Q); full = lambda v: np.broadcast_to(Q, v.shape); own = [f(t, R, t, Q - R).sum() for t in ((0, 1) if c.down else (0,))]; back = [float(f(t, Q, u, -Q)) for t, u in (((0, 0), (0, 1), (1, 1)) if c.down else ((0, 0),))]
        d = k[:, None] - sea[None]; other = (d != 0).any(-1); mirror = (k[:, None] == -sea[None]).all(-1)        # mirror: p is the partner l = -k'
        leg = [(f(0, -d - Q, t, full(d)) + f(0, d, t, full(d)) + f(t, d, t, -d - Q)) * other for t in ((0, 1) if c.down else (0,))]
        g = leg[0].sum(1); same = leg[0] @ mirror.T; like.append((own[0] + (c.up - 2) * back[0] + (c.down * back[2] if c.down else 0.) - g[:, None] - g[None] + same + same.T) / c.N)
        if c.down: g = leg[1].sum(1); unlike.append((own[1] + (c.N - 2) * back[1] - g[:, None] - g[None]) / c.N)
    return unlike, like


def terms(c, top, small, count=100000, strength=1.):
    """three-electron numbers of the cell c for waves up to top, times strength; small: the same cell at small rs. Takes their share out of the pair amplitudes of c"""
    n = sum(q2 <= top * c.scale_q * (1 + 1e-9) for q2, _ in c.stars); legs = Legs(c, n); t = Triples(small, n, [small.like()] + ([small.unlike()] if c.down else []), small.contact_far); x = t.fit(count); a, b = simple(c, legs), simple(small, legs); m = legs.m
    x = x * np.tile((a[:m] * b[:m] + a[m:] * b[m:]) / (b[:m] ** 2 + b[m:] ** 2), 2) * small.rs ** 2 * strength; unlike, like = room(c, legs, x)
    if c.down: c.amp = [A - B for A, B in zip(c.amp, unlike)]
    c.amp_like = [A - B for A, B in zip(c.amp_like, like)]; return legs, x, t.held
