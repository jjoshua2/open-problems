"""State of any closed-shell cell of the electron gas from theory alone: nothing trained, no fitted number. Lattices sc, bcc, fcc (3D) and sq (2D: the third component of every
vector is 0). What depends on the dimension: the interaction, the density, the slope of the contact term with its Fourier transform, kF, the grid of repel.

Two electrons go from k, l inside the Fermi sea to K, L outside, q = K - k. Three steps give the amplitude A(q; k, l) that the state needs for unlike spins:
  solve     ring sum with exchange, T: V(q) unscreened in the direct terms, statically screened in the exchange terms and in the self-energy
  repel     two electrons repel at short distance, q^2 u = -(V - W) with W = |grad u|^2 (each u times the structure factor): T is scaled by 1 - W/V
  exponent  the pair terms of the state also take excitations back, so A is larger than T
Like spins, singlet state: A(q) - A(q'), q' = L - k.
The state has s(q) = u + y (x+x') - s (x^2+x'^2) + t x x' for every star of q, x = k.q/|q|, x' = -l.q/|q|. Unlike spins: s is fitted to A over the pairs that no lift
covers, the lifts carry the rest. Like spins: s(q) - s(q') is fitted to A(q) - A(q'); their s and t end at q^2 = 3.5 kF^2, more changes nothing (left.py). Weight: energy of the excitation.
Three-electron terms (three.py): what second-order triples need beyond products of pair amplitudes; the pair terms make room for their action on two electrons.

Option spin=a,b: like spins follow from the amplitude that unlike spins have after the pair terms acted twice (singlet), from a to b kF on. In 2D spin=1.3,1.6 lowers the energy at all densities
(NOTES.md, "The spin rule"), in 3D see ../../gas-pair-amplitude/README.md.

usage: derive.py lattice N_up N_dn rs out.txt [q2max] [q2max of S and T] [Dmax of the lifts] [q2max of the three-electron terms] [like=q2max of S and T between like spins] [three=strength of the three-electron terms, 1: theory] [spin=a,b]   ranges in units of (2 pi)^2 / volume^(2/3), N_dn = N_up or 0"""
import functools
import itertools
import sys

import numpy as np
import scipy.sparse as sp
import scipy.special

import three

CELLS = dict(sc=1, bcc=2, fcc=4, sq=1)
KF = (2.25 * np.pi) ** (1 / 3)
SLOPES = {False: (.25, .5), True: (1 / 3, 1.)}   # of the pair function at contact, per bohr: like and unlike spins in 3D, in 2D


def vectors(lattice, top):
    """reciprocal vectors in units of 2 pi / a (a: edge of the cube) with |n|^2 <= top"""
    n = int(np.sqrt(top)); allowed = lambda a: a[2] == 0 if lattice == 'sq' else {1: lambda a: True, 2: lambda a: sum(a) % 2 == 0, 4: lambda a: len({b % 2 for b in a}) == 1}[CELLS[lattice]](a)
    return [a for a in itertools.product(range(-n, n + 1), repeat=3) if allowed(a) and sum(b * b for b in a) <= top]


def key(a):
    return sum(b * b for b in a), tuple(sorted(map(abs, a), reverse=True))


@functools.lru_cache
def gauss(n): return np.polynomial.legendre.leggauss(n)


def reach(rs, radius, flat):
    """range F of the contact term -F exp(-r/F) for like and unlike spins, from the r^3 term of the pair function: two electrons of relative momentum k have
    ln psi - ln psi_0 = slope rs r + ... + slope rs (a rs^2 + b k^2) r^3; the window (1 - (r/radius)^2)^3 adds 3 / radius^2. Then the waves of the state only have to describe what is smooth"""
    k2 = .5 if flat else .3 * KF ** 2; a, b = ((1 / 270, 1 / 9), (1 / 30, 1 / 9)) if flat else ((1 / 720, 1 / 72), (1 / 45, 1 / 18))
    return tuple((6 * (3 / radius ** 2 + x * rs ** 2 + y * k2)) ** -.5 for x, y in zip(a, b))


def contact(q, radius, flat=False, scale=.4):
    """Fourier transform of -scale exp(-r/scale) (1 - (r/radius)^2)^3, the contact term of the state for slope 1, times the density"""
    r, w = gauss(400); r = (r + 1) / 2 * radius; w = w / 2 * radius; q = np.atleast_1d(q)[:, None]
    return ((2 * r * scipy.special.j0(q * r) if flat else 3 * r * np.sin(q * r) / q) * (-scale * np.exp(-r / scale) * (1 - (r / radius) ** 2) ** 3) * w).sum(1)


def ramp(x, a, b):
    """0 below a, 1 above b, straight in ln x between"""
    return np.clip(np.log(x / a) / np.log(b / a), 0, 1) if a else np.ones(np.shape(x))


def ground_state(A, B):
    """T of exp(sum T b+ b+ / 2) for H = b+ A b + (b+ B b+ + h.c.) / 2: B + A T + T A + T B T = 0"""
    e, U = np.linalg.eigh(A - B); e = np.maximum(e, 1e-9); h = (U * np.sqrt(e)) @ U.T; i = (U / np.sqrt(e)) @ U.T
    w, U = np.linalg.eigh(h @ (A + B) @ h); P = i @ (U * np.sqrt(np.maximum(w, 1e-12))) @ U.T @ i; one = np.eye(len(A)); return np.linalg.solve(one + P, one - P)


class Cell:
    def __init__(s, lattice, up, down, rs, top_J, top_S, top_lift, top_like=None, rounds=None, ranges=None, dynamic=0., spin=None):
        s.lattice, s.up, s.down, s.rs = lattice, up, down, rs; s.ranges = top_J, top_S, top_lift, top_like; N = s.N = up + down; cells = CELLS[lattice]; s.flat = lattice == 'sq'; s.slopes = SLOPES[s.flat]; s.kf = 2 ** .5 if s.flat else KF; edge = (np.pi * N) ** .5 if s.flat else (4 * np.pi * N * cells / 3) ** (1 / 3); s.b = 2 * np.pi / edge
        s.radius = edge * {1: .5, 2: 3 ** .5 / 4, 4: 2 ** .5 / 4}[cells]; c = cells ** (2 / 3) * (1 + 1e-9); s.scale_q = cells ** (2 / 3); s.top_lift = top_lift * c; s.far = 1.7 * top_J * c
        s.waves = np.array(sorted(vectors(lattice, 2.2 * s.far), key=lambda v: (sum(x * x for x in v), v))); s.sea = s.waves[:up]; s.fermi = int((s.sea ** 2).sum(1).max())
        if down not in (0, up) or (s.waves[up] ** 2).sum() <= s.fermi: raise SystemExit('closed shells only, N_dn = N_up or 0')
        near = [v for v in vectors(lattice, s.far) if any(v)]; s.stars = sorted({key(v) for v in near}); index = {k: i for i, k in enumerate(s.stars)}
        s.nJ = sum(q2 <= top_J * c for q2, _ in s.stars); s.nS = sum(q2 <= top_S * c for q2, _ in s.stars); s.nL = min(s.nS, sum(q2 <= (top_like * c if top_like else max(6 * c, 3.5 * s.fermi)) for q2, _ in s.stars)); s.q = s.b * np.sqrt([q2 for q2, _ in s.stars])
        s.near = np.array(near); s.star = np.array([index[key(v)] for v in near]); M = 2 * int(np.sqrt(2.2 * s.far)) + 6; s.at = -np.ones((M,) * 3, int); s.at[tuple(s.near.T)] = np.arange(len(near))
        s.dynamic = dynamic; s.v = s.potential(s.q ** 2); s.range = tuple(ranges) if ranges else reach(rs, s.radius, True) if s.flat else (.4, .4)
        s.ct = [z * rs * contact(s.q, s.radius, s.flat, F) for z, F in zip(s.slopes, s.range)]; s.solve(); s.scale = np.ones((2, len(s.stars))); s.amp = s.amp_old = s.amp_like = s.T
        s.spin, s.rule = spin if down else None, None
        for _ in range(rounds if rounds is not None else 8 if s.spin else 5):          # the rule averages with the last round
            s.now = s.like(), s.unlike(1.) if down else None; s.repel()
            if s.spin: s.singlet()
            s.exponent()

    def potential(s, q2): return 2 * s.rs / s.N / np.sqrt(q2) if s.flat else 3 * s.rs / s.N / q2

    def solve(s):
        """amplitude F T for the first vector G of every star between all allowed k and -l; where[v, k]: place of the electron k in that table for the transfer v"""
        inside = {tuple(v): i for i, v in enumerate(s.sea)}; square = lambda a: (a ** 2).sum(-1); s.k = []; s.d = []
        for _, G in s.stars:
            k = np.array([v for v in s.sea if tuple(v + G) not in inside]); s.k.append(k); s.d.append(2 * k @ np.array(G) + square(np.array(G)))   # d: energy of the pair in units of b^2 / 2
        spins = 2 if s.down else 1; W = {}
        for (q2, _), v, d in zip(s.stars, s.v, s.d): W.setdefault(q2, []).append(v / (1 + 2 * spins * v * (2 / s.b ** 2 / d).sum()))                 # static screening
        far = 8 * (int(np.sqrt(s.far)) + 3) ** 2; screened = np.array([0.] + [np.mean(W[m]) if m in W else s.potential(s.b ** 2 * m) for m in range(1, far)]); W = lambda a: screened[square(a)]
        bare = np.array([0.] + [s.potential(s.b ** 2 * m) for m in range(1, far)]); plasmon = np.sqrt(s.N * bare * s.b ** 2 * np.arange(far) / np.maximum(1 - screened / np.maximum(bare, 1e-300), 1e-9)); plasmon[0] = 1.
        def late(a, D):     # screening takes the time 1 / plasmon: on the way through a state of energy D (0: as good as static) only the share plasmon / (plasmon + D) of it acts
            m = square(a); return bare[m] - (bare[m] - screened[m]) * D(plasmon[m])
        energy = lambda K: s.b ** 2 * square(K) / 2 - W(K[:, None] - s.sea[None]).sum(1); s.T = []; s.S = []
        for (_, G), v, k in zip(s.stars, s.v, s.k):
            G = np.array(G); gap = np.diag(energy(k + G) - energy(k)); like = W(k[:, None] - k[None]); swap = W(k[:, None] + k[None] + G)
            if s.dynamic:
                d = s.dynamic * s.b ** 2 / 2 * (2 * k @ G + G @ G); like = late(k[:, None] - k[None], lambda w: w / (w + (d[:, None] + d[None]) / 2 + d.mean())); swap = late(k[:, None] + k[None] + G, lambda w: .5 + .5 * w / (w + d[:, None] + d[None]))
            x = ground_state(gap - like, -swap)
            T = ground_state(gap + spins * v - like, spins * v - swap); T = s.N * (T - x) / spins; t = T.mean() * len(k) / s.up; s.S.append(len(k) / s.up * (1 + t) / (1 - t)); s.T.append(T)
        s.S = np.array(s.S); s.where = -np.ones((2, len(s.near), s.up), int)
        places = [{tuple(a): i for i, a in enumerate(k)} for k in s.k]
        for n, (v, i) in enumerate(zip(s.near, s.star)):
            G = s.stars[i][1]; order = np.argsort(-np.abs(v), kind='stable'); sign = np.where(v < 0, -1, 1)
            for e, z in enumerate((s.sea, -s.sea)):                       # the rotation that takes v to G, for k and for -l
                r = (z * sign)[:, order]; s.where[e, n] = [places[i].get(tuple(a), -1) for a in r]
            assert tuple((v * sign)[order]) == G

    def basis(s, i, d1, d2):
        x, y = [(s.b ** 2 * d / 2 - s.q[i] ** 2 / 2) / s.q[i] for d in (d1, d2)]; return [np.ones(np.shape(x)), x + y] + ([-(x * x + y * y), x * y] if i < s.nS else [])

    ridge = 1e-4     # small cells have too few pairs on the longest waves to fix u, y, s and t: of all solutions the one with the smallest y, s, t is taken, so that the pair function holds what it can

    def fit(s, B, W, A):
        M = np.array([b.ravel() * W for b in B]).T; size = np.array([1., s.kf, s.kf ** 2, s.kf ** 2])[:len(B)]; H = M.T @ M / size / size[:, None]; d = np.zeros(len(B)); d[1:] = s.ridge * (W ** 2).sum(); d[0] = 1e-12 * d.sum() + 1e-300
        return np.linalg.solve(H + np.diag(d), M.T @ (A * W) / size) / size

    def excess(s, i, f):
        """what the pair terms f = (u, y, s, t) of the state produce for star i beyond their first order. The state multiplies plane waves of fixed k, so an electron j that got -q from one
        partner can take +q from the next one and is back in its orbital; if k_j - q is occupied, the exchange with that orbital takes the same path. Pair function and orbital terms E do
        this any number of times, the pair motion P (linear in the state) once: E J E + E J E J E + ... + (1 + E J + ...) P (1 + J E + ...) - P"""
        q = s.q[i]; G = np.array(s.stars[i][1]); sea = s.b * (s.sea @ G) / np.sqrt(s.stars[i][0]); blocked = ((s.sea + G) ** 2).sum(1) <= s.fermi; x = (s.b ** 2 * s.d[i] / 2 - q * q / 2) / q
        E = lambda a, b: f[0] + f[1] * (a[:, None] + b[None]) - f[2] * (a[:, None] ** 2 + b[None] ** 2); P = lambda a, b: f[3] * a[:, None] * b[None]
        jump = lambda F, b: (F(-sea, b) - blocked[:, None] * F(-sea - q, b)) / s.N; left = E(x, sea) @ np.linalg.inv(np.eye(s.up) - jump(E, sea)); one = left @ jump(P, x)
        return left @ jump(E, x) + one + one.T + left @ jump(lambda a, b: jump(P, a).T, sea) @ left.T

    def pair(s, i): return s.rule[i] if s.rule else (s.T[i] * s.scale[0, i], s.T[i] * s.scale[1, i])

    def second_kicks(s, functions):
        """what pair functions w (one number per star: mean amplitude of the allowed pairs) make when they act twice on the same two electrons, for every star between all k and -l:
        1 / (2 N) sum over p of w(p) w(q - p) (1 - n(k + p) - n(K - p)) (1 - n(l - p) - n(L + p)), K = k + q, L = l - q, n: 1 inside the Fermi sea.
        The brackets hold the exchange with the other electrons: a way through an occupied orbital drops out, one through two occupied orbitals changes its sign"""
        full = lambda v: (v * v).sum(-1) <= s.fermi; half = len(s.at) // 2; out = [[] for _ in functions]
        for i, k in enumerate(s.k):
            G = np.array(s.stars[i][1]); p, rest = s.near, G - s.near; ok = np.abs(rest).max(1) < half; j = np.where(ok, s.at[tuple((rest * ok[:, None]).T)], -1); ok = j >= 0; p, rest, one, two = p[ok], rest[ok], s.star[ok], s.star[j[ok]]
            m = 1. - full(k[:, None] + p[None]) - full(k[:, None] + rest[None])                                       # for the line of l the same table with -l in the place of k
            for w, o in zip(functions, out): o.append((m * (w[one] * w[two])) @ m.T / 2 / s.N)
        return out

    def singlet(s):
        """spin rule. A singlet has F(q) - F(q') for like spins when it has F for unlike ones, F: amplitude found by projection on the Fermi sea. The unlike pair terms A = T (1 - W/V) make
        F = A + second kicks beyond 1.5 kF (measured, README), a third of A at 2.5 kF and rs 5. Like spins get the numbers that make the difference of these F, their own second kicks counted"""
        mean = np.array([t.mean() for t in s.T]); unlike, like = s.second_kicks([mean * s.scale[1], mean * s.scale[0]]); z = ramp(s.q / s.kf, *s.spin)
        new = [(t * (r * b + (1 - r) * a) + r * (d1 - d0), t * b) for t, a, b, r, d1, d0 in zip(s.T, *s.scale, z, unlike, like)]
        s.rule = [((x + u) / 2, (y + v) / 2) for (x, y), (u, v) in zip(new, s.rule or new)]

    def exponent(s, rounds=30):
        """amplitudes that the state needs for its pair terms, so that with their higher orders they give T; like and unlike spins form the sums and differences of the two kinds"""
        s.amp = []; s.amp_like = []
        for i, T in enumerate(s.T):
            f = np.zeros(4) if i >= s.nJ else s.now[0][i]; two, one = s.pair(i)
            if i >= s.nJ: s.amp.append(one); s.amp_like.append(two); continue
            if not s.down: s.amp.append(one); s.amp_like.append(two - s.excess(i, f)); continue
            X, Y = np.meshgrid(s.d[i], s.d[i], indexing='ij'); w = np.sqrt(X + Y).ravel(); B = s.basis(i, X, Y); A = s.amp_old[i]
            for _ in range(rounds):
                g = np.zeros(4); g[:len(B)] = s.fit(B, w, A.ravel()); plus, minus = s.excess(i, f + g), s.excess(i, f - g); A = .5 * A + .5 * (one - (plus - minus) / 2)
            s.amp.append(A); s.amp_like.append(two - (plus + minus) / 2)
        s.amp_old = s.amp

    def repel(s):
        """short-distance repulsion: scale[spin type, star] = 1 - W/V from the pair functions of the last round"""
        for kind in ((1, 0) if s.down else (0,)):
            u = s.unlike(1., True)[:, 0] if kind else s.like(True); n = (96, 96, 1) if s.flat else (64,) * 3; size = np.prod(n); at = tuple(s.near.T % np.array(n)[:, None]); f = np.zeros((3, *n), complex)
            if s.flat:          # waves beyond the list: the contact term. For like spins a number added to every u(q) has no effect, so that the list can join it
                if not kind: many = np.bincount(s.star)[s.nJ:]; u = u - ((u - s.ct[0])[s.nJ:] * many).sum() / many.sum()
                g = np.arange(-31, 32); X, Y = [a.ravel() for a in np.meshgrid(g, g, indexing='ij')]; m = X * X + Y * Y; far = m > s.far; X, Y, m = X[far], Y[far], m[far]
                one, back = np.unique(m, return_inverse=True); tail = (s.slopes[kind] * s.rs * contact(s.b * np.sqrt(one), s.radius, True, s.range[kind]))[back]
                for a, x in enumerate((X, Y)): f[a][X % 96, Y % 96, 0] = s.b * x * tail
            u = u * s.S
            for a in range(3): f[a][at] = s.b * s.near[:, a] * u[s.star]
            r = np.fft.ifftn(f, axes=(1, 2, 3)) * size; W = np.fft.fftn(-(r * r).sum(0)).real[at] / size / s.N ** 2
            s.scale[kind] = 1 - np.bincount(s.star, W) / np.bincount(s.star) / s.v

    def unlike(s, weak=.02, all_stars=False):
        """numbers u, y, s, t of every star; pairs that a lift covers count with the small weight weak"""
        out = np.zeros((len(s.stars) if all_stars else s.nJ, 4))
        for i in range(len(out)):
            X, Y = np.meshgrid(s.d[i], s.d[i], indexing='ij'); W = np.sqrt((X + Y) * np.where(X + Y > s.top_lift, 1., weak)).ravel(); B = s.basis(i, X, Y)
            f = s.fit(B, W, s.amp[i].ravel()); out[i, :len(f)] = f
        return out

    def lifts(s, smooth):
        """class (k^2, l^2, K^2, L^2, |K-k|^2, |L-k|^2) of the pairs with K^2 + L^2 - k^2 - l^2 <= top_lift: what the smooth part leaves of the amplitude"""
        E = s.waves[s.up:]; E = E[(E ** 2).sum(1) <= s.fermi + s.top_lift]; out = {}
        for a, k in enumerate(s.sea):
            for c, l in enumerate(s.sea):
                L = k + l - E; D = (E ** 2).sum(1) + (L ** 2).sum(1) - k @ k - l @ l; ok = (D <= s.top_lift) & ((L ** 2).sum(1) > s.fermi)
                for K, L in zip(E[ok], L[ok]):
                    p = K - k; n = s.at[tuple(p)]; i = s.star[n]; d1, d2 = 2 * k @ p + p @ p, p @ p - 2 * l @ p
                    rest = s.amp[i][s.where[0, n, a], s.where[1, n, c]] - (sum(f * b for f, b in zip(smooth[i], s.basis(i, d1, d2))) if i < s.nJ else 0.)
                    one, two = sorted([(k @ k, K @ K), (l @ l, L @ L)]); x = L - k; out.setdefault((one[0], two[0], one[1], two[1], p @ p, x @ x), []).append(rest)
        return out

    def like(s, only_u=False):
        """numbers u, y, s, t of every star for like spins; one pair k, l of every symmetry class; beyond the range of the pair function only the contact term is left"""
        turns = [(p, np.array(e)) for p in itertools.permutations(range(3)) for e in itertools.product((1, -1), repeat=3)]; pairs = {}; place = {tuple(v): i for i, v in enumerate(s.sea)}
        for a in range(s.up):
            for c in range(a):
                k, l = s.sea[a], s.sea[c]; m = max(max((tuple(k[list(p)] * e), tuple(l[list(p)] * e)), (tuple(l[list(p)] * e), tuple(k[list(p)] * e))) for p, e in turns); pairs[m] = pairs.get(m, 0) + 1
        ct = s.ct[0]; nu = len(s.stars); m = nu + s.nJ + 2 * s.nL; H = np.zeros((m, m)); B = np.zeros(m); first = (0, nu, nu + s.nJ, nu + s.nJ + s.nL); E = s.waves[s.up:]; total = 0.
        for (k, l), many in pairs.items():
            a, c = place[k], place[l]; k, l = np.array(k), np.array(l); L = k + l - E; q, p = E - k, L - k; ok = ((L ** 2).sum(1) > s.fermi) & ((q * q).sum(1) <= s.far) & ((p * p).sum(1) <= s.far); q, p = q[ok], p[ok]; n = len(q)
            if not n: continue
            D = (q * q).sum(1) + q @ (k - l); target = np.zeros(n); I, J, X = [], [], []; rows = np.arange(n)
            for v, sign in ((q, 1.), (p, -1.)):
                at = s.at[tuple(v.T)]; star = s.star[at]; d1, d2 = (v * v).sum(1) + 2 * v @ k, (v * v).sum(1) - 2 * v @ l; i1, i2 = s.where[0, at, a], s.where[1, at, c]
                for i in np.unique(star):
                    z = rows[star == i]; target[z] += sign * s.amp_like[i][i1[z], i2[z]]
                    if i >= s.nJ and not only_u: target[z] -= sign * ct[i]; continue
                    for f, b in enumerate(s.basis(i, d1[z], d2[z])[:4 if i < s.nL else 2 if i < s.nJ else 1]): I.append(z); J.append(np.full(len(z), first[f] + i)); X.append(sign * b)
            M = sp.csr_matrix((np.concatenate(X), (np.concatenate(I), np.concatenate(J))), shape=(n, m)); W = 1. * many * D; H += (M.T @ sp.diags(W) @ M).toarray(); B += M.T @ (W * target); total += (W * target ** 2).sum()
        top = np.diag(H)[:nu].copy()
        for a, k, p in ((first[1], s.nJ, 2), (first[2], s.nL, 4), (first[3], s.nL, 4)): j = np.arange(a, a + k); H[j, j] += s.ridge * s.kf ** p * top[:k]
        size = np.sqrt(np.diag(H)); size[size == 0] = 1.; f = np.linalg.solve(H / size / size[:, None] + 1e-8 * np.eye(m), B / size) / size; s.like_left = total - f @ B
        if only_u: return f[:nu]
        out = np.zeros((s.nJ, 4)); out[:, 0] = f[:s.nJ]; out[:, 1] = f[nu:nu + s.nJ]; out[:s.nL, 2] = f[first[2]:first[3]]; out[:s.nL, 3] = f[first[3]:]; return out

    def three(s, top, count=100000, strength=1.):
        """three-electron terms (three.py) for waves up to top, whose share is taken out of the pair amplitudes"""
        small = Cell(s.lattice, s.up, s.down, .01, *s.ranges, rounds=1, dynamic=s.dynamic); small.contact_far = np.array(small.ct); return three.terms(s, top, small, count, strength)

    def write(s, file, extra=None):
        two = [s.like()] + ([s.unlike()] if s.down else []); lifts = s.lifts(two[1]) if s.down and s.top_lift else {}
        with open(file, 'w') as o:
            o.write('# %s %d %d rs %g from theory, nothing trained\n' % (s.lattice, s.up, s.down, s.rs))
            if s.flat: o.write(''.join('F %d 0 %.10g\n' % (t, np.log(F / .4)) for t, F in enumerate(s.range)))
            for i in range(s.nJ):
                for kind, f in enumerate(two):
                    for name, x in zip('UYST'[:4 if i < (s.nS if kind else s.nL) else 2], f[i] - np.array([s.ct[kind][i], 0, 0, 0])): o.write('%s %d %d %.10g\n' % (name, kind, i, x))
            for c, v in sorted(lifts.items(), key=lambda a: (a[0][2] + a[0][3] - a[0][0] - a[0][1], a[0])): o.write('L %d %d %d %d %d %d %.8g\n' % (*c, np.mean(v)))
            if extra:
                legs, x, _ = extra; name = [a // legs.n * 100 + a % legs.n for a in range(len(legs.table))]
                for k, (a, b) in enumerate(legs.names): o.write('3v %d %d %.8g\n3a %d %d %.8g\n' % (name[a], name[b], x[k], name[a], name[b], x[legs.m + k]))
        return two, lifts


if __name__ == '__main__':
    lattice, up, down, rs, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), sys.argv[5]; word = dict(a.split('=') for a in sys.argv[6:] if '=' in a); o = [float(a) for a in sys.argv[6:] if '=' not in a]; f = up / 9 * 2.035 if lattice == 'sq' else (up / 7) ** (2 / 3)          # ranges in proportion to kF^2
    c = Cell(lattice, up, down, rs, o[0] if o else round(24 * f), o[1] if len(o) > 1 else round(5 * f), (o[2] if len(o) > 2 else 4) if down else 0, float(word.get('like', 0)), ranges=[float(a) for a in word['F'].split(',')] if 'F' in word else None, dynamic=float(word.get('dynamic', 0)), spin=tuple(map(float, word['spin'].split(','))) if 'spin' in word else None)
    if 'ratio' in word: import carry; carry.apply(c, np.loadtxt(word['ratio']))                                                             # trained / theory of a small cell, see carry.py
    top = o[3] if len(o) > 3 else round(3 * f); extra = c.three(top, strength=float(word.get('three', 1))) if top else None; _, lifts = c.write(out, extra)
    print('stars', c.nJ, c.nS, '| W/T', np.round([a.mean() / b.mean() for a, b in zip(c.amp[:4], c.T)], 3), '| repulsion', np.round(c.scale[:, :6], 3).tolist(), '| lift classes', len(lifts), 'spread %.1e' % max([np.std(v) for v in lifts.values()] or [0]), '| three-electron terms hold %.2f of what is missing' % extra[2] if extra else '')
