"""Moment relaxation of the Bose-Hubbard model at one boson per site on the square lattice.

On each site we use the matrix units E_ab = |a><b| for occupations a, b <= M and, for everything above,
Q = 1(n > M), R = n Q and B = b Q (b the annihilation operator). Then b = sum_m sqrt(m) E_(m-1,m) + B exactly.
The means are those of the ground state of one L x L cell, which has all lattice symmetries and positive amplitudes.
"""
import itertools
import os
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[_name] = "1"
import numpy as np
import scipy.sparse as sp

SLOTS = 8                       # largest number of sites in a product
POINT = [np.array(m) @ np.diag(s) for m in ([[1, 0], [0, 1]], [[0, 1], [1, 0]]) for s in itertools.product((1, -1), repeat=2)]
INVERSION = next(i for i, g in enumerate(POINT) if (g == -np.eye(2)).all())
STEPS = [(1, 0), (0, 1), (-1, 0), (0, -1)]


class Letters:
    """Operators on one site. 0 is the identity; the product of two letters is a letter, ZERO, or FREE (not tracked)."""

    def __init__(self, M, cell=None):
        """cell: identify sites and moments on the torus of this size; without it only infinite-lattice identities are used."""
        assert 2 <= M <= 5
        self.cell = cell
        d = self.d = M + 1
        self.M = M
        unit = 1 + d * d
        self.Q, self.R, self.B, self.Bd, self.S, self.FREE, self.ZERO = range(unit, unit + 7)
        Q, R, B, Bd, FREE, ZERO = self.Q, self.R, self.B, self.Bd, self.FREE, self.ZERO
        T = np.full((unit + 7, unit + 7), FREE)
        T[0, :] = T[:, 0] = np.arange(unit + 7)
        for a, b, c, e in itertools.product(range(d), repeat=4):
            T[self.E(a, b), self.E(c, e)] = self.E(a, e) if b == c else ZERO
        for a, b in itertools.product(range(d), repeat=2):
            x = self.E(a, b)
            for y in (Q, R):                      # different occupations
                T[x, y] = T[y, x] = ZERO
            T[B, x] = T[x, Bd] = ZERO             # B = b Q and Q E_ab = 0
            T[x, B] = FREE if b == M else ZERO    # b Q ends in n >= M
            T[Bd, x] = FREE if a == M else ZERO
        T[Q, Q], T[Q, R], T[R, Q] = Q, R, R
        T[Bd, B], T[B, Q], T[Q, Bd] = R, B, Bd    # B' B = n Q
        T[B, Bd] = self.S                         # B B' = (n+1) 1(n >= M) = (M+1) P_M + R + Q
        T[:, ZERO] = T[ZERO, :] = ZERO
        self.table = T
        self.adjoint = np.arange(unit + 7)
        for a, b in itertools.product(range(d), repeat=2):
            self.adjoint[self.E(a, b)] = self.E(b, a)
        self.adjoint[[B, Bd]] = Bd, B
        # The identity replaces P_1, so that all moments are independent.
        self.expand = {self.E(1, 1): [(0, 1)] + [(self.E(m, m), -1) for m in range(d) if m != 1] + [(Q, -1)],
                       self.S: [(self.E(M, M), M + 1), (R, 1), (Q, 1)]}
        self.lower = [(self.E(m - 1, m), m**.5) for m in range(1, d)] + [(B, 1.0)]
        self.upper = [(self.adjoint[x], c) for x, c in self.lower]

    def E(self, a, b):
        return 1 + a * self.d + b

    def product(self, pa, la, pb, lb):
        """Site by site product of two lists of monomials (positions, letters); returns also which vanish or are free."""
        if self.cell:
            pa, pb = pa % self.cell, pb % self.cell
        K, sa, sb = len(la), la.shape[1], lb.shape[1]
        pos, let = np.concatenate([pa, pb], axis=1), np.concatenate([la, np.zeros_like(lb)], axis=1)
        for t in range(sb):
            hit = (pa == pb[:, t:t + 1]).all(2) & (la > 0) & (lb[:, t:t + 1] > 0)
            row, slot = np.nonzero(hit)
            new = lb[:, t].copy()
            new[row] = 0
            let[:, sa + t] = new
            let[row, slot] = self.table[let[row, slot], lb[row, t]]
        zero = (let == self.ZERO).any(1)
        return pos, let, zero, (let == self.FREE).any(1) & ~zero

    def moments(self, pos, let, row, val):
        """Independent moments: (row, key, coefficient) with keys equal for monomials equal up to symmetry."""
        for x, terms in self.expand.items():
            for s in range(let.shape[1]):
                at = let[:, s] == x
                if at.any():
                    parts = [(pos[~at], let[~at], row[~at], val[~at])]
                    for y, c in terms:
                        l = let[at].copy()
                        l[:, s] = y
                        parts.append((pos[at], l, row[at], val[at] * c))
                    pos, let, row, val = (np.concatenate(z) for z in zip(*parts))
        assert not np.isin(let, (self.S, self.ZERO, self.FREE)).any()
        key = np.concatenate([self.canonical(pos[i:i + 200000], let[i:i + 200000]) for i in range(0, max(len(let), 1), 200000)])
        return row, key, val

    def canonical(self, pos, let):
        """Smallest code over the point group and the adjoint; translations bring the corner to the origin."""
        if let.shape[1] < SLOTS:
            pad = SLOTS - let.shape[1]
            pos, let = np.pad(pos, ((0, 0), (0, pad), (0, 0))), np.pad(let, ((0, 0), (0, pad)))
        elif let.shape[1] > SLOTS:
            order = np.argsort(let == 0, axis=1, kind="stable")
            assert not np.take_along_axis(let, order, 1)[:, SLOTS:].any()
            order = order[:, :SLOTS]
            pos, let = np.take_along_axis(pos, order[..., None], 1), np.take_along_axis(let, order, 1)
        full = let > 0
        best = None
        for g in POINT:
            p = pos @ g.T
            if self.cell:           # each site in turn goes to the origin of the torus
                some = p[np.arange(len(p)), full.argmax(1)]
                images = [(p - np.where(full[:, s, None], p[:, s], some)[:, None]) % self.cell for s in np.nonzero(full.any(0))[0]]
            else:
                images = [p - np.where(full[..., None], p, 99).min(1)[:, None]]
                assert (images[0][full] < 32).all()
            for p in images or [p]:
                base = (p[..., 0] * 32 + p[..., 1]) * 64
                for l in (let, self.adjoint[let]):
                    code = np.where(full, base + l, 0).astype(np.uint16)
                    code.sort(axis=1)
                    code = code.view("S16").ravel()
                    best = code if best is None else np.where(code < best, code, best)
        return best


def normal(op):
    """An operator is a tuple of ((x, y), letter). Its first site goes to the origin; returns also the shift."""
    if not op:
        return (), (0, 0)
    op = sorted(op)
    s = op[0][0]
    return tuple(((x - s[0], y - s[1]), int(l)) for (x, y), l in op), s


def move(g, op):
    return [(tuple(int(z) for z in g @ np.array(p)), l) for p, l in op]


def arrays(ops, slots):
    pos, let = np.zeros((len(ops), slots, 2), dtype=np.int64), np.zeros((len(ops), slots), dtype=np.int64)
    for i, op in enumerate(ops):
        for s, (p, l) in enumerate(op):
            pos[i, s], let[i, s] = p, l
    return pos, let


def commutator(A, op):
    """[H, op] as (monomials, hopping coefficients) and the part proportional to U: a multiple of op."""
    terms = {}
    sites = dict(op)

    def add(site_letters, c):
        key = tuple(sorted((p, l) for p, l in site_letters.items() if l))
        terms[key] = terms.get(key, 0) + c
    bonds = {tuple(sorted((p, (p[0] + d[0], p[1] + d[1])))) for p in sites for d in STEPS}
    for x, y in bonds:
        for x, y in ((x, y), (y, x)):                    # - b_x' b_y
            for (p, cp), (q, cq) in itertools.product(A.upper, A.lower):
                for side, c in ((0, -cp * cq), (1, cp * cq)):
                    new = dict(sites)
                    for s, l in ((x, p), (y, q)):
                        o = sites.get(s, 0)
                        new[s] = A.table[l, o] if side == 0 else A.table[o, l]
                    if A.ZERO in new.values():
                        continue
                    assert A.FREE not in new.values(), "occupations too high for a commutator"
                    add(new, c)
    square = 0                                            # n(n-1)/2 differences
    for _, l in op:
        if 1 <= l <= A.d**2:
            a, b = divmod(l - 1, A.d)
            square += (a * (a - 1) - b * (b - 1)) // 2
    return [(k, c) for k, c in terms.items() if abs(c) > 1e-14], square


class Block:
    """Operators up to translations of the L x L cell, and the orbits of their Gram entries under the lattice symmetries.

    Entries between operators whose centres are further apart than `reach` are left free: the certificate is zero there."""

    def __init__(self, A, ops, L, reach=None, kind=0, one=False):
        self.A, self.kind, self.one, self.L = A, kind, one, L
        self.ops = list(dict.fromkeys(normal(o)[0] for o in ops))
        self.n = n = len(self.ops)
        find = {o: i for i, o in enumerate(self.ops)}
        self.perm, self.shift = np.zeros((8, n), dtype=np.int64), np.zeros((8, n, 2), dtype=np.int64)
        for g, m in enumerate(POINT):
            for i, o in enumerate(self.ops):
                q, s = normal(move(m, o))
                self.perm[g, i], self.shift[g, i] = find[q], s
        self.pos, self.let = arrays(self.ops, max(map(len, self.ops)))
        low = np.array([np.min([p for p, _ in o], axis=0) for o in self.ops])
        high = np.array([np.max([p for p, _ in o], axis=0) for o in self.ops])
        r = np.array(list(itertools.product(range(L), repeat=2)))
        centre = (low + high)[None, :, None] - (low + high)[:, None, None]                 # twice the difference
        r = r[None, None] - L * np.rint((2 * r[None, None] + centre) / (2 * L)).astype(int)   # nearest image
        far = abs(2 * r + centre).max(-1) / 2
        i, j, k = np.nonzero(far <= (L if reach is None else reach))
        self.i, self.j, self.r = i, j, r[i, j, k]
        self.extent = 0                                                                     # largest box of all sites involved
        for a, b in ((0, 1), (1, 0)) if kind else ((0, 0),):
            top = np.maximum(high[i] + a, high[j] + b + self.r)
            self.extent = max(self.extent, int((top - np.minimum(low[i] - a, low[j] - b + self.r)).max()))
        assert A.cell == L or self.extent < L, "operators too large for this cell"
        code = lambda a, b, s: ((a * n + b) * L + s[:, 0] % L) * L + s[:, 1] % L
        best = np.full(len(i), np.iinfo(np.int64).max)
        for g, m in enumerate(POINT):
            a, b = self.perm[g, i], self.perm[g, j]
            s = self.r @ m.T + self.shift[g, j] - self.shift[g, i]
            best = np.minimum(best, np.minimum(code(a, b, s), code(b, a, -s)))
        _, self.first, self.orbit, self.count = np.unique(best, return_index=True, return_inverse=True, return_counts=True)
        self.classes = np.unique(self.perm.min(axis=0), return_inverse=True)[1]     # operators up to the point group
        self.rows = len(self.count) + (1 + self.classes.max() + 1 if one else 0)

    def table(self):
        """Moments of every entry orbit: list of (row, key, value, power of U). Orbits with untracked products are dropped."""
        A, out = self.A, []
        i, j, r = self.i[self.first], self.j[self.first], self.r[self.first]
        free = np.zeros(self.rows, dtype=bool)
        if self.kind == 0:
            pos, let, zero, unknown = A.product(self.pos[i], A.adjoint[self.let[i]], self.pos[j] + r[:, None] * (self.let[j] > 0)[..., None], self.let[j])
            free[:len(i)] = unknown
            keep = np.nonzero(~zero & ~unknown)[0]
            out.append((*A.moments(pos[keep], let[keep], keep, np.ones(len(keep))), 0))
        else:
            com = [commutator(A, o) for o in self.ops]
            start = np.concatenate([[0], np.cumsum([len(c[0]) for c in com])])
            mono = [t for c, _ in com for t, _ in c]
            coef = np.array([v for c, _ in com for _, v in c])
            mpos, mlet = arrays(mono, max(map(len, mono)))
            square = np.array([c[1] for c in com])
            for a, b, s in ((i, j, r), (j, i, -r)):               # <O_a' T_s [H, O_b]> and its transpose
                size = start[b + 1] - start[b]
                row = np.repeat(np.arange(len(a)), size)
                t = np.arange(size.sum()) - np.repeat(np.cumsum(size) - size, size) + np.repeat(start[b], size)
                for lo in range(0, len(row), 500000):
                    R, t1 = row[lo:lo + 500000], t[lo:lo + 500000]
                    pos, let, zero, unknown = A.product(self.pos[a[R]], A.adjoint[self.let[a[R]]], mpos[t1] + s[R][:, None] * (mlet[t1] > 0)[..., None], mlet[t1])
                    free[R[unknown]] = True
                    keep = ~zero & ~unknown
                    out.append((*A.moments(pos[keep], let[keep], R[keep], coef[t1][keep]), 0))
                pos, let, zero, unknown = A.product(self.pos[a], A.adjoint[self.let[a]], self.pos[b] + s[:, None] * (self.let[b] > 0)[..., None], self.let[b])
                free[:len(a)] |= unknown & (square[b] != 0)
                keep = np.nonzero(~zero & ~unknown & (square[b] != 0))[0]
                out.append((*A.moments(pos[keep], let[keep], keep, square[b][keep].astype(float)), 1))
        if self.one:                                              # <1> and <O_j>
            _, rep = np.unique(self.classes, return_index=True)
            row = len(self.count) + 1 + np.arange(len(rep))
            out.append((*A.moments(self.pos[rep], self.let[rep], row, np.ones(len(rep))), 0))
            out.append((*A.moments(self.pos[:1], 0 * self.let[:1], np.array([len(self.count)]), np.ones(1)), 0))
        self.drop(free[:len(i)])
        renumber = np.cumsum(~free) - 1
        return [(renumber[row[~free[row]]], key[~free[row]], val[~free[row]], p) for row, key, val, p in out]

    def drop(self, free):
        """Entries with untracked products are left free like the far ones."""
        keep = ~free[self.orbit]
        self.i, self.j, self.r, self.orbit = self.i[keep], self.j[keep], self.r[keep], self.orbit[keep]
        _, self.first, self.orbit, self.count = np.unique(self.orbit, return_index=True, return_inverse=True, return_counts=True)
        self.rows -= free.sum()
        self.dropped = int(free.sum())

    def momenta(self):
        """One momentum of each star: the momenta, their multiplicity and the real basis."""
        L = self.L
        ks = [(a, b) for a in range(L // 2 + 1) for b in range(a + 1)]
        star = np.array([len({tuple((m @ np.array(k)) % L) for m in POINT}) for k in ks], dtype=float)
        assert star.sum() == L * L
        ks = 2 * np.pi * np.array(ks) / L
        real = []
        for k in ks:
            W, c = np.zeros((self.n, self.n), dtype=complex), 0
            for i, j in enumerate(self.perm[INVERSION]):
                f = np.exp(-1j * (self.shift[INVERSION, i] @ k))
                if j == i:
                    W[i, c] = np.sqrt(f + 0j)
                    c += 1
                elif j > i:
                    W[i, c], W[j, c] = 2**-.5, f * 2**-.5
                    W[i, c + 1], W[j, c + 1] = 1j * 2**-.5, -1j * f * 2**-.5
                    c += 2
            assert c == self.n
            real.append(W)
        return ks, star, real


class Grid:
    """Maps between coefficients per entry orbit and momentum blocks, adjoint to each other for the
    inner product sum_k star_k / N tr(X_k Y_k)."""

    def __init__(self, block):
        b = self.b = block
        self.N = b.L**2
        self.ks, self.star, self.real = b.momenta()
        # Blocks are Hermitian: only entries with i <= j are transformed, in real arithmetic.
        rs, which = np.unique(b.r, axis=0, return_inverse=True)
        self.cos, self.sin = np.cos(rs @ self.ks.T), np.sin(rs @ self.ks.T)
        self.nr = len(rs)
        self.pair = np.triu_indices(b.n)
        number = np.zeros((b.n, b.n), dtype=np.int64)
        number[self.pair] = np.arange(len(self.pair[0]))
        self.half = np.nonzero(b.i <= b.j)[0]
        i, j = b.i[self.half], b.j[self.half]
        self.at = number[i, j] * self.nr + which.ravel()[self.half]
        self.orbit, self.twice = b.orbit[self.half], np.where(i < j, 2.0, 1.0)
        self.mult = b.count.astype(float)
        self.weight = self.star / self.N
        if b.one:
            self.mult = np.concatenate([self.mult, [1 / self.N], 2.0 * np.bincount(b.classes)])

    def blocks(self, v):
        b, n = self.b, self.b.n
        full = np.zeros(len(self.pair[0]) * self.nr)
        full[self.at] = v[self.orbit]
        full = full.reshape(-1, self.nr)
        half = (full @ self.cos + 1j * (full @ self.sin)).T
        out, (i, j) = [], self.pair
        for W, h in zip(self.real, half):
            g = np.empty((n, n), dtype=complex)
            g[j, i] = h.conj()
            g[i, j] = h
            out.append((W.conj().T @ g @ W).real)
        if b.one:
            tail = v[len(b.count):]
            side = (self.real[0].conj().T @ tail[1:][b.classes]).real * self.N**.5
            out[0] = np.block([[tail[:1, None], side[None]], [side[:, None], out[0]]])
        return out

    def rows(self, X):
        b, n = self.b, self.b.n
        half, extra = np.empty((len(X), len(self.pair[0])), dtype=complex), []
        for k, W in enumerate(self.real):
            x = X[k]
            if b.one and k == 0:
                side = (self.real[0] @ (x[0, 1:] + x[1:, 0])).real / self.N**.5
                extra = np.concatenate([[x[0, 0] / self.N], np.bincount(b.classes, side)])
                x = x[1:, 1:]
            half[k] = (W @ x @ W.conj().T)[self.pair] * self.weight[k]
        r = half.real.T @ self.cos.T + half.imag.T @ self.sin.T
        return np.concatenate([np.bincount(self.orbit, r.ravel()[self.at] * self.twice, minlength=len(b.count)), extra])


def identity(b):
    """Orbit coefficients of the unit matrix."""
    one = ((b.i[b.first] == b.j[b.first]) & (b.r[b.first] == 0).all(1)).astype(float)
    if b.one:
        one = np.concatenate([one, [1.0], np.zeros(b.classes.max() + 1)])
    return one


class Tables:
    """Everything that does not depend on U: entries, equalities and energy in moments."""

    def __init__(self, A, blocks, equalities=(), log=print):
        self.A, self.blocks, self.L = A, blocks, blocks[0].L
        parts = []
        for b in blocks:
            parts.append(b.table())
            log(f"block kind {b.kind}: {b.n} operators, {b.rows} entry orbits, {b.dropped} untracked, extent {b.extent}", flush=True)
        # <n> = 1, and <[H, X]> = 0
        num = [(m, A.E(m, m), m - 1) for m in range(A.d) if m != 1]
        letters = [l for _, l, _ in num] + [A.R, A.Q]
        self.eq = [(*A.moments(*arrays([(((0, 0), l),) for l in letters], 1), np.zeros(len(letters), int), np.array([c for *_, c in num] + [1, -1.0])), 0)]
        at = 1
        for x in equalities:
            com, square = commutator(A, x)
            self.eq.append((*A.moments(*arrays([t for t, _ in com], SLOTS), np.full(len(com), at), np.array([c for _, c in com])), 0))
            self.eq.append((*A.moments(*arrays([x], SLOTS), np.array([at]), np.array([float(square)])), 1))
            at += 1
        # Energy per site, with n(n-1) Q >= M n Q for the tail.
        hop = [(((0, 0), p), ((1, 0), q)) for (p, _), (q, _) in itertools.product(A.upper, A.lower)]
        self.energy = [(*A.moments(*arrays(hop, 2), np.zeros(len(hop), int), np.array([-4 * c * d for (_, c), (_, d) in itertools.product(A.upper, A.lower)])), 0)]
        site = [(A.E(m, m), m * (m - 1) / 2) for m in range(2, A.d)] + [(A.R, A.M / 2)]
        self.energy.append((*A.moments(*arrays([(((0, 0), l),) for l, _ in site], 1), np.zeros(len(site), int), np.array([c for _, c in site])), 1))
        self.keys = np.unique(np.concatenate([p[1] for t in parts + [self.eq, self.energy] for p in t]))
        size = len(self.keys)
        make = lambda t, rows: [sum((sp.csr_matrix((v, (r, np.searchsorted(self.keys, k))), shape=(rows, size)) for r, k, v, q in t if q == p),
                                    sp.csr_matrix((rows, size))) for p in (0, 1)]
        size_of = lambda t: [(r, k, abs(v), p) for r, k, v, p in t]
        self.terms = sum(np.bincount(np.searchsorted(self.keys, p[1]), minlength=size) for t in parts + [self.eq, self.energy] for p in t)
        self.tab_size = [make(size_of(t), b.rows) for t, b in zip(parts, blocks)]        # sums of absolute values
        self.tab = [make(t, b.rows) for t, b in zip(parts, blocks)]
        self.eq_size, self.energy_size = make(size_of(self.eq), at), make(size_of(self.energy), 1)
        self.eq, self.energy = make(self.eq, at), make(self.energy, 1)
        assert all(abs(p[c] - q[c]) + 2 < max(self.L, 4) for x in equalities for p, _ in x for q, _ in x for c in (0, 1))
        log(f"{size} moments, {at} equalities", flush=True)


class Problem:
    """Minimise c . y over moments y (y_0 = 1) with B y = 0 and all blocks positive, for one U."""

    def __init__(self, tables, U, guess=None):
        T = self.T = tables
        self.U, self.L = float(U), T.L
        self.blocks, self.keys = T.blocks, T.keys
        self.grids = [Grid(b) for b in T.blocks]
        self.weights = [g.weight for g in self.grids]
        self.c = np.asarray((T.energy[0] + self.U * T.energy[1]).todense()).ravel()
        self.c_size = np.asarray((T.energy_size[0] + abs(self.U) * T.energy_size[1]).todense()).ravel()
        B = (T.eq[0] + self.U * T.eq[1]).tocsr()
        probe = np.round(B @ np.random.default_rng(0).normal(size=B.shape[1]), 9)          # drop repeated equalities
        keep = np.unique(abs(probe), return_index=True)[1]
        keep = np.sort(keep[abs(probe[keep]) > 0])
        self.B, self.B_size = B[keep], (T.eq_size[0] + abs(self.U) * T.eq_size[1]).tocsr()[keep]
        self.A, self.size, self.factor = [], [], []
        for b, t, z in zip(T.blocks, T.tab, T.tab_size):
            s = np.ones(b.n) if guess is None else np.array([guess(b.kind, o) for o in b.ops])
            i, j = b.i[b.first], b.j[b.first]
            row = s[i] * s[j]
            if b.one:
                _, rep = np.unique(b.classes, return_index=True)
                row = np.concatenate([row, [1.0], s[rep]])
            self.factor.append(row)
            self.A.append((sp.diags(row) @ (t[0] + self.U * t[1])).tocsr())
            self.size.append((sp.diags(row) @ (z[0] + abs(self.U) * z[1])).tocsr())
        # The ground state has positive amplitudes, so every product of site operators has a mean >= 0:
        # all moments, and the Gram entries that contain E_11 and are therefore sums of moments.
        rows, sizes, factors, seen = [], [], [], set()
        for b, g, M, Z, t, f in zip(self.blocks, self.grids, self.A, self.size, T.tab, self.factor):
            if b.kind == 0:
                t = t[0].copy()                     # integers, so equal rows are found exactly
                t.sum_duplicates()
                t.eliminate_zeros()
                new = []
                for r in np.nonzero(np.diff(t.indptr) > 1)[0]:
                    part = slice(t.indptr[r], t.indptr[r + 1])
                    key = t.indices[part].tobytes(), t.data[part].tobytes()
                    if key not in seen:
                        seen.add(key)
                        new.append(r)
                scale = sp.diags(0.3 * g.mult[new]**.5)
                rows.append(scale @ M[new])
                sizes.append(scale @ Z[new])
                factors.append(f[new])
        self.sums, self.sums_size, self.sums_factor = sp.vstack(rows).tocsr(), sp.vstack(sizes).tocsr(), np.concatenate(factors)
        weight = 0.3 * np.sqrt(self.normal().diagonal())
        weight[0] = 0
        self.D = sp.vstack([self.sums, sp.diags(weight).tocsr()[1:]]).tocsr()

    def values(self, y):
        return [A @ y for A in self.A]

    def blocks_of(self, y):
        return [g.blocks(v) for g, v in zip(self.grids, self.values(y))]

    def rows_of(self, X):
        return [g.rows(x) for g, x in zip(self.grids, X)]

    def from_rows(self, t):
        return sum(A.T @ v for A, v in zip(self.A, t))

    def moments_of(self, X):
        return self.from_rows(self.rows_of(X))

    def normal(self):
        return sum(A.T @ sp.diags(g.mult) @ A for A, g in zip(self.A, self.grids)).tocsc()
