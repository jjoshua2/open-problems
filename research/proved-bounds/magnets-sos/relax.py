"""Moment relaxation of a periodic spin-1/2 magnet: operators, moments and momentum blocks.

The state is averaged over the lattice symmetries, spin rotations and time reversal, so its moments
are those of matchings (see words.cpp). The Gram matrix of a set of translated operators is block
diagonal in momentum and, with an inversion centre, real in a suitable basis.
"""
import ctypes
import os
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):   # one core per run is fastest; run several at once
    os.environ[_name] = "1"
import itertools
import subprocess
from fractions import Fraction
import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
# Square root of the norm of one operator in the fully mixed state, to give the blocks a common scale.
NORM = {0: 1.0, 1: 2**.5, 2: 3**.5, 3: 1.0, 4: 3**.5, 5: 6**.5, 6: 2**.5, 7: 2.0, 9: 3.0, 10: 6**.5, 11: 6**.5}


def library(name):
    src, out = os.path.join(HERE, name + ".cpp"), os.path.join(HERE, "build", name + ".so")
    if not os.path.exists(out) or os.path.getmtime(out) < os.path.getmtime(src):
        os.makedirs(os.path.dirname(out), exist_ok=True)
        part = f"{out}.{os.getpid()}"
        subprocess.run(["g++", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", "-o", part, src], check=True)
        os.replace(part, out)
    return ctypes.CDLL(out)


class Lattice:
    """shape: cells per direction; basis: positions; bonds: (site, site, coupling index)."""

    def __init__(self, shape, nbasis, position, metric, bonds, symmetries):
        self.shape, self.nb = shape, nbasis
        self.cells = list(itertools.product(*map(range, shape)))
        self.nc = len(self.cells)
        self.n = self.nc * nbasis
        self.cell_index = {c: i for i, c in enumerate(self.cells)}
        self.position, self.metric = position, metric
        # translations[r][s]
        self.trans = np.array([[self.site(tuple(np.add(c, d)), b) for d in self.cells for b in range(nbasis)]
                               for c in self.cells], dtype=np.int32)
        self.bonds = sorted(set((min(a, b), max(a, b), j) for a, b, j in bonds))
        assert len(set(b[:2] for b in self.bonds)) == len(self.bonds)
        table = {b[:2]: b[2] for b in self.bonds}
        self.point = [np.array(p, dtype=np.int32) for p in symmetries]
        for p in list(self.trans) + self.point:
            assert sorted(p) == list(range(self.n))
            assert all(table[tuple(sorted((int(p[a]), int(p[b]))))] == j for a, b, j in self.bonds)
        self.group = np.array(sorted({tuple(t[p]) for t in self.trans for p in self.point}), dtype=np.int16)
        assert len(self.group) == self.nc * len(self.point)
        # symmetries that carry each site to the first site of its orbit
        first = self.group.min(axis=0)
        rows = [self.group[self.group[:, s] == first[s]] for s in range(self.n)]
        self.stab = max(map(len, rows))
        self.origin = np.array([np.concatenate([r] * self.stab)[:self.stab] for r in rows], dtype=np.int16)

    def site(self, cell, b):
        return self.cell_index[tuple(int(x) % l for x, l in zip(cell, self.shape))] * self.nb + b

    def distances(self):
        """Squared distance on the torus, from the given metric on (cell, basis) coordinates."""
        pos = np.array([np.add(c, self.position[b]) for c in self.cells for b in range(self.nb)], dtype=float)
        best = np.full((self.n, self.n), np.inf)
        for shift in itertools.product(*[range(-3 * l, 3 * l + 1, l) for l in self.shape]):
            d = pos[None] - pos[:, None] + np.array(shift)
            best = np.minimum(best, np.einsum("abi,ij,abj->ab", d, self.metric, d))
        return np.round(best, 9)


def torus(basis, vectors, shape, bond, form=None):
    """A periodic cell from integer coordinates.

    basis: sites of the unit cell; vectors: rows are lattice translations; bond(p, q): index of the
    coupling between two points of the infinite lattice, or None; form: scalar product of the
    coordinates, if they are not Cartesian. The point group is made of all rotations and reflections,
    combined with a shift where needed, that keep every bond of this cell."""
    basis, vectors = np.array(basis), np.array(vectors)
    dim = len(shape)
    form = np.eye(dim, dtype=int) if form is None else np.array(form)
    cells = list(itertools.product(*map(range, shape)))
    invert = np.linalg.inv(vectors)
    base = {tuple(np.round((q @ invert) % 1, 6) % 1): b for b, q in enumerate(basis)}

    def index(p):
        f = np.asarray(p) @ invert
        b = base.get(tuple(np.round(f % 1, 6) % 1))
        if b is None:
            return None
        c = np.rint(f - basis[b] @ invert).astype(int) % shape
        return int(np.ravel_multi_index(c, shape)) * len(basis) + b

    points = [np.array(c) @ vectors + q for c in cells for q in basis]
    near = [np.array(c) @ vectors + q for c in itertools.product(range(-3, 4), repeat=dim) for q in basis]
    bonds = set()
    for b, p in enumerate(basis):
        for q in near:
            j = bond(tuple(p), tuple(q)) if (p != q).any() else None
            if j is not None:
                bonds |= {(index(p + np.array(c) @ vectors), index(q + np.array(c) @ vectors), j) for c in cells}
    table = {tuple(sorted(x[:2])): x[2] for x in bonds}
    ops = {}
    period = np.array(shape)[:, None] * vectors
    for m in rotations(form):
        turned = period @ m.T @ np.linalg.inv(period)
        if abs(turned - np.rint(turned)).max() > 1e-9:         # the rotation has to map the cell to itself
            continue
        for target in basis:
            shift = target - m @ basis[0]
            image = [index(m @ p + shift) for p in points]
            if None in image or len(set(image)) < len(image):
                continue
            if all(table.get(tuple(sorted((image[a], image[b])))) == j for (a, b), j in table.items()):
                ops[tuple(image)] = m, shift       # site 0 stays in cell 0: one element per class of translations
    lat = Lattice(tuple(shape), len(basis), [q @ invert for q in basis], vectors @ form @ vectors.T, bonds, list(ops))
    lat.vectors, lat.form, lat.pos, lat.moves = vectors, form, np.array(points), list(ops.values())
    return lat


def rotations(form):
    """Integer matrices that keep the scalar product."""
    dim = len(form)
    vectors = [np.array(v) for v in itertools.product((-1, 0, 1), repeat=dim)]
    columns = [[v for v in vectors if v @ form @ v == form[i][i]] for i in range(dim)]
    for c in itertools.product(*columns):
        m = np.array(c).T
        if np.array_equal(m.T @ form @ m, form):
            yield m


def canonical(t, s):
    """Standard site order of an operator and the sign it costs."""
    s = tuple(int(x) for x in s)
    if t in (1, 4, 6):
        return (s, 1) if s[0] < s[1] else (s[::-1], -1 if t == 1 else 1)
    if t == 2:
        return (s if s[1] < s[2] else (s[0], s[2], s[1])), 1
    if t == 7:
        return (s, 1) if s[0] < s[1] else ((s[1], s[0], s[2]), -1)
    if t in (9, 10, 11):
        a, b = s[:2], tuple(sorted(s[2:]))
        sign = -1 if t == 10 and a[0] > a[1] else 1
        a = tuple(sorted(a))
        return (min(a, b) + max(a, b) if t == 9 else a + b), sign
    if t in (5, 8):
        a = s[:3]
        sign = (1 if a[0] < a[1] else -1) * (1 if a[1] < a[2] else -1) * (1 if a[0] < a[2] else -1)
        return tuple(sorted(a)) + tuple(sorted(s[3:])), sign
    return s, 1


class Real:
    """A unitary matrix W with at most two entries per column (w1 at row r1, w2 at row r2) and per row."""

    def __init__(self, r1, r2, w1, w2):
        n = len(r1)
        W = np.zeros((n, n), dtype=complex)
        W[r1, range(n)] = w1
        W[r2, range(n)] += w2
        self.r1, self.r2, self.w1, self.w2 = r1, r2, w1 + 0j, w2 + 0j
        self.c1 = np.argmax(W != 0, axis=1)                          # the same by rows
        self.c2 = n - 1 - np.argmax((W != 0)[:, ::-1], axis=1)
        self.v1, self.v2 = W[range(n), self.c1], np.where(self.c1 == self.c2, 0, W[range(n), self.c2])

    def inward(self, G):
        """Real part of W' G W."""
        H = G[:, self.r1] * self.w1 + G[:, self.r2] * self.w2
        return (H[self.r1] * self.w1.conj()[:, None] + H[self.r2] * self.w2.conj()[:, None]).real

    def outward(self, X):
        """W X W'."""
        Y = X[self.c1] * self.v1[:, None] + X[self.c2] * self.v2[:, None]
        return Y[:, self.c1] * self.v1.conj() + Y[:, self.c2] * self.v2.conj()


def shortest(lat):
    """Shortest vector from site x to any copy of site y, in the integer coordinates."""
    copies = [np.array(c) * lat.shape @ lat.vectors for c in itertools.product(range(-3, 4), repeat=len(lat.shape))]
    d = lat.pos[None] - lat.pos[:, None]
    best, size = d.copy(), np.einsum("abi,ij,abj->ab", d, lat.form, d)
    for c in copies:
        new = np.einsum("abi,ij,abj->ab", d + c, lat.form, d + c)
        less = new < size
        best[less], size[less] = (d + c)[less], new[less]
    return best


class Block:
    """Translation classes of operators with their images under the lattice symmetries."""

    def __init__(self, lat, ops, kind=0):
        self.lat, self.kind = lat, kind
        self.ops, self.find = [], {}
        for t, s in ops:
            if s:                                    # the copy whose first site is in cell 0
                s = min(q for q in (canonical(t, tr[list(s)])[0] for tr in lat.trans) if q[0] < lat.nb)
            if (t, s) in self.find:
                continue
            i = len(self.ops)
            self.ops.append((t, s))
            for r, tr in enumerate(lat.trans):
                q, sign = canonical(t, tr[list(s)] if s else ())
                self.find.setdefault((t, q), (i, r, sign))
        self.n = len(self.ops)
        self.plain = np.array([(1 / NORM[t]) * (lat.nc**-.5 if t == 3 else 1) * (0.7 if kind else 1) for t, _ in self.ops])

    def image(self, p, t, s):
        q, sign = canonical(t, p[list(s)] if s else ())
        i, r, z = self.find[t, q]
        return i, r, sign * z

    def close(self, far=None):
        """Where every Gram entry <O_a' T_d O_b> is found: one entry per class under point group and exchange.

        far: entries whose sites reach further apart than this squared distance are left out. They are free: the
        certificate must vanish there. Translations are then vectors d of the infinite lattice, and the same entries
        serve every larger cell. The identity meets the others only at momentum zero, in one row of its own."""
        lat, n, nc = self.lat, self.n, self.lat.nc
        cells, shape = np.array(lat.cells), np.array(lat.shape)
        place = lambda c: np.ravel_multi_index(tuple(np.moveaxis(c % shape, -1, 0)), lat.shape)
        plus, minus = place(cells[:, None] + cells[None]), place(cells[:, None] - cells[None])
        self.unit = next((i for i, (t, _) in enumerate(self.ops) if t == 3), None)
        first = np.array([s[0] if s else 0 for _, s in self.ops])
        size = max(len(s) for _, s in self.ops)
        sites = np.array([(s * size)[:size] if s else (0,) * size for _, s in self.ops])
        near = np.ones((n, nc, n), bool)
        if far is not None:
            dist = lat.distances()[:, lat.trans]                 # [x][r][y]: from x to the image of y
            for x, y in itertools.product(range(size), repeat=2):
                near &= dist[sites[:, x]][:, :, sites[:, y]] <= far + 1e-6
        self.all = bool(near.all())
        if self.unit is not None:
            near[self.unit] = near[:, :, self.unit] = False
        a, r, b = np.nonzero(near)
        images = [[np.array(x) for x in zip(*[self.image(p, *op) for op in self.ops])] for p in lat.point]
        # translations that carry an operator to plus or minus itself (half periods, for pairs)
        fixed = [[(j, z) for j, tr in enumerate(lat.trans) for q, z in [canonical(t, tr[list(s)])] if q == s] if s else [(0, 1)]
                 for t, s in self.ops]
        many, most = np.array([len(f) for f in fixed]), max(map(len, fixed))
        still, flip = np.moveaxis(np.array([(f * most)[:most] for f in fixed]), -1, 0)
        best, sign, clash = np.full(len(a), n * n * nc), np.zeros(len(a), dtype=int), np.zeros(len(a), bool)
        for p, (B, R, S) in zip(lat.point, images):
            turn = minus[p[lat.trans[:, 0]] // lat.nb, p[0] // lat.nb]          # p T_r = T_turn(r) p
            for x, y in itertools.product(range(most), repeat=2):
                i = np.nonzero((many[B[a]] > x) & (many[B[b]] > y))[0]
                u, w = B[a[i]], B[b[i]]
                q = plus[turn[r[i]], minus[plus[R[b[i]], still[w, y]], plus[R[a[i]], still[u, x]]]]
                s = S[a[i]] * S[b[i]] * flip[u, x] * flip[w, y]
                for code in ((u * n + w) * nc + q, (w * n + u) * nc + minus[0, q]):
                    less, same = code < best[i], code == best[i]
                    clash[i] = np.where(less, False, clash[i] | (same & (s != sign[i])))
                    best[i], sign[i] = np.where(less, code, best[i]), np.where(less, s, sign[i])
        a, r, b, best, sign = (x[~clash] for x in (a, r, b, best, sign))      # these entries vanish by symmetry
        row = np.zeros(n, dtype=np.int64) if self.unit is None else self.unit * n * nc + np.array([B for B, _, _ in images]).min(0) * nc
        self.entries, where = np.unique(np.concatenate([best, row]) if self.unit is not None else best, return_inverse=True)
        where = where.ravel()
        if self.unit is not None:
            pick = np.array([B for B, _, _ in images]).argmin(0)
            self.row, self.row_sign = where[len(best):], np.array([images[p][2][i] for i, p in enumerate(pick)], dtype=float)
        # displacement of every entry in the infinite lattice; on a cell of its own (no far) any copy will do
        if far is None:
            d = cells[r] @ lat.vectors
            self.centre = None
        else:
            step = shortest(lat)
            y = lat.trans[r, first[b]]
            d = step[first[a], y] + lat.pos[first[a]] - lat.pos[first[b]]
            open_ = lat.pos[first][:, None] + step[first[:, None], sites]        # sites of each operator, unwrapped
            self.sites = open_
            self.centre = np.array([x[:max(len(s), 1)].mean(axis=0) for x, (_, s) in zip(open_, self.ops)])
            for x, z in itertools.product(range(size), repeat=2):                # nothing wraps around this cell
                v = open_[b, z] + d - open_[a, x]
                assert np.einsum("ei,ij,ej->e", v, lat.form, v).max() <= far + 1e-6
        self.shifts, index = np.unique(d, axis=0, return_inverse=True)
        at = (index.ravel() * n + a) * n + b
        self.gather = np.zeros(n * n * len(self.shifts), dtype=np.int32)
        self.sign = np.zeros(n * n * len(self.shifts), dtype=np.int8)       # zero marks an entry that is free or vanishes
        self.gather[at], self.sign[at] = where[:len(best)], sign
        zero = int(np.nonzero((self.shifts == 0).all(axis=1))[0][0])
        self.diagonal = np.unique([self.gather[(zero * n + i) * n + i] for i in range(n) if i != self.unit])   # <O_a' O_a>

    def rows(self):
        """Operators of the entries."""
        lat = self.lat
        pad = lambda s: tuple(s) + (0,) * (5 - len(s))
        kinds, sites = np.array([t for t, _ in self.ops]), np.array([pad(s) for _, s in self.ops])
        filled = np.array([[i < len(s) for i in range(5)] for _, s in self.ops])
        ab, r = np.divmod(self.entries, lat.nc)
        a, b = np.divmod(ab, self.n)
        return kinds[a], sites[a], kinds[b], np.where(filled[b], lat.trans[r[:, None], sites[b]], 0)

    def momenta(self, grids=None):
        """Phases, weights and the real basis for one momentum of each star.

        grids: cells (vectors, shape) whose momenta are used, with equal total weight; by default this cell. A sum
        over several grids still tells the translations of the near entries apart, so nothing else changes."""
        lat = self.lat
        back = np.linalg.inv(lat.vectors)
        turns = [np.rint(lat.vectors @ m.T @ back) for m, _ in lat.moves]
        name = lambda q: tuple(np.round(q % 1, 6) % 1)
        points, weight, star = {}, {}, {}
        grids = grids or [(lat.vectors, lat.shape)]
        for vectors, shape in grids:
            part = np.array(list(itertools.product(*map(range, shape)))) / np.array(shape)
            for q in part @ (lat.vectors @ np.linalg.inv(vectors)).T:      # phase of each lattice vector, in turns
                for t in turns:                                            # a cell of low symmetry comes with its images
                    points.setdefault(name(t @ q), t @ q)
                    weight[name(t @ q)] = weight.get(name(t @ q), 0) + 1 / len(part) / len(grids) / len(turns)
        for key in sorted(points):
            star.setdefault(min(name(t @ points[key]) for t in turns), []).append(key)
        assert all(abs(weight[key] - weight[first]) < 1e-12 for first, keys in star.items() for key in keys)
        self.k = np.array([points[key] for key in star])
        self.weight = np.array([sum(weight[key] for key in keys) for keys in star.values()])
        self.size = 1 / self.weight[0]
        assert not self.k[0].any() and abs(self.weight.sum() - 1) < 1e-9
        phase = lambda d: np.exp(2j * np.pi * (np.rint(d @ back) @ self.k.T))
        self.cos, self.sin = phase(self.shifts).real, phase(self.shifts).imag
        p, (m, shift) = next((p, x) for p, x in zip(lat.point, lat.moves) if (x[0] == -np.eye(len(back), dtype=int)).all())
        image = [self.image(p, *op) for op in self.ops]
        if self.centre is None:
            moved = np.array([lat.cells[r] for _, r, _ in image]) @ lat.vectors
        else:
            moved = np.rint(shift - self.centre - self.centre[[j for j, _, _ in image]])
        turned = phase(moved)
        # Real basis for each momentum: columns c of the unitary W have entries w1 at row r1 and w2 at row r2.
        self.real = []
        for k in range(len(self.k)):
            r1, r2, w1, w2 = [], [], [], []
            for i, (j, _, z) in enumerate(image):
                f = z * turned[i, k]
                if j == i:
                    r1 += [i]; r2 += [i]; w1 += [np.sqrt(np.conj(f) + 0j)]; w2 += [0]
                elif j > i:
                    r1 += [i, i]; r2 += [j, j]
                    w1 += [2**-.5, 1j * 2**-.5]; w2 += [np.conj(f) * 2**-.5, -1j * np.conj(f) * 2**-.5]
            assert len(r1) == self.n
            self.real.append(Real(*map(np.array, (r1, r2, w1, w2))))
        self.count = np.bincount(self.gather, self.sign != 0, minlength=len(self.entries))
        if self.unit is not None:
            self.count += np.bincount(self.row, np.where(np.arange(self.n) == self.unit, 1, 2) * self.size, minlength=len(self.entries))


class Tables:
    """Products of the operators as integer combinations of moments, for one lattice and all couplings.

    Commutators are linear in the couplings, so they are kept separately for each kind of bond."""

    def __init__(self, lat, blocks, equalities, far=None, log=print):
        first = set(lat.group.min(axis=0))
        assert lat.n <= 512 and (len(first) <= 2 or (lat.n <= 256 and max(first) < 8))      # see key() in words.cpp
        self.bits = 9 if lat.n > 256 else 8
        self.spins = np.uint64(2**63 - 1 if self.bits == 9 else 2**61 - 1)                  # a key without its orbit
        self.lat, self.blocks = lat, blocks
        self.lib = library("words")
        self.lib.words_run.restype = ctypes.c_int64
        self.bonds = [np.array([(a, b, 1) for a, b, j in lat.bonds if j == c], dtype=np.int32) for c in sorted({b[2] for b in lat.bonds})]
        self.products = []            # for each block one table, or one per kind of bond
        for b in blocks:
            b.close(far)
            b.momenta()
            args = b.rows()
            parts = [self.expand(*args, kind=b.kind, bonds=x) for x in (self.bonds if b.kind else self.bonds[:1])]
            self.products.append(parts)
            log(f"block kind {b.kind}: {b.n} operators, {len(b.entries)} entries of {b.n**2 * lat.nc}, "
                f"{sum(len(p[0]) for p in parts)} terms, {len(b.shifts)} translations", flush=True)
        kinds, sites = [8 if len(s) == 5 else 5 for s in equalities], [tuple(s) + (0,) * (5 - len(s)) for s in equalities]
        self.rest = [self.expand(kinds, sites, None, None, kind=2, bonds=x) for x in self.bonds]
        self.keys = np.unique(np.concatenate([np.zeros(1, np.uint64)] + [p[1] for t in self.products for p in t]))
        # Largest size of a moment: 1 for a mean of a Pauli string, 28 for a coefficient of four pairs (README).
        self.most = np.where(self.keys & self.spins >= np.uint64(1) << np.uint64(6 * self.bits), 28.0, 1.0)
        self.energy = []
        for x in self.bonds:          # every bond contributes J <S.S> = (3/4) J (pair moment); its key is the moment of D_ab / 3
            row, key, val = self.expand([3] * len(x), [(0,) * 5] * len(x), [4] * len(x), [(a, b, 0, 0, 0) for a, b, _ in x], kind=0, bonds=x)
            assert len(row) == len(x) and (val == 3).all()
            self.energy.append(np.bincount(self.place(key), minlength=len(self.keys)) * 0.75 / lat.n)

    def place(self, key):
        return np.searchsorted(self.keys, key)

    def expand(self, ta, sa, tb, sb, kind, bonds):
        n = len(ta)
        ta = np.array(ta, dtype=np.int8)
        sa = np.array(sa, dtype=np.int32).reshape(n, 5)
        tb = ta if tb is None else np.array(tb, dtype=np.int8)
        sb = sa if sb is None else np.array(sb, dtype=np.int32).reshape(n, 5)
        ptr = lambda a: a.ctypes.data_as(ctypes.c_void_p)
        out, at, step, cap = [], 0, 4096, 1 << 20
        row, key, val = np.empty(cap, np.int64), np.empty(cap, np.uint64), np.empty(cap, np.int64)
        while at < n:                       # in pieces, to keep memory low
            to = min(n, at + step)
            kinds = np.full(to - at, kind, dtype=np.int8)
            m = self.lib.words_run(self.lat.n, self.lat.stab, ptr(self.lat.origin), len(bonds), ptr(bonds),
                                   ctypes.c_int64(to - at), ptr(kinds), ptr(ta[at:to]), ptr(sa[at:to]), ptr(tb[at:to]), ptr(sb[at:to]),
                                   ctypes.c_int64(cap), ptr(row), ptr(key), ptr(val))
            if m < 0:
                cap *= 2
                row, key, val = np.empty(cap, np.int64), np.empty(cap, np.uint64), np.empty(cap, np.int64)
                continue
            out.append(((row[:m] + at).astype(np.int32), key[:m].copy(), val[:m].astype(np.int32)))
            at = to
        if not out:
            return np.empty(0, np.int64), np.empty(0, np.uint64), np.empty(0, np.int64)
        return tuple(np.concatenate([o[i] for o in out]) for i in range(3))


class Relaxation:
    """Blocks G(y) = sum_m y_m A_m (y_0 = 1), equalities B y = 0 and the energy c . y per site."""

    def __init__(self, tables, couplings):
        T, lat = tables, tables.lat
        self.lat, self.blocks, self.keys, self.most, self.bits, self.spins = lat, T.blocks, T.keys, T.most, T.bits, T.spins
        couplings = [Fraction(c) for c in couplings]
        assert len(couplings) == len(T.bonds)
        self.unit = int(np.lcm.reduce([c.denominator for c in couplings]))
        integer = [int(c * self.unit) for c in couplings]
        self.int_bonds = np.concatenate([x * [1, 1, j] for x, j in zip(T.bonds, integer) if j])
        # weight of each matrix in the inner product
        self.weights = [b.weight for b in self.blocks]
        self.A = []
        for b, parts in zip(self.blocks, T.products):
            b.scale = b.plain / (max(integer)**.5 if b.kind else 1)      # commutators are proportional to the integer couplings
            left, right = np.divmod(b.entries // lat.nc, b.n)
            both = b.scale[left] * b.scale[right]
            A = sp.csr_matrix((len(b.entries), len(self.keys)))
            for (row, key, val), j in zip(parts, integer if b.kind else [1]):
                if j:
                    A = A + sp.csr_matrix((float(j) * val * both[row], (row, T.place(key))), shape=A.shape)
            A.sum_duplicates(); A.eliminate_zeros()
            self.A.append(A)
        row = np.concatenate([r for (r, _, _), j in zip(T.rest, integer) if j])
        key = np.concatenate([k for (_, k, _), j in zip(T.rest, integer) if j])
        val = np.concatenate([v * float(j) for (_, _, v), j in zip(T.rest, integer) if j])
        known = np.isin(key, self.keys)
        keep = ~np.isin(row, np.unique(row[~known]))
        ids, row = np.unique(row[keep], return_inverse=True)
        self.B = sp.csr_matrix((val[keep], (row, T.place(key[keep]))), shape=(len(ids), len(self.keys)))
        self.B.eliminate_zeros()
        self.c = sum(e * j for e, j in zip(T.energy, integer)) / self.unit

    # Linear maps between Gram entries and momentum blocks. They are adjoint for the inner products
    # sum_k star_k/nc tr(X_k Y_k) and the plain one on entries.
    def blocks_from(self, entries):
        out = []
        for b, v in zip(self.blocks, entries):
            full = (v[b.gather] * b.sign).reshape(len(b.shifts), -1)
            re, im = (x.T @ full for x in (b.cos, b.sin))
            re, im = re.reshape(-1, b.n, b.n), im.reshape(-1, b.n, b.n)
            if b.unit is not None:
                re[0, b.unit] = re[0, :, b.unit] = b.size * v[b.row] * b.row_sign
            out.append([W.inward(x + 1j * y) for W, x, y in zip(b.real, re, im)])
        return out

    def entries_of(self, X):
        out = []
        for b, Xb in zip(self.blocks, X):
            re, im = np.empty((len(b.k), b.n**2)), np.empty((len(b.k), b.n**2))
            for k, W in enumerate(b.real):
                x = W.outward(Xb[k]) * b.weight[k]
                re[k], im[k] = x.real.ravel(), x.imag.ravel()
            full = b.cos @ re + b.sin @ im
            out.append(np.bincount(b.gather, full.ravel() * b.sign, minlength=len(b.entries)))
            if b.unit is not None:
                row = re[0, b.unit * b.n:(b.unit + 1) * b.n] * b.row_sign * b.size * 2
                row[b.unit] /= 2
                out[-1] += np.bincount(b.row, row, minlength=len(b.entries))
        return out

    def blocks_of(self, y):
        return self.blocks_from([A @ y for A in self.A])

    def moments_of(self, X):
        return sum(A.T @ e for A, e in zip(self.A, self.entries_of(X)))

    def near(self, X):
        """X without its free entries."""
        return self.blocks_from([e / b.count for b, e in zip(self.blocks, self.entries_of(X))])

    def normal(self):
        return sum(A.T @ sp.diags(b.count) @ A for b, A in zip(self.blocks, self.A)).tocsc()


def pairings(kind, s):
    """All operators of one kind on a group of sites."""
    if kind == 2:
        return [(2, (s[i],) + tuple(x for x in s if x != s[i])) for i in range(3)]
    if kind in (9, 10, 11):
        return [(kind, (s[i], s[j]) + tuple(s[k] for k in range(4) if k not in (i, j))) for i, j in itertools.combinations(range(4), 2)]
    return [(kind, s)]


def stationary(lat, dist, triples, fives):
    """Orbit representatives of three-spin and five-spin operators for <[H, A]> = 0."""
    out, seen = [], set()
    def add(t, s):
        q = min(canonical(t, g[list(s)])[0] for g in lat.group)
        if q not in seen:
            seen.add(q)
            out.append(q)
    for a in sorted(set(lat.group.min(axis=0))):
        a = int(a)
        near = [b for b in range(lat.n) if b != a and dist[a, b] <= triples]
        for b, c in itertools.combinations(near, 2):
            if dist[b, c] <= triples:
                add(5, (a, b, c))
        near = [b for b in range(lat.n) if b != a and dist[a, b] <= fives]
        for rest in itertools.combinations(near, 4):
            s = (a,) + rest
            if all(dist[x, y] <= fives for x, y in itertools.combinations(rest, 2)):
                for tri in itertools.combinations(s, 3):
                    add(8, tri + tuple(x for x in s if x not in tri))
    return out
