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
        for shift in itertools.product(*[(-l, 0, l) for l in self.shape]):
            d = pos[None] - pos[:, None] + np.array(shift)
            best = np.minimum(best, np.einsum("abi,ij,abj->ab", d, self.metric, d))
        return np.round(best, 9)


def torus(basis, vectors, shape, bond, matrices, shifts):
    """A periodic cell from integer coordinates.

    basis: sites of the unit cell; vectors: rows are lattice translations; bond(p, q): index of the
    coupling between two points of the infinite lattice, or None; matrices, shifts: candidates for the
    point group, of which those that keep every bond of this cell are used."""
    basis, vectors = np.array(basis), np.array(vectors)
    dim = len(shape)
    cells = list(itertools.product(*map(range, shape)))
    invert = np.linalg.inv(vectors)
    base = {}
    for b, q in enumerate(basis):
        base[tuple(np.round((q @ invert) % 1, 6) % 1)] = b

    def index(p):
        f = np.asarray(p) @ invert
        b = base.get(tuple(np.round(f % 1, 6) % 1))
        if b is None:
            return None
        c = np.rint(f - basis[b] @ invert).astype(int) % shape
        return int(np.ravel_multi_index(c, shape)) * len(basis) + b

    points = [np.array(c) @ vectors + q for c in cells for q in basis]
    near = [np.array(c) @ vectors + q for c in itertools.product(range(-1, 2), repeat=dim) for q in basis]
    bonds = set()
    for b, p in enumerate(basis):
        for q in near:
            j = bond(tuple(p), tuple(q)) if (p != q).any() else None
            if j is not None:
                bonds |= {(index(p + np.array(c) @ vectors), index(q + np.array(c) @ vectors), j) for c in cells}
    table = {tuple(sorted(x[:2])): x[2] for x in bonds}
    ops = {}
    for m in matrices:
        m = np.array(m).reshape(dim, dim)
        for shift in shifts:
            image = [index(m @ p + shift) for p in points]
            if None in image or len(set(image)) < len(image):
                continue
            if all(table.get(tuple(sorted((image[a], image[b])))) == j for (a, b), j in table.items()):
                # one element per class of translations: the one that keeps site 0 in cell 0
                back = np.array(cells[image[0] // len(basis)]) @ vectors
                image = [index(m @ p + shift - back) for p in points]
                ops[tuple(image)] = image
    metric = vectors @ vectors.T
    return Lattice(tuple(shape), len(basis), [q @ invert for q in basis], metric, bonds, list(ops.values()))


def signed_permutations(dim):
    for p in itertools.permutations(range(dim)):
        for signs in itertools.product((1, -1), repeat=dim):
            m = np.zeros((dim, dim), dtype=int)
            m[range(dim), p] = signs
            yield m


def length(p, q):
    return sum((a - b)**2 for a, b in zip(p, q))


def square(L):
    """J1 (coupling 0) on edges and J2 (coupling 1) on diagonals."""
    return torus([(0, 0)], np.eye(2, dtype=int), (L, L), lambda p, q: {1: 0, 2: 1}.get(length(p, q)),
                 signed_permutations(2), [(0, 0)])


def shastry(L):
    """J (coupling 0) on edges; dimers (coupling 1) on (0,0)-(1,1) and (1,0)-(0,1) + (0,1), repeated by 2."""
    assert L % 2 == 0

    def bond(p, q):
        if length(p, q) == 1:
            return 0
        a, b = sorted((p, q))
        if length(p, q) == 2 and a[0] % 2 == a[1] % 2 == 0 and b == (a[0] + 1, a[1] + 1):
            return 1
        if length(p, q) == 2 and a[0] % 2 == 1 and a[1] % 2 == 0 and b == (a[0] + 1, a[1] - 1):
            return 1
    return torus([(0, 0), (0, 1), (1, 0), (1, 1)], 2 * np.eye(2, dtype=int), (L // 2, L // 2), bond,
                 signed_permutations(2), list(itertools.product((0, 1), repeat=2)))


def shuriken(L):
    """Squares joined by corner-sharing triangles, 6 sites per cell, cell length 4; all bonds equal."""
    def bond(p, q):
        inside = lambda s: (s[0] // 4 if s[0] % 4 == 1 else (s[0] + 1) // 4, (s[1] + 1) // 4)
        if length(p, q) == 2 or (length(p, q) == 4 and p[0] % 2 and q[0] % 2 and inside(p) == inside(q)):
            return 0
    return torus([(-1, -1), (-1, 1), (1, 1), (1, -1), (0, -2), (2, 0)], 4 * np.eye(2, dtype=int), (L, L), bond,
                 signed_permutations(2), list(itertools.product((0, 2), repeat=2)))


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


class Block:
    """Translation classes of operators with their images under the lattice symmetries."""

    def __init__(self, lat, ops, kind=0):
        self.lat, self.kind = lat, kind
        self.ops, self.find = [], {}
        for t, s in ops:
            s, _ = canonical(t, s)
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

    def close(self):
        """Representatives under the point group, and where every Gram entry is found."""
        lat, n, nc = self.lat, self.n, self.lat.nc
        neg = [lat.cell_index[tuple(-x % l for x, l in zip(c, lat.shape))] for c in lat.cells]
        self.reps, self.weight = [], []
        self.gather = np.full((n, n * nc), -1, dtype=np.int64)
        self.sign = np.zeros((n, n * nc), dtype=np.int8)
        for i in range(n):
            if self.gather[i, 0] >= 0:
                continue
            orbit = {}
            for p in lat.point:
                a, ra, za = self.image(p, *self.ops[i])
                orbit.setdefault(a, (p, ra, za))
            k = len(self.reps)
            self.reps.append(i)
            self.weight.append(len(orbit))
            for a, (p, ra, za) in orbit.items():
                back = lat.trans[neg[ra]][p]   # carries O_i to za O_a
                for j in range(n):
                    t, s = self.ops[j]
                    for r in range(nc):
                        b, rb, zb = self.image(back[lat.trans[r]], t, s)
                        self.gather[a, b * nc + rb] = (k * n + j) * nc + r
                        self.sign[a, b * nc + rb] = za * zb
        # Operators that a translation maps to themselves appear several times; fill the copies.
        for a, to in np.argwhere(self.gather < 0):
            j, r = divmod(int(to), nc)
            t, s = self.ops[j]
            q, sign = canonical(t, lat.trans[r][list(s)] if s else ())
            b, rb, zb = self.find[t, q]
            assert self.gather[a, b * nc + rb] >= 0
            self.gather[a, to] = self.gather[a, b * nc + rb]
            self.sign[a, to] = self.sign[a, b * nc + rb] * sign * zb
        self.gather = self.gather.reshape(n, n, nc)
        self.sign = self.sign.reshape(n, n, nc)
        self.weight = np.array(self.weight, dtype=float)

    def rows(self):
        """Operators of the entries (rep, j, r), in the order used by gather."""
        lat = self.lat
        ta, sa, tb, sb = [], [], [], []
        pad = lambda s: tuple(s) + (0,) * (5 - len(s))
        shifted = [[pad(tr[list(s)] if s else ()) for tr in lat.trans] for _, s in self.ops]
        for i in self.reps:
            for j in range(self.n):
                ta += [self.ops[i][0]] * lat.nc
                sa += [pad(self.ops[i][1])] * lat.nc
                tb += [self.ops[j][0]] * lat.nc
                sb += shifted[j]
        return ta, sa, tb, sb

    def momenta(self):
        """Phases, multiplicities and the real basis for one momentum of each star."""
        lat = self.lat
        K = np.array(lat.cells) / np.array(lat.shape)
        phase = np.exp(2j * np.pi * (np.array(lat.cells) @ K.T))   # [r][k]
        star = {}
        # A symmetry acts on momenta through its action on translations.
        seen = {}
        maps = []
        for p in lat.point:
            inv = np.argsort(p)
            maps.append([int(p[lat.trans[r][inv[0]]]) // lat.nb for r in range(lat.nc)])   # p T_r p^-1 on site 0
        maps = np.array(maps)
        for k in range(lat.nc):
            images = {tuple(np.round(phase[m, k] / phase[m[0], k], 6)) for m in maps}
            seen.setdefault(frozenset(images), []).append(k)
        self.k = [v[0] for v in seen.values()]
        self.star = np.array([len(v) for v in seen.values()], dtype=float)
        self.phase = phase[:, self.k]
        assert self.star.sum() == lat.nc
        inversion = [p for p, m in zip(lat.point, maps)
                     if all(np.allclose(phase[m, k] / phase[m[0], k], phase[:, k].conj()) for k in self.k)]
        p = inversion[0]
        image = [self.image(p, *op) for op in self.ops]
        self.real = []
        for k in range(len(self.k)):
            W = np.zeros((self.n, self.n), dtype=complex)
            c = 0
            for i, (j, r, z) in enumerate(image):
                f = z * self.phase[r, k]
                if j == i:
                    W[i, c] = np.sqrt(np.conj(f) + 0j)
                    c += 1
                elif j > i:
                    W[i, c], W[j, c] = 2**-.5, np.conj(f) * 2**-.5
                    W[i, c + 1], W[j, c + 1] = 1j * 2**-.5, -1j * np.conj(f) * 2**-.5
                    c += 2
            assert c == self.n
            self.real.append(sp.csr_matrix(W))


class Tables:
    """Products of the operators as integer combinations of moments, for one lattice and all couplings.

    Commutators are linear in the couplings, so they are kept separately for each kind of bond."""

    def __init__(self, lat, blocks, equalities, log=print):
        assert lat.n <= 512 and len(set(lat.group.min(axis=0))) <= 2
        self.lat, self.blocks = lat, blocks
        self.lib = library("words")
        self.lib.words_run.restype = ctypes.c_int64
        self.bonds = [np.array([(a, b, 1) for a, b, j in lat.bonds if j == c], dtype=np.int32) for c in sorted({b[2] for b in lat.bonds})]
        self.products = []            # for each block one table, or one per kind of bond
        for b in blocks:
            b.close()
            b.momenta()
            ta, sa, tb, sb = b.rows()
            used = np.unique(b.gather)        # entries that a symmetry carries to an earlier one are never read
            pick = lambda a: np.asarray(a)[used]
            args = [pick(a) for a in (ta, sa, tb, sb)]
            del ta, sa, tb, sb
            parts = [self.expand(*args, kind=b.kind, bonds=x) for x in (self.bonds if b.kind else self.bonds[:1])]
            self.products.append([(used[row], key, val) for row, key, val in parts])
            log(f"block kind {b.kind}: {b.n} operators, {len(b.reps)} reps, {sum(len(p[0]) for p in parts)} entries", flush=True)
        kinds, sites = [8 if len(s) == 5 else 5 for s in equalities], [tuple(s) + (0,) * (5 - len(s)) for s in equalities]
        self.rest = [self.expand(kinds, sites, None, None, kind=2, bonds=x) for x in self.bonds]
        self.keys = np.unique(np.concatenate([np.zeros(1, np.uint64)] + [p[1] for t in self.products for p in t]))
        # Largest size of a moment: 1 for a mean of a Pauli string, 28 for a coefficient of four pairs (README).
        self.most = np.where(self.keys & np.uint64(2**63 - 1) >= np.uint64(1) << np.uint64(54), 28.0, 1.0)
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
        self.lat, self.blocks, self.keys, self.most = lat, T.blocks, T.keys, T.most
        self.couplings = couplings = [Fraction(c) for c in couplings]
        assert len(couplings) == len(T.bonds)
        self.unit = int(np.lcm.reduce([c.denominator for c in couplings]))
        integer = [int(c * self.unit) for c in couplings]
        self.int_bonds = np.concatenate([x * [1, 1, j] for x, j in zip(T.bonds, integer) if j])
        self.families = list(self.blocks)
        for i, b in enumerate(self.blocks):
            b.source, b.total = i, lat.nc
        # weight of each matrix in the inner product
        self.weights = [b.star / lat.nc for b in self.blocks]
        self.A = []
        for b, parts in zip(self.blocks, T.products):
            shape = (len(b.reps) * b.n * lat.nc, len(self.keys))
            b.scale = b.plain / (max(integer)**.5 if b.kind else 1)      # commutators are proportional to the integer couplings
            A = 0
            for (row, key, val), j in zip(parts, integer if b.kind else [1]):
                if j:
                    left, right, _ = np.unravel_index(row, (len(b.reps), b.n, lat.nc))
                    A = A + sp.csr_matrix((float(j) * val * b.scale[np.array(b.reps)[left]] * b.scale[right], (row, T.place(key))), shape=shape)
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

    # Linear maps between moments and momentum blocks. They are adjoint for the inner products
    # sum_k star_k/total tr(X_k Y_k) and the plain one on moments. A family is a Gram block or a mirror block (mirror.py),
    # whose entries are those of the Gram block `source` with signs.
    def add(self, mirrors):
        self.families = self.families + mirrors
        self.weights = self.weights + [m.star / m.total for m in mirrors]

    def blocks_of(self, y):
        entries = [A @ y for A in self.A]
        out = []
        for b in self.families:
            full = entries[b.source][b.gather] * b.sign
            g = full.reshape(b.n * b.n, -1) @ b.phase
            g = g.reshape(b.n, b.n, -1)
            out.append([(W.conj().T @ (W.T @ g[:, :, k].T).T).real for k, W in enumerate(b.real)])
        return out

    def moments_of(self, X):
        total = [np.zeros(A.shape[0]) for A in self.A]
        for b, Xb in zip(self.families, X):
            full = np.zeros((b.n * b.n, len(b.k)), dtype=complex)
            for k, W in enumerate(b.real):
                x = W @ Xb[k]
                full[:, k] = np.asarray((W.conj() @ x.T).T).ravel() * b.star[k] / b.total
            r = full.real @ b.phase.real.T + full.imag @ b.phase.imag.T
            total[b.source] += np.bincount(b.gather.ravel(), (r.ravel() * b.sign.ravel()), minlength=len(total[b.source]))
        return sum(A.T @ r for A, r in zip(self.A, total))

    def normal(self):
        count = [np.zeros(A.shape[0]) for A in self.A]
        for b in self.families:
            count[b.source] += np.bincount(b.gather.ravel(), minlength=len(count[b.source]))
        return sum(A.T @ sp.diags(n) @ A for A, n in zip(self.A, count)).tocsc()


def groups(lat, dist, n, shapes=None, far=None, near=None):
    """Classes under translations of n sites, one of them in cell 0.

    shapes: allowed sorted lists of squared distances; or far: largest and near: needed smallest distance."""
    reach = max(q[-1] for q in shapes) if shapes else far
    out = set()
    for a in range(lat.nb):
        close = [b for b in range(lat.n) if b != a and dist[a, b] <= reach]
        for rest in itertools.combinations(close, n - 1):
            s = (a,) + rest
            d = tuple(sorted(dist[x, y] for x, y in itertools.combinations(s, 2)))
            if d[-1] <= reach and (d in shapes if shapes else near is None or d[0] == near):
                out.add(min(tuple(sorted(int(t[x]) for x in s)) for t in lat.trans))
    return sorted(out)


def pairings(kind, s):
    """All operators of one kind on a group of sites."""
    if kind == 2:
        return [(2, (s[i],) + tuple(x for x in s if x != s[i])) for i in range(3)]
    if kind in (9, 10, 11):
        return [(kind, (s[i], s[j]) + tuple(s[k] for k in range(4) if k not in (i, j))) for i, j in itertools.combinations(range(4), 2)]
    return [(kind, s)]


# Groups of four connected sites on the square lattice, as sorted squared distances: square, L, T, Z.
FOURS = (1, 1, 1, 1, 2, 2), (1, 1, 1, 2, 4, 5), (1, 1, 1, 2, 2, 4), (1, 1, 1, 2, 2, 5)


def wide(lat, triples=5, fours=FOURS, odd=9, fives=5, log=print):
    """Spin-1 operators on single sites, all pairs, triples and groups of four; spin 0 on pairs,
    chiralities and squares; spin 2 on pairs. The stronger set: spin-1 four-spin operators on every connected group of four sites.

    Triples need a nearest-neighbour bond; ground-state conditions for all pairs of spin 0."""
    d = lat.distances()
    ops = lambda kind, sets: [o for s in sets for o in pairings(kind, s)]
    single = [(0, (a,)) for a in range(lat.nb)]
    pairs = groups(lat, d, 2, far=d.max())
    short = groups(lat, d, 3, far=2)
    blocks = [Block(lat, single + ops(1, pairs) + ops(2, groups(lat, d, 3, far=triples, near=1)) + ops(10, groups(lat, d, 4, fours))),
              Block(lat, [(3, ())] + ops(4, pairs) + ops(5, short) + ops(9, groups(lat, d, 4, fours[:1]))),
              Block(lat, ops(6, pairs)),
              Block(lat, ops(4, pairs) + ops(5, short), 1)]
    return Tables(lat, blocks, stationary(lat, d, odd, fives), log)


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
