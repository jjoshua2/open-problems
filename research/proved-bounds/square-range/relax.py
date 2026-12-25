"""Moment relaxation of the infinite square lattice (couplings J1, J2) with operators of limited range.

Sites are integer points. The state is averaged over translations, point group, spin rotations and
time reversal, so its moments are those of matchings (words.cpp). A Gram entry is
G_ij(r) = <O_i' T_r O_j> with |r| <= reach. The same entries and moments occur on every periodic cell
that is too large to wrap a product of two operators around, so nothing here depends on the cell.
"""
import ctypes
import os
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[_name] = "1"
import itertools
import subprocess
from fractions import Fraction
import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
SIDE = 22            # sites are stored modulo this; wider than any product of operators (checked in Tables)
POINT = np.array([[[a, 0], [0, b]] for a in (1, -1) for b in (1, -1)] + [[[0, a], [b, 0]] for a in (1, -1) for b in (1, -1)])
BONDS = ((1, 0), (0, 1)), ((1, 1), (1, -1))      # J1 and J2, one direction each
# Square root of the norm of one operator in the fully mixed state, to give the blocks a common scale.
NORM = {0: 1.0, 1: 2**.5, 2: 3**.5, 3: 1.0, 4: 3**.5, 5: 6**.5, 6: 2**.5, 7: 2.0, 9: 3.0, 10: 6**.5, 11: 6**.5}


def library(name):
    src, out = os.path.join(HERE, name + ".cpp"), os.path.join(HERE, "build", name + ".so")
    if not os.path.exists(out) or os.path.getmtime(out) < os.path.getmtime(src):
        os.makedirs(os.path.dirname(out), exist_ok=True)
        part = f"{out}.{os.getpid()}"
        subprocess.run(["g++", "-O3", "-march=native", "-shared", "-fPIC", "-o", part, src], check=True)
        os.replace(part, out)
    return ctypes.CDLL(out)


def canonical(t, s):
    """Standard site order of an operator and the sign it costs. The order of points is the same after a translation."""
    s = tuple((int(x), int(y)) for x, y in s)
    if t in (1, 4, 6):
        return (s, 1) if s[0] < s[1] else (s[::-1], -1 if t == 1 else 1)
    if t == 2:
        return (s if s[1] < s[2] else (s[0], s[2], s[1])), 1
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


def home(t, s):
    """The translate with its box centred at the origin, the translation and the sign: O = sign T_shift O_home."""
    s, sign = canonical(t, s)
    if not s:
        return s, (0, 0), sign
    c = tuple((min(p[a] for p in s) + max(p[a] for p in s)) // 2 for a in (0, 1))
    return tuple((x - c[0], y - c[1]) for x, y in s), c, sign


class Block:
    """Operators up to translation, their images under the point group and the classes of Gram entries."""

    def __init__(self, ops, kind=0):
        self.kind, self.identity = kind, any(t == 3 for t, _ in ops)
        self.ops, find = [], {}
        for t, s in ops:
            q = home(t, s)[0]
            if t != 3 and (t, q) not in find:
                find[t, q] = len(self.ops)
                self.ops.append((t, q))
        self.n = len(self.ops)
        images = [[home(t, [g @ p for p in s]) for t, s in self.ops] for g in POINT]
        self.to = np.array([[find[t, q] for (t, _), (q, _, _) in zip(self.ops, row)] for row in images])
        self.shift = np.array([[c for _, c, _ in row] for row in images])
        self.flip = np.array([[z for _, _, z in row] for row in images])
        self.scale = np.array([(0.7 if kind else 1) / NORM[t] for t, _ in self.ops])
        box = np.array([(np.min(s, axis=0), np.max(s, axis=0)) for _, s in self.ops])
        self.centre = box.sum(axis=1) / 2                # 0 or 1/2 in each direction

    def classes(self, reach, gap):
        """Entries (i <= j, r) in classes under the point group and exchange of the two operators.

        Kept are those with |r| <= reach, for operators of three and four sites only if some site of one
        is at a squared distance of at most `gap` from one of the other."""
        n, side = self.n, 2 * reach + 1
        self.r = np.array(list(itertools.product(range(-reach, reach + 1), repeat=2)))
        self.i, self.j = np.triu_indices(n)
        I, J, X = np.repeat(self.i, len(self.r)), np.repeat(self.j, len(self.r)), np.tile(self.r, (len(self.i), 1))
        code = lambda a, b, x: ((a * n + b) * side + x[:, 0] + reach) * side + x[:, 1] + reach
        own = code(I, J, X)
        best, sign = own.copy(), np.ones(len(I), dtype=np.int8)
        near, zero = np.ones(len(I), bool), np.zeros(len(I), bool)
        for g, to, shift, flip in zip(POINT, self.to, self.shift, self.flip):
            a, b, z = to[I], to[J], flip[I] * flip[J]
            x = X @ g.T + shift[J] - shift[I]
            near &= (abs(x) <= reach).all(1)
            for c in (code(a, b, x), code(b, a, -x)):
                zero |= (c == own) & (z < 0)
                less = c < best
                best[less], sign[less] = c[less], z[less]
        near &= ~zero                                    # entries that a symmetry maps to minus themselves
        sites = np.array([list(s) + [s[0]] * (4 - len(s)) for _, s in self.ops])
        close = np.full(len(I), 99, dtype=np.int32)
        for p in range(4):
            for q in range(4):
                d = X + sites[J, q] - sites[I, p]
                close = np.minimum(close, d[:, 0]**2 + d[:, 1]**2)
        few = np.array([len(s) <= 2 for _, s in self.ops])       # far pairs of sites are tied to pairs that are far apart
        near &= (close <= gap) | (few[I] & few[J])
        at = np.nonzero(near)[0]
        codes, member = np.unique(best[at], return_inverse=True)
        self.at, self.member = at, member.ravel()
        self.sign = sign[at].astype(float) * np.where(I[at] == J[at], 1, 2)
        self.count = len(codes)
        self.size = np.bincount(self.member, abs(self.sign), minlength=self.count)
        codes, y = np.divmod(codes, side)
        codes, x = np.divmod(codes, side)
        a, b = np.divmod(codes, n)
        self.rep = a, b, np.stack([x, y], axis=1) - reach
        # means of single operators, which couple to the identity at zero momentum
        first = np.min(self.to, axis=0)
        self.lone, self.lone_member = np.unique(first, return_inverse=True)
        self.lone_sign = self.flip[np.argmin(self.to, axis=0), np.arange(n)].astype(float)
        self.lone_size = np.bincount(self.lone_member).astype(float)


def index(points):
    p = np.asarray(points) % SIDE
    return p[..., 0] * SIDE + p[..., 1]


class Tables:
    """Every Gram entry class as an integer combination of moments, for all couplings.

    Commutators are linear in the couplings, so they are kept separately for J1 and J2."""

    def __init__(self, blocks, equalities, reach, gap=99, log=print):
        self.blocks, self.reach = blocks, reach
        sites = np.array(list(itertools.product(range(SIDE), repeat=2)))
        # symmetries that carry site s to site 0
        self.origin = np.stack([np.stack([index((sites - s) @ g.T) for g in POINT]) for s in sites]).astype(np.int16)
        self.lib = library("words")
        self.lib.words_run.restype = ctypes.c_int64
        self.bonds = [np.array([(index(s), index(s + d), 1) for s in sites for d in kind], dtype=np.int32) for kind in BONDS]
        self.products = []
        width = 0
        for b in blocks:
            b.classes(reach, gap)
            left, right, r = b.rep
            points = np.array([list(s) + [s[0]] * (4 - len(s)) for _, s in b.ops])
            kinds = np.array([t for t, _ in b.ops])
            A, B = points[left], points[right] + r[:, None]
            both = np.concatenate([A, B], axis=1)
            width = max(width, (both.max(1) - both.min(1)).max() + 1 + 2 * b.kind)
            args = kinds[left], self.five(A), kinds[right], self.five(B)
            parts = [self.expand(*args, kind=b.kind, bonds=x) for x in (self.bonds if b.kind else self.bonds[:1])]
            self.products.append(parts)
            log(f"block kind {b.kind}: {b.n} operators, {b.count} classes, {sum(len(p[0]) for p in parts)} terms", flush=True)
        self.width = int(width)                          # any cell at least this wide has the same products
        assert self.width < SIDE
        self.lone = []
        for b in blocks:
            if b.identity:
                pts = np.array([list(b.ops[i][1]) + [b.ops[i][1][0]] * (4 - len(b.ops[i][1])) for i in b.lone])
                self.lone.append(self.expand([3] * len(b.lone), np.zeros((len(b.lone), 5), int), [b.ops[i][0] for i in b.lone],
                                             self.five(pts), kind=0, bonds=self.bonds[0]))
            else:
                self.lone.append(None)
        self.equalities = equalities
        kinds = [t for t, _ in equalities]
        points = np.array([list(s) + [s[0]] * (5 - len(s)) for _, s in equalities])
        assert np.ptp(points, axis=1).max() + 3 <= self.width      # the commutator reaches one site further on each side
        points = self.five(points)
        self.rest = [self.expand(kinds, points, None, None, kind=2, bonds=x) for x in self.bonds]
        self.keys = np.unique(np.concatenate([np.zeros(1, np.uint64)] + [p[1] for t in self.products for p in t]
                                             + [p[1] for p in self.lone if p]))
        # Largest size of a moment: 1 for a mean of a Pauli string, 28 for a coefficient of four pairs (squares/README.md).
        self.most = np.where(self.keys & np.uint64(2**63 - 1) >= np.uint64(1) << np.uint64(54), 28.0, 1.0)
        # energy per site: two bonds of each kind, each (3/4) J times the moment of the pair
        pair = [self.expand([3], [[0] * 5], [4], self.five(np.array([[(0, 0), k[0], (0, 0), (0, 0)]])), kind=0, bonds=self.bonds[0]) for k in BONDS]
        assert all(len(p[0]) == 1 and p[2][0] == 3 for p in pair)
        self.energy = [np.bincount(self.place(p[1]), minlength=len(self.keys)) * 1.5 for p in pair]

    @staticmethod
    def five(points):
        p = index(points)
        return np.pad(p, ((0, 0), (0, 5 - p.shape[1])))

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
            m = self.lib.words_run(SIDE * SIDE, len(POINT), ptr(self.origin), len(bonds), ptr(bonds),
                                   ctypes.c_int64(to - at), ptr(kinds), ptr(ta[at:to]), ptr(sa[at:to]), ptr(tb[at:to]), ptr(sb[at:to]),
                                   ctypes.c_int64(cap), ptr(row), ptr(key), ptr(val))
            if m < 0:
                cap *= 2
                row, key, val = np.empty(cap, np.int64), np.empty(cap, np.uint64), np.empty(cap, np.int64)
                continue
            out.append(((row[:m] + at).astype(np.int32), key[:m].copy(), val[:m].astype(np.int32)))
            at = to
        return tuple(np.concatenate([o[i] for o in out]) for i in range(3))


class Relaxation:
    """Entry classes A y (y_0 = 1), equalities B y = 0 and the energy c . y per site.

    Rows of A: for each block its classes, then for a block with identity the means <O_j> and the number 1."""

    def __init__(self, tables, couplings):
        T = tables
        self.T, self.blocks, self.keys, self.most = T, T.blocks, T.keys, T.most
        self.couplings = [Fraction(c) for c in couplings]
        self.unit = int(np.lcm.reduce([c.denominator for c in self.couplings]))
        self.integer = [int(c * self.unit) for c in self.couplings]
        m = len(self.keys)
        rows, mult, kinds = [], [], []
        self.start = [0]
        for b, parts, lone in zip(self.blocks, T.products, T.lone):
            b.factor = b.scale / (max(self.integer)**.5 if b.kind else 1)      # commutators are proportional to the integer couplings
            left, right, _ = b.rep
            A = sp.csr_matrix((b.count, m))
            for (row, key, val), j in zip(parts, self.integer if b.kind else [1]):
                if j:
                    A = A + sp.csr_matrix((float(j) * val * b.factor[left[row]] * b.factor[right[row]], (row, T.place(key))), shape=A.shape)
            rows.append(A); mult.append(b.size)
            if b.identity:
                row, key, val = lone
                rows.append(sp.csr_matrix((val * b.factor[b.lone[row]], (row, T.place(key))), shape=(len(b.lone), m)))
                rows.append(sp.csr_matrix(([1.0], ([0], [0])), shape=(1, m)))
                mult += [2 * b.lone_size, [np.nan]]      # the last weight depends on the momentum grid
            total = b.count + (len(b.lone) + 1 if b.identity else 0)
            kinds.append(np.full(total, b.kind))
            self.start.append(self.start[-1] + total)
        self.A = sp.vstack(rows).tocsr()
        self.A.eliminate_zeros()
        self.mult, self.kinds = np.concatenate(mult), np.concatenate(kinds)
        row = np.concatenate([r for (r, _, _), j in zip(T.rest, self.integer) if j])
        key = np.concatenate([k for (_, k, _), j in zip(T.rest, self.integer) if j])
        val = np.concatenate([v * float(j) for (_, _, v), j in zip(T.rest, self.integer) if j])
        known = np.isin(key, self.keys)
        keep = ~np.isin(row, np.unique(row[~known]))
        self.eq_ids, row = np.unique(row[keep], return_inverse=True)
        self.B = sp.csr_matrix((val[keep], (row, T.place(key[keep]))), shape=(len(self.eq_ids), m))
        self.B.eliminate_zeros()
        self.c = sum(e * j for e, j in zip(T.energy, self.integer)) / self.unit

    def moments(self, z):
        """Adjoint of A for the weights of the classes."""
        return self.A.T @ (self.mult * z)


def distance(a, b):
    return (a[0] - b[0])**2 + (a[1] - b[1])**2


def groups(n, far, near=None, shapes=None):
    """Groups of n sites up to translation with squared distances at most far (and smallest one near, or sorted list in shapes)."""
    R = int(far**.5)
    around = [p for p in itertools.product(range(-R, R + 1), repeat=2) if 0 < distance(p, (0, 0)) <= far and p > (0, 0)]
    out = set()
    for rest in itertools.combinations(around, n - 1):
        s = ((0, 0),) + rest
        d = tuple(sorted(distance(a, b) for a, b in itertools.combinations(s, 2)))
        if d[-1] <= far and (near is None or d[0] == near) and (shapes is None or d in shapes):
            out.add(s)
    return sorted(out)


def pairings(kind, s):
    """All operators of one kind on a group of sites."""
    if kind == 2:
        return [(2, (s[i],) + tuple(x for x in s if x != s[i])) for i in range(3)]
    if kind in (9, 10, 11):
        return [(kind, (s[i], s[j]) + tuple(s[k] for k in range(4) if k not in (i, j))) for i, j in itertools.combinations(range(4), 2)]
    return [(kind, s)]


# Groups of four connected sites, as sorted squared distances: square, L, T, Z.
SQ, L4, T4, Z4 = (1, 1, 1, 1, 2, 2), (1, 1, 1, 2, 4, 5), (1, 1, 1, 2, 2, 4), (1, 1, 1, 2, 2, 5)


def operators(pairs=10, triples=5, fours=(SQ, L4, T4, Z4), chi=2, local=10):
    """Spin 1: sites, pairs, triples with a short bond, groups of four. Spin 0: identity, pairs, chiralities, squares.
    Spin 2: pairs. Ground-state block: spin-0 pairs and chiralities."""
    ops = lambda kind, sets: [o for s in sets for o in pairings(kind, s)]
    return [Block([(0, ((0, 0),))] + ops(1, groups(2, pairs)) + ops(2, groups(3, triples, near=1)) + ops(10, groups(4, 5, shapes=fours))),
            Block([(3, ())] + ops(4, groups(2, pairs)) + ops(5, groups(3, chi)) + ops(9, groups(4, 2, shapes=fours[:1]))),
            Block(ops(6, groups(2, pairs))),
            Block(ops(4, groups(2, local)) + ops(5, groups(3, chi)), kind=1)]


def stationary(triples=9, fives=5):
    """Three-spin and five-spin operators for <[H, A]> = 0, one per symmetry class."""
    out = set()
    def add(t, s):
        out.add(min((t, home(t, [g @ p for p in s])[0]) for g in POINT))
    for s in groups(3, triples):
        add(5, s)
    for s in groups(5, fives):
        for tri in itertools.combinations(s, 3):
            add(8, tri + tuple(x for x in s if x not in tri))
    return sorted(out)
