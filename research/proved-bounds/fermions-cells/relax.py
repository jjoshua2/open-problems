"""Moment relaxation of the Hubbard model with operators on the infinite square lattice.

H = -t sum_<ij>s (c'_is c_js + h.c.) - t' sum_<<ij>>s (c'_is c_js + h.c.) + U sum_i n_iu n_id.

Every operator, product and moment lives on a few sites of the infinite lattice (words.cpp). A Gram entry <O_i' T_r O_j>
is kept if its sites fit into a box of `box` by `box` sites; all other entries are free, so a certificate has no weight
there. The same certificate therefore holds on every periodic or antiperiodic cell whose sides are at least `box`.
"""
import os
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[_name] = "1"
import ctypes
import itertools
import subprocess
import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

HERE = os.path.dirname(os.path.abspath(__file__))
UP, DOWN = 0, 1
MOST = 12                       # operators per word, as in words.cpp
POINT = [(sx, sy, swap) for swap in (0, 1) for sy in (1, -1) for sx in (1, -1)]
CATALAN = [1, 1, 2, 5, 14, 42]


def library(name, *options):
    src, out = os.path.join(HERE, name + ".cpp"), os.path.join(HERE, "build", name + ".so")
    if not os.path.exists(out) or os.path.getmtime(out) < os.path.getmtime(src):
        os.makedirs(os.path.dirname(out), exist_ok=True)
        part = f"{out}.{os.getpid()}"
        subprocess.run(["g++", "-O3", "-march=native", *options, "-shared", "-fPIC", "-o", part, src], check=True)
        os.replace(part, out)
    return ctypes.CDLL(out)


def ptr(a):
    return a.ctypes.data_as(ctypes.c_void_p)


def ballot(pairs):
    """Patterns (first position = lowest bit, 1 = up) in which every prefix has at least as many ups as downs."""
    out = []
    for p in range(1 << 2 * pairs):
        level = np.cumsum([1 if p >> j & 1 else -1 for j in range(2 * pairs)])
        if pairs == 0 or (level.min() >= 0 and level[-1] == 0):
            out.append(p)
    return out


def spin_table(pairs):
    """Components of an invariant tensor of 2*pairs spins 1/2 as integer combinations of the ballot components."""
    n, basis = 2 * pairs, ballot(pairs)
    table = np.zeros((1 << n, len(basis)))
    level = lambda p: 2 * bin(p).count("1") - n
    zero = [p for p in range(1 << n) if level(p) == 0]
    at = {p: i for i, p in enumerate(zero)}
    rows = []
    for p in range(1 << n):
        if level(p) == -2:                  # raising any one spin and adding up gives zero
            row = np.zeros(len(zero))
            for j in range(n):
                if not p >> j & 1:
                    row[at[p | 1 << j]] = 1
            rows.append(row)
    if rows:
        M = np.array(rows)
        free = [at[p] for p in basis]
        rest = [i for i in range(len(zero)) if i not in free]
        X = np.linalg.lstsq(M[:, rest], -M[:, free], rcond=None)[0]
        assert np.allclose(X, np.rint(X)) and not (M[:, rest] @ np.rint(X) + M[:, free]).any()
        for i, x in zip(rest, np.rint(X)):
            table[zero[i]] = x
    for i, p in enumerate(basis):
        table[p] = 0
        table[p, i] = 1
    return table


# Polynomials: lists of (integer, [(x, y, spin, 1 for creation), ...]).
def cre(a, s):
    return (a[0], a[1], s, 1)


def ann(a, s):
    return (a[0], a[1], s, 0)


def mul(p, q):
    return [(a * b, u + v) for a, u in p for b, v in q]


def dagger(p):
    return [(a, [(x, y, s, 1 - d) for x, y, s, d in reversed(u)]) for a, u in p]


def scaled(p, f):
    return [(a * f, u) for a, u in p]


def pair(a, b):
    """Singlet pair of annihilation operators."""
    if a == b:
        return [(1, [ann(a, UP), ann(a, DOWN)])]
    return [(1, [ann(a, UP), ann(b, DOWN)]), (1, [ann(b, UP), ann(a, DOWN)])]


def trio(a, b, m):
    """Triplet pair of annihilation operators; m = 2: both up, 0: the middle component times 2^(1/2), -2: both down."""
    if m:
        s = UP if m > 0 else DOWN
        return [(1, [ann(a, s), ann(b, s)])]
    return [(1, [ann(a, UP), ann(b, DOWN)]), (1, [ann(a, DOWN), ann(b, UP)])]


# One component (the lowest) of every multiplet. PAIRS: which places may be exchanged and the sign this costs.
KINDS = {
    "c": lambda a: [(1, [ann(a, UP)])],
    "s": lambda a, b, c: mul([(1, [cre(a, DOWN)])], pair(b, c)),
    "t": lambda a, b, c: mul([(2, [cre(a, UP)])], trio(b, c, 2)) + mul([(1, [cre(a, DOWN)])], trio(b, c, 0)),
    "q": lambda a, b, c: mul([(1, [cre(a, DOWN)])], trio(b, c, 2)),
    "P": lambda a, b: pair(a, b),
    "T": lambda a, b: trio(a, b, 2),
    "E": lambda a, b: [(1, [cre(a, UP), ann(b, UP)]), (1, [cre(a, DOWN), ann(b, DOWN)])],
    "V": lambda a, b: [(1, [cre(a, DOWN), ann(b, UP)])],
    # operators of five to eight fermions on two sites; "a, a" is a full pair on one site
    "s5": lambda x, y, a, b: mul(dagger(pair(x, y)), mul(pair(a, a), [(1, [ann(b, UP)])])),
    "t5": lambda x, y, a, b: mul(dagger(trio(x, y, 0)), mul(pair(a, a), [(1, [ann(b, UP)])]))
        + scaled(mul(dagger(trio(x, y, -2)), mul(pair(a, a), [(1, [ann(b, DOWN)])])), 2),
    "q5": lambda x, y, a, b: mul(dagger(trio(x, y, -2)), mul(pair(a, a), [(1, [ann(b, UP)])])),
    "s7": lambda a, b, x, y: mul(dagger(pair(a, a)), mul([(1, [cre(b, DOWN)])], mul(pair(x, x), pair(y, y)))),
    "E6": lambda a, b, c, d: mul(dagger(pair(a, a)), mul(KINDS["E"](b, d), pair(c, c))),
    "V6": lambda a, b, c, d: mul(dagger(pair(a, a)), mul(KINDS["V"](b, d), pair(c, c))),
    "N8": lambda a, b: mul(mul(dagger(pair(a, a)), dagger(pair(b, b))), mul(pair(a, a), pair(b, b))),
    "P4": lambda x, a, b: mul(KINDS["E"](x, b), pair(a, a)),
    "T4": lambda x, a, b: mul(KINDS["V"](x, b), pair(a, a)),
    "P6": lambda x, y, a, b: mul(dagger(pair(x, y)), mul(pair(a, a), pair(b, b))),
    "T6": lambda x, y, a, b: mul(dagger(trio(x, y, -2)), mul(pair(a, a), pair(b, b))),
    "PP": lambda a, c, b, d: mul(dagger(pair(a, c)), pair(b, d)),
    "TT": lambda a, c, b, d: mul(dagger(trio(a, c, 2)), scaled(trio(b, d, 2), 2)) + mul(dagger(trio(a, c, -2)), scaled(trio(b, d, -2), 2))
        + mul(dagger(trio(a, c, 0)), trio(b, d, 0)),
    "PT": lambda a, c, b, d: mul(dagger(pair(a, c)), trio(b, d, 2)),
    "TP": lambda a, c, b, d: mul(dagger(trio(a, c, -2)), pair(b, d)),
    "TV": lambda a, c, b, d: mul(dagger(trio(a, c, -2)), trio(b, d, 0)) + mul(dagger(trio(a, c, 0)), trio(b, d, 2)),
    "TQ": lambda a, c, b, d: mul(dagger(trio(a, c, -2)), trio(b, d, 2)),
    # five fermions on three sites: an up electron leaves r, dressed by the spin singlets c'_a c_p and c'_b c_q
    "w": lambda a, b, p, q, r: [(1, [cre(a, s), cre(b, t), ann(q, t), ann(p, s), ann(r, UP)]) for s in (UP, DOWN) for t in (UP, DOWN)],
}
PAIRS = {"s": [(1, 1)], "t": [(1, -1)], "q": [(1, -1)], "P": [(0, 1)], "T": [(0, -1)], "PP": [(0, 1), (2, 1)], "TT": [(0, -1), (2, -1)],
         "PT": [(0, 1), (2, -1)], "TP": [(0, -1), (2, 1)], "TV": [(0, -1), (2, -1)], "TQ": [(0, -1), (2, -1)],
         "s5": [(0, 1)], "t5": [(0, -1)], "q5": [(0, -1)], "s7": [(2, 1)], "N8": [(0, 1)], "P6": [(0, 1), (2, 1)], "T6": [(0, -1), (2, 1)]}
# places whose site must differ from the next one
APART = {"s5": [2], "t5": [2], "q5": [2], "s7": [0, 2], "E6": [0, 2], "V6": [0, 2], "N8": [0], "P4": [1], "T4": [1], "P6": [2], "T6": [2]}
SMALL, LARGE = ("c", "E", "V", "P", "T"), ("w", *APART)


def canonical(kind, s):
    """Standard order of the sites and the sign it costs."""
    if kind == "w":                 # the two singlets commute
        a, b, p, q, r = s
        if a == b:
            p, q = sorted((p, q))
        return ((a, b, p, q, r) if a <= b else (b, a, q, p, r)), 1
    s, sign = list(s), 1
    for i, z in PAIRS.get(kind, []):
        if s[i] > s[i + 1]:
            s[i], s[i + 1] = s[i + 1], s[i]
            sign *= z
    return tuple(s), sign


def move(g, a):
    x, y = (a[1], a[0]) if g[2] else a
    return g[0] * x, g[1] * y


def shift(s, r):
    return tuple((x + r[0], y + r[1]) for x, y in s)


def exact(sites, kinds):
    """All operators of these kinds that touch every one of the given sites and no other."""
    out = []
    for kind in kinds:
        n = KINDS[kind].__code__.co_argcount
        for s in itertools.product(sites, repeat=n):
            if set(s) == set(sites) and canonical(kind, s) == (s, 1) and not any(z < 0 and s[i] == s[i + 1] for i, z in PAIRS.get(kind, [])) \
                    and all(s[i] != s[i + 1] for i in APART.get(kind, [])):
                out.append((kind, s))
    return out


def triangles(types):
    """The kind "w" on three sites h, a, b with (|a-h|^2, |b-h|^2, |a-b|^2) in the list, in either order of a and b. Of the six ways to give
    the partners p, q, r the places a, b, h one is left out, (b, a, h): the alternating sum of all six vanishes for spins 1/2."""
    dist = lambda a, b: (a[0] - b[0])**2 + (a[1] - b[1])**2
    want = {t for a, b, c in types for t in ((a, b, c), (b, a, c))}
    out = []
    for s in shapes(3, max(max(t) for t in types)):
        for h in s:
            a, b = (x for x in s if x != h)
            if (dist(a, h), dist(b, h), dist(a, b)) in want:
                out += [("w", canonical("w", (a, b, *p))[0]) for p in itertools.permutations((a, b, h)) if p != (b, a, h)]
    return out


def plaquette(have, size=(2, 2), most=4):
    """More operators of the kind "w", with all five places anywhere on a patch of sites (touching `most` of them at most): whole orbits under
    the eight operations of the square, as long as they add something independent to the five-fermion operators `have` and those chosen before."""
    patch = [(x, y) for x in range(size[0]) for y in range(size[1])]
    inside = lambda s: {shift(s, r) for r in itertools.product(range(-max(size), max(size) + 1), repeat=2) if set(shift(s, r)) <= set(patch)}
    basis = []                                                  # rows in echelon form, as {monomial: number}, over a large prime
    prime = 2**61 - 1
    def vector(kind, s):
        v = {}
        for a, u in KINDS[kind](*s):
            up, sign = list(u), 1
            for group in (0, 1):                                # creation operators first, each group in order
                i, j = (0, 2) if group == 0 else (2, len(up))
                part = up[i:j]
                for x in range(len(part)):
                    for y in range(len(part) - 1 - x):
                        if part[y] > part[y + 1]:
                            part[y], part[y + 1] = part[y + 1], part[y]; sign = -sign
                if len(set(part)) < len(part):
                    sign = 0
                up[i:j] = part
            if sign:
                v[tuple(up)] = (v.get(tuple(up), 0) + a * sign) % prime
        return {k: x for k, x in v.items() if x}
    def insert(v):
        for lead, w in basis:
            if lead in v:
                f = v[lead]
                for k, x in w.items():
                    z = (v.get(k, 0) - f * x) % prime
                    if z: v[k] = z
                    else: v.pop(k, None)
        if not v:
            return False
        lead = next(iter(v)); f = pow(v[lead], prime - 2, prime)
        basis.append((lead, {k: x * f % prime for k, x in v.items()}))
        return True
    for kind, s in have:
        if kind in ("w", "s5", "t5"):
            for m in inside(s):
                insert(vector(kind, m))
    home = lambda s: canonical("w", shift(s, tuple(-c for c in min(s))))[0]
    out, seen = [], {home(s) for kind, s in have if kind == "w"}
    ops = [g for g in itertools.product((1, -1), (1, -1), (False, True))]
    for s in sorted(itertools.product(patch, repeat=5), key=lambda s: (len(set(s)), s)):
        if len(set(s)) < 3 or len(set(s)) > most or home(s) in seen or not vector("w", s):
            continue
        orbit = {home(tuple(move(g, a) for a in s)) for g in ops}
        seen |= orbit
        gain = [insert(vector("w", m)) for o in sorted(orbit) for m in sorted(inside(o))]
        if any(gain):
            out += [("w", o) for o in sorted(orbit)]
    return out


def shapes(n, far, near=None):
    """Sets of n sites up to translations with largest squared distance `far` at most; near: they hang together by such steps."""
    reach = int(far**.5) + 1
    box = [(x, y) for x in range(0, reach + 1) for y in range(-reach, reach + 1) if (x, y) > (0, 0)]
    dist = lambda a, b: (a[0] - b[0])**2 + (a[1] - b[1])**2
    out = []
    for rest in itertools.combinations(box, n - 1):
        s = ((0, 0),) + rest
        if any(dist(a, b) > far for a, b in itertools.combinations(s, 2)):
            continue
        if near is not None:
            seen, todo = {s[0]}, [s[0]]
            while todo:
                a = todo.pop()
                for b in s:
                    if b not in seen and dist(a, b) <= near:
                        seen.add(b); todo.append(b)
            if len(seen) < n:
                continue
        out.append(s)
    return out


class Block:
    """Operators of one charge and spin, modulo translations, with their images under the lattice symmetries.

    dag: use O' instead of O. odd: the operators change the particle number by an odd amount.
    boxes: sides of the box for the sites of two operators, by the sum of their classes: 0 for one or two fermions,
    1 for three or four, 2 for more.
    one: at zero momentum the identity is added to the operators, as row and column 0.
    ground: the block of <O_i' [H, O_j]> = <O_i' (H - E0) O_j> instead, for operators that conserve the particle numbers."""

    def __init__(self, name, ops, boxes, dag=False, one=False, side=0, ground=False):
        self.name, self.dag, self.boxes, self.one, self.side, self.ground = name, dag, boxes, one, side, ground
        self.group = POINT if not side or side[0] == side[1] else POINT[:4]
        self.ops, self.find = [], {}
        for kind, s in ops:
            s, _, _ = self.standard(kind, s)
            if (kind, s) not in self.find:
                self.find[kind, s] = len(self.ops)
                self.ops.append((kind, s))
        self.n = len(self.ops)
        self.odd = self.ops[0][0][0] in "cstq"
        self.polys = [dagger(KINDS[k](*s)) if dag else KINDS[k](*s) for k, s in self.ops]
        self.large = np.array([0 if k in SMALL else 2 if k in LARGE else 1 for k, _ in self.ops])
        self.scale = np.ones(self.n)
        self.symmetry()
        self.entries()

    def standard(self, kind, s):
        """Standard translate of an operator, where it was moved from, and the sign of sorting its sites."""
        s, z = canonical(kind, s)
        if not self.side:
            r = min(s)
            return shift(s, (-r[0], -r[1])), r, z
        best = None
        for r in s:
            q, y = canonical(kind, [((a - r[0]) % self.side[0], (b - r[1]) % self.side[1]) for a, b in s])
            if best is None or q < best[0]:
                best = q, (r[0] % self.side[0], r[1] % self.side[1]), z * y
        return best

    def symmetry(self):
        n = self.n
        m = len(self.group)
        self.to = np.zeros((m, n), int); self.by = np.zeros((m, n, 2), int); self.sg = np.zeros((m, n), int)
        for a, g in enumerate(self.group):
            for i, (kind, s) in enumerate(self.ops):
                q, r, z = self.standard(kind, [move(g, p) for p in s])
                self.to[a, i], self.by[a, i], self.sg[a, i] = self.find[kind, q], r, z
        # on a cell a translation by half its side can map a pair to itself, up to a sign
        self.own, self.osign = np.zeros((n, 2), int), np.ones(n, int)
        for i, (kind, s) in enumerate(self.ops):
            for r in s if self.side else ():
                q, z = canonical(kind, [((a - r[0]) % self.side[0], (b - r[1]) % self.side[1]) for a, b in s])
                if q == s and r != (0, 0):
                    self.own[i], self.osign[i] = r, z

    def entries(self):
        """Entries (i, j, r) whose sites fit into the box, one representative of each symmetry class, and the map to them."""
        n, w, L = self.n, max(self.boxes) - 1, self.side
        self.shifts = np.array(list(itertools.product(range(L[0]), range(L[1])) if L else itertools.product(range(-w, w + 1), repeat=2)))
        most = max(len(s) for _, s in self.ops)
        sites = np.array([[s[min(a, len(s) - 1)] for a in range(most)] for _, s in self.ops])
        side = np.array(list(self.boxes) + [self.boxes[-1]] * 4)[self.large[:, None] + self.large[None]]
        keep = []
        for i in range(n):
            both = np.concatenate([np.broadcast_to(sites[i], (n, len(self.shifts), most, 2)), sites[:, None] + self.shifts[None, :, None]], axis=2)
            if L:                                 # smallest interval on the ring
                both = np.sort(both % np.array(L), axis=2)
                wide = np.array(L) - np.maximum(np.diff(both, axis=2).max(axis=2), both[:, :, 0] + np.array(L) - both[:, :, -1]) + 1
            else:
                wide = both.max(axis=2) - both.min(axis=2) + 1
            keep.append((wide <= side[i][:, None, None]).all(axis=-1))
        I, J, K = np.nonzero(np.array(keep))
        r = self.shifts[K]
        code = lambda i, j, r: ((i * n + j) * 64 + (r[:, 0] % L[0] if L else r[:, 0] + 32)) * 64 + (r[:, 1] % L[1] if L else r[:, 1] + 32)
        best, sign = np.full(len(I), np.iinfo(np.int64).max), np.zeros(len(I), int)
        for a, g in enumerate(self.group):
            q = r[:, ::-1] if g[2] else r
            q = q * [g[0], g[1]] + self.by[a, J] - self.by[a, I]
            i, j = self.to[a, I], self.to[a, J]
            for u, v in itertools.product((0, 1), repeat=2) if self.own.any() else [(0, 0)]:
                p = q + v * self.own[j] - u * self.own[i]
                z = self.sg[a, I] * self.sg[a, J] * np.where(v, self.osign[j], 1) * np.where(u, self.osign[i], 1)
                for c in (code(i, j, p), code(j, i, -p)):
                    less, same = c < best, (c == best) & (z != sign)
                    sign = np.where(less, z, np.where(same, 0, sign))      # equal to minus itself: the entry is zero
                    best = np.minimum(best, c)
        names, self.gather = np.unique(best, return_inverse=True)
        self.sign, self.place = sign, (I * n + J) * len(self.shifts) + K
        c = names
        ry, c = c % 64 - (0 if L else 32), c // 64
        rx, c = c % 64 - (0 if L else 32), c // 64
        self.rows = c // n, c % n, np.stack([rx, ry], axis=1)
        self.kept, self.middle = len(names), np.zeros(n)
        self.count = np.concatenate([np.bincount(self.gather, abs(sign), minlength=len(names)), [1.0] + [2.0] * n if self.one else []])

    def momenta(self, grid):
        """One momentum of each star of a square grid, its weight, and a basis in which the block is real."""
        star, size = {}, (grid, grid) if isinstance(grid, int) else tuple(grid)
        for k in itertools.product(*map(range, size)):
            star.setdefault(min(tuple(x % s for x, s in zip(move(g, k), size)) for g in self.group), []).append(k)
        self.k = np.array(sorted(star)) / size
        self.star = np.array([len(star[k]) for k in sorted(star)]) / (size[0] * size[1])
        if self.one:
            self.count[self.kept] = self.star[0]
        self.size = np.where(self.count > 0, self.count, 1)
        self.phase = self.phases(self.k)
        self.real = self.basis(self.k)
        a, b, alpha, beta = self.real                    # the same matrices by rows: at most two entries each
        columns = [[(c, alpha[:, c]) for c in np.nonzero(a == i)[0]] + [(c, beta[:, c]) for c in np.nonzero((b == i) & (a != b))[0]] for i in range(self.n)]
        columns = [(x * 2 if len(x) == 1 else x) for x in columns]
        self.back = (np.array([x[0][0] for x in columns]), np.array([x[1][0] for x in columns]), np.array([x[0][1] for x in columns]).T,
                     np.array([x[1][1] * (x[0][0] != x[1][0]) for x in columns]).T)
        self.table = None
        self.turn = [None if self.one or self.n < 50 else self.mirror(k, a, b, alpha[i], beta[i]) for i, k in enumerate(self.k)]

    def mirror(self, k, a, b, alpha, beta):
        """If a mirror keeps the momentum k: an orthogonal matrix that splits the real block into an even and an odd part, the number of
        even columns, and for each column one operator that it contains."""
        for m, g in enumerate(self.group):
            if g not in [(-1, 1, 0), (1, -1, 0), (1, 1, 1), (-1, -1, 1)]:
                continue
            gk = np.array([k[1], k[0]] if g[2] else k) * [g[0], g[1]]
            if abs(gk - k - np.rint(gk - k)).max() > 1e-12:
                continue
            n, c = self.n, np.arange(self.n)
            W = sp.csr_matrix((np.concatenate([alpha, beta]), (np.concatenate([a, b]), np.concatenate([c, c]))), shape=(n, n))
            U = sp.csr_matrix((self.sg[m] * np.exp(-2j * np.pi * (self.by[m] @ gk)), (self.to[m], c)), shape=(n, n))
            R = (W.conj().T @ U @ W).tocsr()
            assert abs(R.imag).max() < 1e-12
            R = R.real.tocsr()
            assert abs(R - R.T).max() < 1e-12 and abs(R @ R - sp.identity(n)).max() < 1e-12
            R.data[abs(R.data) < 1e-9] = 0
            R.eliminate_zeros()
            _, label = connected_components(R)
            order = np.argsort(label, kind="stable")
            even, odd = [], []
            for part in np.split(order, np.nonzero(np.diff(label[order]))[0] + 1):
                w, v = np.linalg.eigh(R[part][:, part].toarray())
                for x, y in zip(w, v.T):
                    (even if x > 0 else odd).append((part, y))
            both = even + odd
            Q = sp.csr_matrix((np.concatenate([y for _, y in both]), (np.concatenate([p for p, _ in both]), np.repeat(c, [len(p) for p, _ in both]))), shape=(n, n))
            return Q, Q.T.tocsr(), len(even), a[[p[0] for p, _ in both]]
        return None

    def phases(self, k):
        return np.exp(2j * np.pi * (self.shifts @ np.asarray(k).T))

    def basis(self, k):
        """Columns alpha e_a + beta e_b, one set per momentum, that turn Hermitian blocks with inversion into real ones."""
        g = POINT.index((-1, -1, 0))
        f = np.conj(self.sg[g] * np.exp(2j * np.pi * (np.asarray(k) @ self.by[g].T)))
        a, b, alpha, beta = [], [], [], []
        for i, j in enumerate(self.to[g]):
            if j == i:
                a += [i]; b += [i]; alpha += [np.sqrt(f[:, i] + 0j)]; beta += [0 * f[:, i]]
            elif j > i:
                a += [i, i]; b += [j, j]
                alpha += [np.full(len(k), 2**-.5 + 0j), np.full(len(k), 1j * 2**-.5)]; beta += [f[:, i] * 2**-.5, -1j * f[:, i] * 2**-.5]
        assert len(a) == self.n
        return np.array(a), np.array(b), np.array(alpha).T, np.array(beta).T

    def lattice(self, v):
        """All kept entries [i, j, shift] from their representatives."""
        full = np.zeros(self.n * self.n * len(self.shifts))
        full[self.place] = v[self.gather] * self.sign
        return full.reshape(self.n, self.n, -1)

    def interpolate(self, X, coarse, fine):
        """Trigonometric interpolation of Gram matrices from one grid of momenta to another one; a starting point for the search only."""
        n, L = self.n, coarse
        self.momenta(coarse)
        a, b, alpha, beta = self.real
        rows, zero = np.arange(n), X[-1]
        if self.one:
            X = [zero[1:, 1:], *X[:-1]]
        X, real = iter(X), np.zeros((n, n, L, L), complex)
        for m, k in enumerate(self.k):
            if self.turn[m]:
                Q, _, e, _ = self.turn[m]
                x = np.zeros((n, n))
                x[:e, :e], x[e:, e:] = next(X), next(X)
                x = Q @ (Q @ x).T
            else:
                x = next(X)
            W = sp.csr_matrix((np.concatenate([alpha[m], beta[m]]), (np.concatenate([a, b]), np.concatenate([rows, rows]))), shape=(n, n))
            G = (W.conj() @ (W @ x).T).T                                    # W x W'
            seen = set()
            for g, p in enumerate(POINT):
                gk = np.array([k[1], k[0]] if p[2] else k) * [p[0], p[1]]
                at = tuple(np.rint(gk * L).astype(int) % L)
                if at in seen:
                    continue
                seen.add(at)
                f = self.sg[g] * np.exp(-2j * np.pi * (self.by[g] @ gk))    # G(gk) = U G(k) U', U = f at (to_j, j)
                H = np.empty((n, n), complex)
                H[np.ix_(self.to[g], self.to[g])] = f[:, None] * G * f.conj()
                real[:, :, at[0], at[1]] = H
        real = np.fft.fft2(real, axes=(2, 3)).real / L**2
        middle = np.array([np.mean([p for p in s], axis=0) for _, s in self.ops])
        delta = middle[None] - middle[:, None]                             # shifts are taken so that the operators are as close as possible
        r = np.arange(L)
        near = [((r + delta[:, :, c, None] + L / 2) % L - L / 2 - delta[:, :, c, None]) for c in (0, 1)]
        self.momenta(fine)
        a, b, alpha, beta = self.real
        out = []
        for m, k in enumerate(self.k):
            G = np.einsum("ijxy,ijx,ijy->ij", real, np.exp(2j * np.pi * k[0] * near[0]), np.exp(2j * np.pi * k[1] * near[1]), optimize=True)
            W = sp.csr_matrix((np.concatenate([alpha[m], beta[m]]), (np.concatenate([a, b]), np.concatenate([rows, rows]))), shape=(n, n))
            x = (W.conj().T @ (W.T @ G.T).T).real
            x = (x + x.T) / 2
            if self.turn[m]:
                _, Q, e, _ = self.turn[m]
                x = Q @ (Q @ x).T
                out += [x[:e, :e], x[e:, e:]]
            else:
                out.append(x)
        if self.one:
            x = np.zeros((n + 1, n + 1))
            x[1:, 1:], x[0, 0] = out[0], zero[0, 0]
            x[0, 1:] = x[1:, 0] = zero[0, 1:] * fine / coarse
            out = [*out[1:], x]
        return out

    def arrays(self):
        """Arguments of the routines in fourier.cpp."""
        if self.table is None:
            assert len(self.shifts) <= 600 and (np.diff(self.place) > 0).all()
            pair, K = np.divmod(self.place, len(self.shifts))
            upper = pair // self.n <= pair % self.n
            begin = np.searchsorted(pair[upper], np.arange(self.n**2 + 1))
            a, b, alpha, beta = self.real
            split = lambda z: np.ascontiguousarray(np.concatenate([z.T.real, z.T.imag]))
            self.table = [np.ascontiguousarray(x) for x in (begin.astype(np.int64), K[upper].astype(np.uint16), self.gather[upper].astype(np.int32), self.sign[upper].astype(np.int8),
                          self.phase.real, self.phase.imag, a.astype(np.int64), b.astype(np.int64), split(alpha), split(beta), self.star)]
            self.lib = library("fourier", "-ffast-math")
        return self.table

    def matrices(self, v):
        """Gram matrices, one or two (even and odd under a mirror) for each momentum; with the identity: zero momentum comes last."""
        *entries, a, b, alpha, beta, _ = (ptr(x) for x in self.arrays())
        g, v = np.empty((len(self.k), self.n, self.n)), np.ascontiguousarray(v, float)
        self.lib.forward(self.n, len(self.k), *entries[:4], ptr(v), *entries[4:], a, b, alpha, beta, ptr(g))
        if not self.one:
            out = []
            for x, t in zip(g, self.turn):
                if t:
                    x = t[1] @ (t[1] @ x).T
                    out += [x[:t[2], :t[2]], x[t[2]:, t[2]:]]
                else:
                    out.append(x)
            return out
        a, b, alpha, beta = self.real
        zero, mean = np.zeros((1, self.n + 1, self.n + 1)), v[self.kept + 1:] * self.star[0]**-.5
        zero[0, 1:, 1:] = g[0]
        zero[0, 0, 0] = v[self.kept]
        zero[0, 0, 1:] = zero[0, 1:, 0] = (mean[a] * alpha[0].conj() + mean[b] * beta[0].conj()).real
        return [*g[1:], zero[0]]

    def collect(self, X):
        """Adjoint of `matrices`."""
        if self.one:
            zero, X = X[-1], np.stack([X[-1][1:, 1:], *X[:-1]])
        else:
            X, stack = iter(X), np.zeros((len(self.k), self.n, self.n))
            for x, t in zip(stack, self.turn):
                if t:
                    x[:t[2], :t[2]], x[t[2]:, t[2]:] = next(X), next(X)
                    x[:] = t[0] @ (t[0] @ x).T
                else:
                    x[:] = next(X)
            X = stack
        *entries, a, b, alpha, beta, star = (ptr(x) for x in self.arrays())
        out = np.zeros(self.kept)
        self.lib.backward(self.n, len(self.k), *entries[:4], ptr(np.ascontiguousarray(X)), *entries[4:], a, b, alpha, beta, star, ptr(out))
        if self.one:
            p, q, u, v = self.back
            row = (zero[0, 1:] + zero[1:, 0]) * self.star[0]**.5
            out = np.concatenate([out, [zero[0, 0] * self.star[0]], (row[p] * u[0].conj() + row[q] * v[0].conj()).real])
        return out

    def shapes(self):
        """For each matrix its size, the weight of its momentum, and for each row an operator that it contains (-1: the identity)."""
        own = self.real[0]
        if self.one:
            return [(self.n, x, own) for x in self.star[1:]] + [(self.n + 1, 1.0, np.concatenate([[-1], own]))]
        out = []
        for x, t in zip(self.star, self.turn):
            out += [(t[2], x, t[3][:t[2]]), (self.n - t[2], x, t[3][t[2]:])] if t else [(self.n, x, own)]
        return out


class Words:
    """Expands products of polynomials in basis moments. side: a square cell, or 0 for the infinite lattice."""

    def __init__(self, side=0):       # side: 0 or the two sides of a cell
        self.lib = library("words")
        self.lib.words_run.restype = self.lib.words_count.restype = ctypes.c_int64
        t = np.concatenate([spin_table(m).ravel() for m in range(len(CATALAN))])
        self.lib.words_reset(ptr(t), *(side or (0, 0)))

    def expand(self, left, right, shifts, polys):
        start = np.concatenate([[0], np.cumsum([len(p) for p in polys])]).astype(np.int32)
        words = [w for p in polys for w in p]
        coef = np.array([a for a, _ in words], dtype=np.int32)
        length = np.array([len(u) for _, u in words], dtype=np.int32)
        ops = np.zeros((len(words), MOST, 4), dtype=np.int8)
        for i, (_, u) in enumerate(words):
            for j, o in enumerate(u):
                ops[i, j] = o
        left, right, shifts = (np.ascontiguousarray(x, dtype=np.int32) for x in (left, right, shifts))
        cap = 64 * len(left) + 1000
        while True:
            row, key, val = np.empty(cap, np.int64), np.empty(cap, np.int32), np.empty(cap)
            m = self.lib.words_run(ctypes.c_int64(len(left)), ptr(left), ptr(right), ptr(shifts), ptr(start), ptr(coef), ptr(length), ptr(ops),
                                   ctypes.c_int64(cap), ptr(row), ptr(key), ptr(val))
            if m >= 0:
                return row[:m], key[:m], val[:m]
            cap *= 4

    def mean(self, polys):
        """Means of single polynomials."""
        n = len(polys)
        return self.expand(np.full(n, n), np.arange(n), np.zeros((n, 2), int), polys + [[(1, [])]])

    def still(self, which, part):
        """Means of [H_part, X] for basis moments X in terms of the known moments (key -1: not known)."""
        which = np.ascontiguousarray(which, dtype=np.int32)
        self.lib.words_still.restype = ctypes.c_int64
        cap = 200 * len(which) + 1000
        while True:
            row, key, val = np.empty(cap, np.int64), np.empty(cap, np.int32), np.empty(cap)
            m = self.lib.words_still(ctypes.c_int64(len(which)), ptr(which), part, ctypes.c_int64(cap), ptr(row), ptr(key), ptr(val))
            if m >= 0:
                return row[:m], key[:m], val[:m]
            cap *= 4

    def names(self):
        out = np.empty((self.lib.words_count(), 33), np.int32)
        self.lib.words_names(ptr(out))
        return out


def hopping(sites, bonds):
    """Terms -(c'_as c_bs + h.c.) of all bonds that touch the given sites."""
    out, seen = [], set()
    for a in sites:
        for e in bonds:
            b = (a[0] + e[0], a[1] + e[1])
            if (min(a, b), max(a, b)) not in seen:
                seen.add((min(a, b), max(a, b)))
                out += [(-1, [cre(p, s), ann(q, s)]) for p, q in ((a, b), (b, a)) for s in (UP, DOWN)]
    return out


NEAR = [(1, 0), (-1, 0), (0, 1), (0, -1)]
DIAGONAL = [(1, 1), (-1, 1), (1, -1), (-1, -1)]


def hamiltonian(sites, part):
    """The part of H (0: hopping, 1: diagonal hopping, 2: repulsion) that does not commute with operators on these sites."""
    if part < 2:
        return hopping(sites, [NEAR, DIAGONAL][part])
    return [(1, [cre(a, UP), ann(a, UP), cre(a, DOWN), ann(a, DOWN)]) for a in sites]


def normal(p):
    """Collects equal words after moving creation operators to the left and sorting each kind."""
    out, todo = {}, [(a, tuple(u)) for a, u in p]
    while todo:
        a, u = todo.pop()
        for i in range(len(u) - 1):
            x, y = u[i], u[i + 1]
            if y[3] > x[3] or (x[3] == y[3] and x > y):
                todo.append((-a, u[:i] + (y, x) + u[i + 2:]))
                if y[3] > x[3] and x[:3] == y[:3]:
                    todo.append((a, u[:i] + u[i + 2:]))
                break
            if x == y:
                break
        else:
            out[u] = out.get(u, 0) + a
    return [(a, list(u)) for u, a in out.items() if a]


def commutator(p, part):
    """[H, p] for one part of H, with each word written out."""
    out = []
    for a, u in p:
        for b, h in hamiltonian(sorted({o[:2] for o in u}), part):
            out += [(a * b, h + u), (-a * b, u + h)]
    return out


class Relaxation:
    """Matrices G(y) = sum_m y_m A_m, equalities B y = 0 and the energy c.y per site; y_0 = 1 and |y_m| <= 1.

    couplings = (t, t', U); density: electrons per site. grid: momenta used in the search."""

    def __init__(self, blocks, stationary, couplings, density, grid, log=print, chosen=None, numbers=False):
        self.blocks, self.couplings, self.density = blocks, couplings, density
        side = blocks[0].side
        assert (side == tuple(grid)) if side else grid >= 2 * max(max(b.boxes) for b in blocks) - 1
        self.words = Words(side)
        table = []
        for b in blocks:
            b.momenta(grid)
            i, j, r = b.rows
            if b.ground:                    # half of <O_i' [H, O_j]> + <[H, O_i]' O_j>, one part of H at a time
                parts = []
                for part in range(3):
                    if couplings[part]:
                        moved = [normal(commutator(p, part)) for p in b.polys]
                        for left, right in ((i, j + b.n), (i + b.n, j)):
                            row, key, val = self.words.expand(left, right, r, b.polys + moved)
                            parts.append((row, key, val * couplings[part] / 2))
                row, key, val = (np.concatenate(x) for x in zip(*parts))
            else:
                row, key, val = self.words.expand(i, j, r, b.polys)
            if b.one:
                more = self.words.mean(b.polys)
                row, key = np.concatenate([row, [b.kept], more[0] + b.kept + 1]), np.concatenate([key, [0], more[1]])
                val = np.concatenate([val, [1.0], more[2]])
            table.append((row, key, val))
            assert (key >= 0).all()
            log(f"{b.name}: {b.n} operators, {len(i)} entries, {self.words.lib.words_count()} moments", flush=True)
        known = self.words.lib.words_count()
        site, x, y = (0, 0), (1, 0), (1, 1)
        energy = [scaled(KINDS["E"](site, x) + KINDS["E"](site, (0, 1)), -2), scaled(KINDS["E"](site, y), -4), hamiltonian([site], 2)]   # two bonds of each kind per site
        rows, keys, vals = self.words.mean(energy + [KINDS["E"](site, site)])
        assert keys.max() < known
        dense = np.zeros((4, known))
        dense[rows, keys] = vals
        self.c = sum(v * e for v, e in zip(couplings, dense))
        B = [dense[3] - density * np.eye(1, known)[0]]
        if side:                            # fixed particle number: sum_r <E_rr E_0a> = N <E_0a>
            cells = list(itertools.product(*map(range, side)))
            volume = side[0] * side[1]
            to = [a for a in cells if a in {min(tuple(x % s for x, s in zip(move(g, a), side)) for g in blocks[0].group) for a in cells}]
            row, key, val = self.words.mean([mul(KINDS["E"](r, r), KINDS["E"](site, a)) for a in to for r in cells])
            line = row // len(cells)
            good = ~np.isin(np.arange(len(to)), np.unique(line[key >= known]))       # sums over pairs that no block contains are left out
            ok = good[line]
            total = sp.csr_matrix((val[ok], (line[ok], key[ok])), shape=(len(to), known)).toarray()
            row, key, val = self.words.mean([KINDS["E"](site, a) for a in to])
            ok = good[row]
            total[row[ok], key[ok]] -= val[ok] * round(density * volume)
            log(f"fixed number: {good.sum()} of {len(to)} equations")
            B += list(total[good])
        if isinstance(stationary, int):     # all known moments with at most this many creation operators
            creators = self.words.names()[:known, 2:32:4].sum(axis=1)
            which = np.nonzero((creators > 0) & (creators <= stationary))[0]
            parts = [(*self.words.still(which, part), couplings[part]) for part in range(3) if couplings[part]]
            row, key, val = (np.concatenate(x) for x in zip(*((r, k, v * f) for r, k, v, f in parts)))
            keep = ~np.isin(row, np.unique(row[(key < 0) | (key >= known)]))
            M = sp.csr_matrix((val[keep], (row[keep], key[keep])), shape=(len(which), known))
            M.eliminate_zeros()
            M = M[np.diff(M.indptr) > 0]
            log(f"stationarity: {len(which)} products, {M.shape[0]} closed conditions", flush=True)
            B = sp.vstack([sp.csr_matrix(np.array(B)), M]).tocsr()
        elif stationary:
            polys, coef = [], []
            for p in stationary:
                for part in range(3):
                    if couplings[part]:
                        polys.append(commutator(p, part)); coef.append(couplings[part])
            row, key, val = self.words.mean(polys)
            per = len(polys) // len(stationary)
            val, row = val * np.array(coef)[row], row // per
            bad = np.unique(row[(key < 0) | (key >= known)])
            keep = ~np.isin(row, bad)
            M = sp.csr_matrix((val[keep], (row[keep], key[keep])), shape=(len(stationary), known))
            M.eliminate_zeros()
            M = M[np.diff(M.indptr) > 0]
            B = sp.vstack([sp.csr_matrix(np.array(B)), M]).tocsr()
        self.A = [sp.csr_matrix((v, (r, k)), shape=(len(b.count), known)) for b, (r, k, v) in zip(blocks, table)]
        if numbers:
            more = [self.number(a, b, None if numbers is True else numbers) for a, b in enumerate(blocks) if b.name in ("h", "h+")]
            log(f"number rows: {[m.shape[0] for m in more]}", flush=True)
            B = sp.vstack([sp.csr_matrix(np.array(B)) if isinstance(B, list) else B, *more]).tocsr()
        # which independent rows are taken can depend on rounding, so a certificate names those that it uses
        B = sp.csr_matrix(B)
        self.rows = independent(B) if chosen is None else np.arange(B.shape[0]) if isinstance(chosen, str) else np.asarray(chosen)      # "all": for tests
        self.B = B[self.rows]
        log(f"{known} moments, {self.B.shape[0]} equalities", flush=True)

    def number(self, a, b, reach=None):
        """Rows for <O_i' T_r (N c_0 - (number of electrons) c_0)> = 0 (block h) or the same with the adjoint operators (h+): on a cell the sum of
        n_d c_0 over all sites d is N - 1 times c_0. Every product is an entry of the block, because all distances are kept.
        reach: only those with r and the sites of O_i up to this distance along each side."""
        L, n, S = b.side, b.n, len(b.shifts)
        c = b.find["c", ((0, 0),)]
        place = np.full(n * n * S, -1)
        place[b.place] = np.arange(len(b.place))
        parts = []                                              # n_d c_0 = sum of f T_shift O_j
        for d in itertools.product(*map(range, L)):
            goal = dict((tuple(u), x) for x, u in normal(mul([(1, [cre(d, s), ann(d, s)]) for s in (UP, DOWN)], [(1, [ann((0, 0), UP)])])))
            found = []
            for kind in "st":
                for s in ((d, d, (0, 0)), (d, (0, 0), d)):
                    q, r, z = b.standard(kind, s)
                    if (kind, q) in b.find and (b.find[kind, q], r) not in [f[:2] for f in found]:
                        found.append((b.find[kind, q], r, z))
            polys = []
            for j, r, z in found:
                k, s = b.ops[j]
                s = [((x + r[0]) % L[0], (y + r[1]) % L[1]) for x, y in s]
                polys.append(dict((tuple(u), x) for x, u in normal(KINDS[k](*s))))
            words = sorted(set(goal).union(*polys))
            M = np.array([[p.get(u, 0) for p in polys] for u in words], float)
            f, *_ = np.linalg.lstsq(M, np.array([goal.get(u, 0) for u in words], float), rcond=None)
            assert abs(M @ f - np.array([goal.get(u, 0) for u in words])).max() < 1e-12, d
            parts += [(j, r, x) for (j, r, _), x in zip(found, f) if abs(x) > 1e-12]
        parts.append((c, (0, 0), -(round(self.density * L[0] * L[1]) - (not b.dag))))
        I, R = np.meshgrid(np.arange(n), np.arange(S), indexing="ij")
        I, R = I.ravel(), R.ravel()
        if reach is not None:
            near = lambda s: all(min(x % l, -x % l) <= reach for x, l in zip(s, L))
            use = np.array([all(near(s) for s in set(o[1])) for o in b.ops])[I] & np.array([near(s) for s in b.shifts.tolist()])[R]
            I, R = I[use], R[use]
        r = b.shifts[R]
        rows, cols, vals = [], [], []
        for j, s, x in parts:
            k = place[(I * n + j) * S + ((r[:, 0] + s[0]) % L[0]) * L[1] + (r[:, 1] + s[1]) % L[1]]
            assert (k >= 0).all()
            rows.append(np.arange(len(I))); cols.append(b.gather[k]); vals.append(x * b.sign[k])
        T = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(len(I), len(b.count)))
        M = (T @ self.A[a]).tocsr()
        M.data[abs(M.data) < 1e-12] = 0
        M.eliminate_zeros()
        # one row of each class of equal rows (up to a factor)
        seen, keep = set(), []
        for i in range(M.shape[0]):
            u, v = M.indices[M.indptr[i]:M.indptr[i + 1]], M.data[M.indptr[i]:M.indptr[i + 1]]
            if len(u):
                o = np.argsort(u)
                key = (u[o].tobytes(), np.round(v[o] / v[o[0]], 9).tobytes())
                if key not in seen:
                    seen.add(key); keep.append(i)
        return M[keep]

    def rescale(self, y=None, scales=None):
        """Multiply the operators by powers of 2 that bring their norms <O' O> in the state y close to 1 (or by given numbers)."""
        for a, b in enumerate(self.blocks):
            i, j, r = b.rows
            if scales is None:
                norm = np.zeros(b.n)
                own = np.nonzero((i == j) & (r == 0).all(axis=1))[0]
                norm[i[own]] = (self.A[a] @ y)[own]
                norm = np.maximum(np.max([norm[t] for t in b.to], axis=0), 2.0**-8)      # the same for symmetric operators
                new = 2.0**np.rint(-np.log2(norm) / 2)
            else:
                new = np.array(scales[a])
            factor = new / b.scale
            whole = np.concatenate([factor[i] * factor[j]] + ([[1.0], factor] if b.one else []))
            self.A[a] = sp.csr_matrix(sp.diags(whole) @ self.A[a])
            b.scale, b.middle = new, b.middle * factor
        return self

    def center(self, y=None, middle=None):
        """Subtract numbers from the operators of a block with the identity: their means in y rounded to 1/256, or `middle`.
        This changes the basis only; far entries become small and the solver converges faster."""
        for a, b in enumerate(self.blocks):
            if b.one:
                old = b.middle
                A = sp.csr_matrix(self.A[a])
                mean = A[b.kept + 1:].tolil()
                mean[:, 0] = mean[:, 0].toarray() + old[:, None]
                mean = mean.tocsr()
                b.middle = new = np.rint(256 * (mean @ y)) / 256 if middle is None else np.array(middle)
                i, j, _ = b.rows
                one = sp.csr_matrix(([1.0], ([0], [0])), shape=(1, A.shape[1]))
                # <(O_i - m_i)' (O_j - m_j)> = <O_i' O_j> - m_i <O_j> - m_j <O_i> + m_i m_j
                shift = lambda m: sp.vstack([sp.diags(m[i]) @ mean[j] + sp.diags(m[j]) @ mean[i] - sp.csr_matrix((m[i] * m[j])[:, None]) @ one,
                                             sp.csr_matrix((1, A.shape[1])), sp.csr_matrix(m[:, None]) @ one])
                A = sp.csr_matrix(A + shift(old) - shift(new))
                A.eliminate_zeros()
                self.A[a] = A
        return self

    def dress(self, y=None, coef=None, forms=None):
        """Subtract from every operator that removes (or adds) an electron its projection on c at each of its own sites, computed in the state y
        and rounded to 1/256. A change of basis only: `plain` turns weights back. Returns the coefficients: a matrix [operator, site] per block.
        forms: the Gram entries of the state instead of y."""
        self.turned = getattr(self, "turned", [None] * len(self.blocks))
        out = []
        for a, b in enumerate(self.blocks):
            if not b.name.startswith("h"):
                out.append(None)
                continue
            assert self.turned[a] is None
            L, n, S = b.side, b.n, len(b.shifts)
            w = 0 if L else -b.shifts[0, 0]
            of = lambda r: ((r[..., 0] % L[0]) * L[1] + r[..., 1] % L[1]) if L else (r[..., 0] + w) * (2 * w + 1) + r[..., 1] + w
            place = np.full(n * n * S, -1)
            place[b.place] = np.arange(len(b.place))
            def row(i, j, r):
                k = place[(np.asarray(i) * n + j) * S + of(np.asarray(r))]
                assert (k >= 0).all()
                return b.gather[k], b.sign[k]
            c = b.find["c", ((0, 0),)]
            sites = [sorted(set(s)) for _, s in b.ops]
            if coef is None:
                v = self.A[a] @ y if forms is None else forms[a]
                m = np.zeros((n, 4))
                for i in range(n):
                    if i == c:
                        continue
                    r = np.array(sites[i])
                    d = r[None] - r[:, None]
                    g, s = row(np.full(d.shape[:2], c), c, d)
                    h, u = row(np.full(len(r), c), i, -r)
                    m[i, :len(r)] = np.rint(256 * np.linalg.solve(v[g] * s, v[h] * u)) / 256
            else:
                m = np.asarray(coef[a])
            out.append(m)
            I, J, R = b.rows
            most = max(map(len, sites))
            at = np.array([[s[min(t, len(s) - 1)] for t in range(most)] for s in sites])
            rows, cols, vals = [np.arange(b.kept)], [np.arange(b.kept)], [np.ones(b.kept)]
            def put(i, j, r, f):
                k = np.nonzero(f)[0]
                g, s = row(i[k], j[k], r[k])
                rows.append(k); cols.append(g); vals.append(f[k] * s)
            C = np.full(b.kept, c)
            for t in range(most):
                put(I, C, R + at[J, t], -m[J, t])
                put(C, J, R - at[I, t], -m[I, t])
                for u in range(most):
                    put(C, C, R + at[J, t] - at[I, u], m[J, t] * m[I, u])
            T = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(b.kept, b.kept))
            self.turned[a] = T
            self.A[a] = (T @ self.A[a]).tocsr()
            self.A[a].eliminate_zeros()
        return out

    def dressed(self, z):
        """The inverse of `plain`."""
        import scipy.sparse.linalg as sla
        return [x if T is None else sla.spsolve(T.T.tocsc(), b.count * x) / b.size for b, T, x in zip(self.blocks, self.turned, z)]

    def plain(self, z):
        """Weights for the operators themselves from weights for the dressed ones."""
        out = []
        for b, T, x in zip(self.blocks, getattr(self, "turned", [None] * len(self.blocks)), z):
            f = (b.scale[b.rows[0]] * b.scale[b.rows[1]])
            out.append(x if T is None else (T.T @ (f * b.count * x)) / b.size / f)
        return out

    def regrid(self, z, grid):
        """Change the momentum grid of all blocks and return the weights z for it (only that of the identity changes)."""
        z = [x.copy() for x in z]
        for b, x in zip(self.blocks, z):
            old = b.star[0]
            b.momenta(grid)
            if b.one:
                x[b.kept] *= old / b.star[0]
        return z

    def matrices(self, v):
        return [g for b, x in zip(self.blocks, v) for g in b.matrices(x)]

    def collect(self, X):
        X = iter(X)
        return [b.collect([next(X) for _ in b.shapes()]) for b in self.blocks]

    def forms(self, y):
        return [A @ y for A in self.A]

    def moments(self, e):
        return sum(A.T @ x for A, x in zip(self.A, e))

    def normal(self):
        return sum(A.T @ sp.diags(b.count) @ A for A, b in zip(self.A, self.blocks)).tocsc()


def independent(M):
    """Numbers of independent rows that span all."""
    import scipy.linalg as la
    size = sp.diags(1 / np.sqrt(np.asarray(M.multiply(M).sum(1)).ravel()))
    G = ((size @ M) @ (size @ M).T).toarray()
    _, pivot, rank, _ = la.lapack.dpstrf(G, lower=1, tol=1e-9)
    return np.sort(pivot[:rank] - 1)


def build(q, log=print, rows=None):
    """The relaxation described by a dictionary q:

    U, tp, density; grid: momenta per direction in the search; side: 0, or the side of a square cell, or both sides of a rectangle;
    odd, even: boxes (see Block) of the operators that change the particle number by an odd or even amount;
    cubic, quartic: which site sets carry three- and four-fermion operators; pairs: largest squared distance in a pair;
    bond: also all operators of five to eight fermions on nearest neighbours;
    wide: (optional) more operators that remove an electron with spin 1/2, for every pair or triple of sites up to a squared distance:
      screen: c'_a c_b c_c with a in {b, c};  triple: sum of the three squared distances, c'cc on three sites;
      five: c'c'ccc on two sites with the two c' on different sites;  full: all c'c'ccc on two sites;  triangle: the kind "w" (see triangles);
    still: (optional) stationarity for all known moments with up to this many creation operators;
    ground: box and largest squared distance of the pairs in the ground-state conditions (optional)."""
    side = q.get("side", 0)
    side = (side, side) if side and isinstance(side, int) else tuple(side) if side else 0
    one, near = [((0, 0),)], shapes(2, 1)
    close = [near + [s for s in shapes(2, far) if s not in near] for far in (1, 2, 4, 5)]
    make = lambda sets, *kinds: [o for s in sets for kind in kinds for o in exact(s, [kind])]
    cubic = [[], one + near, one + close[1] + shapes(3, 2, 1), one + close[1] + shapes(3, 4, 1), one + close[2] + shapes(3, 4, 1),
             one + close[3] + shapes(3, 5, 1)][q["cubic"]]
    quartic = [[], one + near, one + close[1]][q["quartic"]]
    width = lambda s: max(max(a[i] for a in s) - min(a[i] for a in s) + 1 for i in (0, 1))
    if side:
        two = one + [((0, 0), a) for a in itertools.product(*map(range, side)) if a != (0, 0)]
    else:
        two = one + [s for s in shapes(2, q["pairs"]) if width(s) <= q["even"][0]]
    blocks = []
    def add(name, ops, boxes, **more):
        if ops and name in q.get("only", [name]):
            blocks.append(Block(name, ops, boxes, side=side, **more))
    bond = near if q.get("bond") else []
    removal = make(one, "c") + make(cubic, "s", "t") + make(bond, "s5", "t5", "s7")
    if "wide" in q:
        w = q["wide"]
        total = lambda s: sum((a[0] - b[0])**2 + (a[1] - b[1])**2 for a, b in itertools.combinations(s, 2))
        fits = [s for s in shapes(2, max(w["screen"], w["five"], w["full"])) if width(s) <= q["odd"][1]]
        removal += [o for s in (two[1:] if side else fits) if side or total(s) <= w["screen"] for o in make([s], "s", "t") if o[1][1] != o[1][2]]
        removal += make([s for s in shapes(3, w["triple"]) if total(s) <= w["triple"]], "s", "t")
        removal += [o for s in fits if total(s) <= max(w["five"], w["full"]) for o in make([s], "s5", "t5") if o[1][0] != o[1][1] or total(s) <= w["full"]]
        removal += triangles(w["triangle"]) if w["triangle"] else []
        if w.get("plaquette"):
            removal += plaquette(removal, tuple(w["plaquette"][:2]), w["plaquette"][2])
    for name, ops in ("h", removal), ("q", make(cubic, "q") + make(bond, "q5")):
        add(name, ops, q["odd"])
        add(name + "+", ops, q["odd"], dag=True)
    for name in "PT":
        ops = make(two, name) + make(bond, name + "4", name + "6")
        add(name, ops, q["even"])
        add(name + "+", ops, q["even"], dag=True)
    add("n0", make(two, "E") + make(quartic, "PP", "TT") + make(bond, "E6", "N8"), q["even"], one=True)
    add("n1", make(two, "V") + make(quartic, "PT", "TP", "TV") + make(bond, "V6"), q["even"])
    add("n2", make(quartic, "TQ"), q["even"])
    if "ground" in q:
        some = one + shapes(2, q["ground"][1])
        for kind in "EV":
            add("H" + kind, make(some, kind), [q["ground"][0]] * 3, ground=True)
    still = q["still"] if "still" in q else [KINDS[k](*s) for k, s in make(two, "E") + make(one + close[1] + shapes(3, 2), "PP", "TT")]
    return Relaxation(blocks, still, (1.0, q["tp"], q["U"]), q["density"], side or q["grid"], log=log, chosen=rows, numbers=q.get("numbers", False))
