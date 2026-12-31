"""Moment relaxation of the transverse-field Ising model H = -sum ZZ - h sum X (Pauli matrices).

Moments are means of Pauli strings in the ground state, averaged over the lattice symmetries. The ground state is real and
even under the flip of all spins. Gram matrices of translated operators are block diagonal in momentum and real in a suitable basis.
"""
import ctypes
import itertools
import os
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[_name] = "1"
import subprocess
import numpy as np
import scipy.sparse as sp
from scipy.sparse import csgraph

HERE = os.path.dirname(os.path.abspath(__file__))
FULL = 2**64 - 1


def library(name):
    src, out = os.path.join(HERE, name + ".cpp"), os.path.join(HERE, "build", name + ".so")
    if not os.path.exists(out) or os.path.getmtime(out) < os.path.getmtime(src):
        os.makedirs(os.path.dirname(out), exist_ok=True)
        part = f"{out}.{os.getpid()}"
        subprocess.run(["g++", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", "-o", part, src], check=True)
        os.replace(part, out)
    return ctypes.CDLL(out)


def ptr(a):
    return a.ctypes.data_as(ctypes.c_void_p)


def words(m):
    return m & FULL, m >> 64


class Lattice:
    """W x P sites. closed: which directions are rings. Translations act along the rings, all other symmetries are `point`."""

    def __init__(self, W, P, closed=(True, True)):
        self.size, self.closed = (W, P), closed
        self.shape = tuple(l if c else 1 for l, c in zip(self.size, closed))
        self.cells = list(itertools.product(*map(range, self.shape)))
        inner = [range(1) if c else range(l) for l, c in zip(self.size, closed)]
        self.basis = list(itertools.product(*inner))
        self.nb, self.nc = len(self.basis), len(self.cells)
        self.n = self.nb * self.nc
        self.points = [(c[0] + b[0], c[1] + b[1]) for c in self.cells for b in self.basis]
        self.index = {p: i for i, p in enumerate(self.points)}
        self.trans = np.array([[self.at(p[0] + c[0], p[1] + c[1]) for p in self.points] for c in self.cells])
        self.bonds = sorted({tuple(sorted((i, self.at(*q)))) for i, p in enumerate(self.points)
                             for q in ((p[0] + 1, p[1]), (p[0], p[1] + 1)) if self.at(*q) is not None})
        assert len(self.bonds) == sum((self.size[d] if closed[d] else self.size[d] - 1) * self.size[1 - d] for d in (0, 1))
        flips = [lambda x, y: (x, y), lambda x, y: (-x if closed[0] else W - 1 - x, y), lambda x, y: (x, -y if closed[1] else P - 1 - y)]
        flips.append(lambda x, y: flips[2](*flips[1](x, y)))
        maps = [[self.at(*f(*p)) for p in self.points] for f in flips]
        if W == P and closed[0] == closed[1]:
            maps += [[self.at(q[1], q[0]) for q in (f(*p) for p in self.points)] for f in flips]
        self.point = np.array(maps)
        self.group = np.unique(np.array([t[p] for t in self.trans for p in self.point]), axis=0)
        table = set(self.bonds)
        for g in self.group:
            assert sorted(g) == list(range(self.n)) and all(tuple(sorted((int(g[a]), int(g[b])))) in table for a, b in self.bonds)
        # addition of cells, and the action of the point group on them
        where = {c: i for i, c in enumerate(self.cells)}
        self.add = np.array([[where[tuple((a + b) % l for a, b, l in zip(c, d, self.shape))] for d in self.cells] for c in self.cells])
        self.neg = np.array([where[tuple(-a % l for a, l in zip(c, self.shape))] for c in self.cells])
        lookup = {tuple(t): r for r, t in enumerate(self.trans)}
        self.act = np.array([[lookup[tuple(p[self.trans[r][np.argsort(p)]])] for r in range(self.nc)] for p in self.point])

    def at(self, x, y):
        q = []
        for a, l, c in zip((x, y), self.size, self.closed):
            if c:
                a %= l
            elif not 0 <= a < l:
                return None
            q.append(a)
        return self.index.get(tuple(q))

    def distances(self):
        d = np.zeros((self.n, self.n), dtype=int)
        for i, p in enumerate(self.points):
            for j, q in enumerate(self.points):
                for a, b, l, c in zip(p, q, self.size, self.closed):
                    t = abs(a - b)
                    d[i, j] += (min(t, l - t) if c else t)**2
        return d

    def move(self, perm, op):
        return tuple(sum(1 << int(perm[s]) for s in range(self.n) if m >> s & 1) for m in op)


def groups(lat, dist, n, test):
    """Classes under translations of n sites whose sorted squared distances pass the test."""
    out = set()
    for a in range(lat.nb):
        for rest in itertools.combinations(range(lat.n), n - 1) if n < 3 else near(lat, dist, a, n, test):
            s = (a,) + tuple(rest)
            if len(set(s)) == n and test(tuple(sorted(int(dist[x, y]) for x, y in itertools.combinations(s, 2)))):
                out.add(min(tuple(sorted(int(t[x]) for x in s)) for t in lat.trans))
    return sorted(out)


def near(lat, dist, a, n, test):
    close = [b for b in range(lat.n) if b != a and dist[a, b] <= test.reach]
    return itertools.combinations(close, n - 1)


def shape(*allowed):
    allowed = {tuple(sorted(a)) for a in allowed}
    test = lambda d: d in allowed
    test.reach = max(max(a) for a in allowed) if allowed else 0
    return test


def within(far):
    test = lambda d: d[-1] <= far
    test.reach = far
    return test


def strings(sets, letters):
    """All strings of the letters n, +, - on the given sets of sites; letters tests the word."""
    out = []
    for s in sets:
        for w in itertools.product("n+-", repeat=len(s)):
            if letters("".join(w)):
                hi = sum(1 << a for a, c in zip(s, w) if c != "n")
                lo = sum(1 << a for a, c in zip(s, w) if c != "+")
                out.append((hi, lo))
    return out


class Block:
    def __init__(self, lat, ops, kind=0):
        self.lat, self.kind = lat, kind
        self.ops, self.find = [], {}
        for op in ops:
            if op in self.find:
                continue
            i = len(self.ops)
            self.ops.append(op)
            for r, t in enumerate(lat.trans):
                self.find.setdefault(lat.move(t, op), (i, r))
        self.n = len(self.ops)

    def close(self):
        lat, n, nc = self.lat, self.n, self.lat.nc
        to = np.array([[self.find[lat.move(p, op)] for op in self.ops] for p in lat.point])      # [point][op] -> class, shift
        self.reps = []
        self.gather = np.full((n, n, nc), -1, dtype=np.int64)
        done = np.zeros(n, bool)
        base = np.arange(n * nc).reshape(n, nc)
        for i in range(n):
            if done[i]:
                continue
            k = len(self.reps)
            self.reps.append(i)
            for p in range(len(lat.point)):
                a, ra = to[p, i]
                if done[a]:
                    continue
                done[a] = True
                back = lat.neg[ra]
                # p T_r O_j = T_(p r) T_s O_b with (b, s) = to[p, j]
                rb = lat.add[lat.add[lat.act[p]][:, to[p, :, 1]].T, back]                      # [j][r]
                g = np.empty((n, nc), dtype=np.int64)
                g[to[p, :, 0][:, None], rb] = k * n * nc + base
                self.gather[a] = g
        assert (self.gather >= 0).all()
        self.to = to

    def rows(self):
        lat = self.lat
        first = np.array([words(m)[w] for op in self.ops for m in op for w in (0, 1)], dtype=np.uint64).reshape(self.n, 4)
        moved = np.array([words(m)[w] for op in self.ops for t in lat.trans for m in lat.move(t, op) for w in (0, 1)],
                         dtype=np.uint64).reshape(self.n * lat.nc, 4)
        return np.concatenate([np.repeat(first[self.reps], len(moved), axis=0), np.tile(moved, (len(self.reps), 1))], axis=1)

    def momenta(self):
        lat = self.lat
        K = np.array(lat.cells) / np.array(lat.shape)
        phase = np.exp(2j * np.pi * (np.array(lat.cells) @ K.T))   # [r][k]
        seen = {}
        for k in range(lat.nc):
            images = {tuple(np.round(phase[m, k], 6) + 0) for m in lat.act}
            seen.setdefault(frozenset(images), []).append(k)
        self.k = [v[0] for v in seen.values()]
        self.star = np.array([len(v) for v in seen.values()], dtype=float)
        self.phase = phase[:, self.k]
        assert self.star.sum() == lat.nc
        inversion = [p for p in range(len(lat.point)) if np.array_equal(lat.act[p], lat.neg)]
        p = inversion[0]
        self.real, self.column = [], []          # basis of each sector and its momentum
        for k in range(len(self.k)):
            W = np.zeros((self.n, self.n), dtype=complex)
            c = 0
            for i, (j, r) in enumerate(self.to[p]):
                f = self.phase[r, k]
                if j == i:
                    W[i, c] = np.sqrt(np.conj(f) + 0j)
                    c += 1
                elif j > i:
                    W[i, c], W[j, c] = 2**-.5, np.conj(f) * 2**-.5
                    W[i, c + 1], W[j, c + 1] = 1j * 2**-.5, -1j * np.conj(f) * 2**-.5
                    c += 2
            assert c == self.n
            W = sp.csr_matrix(W)
            for V in self.split(W, k):
                self.real.append((W @ V).tocsr())
                self.column.append(k)
        self.star = self.star[self.column]

    def split(self, W, k):
        """Even and odd combinations under a mirror that keeps the momentum. Any choice of basis is allowed in the proof."""
        lat, f = self.lat, self.phase[:, k]
        same = np.arange(lat.nc)
        for p in range(len(lat.point)):
            q = lat.act[p]
            if np.array_equal(q[q], same) and np.allclose(f[q], f) and not np.array_equal(q, same) and not np.array_equal(q, lat.neg):
                break
        else:
            # a mirror across an open direction leaves every translation alone
            for p in range(len(lat.point)):
                if np.array_equal(lat.act[p], same) and not np.array_equal(lat.point[p], np.arange(lat.n)):
                    break
            else:
                return [sp.identity(self.n, format="csr")]
        D = sp.csr_matrix((np.conj(f[self.to[p, :, 1]]), (self.to[p, :, 0], np.arange(self.n))), shape=(self.n, self.n))
        R = (W.conj().T @ D @ W).tocsr()
        if abs(R.imag).max() > 1e-9:          # a string that a translation maps to itself
            return [sp.identity(self.n, format="csr")]
        R = (R.real + R.real.T) / 2
        R.data[abs(R.data) < 1e-9] = 0
        R.eliminate_zeros()
        count, label = csgraph.connected_components(R, directed=False)
        sides = [], []
        for c in range(count):
            at = np.nonzero(label == c)[0]
            r = R[at][:, at].toarray()
            for side, sign in zip(sides, (1, -1)):        # Gram-Schmidt on the columns of the projector, always in the same order
                found = np.zeros((len(at), 0))
                for u in (np.eye(len(at)) + sign * r).T / 2:
                    for _ in range(2):
                        u = u - found @ (found.T @ u)
                    if np.linalg.norm(u) > 1e-3:
                        found = np.column_stack([found, u / np.linalg.norm(u)])
                side += [(at, u) for u in found.T]
        if sum(map(len, sides)) != self.n:
            return [sp.identity(self.n, format="csr")]
        out = []
        for side in sides:
            if side:
                rows = np.concatenate([a for a, _ in side])
                cols = np.repeat(np.arange(len(side)), [len(a) for a, _ in side])
                out.append(sp.csr_matrix((np.concatenate([u for _, u in side]), (rows, cols)), shape=(self.n, len(side))))
        return out


class Tables:
    """Products of the operators in terms of moments, the bond part and the field part kept separately."""

    def __init__(self, lat, blocks, rest, log=print):
        self.lat, self.blocks = lat, blocks
        self.lib = library("words")
        for f in ("table_new",):
            getattr(self.lib, f).restype = ctypes.c_void_p
        for f in ("table_run", "table_size"):
            getattr(self.lib, f).restype = ctypes.c_int64
        perm = lat.group.astype(np.uint8)
        self.table = ctypes.c_void_p(self.lib.table_new(lat.n, len(perm), ptr(perm)))
        self.bonds = np.array([words(1 << a | 1 << b) for a, b in lat.bonds], dtype=np.uint64)
        self.products = []
        for b in blocks:
            b.close()
            b.momenta()
            used = np.unique(b.gather)
            row, part, key, val = self.expand(b.rows()[used], b.kind)
            self.products.append((used[row], part, key, val))
            log(f"block kind {b.kind}: {b.n} operators, {len(b.reps)} reps, {len(row)} entries, {self.count()} moments", flush=True)
        self.lib.table_clear(self.table)
        mask = np.array([words(m)[w] for op in rest for m in op for w in (0, 1)], dtype=np.uint64).reshape(len(rest), 4)
        self.rest = self.expand(np.concatenate([mask, 0 * mask], axis=1), 2, False)
        self.nkeys = self.count()
        field = np.array([(0,) * 6 + words(1 << a) for a in range(lat.n)], dtype=np.uint64)
        pairs = np.array([(0,) * 4 + words(1 << a | 1 << b) + words(lo) for a, b in lat.bonds for lo in (0, 1 << a, 1 << b, 1 << a | 1 << b)], dtype=np.uint64)
        self.energy = []             # -ZZ on the bonds; -X = 2 n - 1
        for rows, f in ((pairs, -1), (field, 2)):
            row, _, key, val = self.expand(rows, 0, False)
            assert (key > 0).all() and (val == 1).all() and len(row) == len(rows)
            self.energy.append(f * np.bincount(key, minlength=self.nkeys) / lat.n)
        self.energy[1][0] = -1

    def sizes(self, h):
        """Largest size of each moment, from a bound p on the mean of n on one site.

        A string maps the space where its - and n sites are l to the space where its + and n sites are l, so its mean is at most
        sqrt(P_in P_out), the root of the product of the weights of the two spaces. They are orthogonal if there is a + or -."""
        p = share(self.lat, h)
        m = self.masks()
        hi, lo = m[:, :2], m[:, 2:]
        n, plus, minus = (lo & ~hi).any(axis=1), (hi & ~lo).any(axis=1), (hi & lo).any(axis=1)
        flip = plus | minus
        most = np.where(flip, np.where(n, p / 2, np.where(plus & minus, min(p, .5), min(p**.5, .5))), np.where(n, p, 1.0))
        assert most[0] == 1 and not (m[0]).any()
        return most * (1 + 1e-12)

    def count(self):
        return self.lib.table_size(self.table)

    def masks(self):
        out = np.empty((self.count(), 4), np.uint64)
        self.lib.table_keys(self.table, ptr(out))
        return out

    def expand(self, rows, kind, grow=True):
        out, at, cap = [], 0, 1 << 22
        while at < len(rows):
            piece = rows[at:at + (1 << 14)]
            piece = np.ascontiguousarray(piece)
            buf = np.empty(cap, np.int64), np.empty(cap, np.int8), np.empty(cap, np.int64), np.empty(cap, np.int32)
            m = self.lib.table_run(self.table, kind, ctypes.c_int64(len(piece)), ptr(piece), len(self.bonds), ptr(self.bonds),
                                   int(grow), ctypes.c_int64(cap), *map(ptr, buf))
            if m < 0:
                cap *= 2
                continue
            out.append((buf[0][:m] + at,) + tuple(b[:m].copy() for b in buf[1:]))
            at += len(piece)
        return tuple(np.concatenate([o[i] for o in out]) for i in range(4))


def share(lat, h):
    """Upper bound on the mean of n = (1 - X) / 2 in the ground state of a torus.

    E(h') <= E(h) + (h - h') sum <X>, so <X> >= [e(h') - e(h)] / (h - h') for h' < h. A floor for e(h') comes from the 4 x 4 torus, a
    ceiling for e(h) from open 4 x 4 cells side by side (<Z> = 0 in each) or from a product state."""
    assert all(lat.closed) and all(l % 2 == 0 and l >= 4 for l in lat.size) and h > 0
    low, high = {}, -(2 + h * h / 8) if h <= 4 else -h
    for line in open(os.path.join(HERE, "small.txt")):
        w, p, ow, op, f, floor, value = line.split()[:7]
        assert (w, p) == ("4", "4") and ow == op
        if ow == "0":
            low[float(f)] = float(floor) / 16 - 1e-9
        elif abs(float(f) - h) < 1e-12 and all(l % 4 == 0 for l in lat.size):
            high = min(high, float(value) / 16 + 1e-6)
    x = max([(e - high) / (h - f) for f, e in low.items() if f < h - 0.05] + [0.0])
    return (1 - x) / 2 + 1e-6


def combine(row, part, key, val, h, shape):
    """Bond part + h x field part. Whole numbers are added up first, so that nothing is left of terms that cancel."""
    both = []
    for p in (0, 1):
        at = part == p
        M = sp.csr_matrix((val[at].astype(float), (row[at], key[at])), shape=shape)
        M.sum_duplicates(); M.eliminate_zeros()
        both.append(M)
    out = (both[0] + h * both[1]).tocsr()
    out.eliminate_zeros()
    return out


class Relaxation:
    """Blocks G(y) = sum_m y_m A_m (y_0 = 1), equalities B y = 0 and the energy c . y per site, for one field h."""

    def __init__(self, tables, h, scales=None):
        T, lat = tables, tables.lat
        self.lat, self.blocks, self.h, self.source = lat, T.blocks, h, T
        n = T.nkeys
        self.keys, self.most = np.arange(n, dtype=np.uint64), T.sizes(h)
        size = None if scales else Reference(h)
        self.weights = [b.star / lat.nc for b in self.blocks]
        self.A = []
        for i, (b, (row, part, key, val)) in enumerate(zip(self.blocks, T.products)):
            b.scale = scales[i] if scales else np.array([lat.nc**-.5 if op == (0, 0) else size(lat, op) for op in b.ops]) * (0.5 / (1 + h)**.5 if b.kind else 1)
            b.scale = np.round(b.scale, 6)
            shape = (len(b.reps) * b.n * lat.nc, n)
            A = combine(row, part, key, val, h, shape)
            left, right, _ = np.unravel_index(np.arange(shape[0]), (len(b.reps), b.n, lat.nc))
            A = (sp.diags(b.scale[np.array(b.reps)[left]] * b.scale[right]) @ A).tocsr()
            self.A.append(A)
        row, part, key, val = T.rest
        bad = np.unique(row[key < 0])
        keep = ~np.isin(row, bad)
        ids, row = np.unique(row[keep], return_inverse=True)
        self.B = combine(row, part[keep], key[keep], val[keep], h, (len(ids), n))
        live = np.diff(self.B.indptr) > 0
        self.B, self.rest = self.B[live], ids[live]
        self.c = T.energy[0] + h * T.energy[1]

    def uncancelled(self, i):
        """The table of block i with the sizes of all contributions added up, for the error bounds."""
        b, (row, part, key, val) = self.blocks[i], self.source.products[i]
        left, right, _ = np.unravel_index(row, (len(b.reps), b.n, self.lat.nc))
        v = abs(val) * b.scale[np.array(b.reps)[left]] * b.scale[right] * np.where(part, abs(self.h), 1.0)
        return sp.csr_matrix((v, (row, key)), shape=(len(b.reps) * b.n * self.lat.nc, self.source.nkeys))

    def blocks_of(self, y):
        out = []
        for b, A in zip(self.blocks, self.A):
            g = (A @ y)[b.gather].reshape(b.n * b.n, -1) @ b.phase
            g = g.reshape(b.n, b.n, -1)
            out.append([(W.conj().T @ (W.T @ g[:, :, k].T).T).real for k, W in zip(b.column, b.real)])
        return out

    def moments_of(self, X):
        y = np.zeros(len(self.keys))
        for b, A, Xb in zip(self.blocks, self.A, X):
            full = np.zeros((b.n * b.n, len(b.k)), dtype=complex)
            for k, W, star, Z in zip(b.column, b.real, b.star, Xb):
                x = W @ Z
                full[:, k] += np.asarray((W.conj() @ x.T).T).ravel() * star / self.lat.nc
            r = full.real @ b.phase.real.T + full.imag @ b.phase.imag.T
            y += A.T @ np.bincount(b.gather.ravel(), r.ravel(), minlength=A.shape[0])
        return y

    def normal(self):
        M = 0
        for b, A in zip(self.blocks, self.A):
            count = np.bincount(b.gather.ravel(), minlength=A.shape[0])
            M = M + A.T @ sp.diags(count.astype(float)) @ A
        return M.tocsc()


class Reference:
    """Scales of the operators: 1 / sqrt(<O^T O>) in the exact 4 x 4 torus, so that all Gram matrices have a diagonal near 1. Never enters a proof."""

    def __init__(self, h, L=4):
        import scipy.sparse.linalg as sla
        n, self.L = L * L, L
        s = np.arange(1 << n)
        flips = np.array([bin(i).count("1") for i in s])           # in the X basis: bit 1 = l
        pairs = [1 << (x * L + y) | 1 << q for x in range(L) for y in range(L) for q in ((x + 1) % L * L + y, x * L + (y + 1) % L)]
        H = sla.LinearOperator((len(s),) * 2, matvec=lambda v: h * (2 * flips - n) * v.ravel() - sum(v.ravel()[s ^ b] for b in pairs))
        v = sla.eigsh(H, k=1, which="SA", tol=1e-9, v0=np.exp(-1.0 * flips))[1][:, 0]
        self.p, self.s = v * v, s
        self.one = self.p[s & 1 == 1].sum()

    def __call__(self, lat, op):
        hi, lo = op
        sites = [i for i in range(lat.n) if (hi | lo) >> i & 1]
        q = np.array([lat.points[i] for i in sites])
        size = np.array(lat.size)
        d = (q[:, None] - q[None]) % size
        d = np.minimum(d, size - d)
        if (d <= self.L // 2).all():
            q = (q - q[0] + size // 2) % size % self.L
            bits = [int(a * self.L + b) for a, b in q]
            if len(set(bits)) == len(bits):
                want = sum(1 << b for i, b in zip(sites, bits) if lo >> i & 1)
                return self.p[self.s & sum(1 << b for b in bits) == want].sum()**-.5
        p = 1.0
        for i in sites:
            p *= self.one if lo >> i & 1 else 1 - self.one
        return p**-.5


odd = lambda w: (len(w) - w.count("n")) % 2 == 1
even = lambda w: not odd(w)
null = lambda w: even(w) and w.count("n") < len(w)          # strings A for <[H, A]> = 0

LINE, CORNER = (1, 1, 4), (1, 1, 2)
SQUARE, ELL, TEE, ZED, ROW = (1, 1, 1, 1, 2, 2), (1, 1, 1, 2, 4, 5), (1, 1, 1, 2, 2, 4), (1, 1, 1, 2, 2, 5), (1, 1, 1, 4, 4, 9)


KNIGHT, WEDGE, LONG = (1, 2, 5), (2, 2, 4), (1, 4, 5)
DIAMOND, CROSS = (2, 2, 2, 2, 4, 4), (1, 1, 1, 1, 2, 2, 2, 2, 4, 4)
# Sets of sites and the least weight <O^T O> in the reference state that a string on them must have: odd strings, even strings.
CHOICE = [((1,), .01, .003), ((2,), .01, .003), ((4,), .01, .01), ((5,), .01, .01), ((8,), .01, .01), (None, 1, .01),
          (LINE, .01, .01), (CORNER, .01, .01), (KNIGHT, .03, .03), (WEDGE, .03, .03), (LONG, .03, .5),
          (SQUARE, .01, .01), (TEE, .02, .02), (DIAMOND, .5, .5), (ELL, .5, .5), (ZED, .5, .5), (ROW, .5, .5), (CROSS, .5, .5)]


def chosen(lat, choice=CHOICE, gap_two=2, gap_even=5, rest=((2, 99), (3, 5), (4, 5)), field=3.05, log=print):
    """Operators with a large weight in the ground state: mostly +, few n and -."""
    d, size = lat.distances(), Reference(field)
    one = [(b,) for b in range(lat.nb)]
    sets = lambda n, test: groups(lat, d, n, test)
    known = {q for q, _, _ in choice if q and len(q) == 1}
    big = [strings(one, odd), [(0, 0)] + strings(one, even)]
    for q, *least in choice:
        if q is None:
            where = [s for s in sets(2, within(d.max())) if (int(d[s[0], s[1]]),) not in known]
        else:
            where = sets({1: 2, 3: 3, 6: 4, 10: 5}[len(q)], shape(q))
        for side, test, low in zip(big, (odd, even), least):
            if low < 1:
                side += [op for op in strings(where, test) if size(lat, op)**-2 >= low]
    blocks = [Block(lat, big[0]), Block(lat, big[1]),
              Block(lat, strings(one, odd) + strings(sets(2, within(gap_two)), odd), 1),
              Block(lat, strings(one, even) + strings(sets(2, within(gap_even)), even), 1)]
    return Tables(lat, blocks, equalities(lat, sets, rest), log)


def equalities(lat, sets, rest):
    """One string of each class under the symmetries for <[H, A]> = 0."""
    seen, reps = set(), []
    for n, far in rest:
        for op in strings(sets(n, within(far)), null):
            if op not in seen:
                reps.append(op)
                for g in lat.group:
                    hi, lo = lat.move(g, op)
                    seen |= {(hi, lo), (hi, lo ^ hi)}
    return reps


def standard(lat, two=5, three=(LINE, CORNER), four=(SQUARE,), even_two=8, even_three=(LINE, CORNER), even_four=(SQUARE,),
             gap_two=2, gap_three=(), gap_even=5, rest=((2, 99), (3, 5), (4, 5)), log=print):
    """All strings on a few shapes, without looking at their weight. Not used for the certificates; `chosen` is."""
    d = lat.distances()
    one = [(b,) for b in range(lat.nb)]
    sets = lambda n, test: groups(lat, d, n, test)
    blocks = [Block(lat, strings(one, odd) + strings(sets(2, within(two)), odd) + strings(sets(3, shape(*three)), odd) + strings(sets(4, shape(*four)), odd)),
              Block(lat, [(0, 0)] + strings(one, even) + strings(sets(2, within(even_two)), even) + strings(sets(3, shape(*even_three)), even)
                    + strings(sets(4, shape(*even_four)), even)),
              Block(lat, strings(one, odd) + strings(sets(2, within(gap_two)), odd) + strings(sets(3, shape(*gap_three)), odd), 1),
              Block(lat, strings(one, even) + strings(sets(2, within(gap_even)), even), 1)]
    return Tables(lat, blocks, equalities(lat, sets, rest), log)
