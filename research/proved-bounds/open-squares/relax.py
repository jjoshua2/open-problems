"""Moment relaxation of a spin-1/2 magnet on a finite cell: operators, moments and symmetry blocks.

The state is averaged over the symmetries of the cell, spin rotations and time reversal, so its moments
are those of matchings (see words.cpp). The Gram matrix of a set of operators and their images is block
diagonal in the characters of the abelian group of the cell (called momenta), real in a suitable
basis, and splits further by one mirror that keeps the momentum.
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
import scipy.sparse.csgraph as graph

HERE = os.path.dirname(os.path.abspath(__file__))
# Square root of the norm of one operator in the fully mixed state, to give the blocks a common scale.
NORM = {0: 1.0, 1: 2**.5, 2: 3**.5, 3: 1.0, 4: 3**.5, 5: 6**.5, 6: 2**.5, 7: 2.0, 9: 3.0, 10: 6**.5, 11: 6**.5}

WORDS = {0: 1, 1: 2, 2: 3, 3: 1, 4: 3, 5: 6, 6: 2, 7: 4, 9: 9, 10: 6, 11: 6}    # Pauli words, a bound on the norm


def library(name):
    src, out = os.path.join(HERE, name + ".cpp"), os.path.join(HERE, "build", name + ".so")
    if not os.path.exists(out) or os.path.getmtime(out) < os.path.getmtime(src):
        os.makedirs(os.path.dirname(out), exist_ok=True)
        part = f"{out}.{os.getpid()}"
        subprocess.run(["g++", "-O3", "-march=native", "-fopenmp", "-shared", "-fPIC", "-o", part, src], check=True)
        os.replace(part, out)
    return ctypes.CDLL(out)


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
        pad = lambda s: tuple(s) + (0,) * (5 - len(s))
        types = np.array([t for t, _ in self.ops])
        shifted = np.array([[pad(tr[list(s)] if s else ()) for tr in lat.trans] for _, s in self.ops]).reshape(-1, 5)
        ta = np.repeat(types[self.reps], self.n * lat.nc)
        sa = np.repeat([pad(self.ops[i][1]) for i in self.reps], self.n * lat.nc, axis=0)
        return ta, sa, np.tile(np.repeat(types, lat.nc), len(self.reps)), np.tile(shifted, (len(self.reps), 1))

    def distant(self, link):
        """Entries (rep, j, r) of six or eight spins whose operators are further apart than link (squared distance).

        Entries of five or seven spins are left out: they vanish by time reversal when the operators commute."""
        lat = self.lat
        spins = np.repeat([len(s) for _, s in self.ops], lat.nc)
        fill = lambda s: tuple(s) + (s[0] if len(s) else 0,) * (4 - len(s))
        shifted = np.array([[fill(tr[list(s)] if s else ()) for tr in lat.trans] for _, s in self.ops]).reshape(-1, 4)
        out = []
        for i in self.reps:
            s = self.ops[i][1]
            gap = lat.dist[list(s)].min(axis=0)[shifted].min(axis=1) if s else np.zeros(len(shifted))
            out.append((gap > link) & (spins > 0) & (spins + len(s) > 4) & ((spins + len(s)) % 2 == 0))
        return np.concatenate(out)

    def join_free(self):
        """Free entries that a symmetry keeping the left operator carries into each other are one number (or zero)."""
        lat, width = self.lat, self.n * self.lat.nc
        self.to, self.turn = np.arange(len(self.free)), np.ones(len(self.free))
        for k, i in enumerate(self.reps):
            t, s = self.ops[i]
            keep = [(q, z) for tr in lat.trans for p in lat.point for q in (tr[p],)
                    for c, z in (canonical(t, q[list(s)] if s else ()),) if c == s and (q != np.arange(lat.n)).any()]
            for row in k * width + np.nonzero(self.free[k * width:(k + 1) * width])[0] if keep else []:
                j, r = divmod(int(row) - k * width, lat.nc)
                images = {int(row): {1}}
                for q, z in keep:
                    b, rb, zb = self.image(q[lat.trans[r]], *self.ops[j])
                    images.setdefault(int(self.gather[i, b, rb]), set()).add(z * zb * self.sign[i, b, rb])
                self.to[row] = min(images)
                self.turn[row] = 0 if any(len(x) > 1 for x in images.values()) else images[self.to[row]].pop()

    def momenta(self):
        """Phases, multiplicities and real bases of the sectors: one momentum of each star, split by a mirror."""
        lat = self.lat
        K = np.array(lat.cells) / np.array(lat.shape)
        phase = np.exp(2j * np.pi * (np.array(lat.cells) @ K.T))   # [r][k]
        if abs(phase.imag).max() < 1e-9:                           # mirrors only: everything is real
            phase = np.rint(phase.real)
        # A symmetry acts on momenta through its action on translations: p T_r p^-1 on site 0.
        maps = []
        for p in lat.point:
            inv = np.argsort(p)
            maps.append([int(p[lat.trans[r][inv[0]]]) // lat.nb for r in range(lat.nc)])
        maps = np.array(maps)
        moved = np.stack([np.round(phase[m] / phase[m[0]], 6) for m in maps])      # [p][r][k]
        seen = {}
        for k in range(lat.nc):
            seen.setdefault(frozenset(map(tuple, moved[:, :, k])), []).append(k)
        same = lambda a, b: np.allclose(a, b, atol=1e-5)
        inversion = [p for p, m in zip(lat.point, moved) if same(m, phase.conj())][0]
        image = [self.image(inversion, *op) for op in self.ops]
        self.k = [v[0] for v in seen.values()]
        self.phase = phase[:, self.k]
        self.at, self.star, self.real = [], [], []
        for k, v in enumerate(seen.values()):
            W = np.zeros((self.n, self.n), dtype=phase.dtype)
            c = 0
            for i, (j, r, z) in enumerate(image):
                f = z * self.phase[r, k]
                if j == i:
                    W[i, c] = np.sqrt(np.conj(f))
                    c += 1
                elif j > i:
                    W[i, c], W[j, c] = 2**-.5, np.conj(f) * 2**-.5
                    W[i, c + 1], W[j, c + 1] = 1j * 2**-.5, -1j * np.conj(f) * 2**-.5
                    c += 2
            assert c == self.n
            W = sp.csr_matrix(W)
            mirror = [p for p, m in zip(lat.point, moved) if (p != np.arange(lat.n)).any() and p is not inversion
                      and (p[p] == np.arange(lat.n)).all() and same(m[:, v[0]], self.phase[:, k])]
            for part in split(self, W, mirror[0], self.phase[:, k]) if mirror else [W]:
                self.at.append(k)
                self.star.append(float(len(v)))
                self.real.append(part)
        self.star = np.array(self.star)
        self.size = [W.shape[1] for W in self.real]


def split(block, W, mirror, phase):
    """Even and odd combinations of the basis W under a mirror that keeps the momentum."""
    j, r, z = np.array([block.image(mirror, *op) for op in block.ops]).T
    M = sp.csr_matrix((z * phase[r].conj(), (j, np.arange(block.n))), shape=(block.n,) * 2)
    R = (W.conj().T @ M @ W).tocsr()
    assert abs(R.imag).max() < 1e-12
    R = sp.csr_matrix(R.real)
    R.data[abs(R.data) < 1e-12] = 0
    R.eliminate_zeros()
    count, label = graph.connected_components(R, directed=False)
    order = np.argsort(label, kind="stable")
    cut = np.concatenate([[0], np.cumsum(np.bincount(label, minlength=count))])
    parts = {1: ([], [], []), -1: ([], [], [])}
    for a, b in zip(cut[:-1], cut[1:]):
        idx = order[a:b]
        w, v = np.linalg.eigh(R[idx][:, idx].toarray())
        assert np.allclose(abs(w), 1)
        for x, col in zip(w, v.T):
            rows, cols, vals = parts[1 if x > 0 else -1]
            rows += list(idx); vals += list(col); cols += [cols[-1] + 1 if cols else 0] * len(idx)
    return [W @ sp.csr_matrix((vals, (rows, cols)), shape=(block.n, cols[-1] + 1)) for rows, cols, vals in parts.values() if cols]


class Tables:
    """Products of the operators as integer combinations of moments, for one lattice and all couplings.

    Commutators are linear in the couplings, so they are kept separately for each kind of bond."""

    def __init__(self, lat, blocks, equalities, link, log=print):
        assert lat.n <= 256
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
            # The moments of a distant entry occur nowhere else, so the entry is a free number (never so in commutators).
            b.free = np.zeros(len(b.reps) * b.n * lat.nc, dtype=bool)
            if not b.kind:
                b.free[used] = b.distant(link)[used]
                used = used[~b.free[used]]
            b.join_free()
            pick = lambda a: np.asarray(a)[used]
            args = [pick(a) for a in (ta, sa, tb, sb)]
            del ta, sa, tb, sb
            parts = [self.expand(*args, kind=b.kind, bonds=x) for x in (self.bonds if b.kind else self.bonds[:1])]
            self.products.append([(used[row], key, val) for row, key, val in parts])
            log(f"block kind {b.kind}: {b.n} operators, {len(b.reps)} reps, {sum(len(p[0]) for p in parts)} entries, {b.free.sum()} free", flush=True)
        kinds, sites = [8 if len(s) == 5 else 5 for s in equalities], [tuple(s) + (0,) * (5 - len(s)) for s in equalities]
        self.rest = [self.expand(kinds, sites, None, None, kind=2, bonds=x) for x in self.bonds]
        self.keys = np.unique(np.concatenate([np.zeros(1, np.uint64)] + [p[1] for t in self.products for p in t]))
        # Largest size of a moment: 1 for a mean of a Pauli string, 28 for a coefficient of four pairs (README).
        self.most = np.where(self.keys >= np.uint64(1) << np.uint64(48), 28.0, 1.0)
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
        couplings = [Fraction(c) for c in couplings]
        assert len(couplings) == len(T.bonds)
        self.unit = int(np.lcm.reduce([c.denominator for c in couplings]))
        integer = [int(c * self.unit) for c in couplings]
        self.int_bonds = np.concatenate([x * [1, 1, j] for x, j in zip(T.bonds, integer) if j])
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
        # how often every entry occurs, and the largest size of a free one
        self.count = [np.bincount(b.gather.ravel(), minlength=len(b.free)).astype(float) for b in self.blocks]
        self.free_most = []
        for b in self.blocks:
            size = b.scale * [WORDS[t] for t, _ in b.ops]
            self.free_most.append(b.free * np.repeat(np.outer(size[b.reps], size), lat.nc))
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
    # sum_k star_k/nc tr(X_k Y_k) and the plain one on moments.
    def blocks_of(self, y, free=None):
        """Symmetry blocks for given moments and given values of the free entries."""
        out = []
        for i, (b, A) in enumerate(zip(self.blocks, self.A)):
            row = A @ y if free is None else A @ y + free[i]
            g = ((row[b.gather] * b.sign).reshape(b.n * b.n, -1) @ b.phase).reshape(b.n, b.n, -1)
            out.append([(W.conj().T @ (W.T @ g[:, :, k].T).T).real for k, W in zip(b.at, b.real)])
        return out

    def sums(self, X):
        """For each block the sum of X over all places of every entry (rep, j, r)."""
        out = []
        for b, A, Xb in zip(self.blocks, self.A, X):
            full = np.zeros((b.n * b.n, len(b.k)), dtype=b.phase.dtype)
            for k, W, star, x in zip(b.at, b.real, b.star, Xb):
                full[:, k] += np.asarray((W.conj() @ (W @ x).T).T).ravel() * star / self.lat.nc
            r = full @ b.phase.T if np.isrealobj(full) else full.real @ b.phase.real.T + full.imag @ b.phase.imag.T
            out.append(np.bincount(b.gather.ravel(), r.ravel() * b.sign.ravel(), minlength=A.shape[0]))
        return out

    def moments_of(self, X):
        return sum(A.T @ r for A, r in zip(self.A, self.sums(X)))

    def mean_free(self, sums):
        """Values of the free entries closest to X, from sums(X)."""
        out = []
        for b, n, total in zip(self.blocks, self.count, self.join(sums)):
            size = np.bincount(b.to, b.free * n, minlength=len(b.to))
            out.append(b.turn * (total / np.maximum(size, 1))[b.to] * b.free)
        return out

    def join(self, sums):
        """Coefficients of the free numbers: sums over the entries that are equal by symmetry."""
        return [np.bincount(b.to, b.free * b.turn * r, minlength=len(b.to)) for b, r in zip(self.blocks, sums)]

    def normal(self):
        return sum(A.T @ sp.diags(n) @ A for A, n in zip(self.A, self.count)).tocsc()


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


# Groups of three and four sites on the square lattice, as sorted squared distances. Three: right angle, line, bent ones.
THREES = (1, 1, 2), (1, 1, 4), (1, 2, 5), (1, 4, 5)
# Four connected sites on the square lattice, as sorted squared distances: square, L, T, Z.
FOURS = (1, 1, 1, 1, 2, 2), (1, 1, 1, 2, 4, 5), (1, 1, 1, 2, 2, 4), (1, 1, 1, 2, 2, 5)


def tables(lat, pairs=99, triples=THREES, fours=FOURS, near=2, spin2=99, ground=99, swirl=2, odd=9, fives=5, link=999, log=print):
    """Operators of the relaxation. All numbers are largest squared distances between two sites of an operator.

    Spin 1: single sites, pairs, triples and groups of four of the given shapes. Spin 0: pairs, chiralities (near),
    squares. Spin 2: pairs. Ground-state conditions: pairs of spin 0 (ground) and chiralities. Stationarity: odd, fives.
    link: operators further apart than this have no known product if it has more than four spins."""
    d = lat.dist
    ops = lambda kind, sets: [o for s in sets for o in pairings(kind, s)]
    two = lambda far: groups(lat, d, 2, far=min(far, d.max()))
    four = lambda shapes: groups(lat, d, 4, shapes) if shapes else []
    chiral = groups(lat, d, 3, far=near)
    blocks = [Block(lat, [(0, (a,)) for a in range(lat.nb)] + ops(1, two(pairs)) + ops(2, groups(lat, d, 3, triples))
                    + ops(10, four(fours))),
              Block(lat, [(3, ())] + ops(4, two(pairs)) + ops(5, chiral) + ops(9, four(fours[:1]))),
              Block(lat, ops(6, two(spin2))),
              Block(lat, ops(4, two(ground)) + ops(5, groups(lat, d, 3, far=swirl)), 1)]
    return Tables(lat, blocks, stationary(lat, d, odd, fives), link, log)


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
