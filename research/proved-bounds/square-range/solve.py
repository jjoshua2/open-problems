"""Douglas-Rachford search for a certificate: positive matrices Z(k) = sum over |r| <= reach of Z_r e^(ikr).

The certificate is one number z per class of Gram entries and one multiplier per equality. It is found on
a grid of momenta (one cell, or several cells at once); proof.py then checks it on any cell.
"""
import copy
import ctypes
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.csgraph as graph
import scipy.sparse.linalg as sla
from fractions import Fraction
from scipy.linalg import cython_blas, cython_lapack
from relax import POINT, library


def ptr(a):
    return a.ctypes.data_as(ctypes.c_void_p)


def pointer(module, name):
    """Address of a LAPACK or BLAS routine that scipy ships."""
    capsule = module.__pyx_capi__[name]
    api = ctypes.pythonapi
    api.PyCapsule_GetName.restype, api.PyCapsule_GetName.argtypes = ctypes.c_char_p, [ctypes.py_object]
    api.PyCapsule_GetPointer.restype, api.PyCapsule_GetPointer.argtypes = ctypes.c_void_p, [ctypes.py_object, ctypes.c_char_p]
    return ctypes.c_void_p(api.PyCapsule_GetPointer(capsule, api.PyCapsule_GetName(capsule)))


def stars(cells):
    """One momentum per star, as fractions of 2 pi, with weights; cells: {L: share}."""
    out = {}
    for L, share in cells.items():
        for a in range(L // 2 + 1):
            for b in range(a + 1):
                orbit = {tuple((g @ (a, b)) % L) for g in POINT}
                key = Fraction(a, L), Fraction(b, L)
                out[key] = out.get(key, 0) + share * len(orbit) / L**2
    assert abs(sum(out.values()) - 1) < 1e-12
    return list(out), np.array(list(out.values()))


def split_signs(S):
    """Sparse orthonormal vectors for the eigenvalues +1 and -1 of a real symmetric S with S S = 1."""
    S = sp.csr_matrix(S)
    S.data[abs(S.data) < 1e-9] = 0
    S.eliminate_zeros()
    count, label = graph.connected_components(S, directed=False)
    order = np.argsort(label, kind="stable")
    cut = np.concatenate([[0], np.cumsum(np.bincount(label, minlength=count))])
    parts = {1: ([], [], []), -1: ([], [], [])}
    size = {1: 0, -1: 0}
    for a, b in zip(cut[:-1], cut[1:]):
        idx = order[a:b]
        w, v = np.linalg.eigh(S[idx][:, idx].toarray())
        assert np.allclose(abs(w), 1, atol=1e-7)
        for x, col in zip(w, v.T):
            s = 1 if x > 0 else -1
            rows, cols, vals = parts[s]
            rows += list(idx); cols += [size[s]] * len(idx); vals += list(col)
            size[s] += 1
    return [sp.csr_matrix((parts[s][2], (parts[s][0], parts[s][1])), shape=(S.shape[0], size[s])) for s in (1, -1) if size[s]]


class Grid:
    """Maps between numbers per entry class and real matrices, one per block, momentum star and mirror parity."""

    def __init__(self, blocks, alive, start, cells):
        self.blocks, self.start = blocks, start
        self.k, self.weight = stars(cells)
        self.zero = self.k.index((0, 0))
        self.root = self.weight[self.zero]**-.5               # square root of the number of cells, for the identity
        angle = 2 * np.pi * np.array([[float(x) for x in k] for k in self.k])
        r = blocks[0].r
        self.wave = np.concatenate([np.cos(angle @ r.T), np.sin(angle @ r.T)])     # [2 k, r]
        self.basis, self.parts, self.pairs, self.kept = [], [], [], []
        for b, s in zip(blocks, start):
            live = alive[s:s + b.count][b.member]
            self.parts.append(self.split(b, b.at[live], b.member[live].astype(np.int32), b.sign[live]))
            self.pairs.append([ptr(self.keep(a.astype(np.int32))) for a in (b.i, b.j)])
            known = b.__dict__.setdefault("known_sectors", {})      # they do not depend on the couplings
            for k, a in zip(self.k, angle):
                if k not in known:
                    known[k] = self.sectors(b, k, np.array(a))
            self.basis.append([known[k] for k in self.k])
        self.jobs = [(b, k, W) for b, row in enumerate(self.basis) for k, Ws in enumerate(row) for W in Ws]
        self.size = np.array([W.shape[1] for _, _, W in self.jobs], dtype=np.int32)
        self.at = np.concatenate([[0], np.cumsum(self.size.astype(np.int64)**2)])
        self.metric = np.concatenate([np.full(n * n, self.weight[k]) for (_, k, _), n in zip(self.jobs, self.size)])
        self.lib = library("fold")
        self.table, self.part = [], []
        for b in range(len(blocks)):
            mine = [i for i, job in enumerate(self.jobs) if job[0] == b]
            W = sp.hstack([self.jobs[i][2] for i in mine]).tocsc()
            W.sort_indices()
            size = self.size[mine]
            arrays = np.array([self.jobs[i][1] for i in mine], np.int32), size, np.concatenate([[0], np.cumsum(size)[:-1]]).astype(np.int64), \
                W.indptr.astype(np.int64), W.indices.astype(np.int32), W.data.astype(complex)
            self.table.append([len(mine)] + [ptr(self.keep(a)) for a in arrays])
            self.part.append(self.at[mine[0]])

    @staticmethod
    def split(b, at, member, sign):
        """Pairs of operators in two groups, those that need many translations r and the rest, to save work."""
        pair, r = np.divmod(at, len(b.r))
        wide = np.bincount(pair, minlength=len(b.i)) > 0.6 * len(b.r)
        out = []
        for group in (wide, ~wide):
            pairs, mine = np.nonzero(group)[0], group[pair]
            if mine.any():
                rs, place = np.unique(r[mine], return_inverse=True)
                order = np.zeros(len(b.i), dtype=np.int64)
                order[pairs] = np.arange(len(pairs))
                out.append((pairs, rs, (place * len(pairs) + order[pair[mine]], member[mine], np.sign(sign[mine]), sign[mine])))
        return out

    def keep(self, a):
        """The C++ routines get bare pointers, so the arrays must stay alive."""
        self.kept.append(np.ascontiguousarray(a))
        return self.kept[-1]

    @staticmethod
    def monomial(b, g, angle):
        """Action of a point-group element that keeps the momentum."""
        return sp.csr_matrix((b.flip[g] * np.exp(-1j * (b.shift[g] @ angle)), (b.to[g], np.arange(b.n))), shape=(b.n, b.n))

    def sectors(self, b, k, angle):
        inversion = [g for g, m in enumerate(POINT) if (m == -np.eye(2)).all()][0]
        to, f = b.to[inversion], b.flip[inversion] * np.exp(1j * (b.shift[inversion] @ angle))
        rows, cols, vals, c = [], [], [], 0
        for i, j in enumerate(to):
            if j == i:
                rows.append(i); cols.append(c); vals.append(np.sqrt(np.conj(f[i]) + 0j)); c += 1
            elif j > i:
                rows += [i, j, i, j]; cols += [c, c, c + 1, c + 1]
                vals += [2**-.5, np.conj(f[i]) * 2**-.5, 1j * 2**-.5, -1j * np.conj(f[i]) * 2**-.5]
                c += 2
        out = [sp.csr_matrix((vals, (rows, cols)), shape=(b.n, b.n))]
        half = Fraction(0), Fraction(1, 2)
        mirrors = [m for m, ok in ((np.diag([-1, 1]), k[0] in half), (np.diag([1, -1]), k[1] in half)) if ok]
        if not mirrors and k[0] == k[1]:
            mirrors = [np.array([[0, 1], [1, 0]])]
        for m in mirrors:
            g = [i for i, p in enumerate(POINT) if (p == m).all()][0]
            M = self.monomial(b, g, angle)
            new = []
            for W in out:
                S = (W.conj().T @ M @ W).toarray()
                assert abs(S.imag).max() < 1e-9 and abs(S @ S - np.eye(len(S))).max() < 1e-9
                new += [sp.csr_matrix(W @ v) for v in split_signs(S.real)]
            out = new
        if b.identity:          # the identity lives at zero momentum, in the sector of the invariant operators
            pad = [sp.vstack([W, sp.csr_matrix((1, W.shape[1]))]).tocsr() for W in out]
            if k == (0, 0):
                pad[0] = sp.hstack([pad[0], sp.csr_matrix(([1.0], ([b.n], [0])), shape=(b.n + 1, 1))]).tocsr()
            return pad
        return out

    def view(self, flat):
        return [flat[a:b].reshape(n, n) for a, b, n in zip(self.at[:-1], self.at[1:], self.size)]

    def unfold(self, z, single=False):
        """Matrices sum_r Z_r e^(ikr) from one number per class."""
        out, real, kind = np.empty(self.at[-1]), np.float32 if single else float, "single" if single else "double"
        for b, (B, s) in enumerate(zip(self.blocks, self.start)):
            half = np.zeros((2 * len(self.k), len(B.i)), dtype=real)
            for pairs, r, (at, member, sign, _) in self.parts[b]:
                table = np.zeros((len(r), len(pairs)), dtype=real)
                getattr(self.lib, "scatter_" + kind)(ctypes.c_int64(len(at)), ptr(at), ptr(member), ptr(sign), ptr(z[s:]), ptr(table))
                half[:, pairs] = self.wave[:, r].astype(real) @ table
            lone, corner = None, 0.0
            if B.identity:
                s += B.count
                lone, corner = z[s:s + len(B.lone)][B.lone_member] * B.lone_sign * self.root, z[s + len(B.lone)]
            getattr(self.lib, "unfold_" + kind)(B.n + B.identity, len(B.i), *self.pairs[b], len(self.k), ptr(half), self.zero,
                                                lone if lone is None else ptr(lone), ctypes.c_double(corner), *self.table[b], ptr(out[self.part[b]:]))
        return out

    def fold(self, flat, single=False):
        """Average of the entries of each class."""
        z, real, kind = np.zeros(self.start[-1]), np.float32 if single else float, "single" if single else "double"
        for b, (B, s) in enumerate(zip(self.blocks, self.start)):
            half = np.empty((2 * len(self.k), len(B.i)), dtype=real)
            lone = np.empty(B.n + 1) if B.identity else None
            getattr(self.lib, "fold_" + kind)(B.n + B.identity, len(B.i), *self.pairs[b], len(self.k), ptr(half), self.zero,
                                              lone if lone is None else ptr(lone), ptr(self.weight), *self.table[b], ptr(flat[self.part[b]:]))
            total = np.zeros(B.count)
            for pairs, r, (at, member, _, sign) in self.parts[b]:
                table = self.wave[:, r].T.astype(real) @ half[:, pairs]
                getattr(self.lib, "collect_" + kind)(ctypes.c_int64(len(at)), ptr(at), ptr(member), ptr(sign), ptr(total), ptr(table))
            z[s:s + B.count] = total / B.size
            if B.identity:
                s += B.count
                z[s:s + len(B.lone)] = np.bincount(B.lone_member, lone[:B.n] * B.lone_sign) / B.lone_size / self.root
                z[s + len(B.lone)] = lone[B.n]
        return z


def keep_only(P, wanted):
    """Drop operators from the certificate: wanted(block number, kind of operator, sites) says which ones stay."""
    for number, (b, s) in enumerate(zip(P.blocks, P.start)):
        good = np.array([wanted(number, t, sites) for t, sites in b.ops])
        P.alive[s:s + b.count] &= good[b.rep[0]] & good[b.rep[1]]
        if b.identity:
            P.alive[s + b.count:s + b.count + len(b.lone)] &= good[b.lone]
    P.A = (sp.diags(P.alive.astype(float)) @ P.A).tocsr()


class Solver:
    def __init__(self, P, cells, rho=1e-2):
        self.P, self.rho, self.cells = P, rho, cells
        self.grid = G = Grid(P.blocks, P.alive, P.start, cells)
        self.mult = np.where(np.isnan(P.mult), G.weight[G.zero], P.mult) * P.alive
        self.full = P.A.tocsr()
        self.A, self.At = self.full[:, 1:].tocsr(), (sp.diags(self.mult) @ self.full[:, 1:]).T.tocsr()
        self.const = self.full[:, 0].toarray().ravel()
        self.Bs = P.B[:, 1:].tocsr()
        self.m, self.e = self.A.shape[1], self.Bs.shape[0]
        self.factor = self.prepare(np.ones(len(self.mult)))
        self.beq = -P.B[:, 0].toarray().ravel()
        self.lib = library("positive")
        self.lapack = {True: (self.lib.split_single, pointer(cython_lapack, "ssyevd"), pointer(cython_blas, "sgemm")),
                       False: (self.lib.split_double, pointer(cython_lapack, "dsyevd"), pointer(cython_blas, "dgemm"))}
        self.buffer = np.empty(G.at[-1])

    def prepare(self, soft):
        """Factor of the normal matrix with a weight per class."""
        M = (self.A.T @ sp.diags(self.mult * soft) @ self.A).tocsc() + 1e-9 * sp.identity(self.m, format="csc")
        lu = sla.splu(M, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0, options=dict(SymmetricMode=True))
        MB = np.stack([lu.solve(row.toarray().ravel()) for row in self.Bs], axis=1) if self.e else np.zeros((self.m, 0))
        schur = self.Bs @ MB
        return lu, MB, np.linalg.pinv((schur + schur.T) / 2, rcond=1e-12, hermitian=True)

    def solve(self, rhs, eq, factor=None):
        """y and nu with M y + B' nu = rhs and B y = eq."""
        lu, MB, schur = factor or self.factor
        y = lu.solve(rhs)
        nu = schur @ (self.Bs @ y - eq)
        return y - MB @ nu, nu

    def positive(self, w, single=False):
        """Positive part of every matrix."""
        G = self.grid
        split, *lapack = self.lapack[single]
        split(len(G.size), ptr(G.size), ptr(G.at), ptr(w), ptr(self.buffer), *lapack)
        return self.buffer.copy()

    def step(self, w, relax):
        G, P = self.grid, self.P
        single = self.rho > 1e-5                  # errors of S and U enter the certificate times rho
        s = self.positive(w, single)
        u = w - s
        d = s - u
        f = G.fold(d, single) * P.alive
        y, nu = self.solve(self.At @ (f - self.const) - P.c[1:] / self.rho, self.beq)
        self.y, self.nu, self.u, self.s = y, nu, u, s
        self.g = d + G.unfold((self.A @ y + self.const - f) * P.alive, single)
        return relax * self.g + (1 - relax) * s + u

    def value(self, z, lam):
        """Dual value and the mismatch of each variable."""
        r = self.P.c - self.full.T @ (self.mult * z) - self.P.B.T @ lam
        return r[0], r[1:]

    def tidy(self, z, lam):
        """Least-squares change that makes the identity exact. Entries of ground-state blocks are changed less, because
        their operators are larger and lifting them costs more."""
        if not hasattr(self, "gentle"):
            self.soft = np.where(self.P.kinds == 1, 0.3, 1.0) * self.P.alive
            self.gentle = self.prepare(self.soft)
        for _ in range(2):
            y, nu = self.solve(self.value(z, lam)[1], np.zeros(self.e), self.gentle)
            z, lam = z + (self.A @ y) * self.soft, lam + nu
        return z, lam

    def corner(self, z):
        """The least number for the identity's own entry that keeps the matrix at zero momentum positive."""
        G = self.grid
        for (b, k, W), a, n in zip(G.jobs, G.at, G.size):
            B = G.blocks[b]
            if B.identity and k == G.zero and W[B.n].nnz:
                m = G.unfold(z)[a:a + n * n].reshape(n, n)
                w, v = np.linalg.eigh(m[:-1, :-1])
                small = 1e-10 + 2 * max(-w[0], 0)
                z = z.copy()
                z[self.start_of_corner(b)] = ((m[-1, :-1] @ v)**2 / (w + small)).sum() * (1 + 1e-9) + small
        return z

    def start_of_corner(self, b):
        return self.P.start[b] + self.grid.blocks[b].count + len(self.grid.blocks[b].lone)

    def result(self):
        """Certificate proposed by the last step."""
        return self.tidy(-self.rho * self.grid.fold(self.u) * self.P.alive, -self.rho * self.nu)

    def out(self, z):
        """Numbers that do not depend on the grid: the identity's own entry times the weight of zero momentum."""
        return np.where(np.isnan(self.P.mult), z * self.grid.weight[self.grid.zero], z)

    def take(self, z):
        """The inverse of `out`."""
        return np.where(np.isnan(self.P.mult), z / self.grid.weight[self.grid.zero], z)

    def warm(self, z, old, s):
        """Starting point from the certificate z and the positive matrices s of a search on the grid `old`:
        the Gram entries of all distances up to the reach are carried over, also those that are free."""
        P = self.P
        if not hasattr(P.T, "everything"):
            P.T.everything = [copy.copy(b) for b in P.blocks]
            for b in P.T.everything:
                b.classes(P.T.reach, 10**6)
        blocks = P.T.everything
        start = np.concatenate([[0], np.cumsum([b.count + (len(b.lone) + 1 if b.identity else 0) for b in blocks])])
        grids = [Grid(blocks, np.ones(start[-1], bool), start, cells) for cells in (old, self.cells)]
        G = grids[0].fold(s, True)
        return grids[1].unfold(G, True) - self.grid.unfold(z) / self.rho

    def least(self, z):
        """Least eigenvalue per block on the grid."""
        G = self.grid
        low = np.full(len(G.blocks), np.inf)
        for (b, _, _), m in zip(G.jobs, G.view(G.unfold(z))):
            low[b] = min(low[b], np.linalg.eigvalsh(m)[0])
        return low

    def diagonals(self):
        """For each block the rows of the products O_i' O_i that are in use."""
        out = []
        for b, s in zip(self.P.blocks, self.P.start):
            left, right, r = b.rep
            rows = s + np.nonzero((left == right) & (r == 0).all(1))[0]
            out.append(rows[self.P.alive[rows]])
        return out

    def floor(self, z, lam):
        """Value after lifting each block by its most negative eigenvalue; an estimate, the proof is elsewhere."""
        low = self.least(z)
        size = abs(self.full) @ np.ones(self.full.shape[1])
        cost = sum(-min(x, 0) * (self.mult[d] @ size[d]) for x, d in zip(low, self.diagonals()))
        return self.value(z, lam)[0] - cost, low

    def polish(self, z, lam, steps):
        """Alternate between positive matrices and the exact identity."""
        G = self.grid
        for _ in range(steps):
            z = G.fold(self.positive(G.unfold(z), True), True) * self.P.alive
            z, lam = self.tidy(z, lam)
            z = self.corner(z)
        return z, lam

    def finish(self, z, lam, steps=20, rounds=8):
        """Polish, then lift and restore the identity a few times; the best certificate on the way and its least eigenvalues."""
        z, lam = self.tidy(z * self.P.alive, lam)
        z, lam = self.polish(self.corner(z), lam, steps)
        best = None
        for _ in range(rounds):
            low, least = self.floor(z, lam)
            if best is None or low > best[0]:
                best = low, z.copy(), lam, least
            for x, d in zip(least, self.diagonals()):
                z[d] += 1.2 * max(-x, 0)
            z, lam = self.tidy(z, lam)
            z = self.corner(z)
        return best

    def change(self, rho):
        """New penalty; the proposed certificate -rho U stays the same."""
        self.w = self.s + self.u * (self.rho / rho)
        self.rho = rho

    def run(self, iterations, relax=1.5, memory=12, log=print, every=100, seconds=1e9, w=None):
        P, G = self.P, self.grid
        begin = time.time()
        root = G.metric**.5
        w = np.concatenate([np.eye(n).ravel() for n in G.size]) if w is None else w
        dF, dG, last, rejected = [], [], None, 0
        gram = np.zeros((memory, memory))
        for it in range(1, iterations + 1):
            g = self.step(w, relax)
            f = g - w
            size = np.linalg.norm(root * f)
            if last is not None and size > 2 * last[2]:      # the extrapolation went wrong: go back to the plain step
                rejected += 1
                w, last, dF, dG = last[1], None, [], []
                continue
            if last is not None:
                if len(dF) == memory:
                    dF.pop(0); dG.pop(0)
                    gram[:-1, :-1] = gram[1:, 1:].copy()
                dF.append((root * (f - last[0])).astype(np.float32)); dG.append((g - last[1]).astype(np.float32))
                m = len(dF)
                gram[m - 1, :m] = gram[:m, m - 1] = [float(np.dot(a, dF[-1])) for a in dF]
            last = (f, g, size)
            if dF:
                rf = (root * f).astype(np.float32)
                A = gram[:len(dF), :len(dF)]
                coef = np.linalg.solve(A + 1e-10 * np.trace(A) * np.eye(len(A)), [float(np.dot(a, rf)) for a in dF])
                w = g.copy()
                for x, v in zip(coef, dG): w -= x * v
            else:
                w = g
            if it % every == 0 or it == iterations or time.time() - begin > seconds:
                z, lam = self.result()
                low, least = self.floor(z, lam)
                rp = np.linalg.norm(root * (self.g - self.s)) / np.linalg.norm(root * self.s)
                log(f"{it:6d} {time.time()-begin:7.0f}s energy {P.c[1:] @ self.y:.7f} dual {self.value(z, lam)[0]:.7f} floor {low:.7f} "
                    f"step {size:.2e} primal {rp:.1e} least {least.min():.1e} rho {self.rho:.1e} rejected {rejected}", flush=True)
                self.w = g
                if time.time() - begin > seconds:
                    break
        return self.result()
