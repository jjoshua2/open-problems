"""Checks a certificate: exact integers for the identity, Cholesky factors with bounded rounding for the positivity.

A certificate holds integers x (one per class of Gram entries) and lam (one per equality), in units of GRID.
With X(k) = sum_r x_r e^(ikr) and whole numbers d_i >= 0 the energy per site of a cell is

    E = (1/N) sum_k tr (X(k) + diag d) G(k) - sum_i d_i <O_i' O_i> + sum_m r_m y_m,

where G(k) >= 0 are the Gram matrices of the ground state, y_m its moments with |y_m| <= most_m, and r_m what
is left of the energy after the sums over classes and equalities (integers, computed exactly). So once
X(k) + diag d >= 0 at every momentum of the cell, E >= r_0 - sum_i d_i <O_i'O_i> - sum_m most_m |r_m|.
"""
import ctypes
from fractions import Fraction
import numpy as np
import scipy.sparse as sp
from scipy.linalg import cython_blas, cython_lapack
from relax import POINT, library
from solve import pointer, ptr

GRID = Fraction(1, 2**44)
UNIT = 2.0**-53


def lifts(P, x, delta):
    """d_i in units of GRID: at least delta_b factor_i^2 for the operators of block b that x uses, next to nothing for the others."""
    out = []
    for b, B in enumerate(P.blocks):
        live = x[P.start[b]:P.start[b] + B.count] != 0
        used = np.zeros(B.n, bool)
        used[np.concatenate([B.rep[0][live], B.rep[1][live]])] = True
        used = used[B.to].any(axis=0)                             # the same for all images of an operator
        size = np.where(used, delta[b], np.minimum(delta[b], 2e-11))
        out.append(np.ceil(size * B.factor**2 * P.unit / float(GRID)).astype(np.int64))
    return out


def exact_floor(P, x, lam, d):
    """The bound per site as a fraction, if the matrices X(k) + diag d are positive."""
    T, m = P.T, len(P.T.keys)
    total, size = np.zeros(m, dtype=np.int64), np.zeros(m)

    def add(key, val):
        np.add.at(total, T.place(key), val)
        np.add.at(size, T.place(key), abs(val.astype(float)))

    for b, (B, parts, lone) in enumerate(zip(P.blocks, T.products, T.lone)):
        s = P.start[b]
        weight = x[s:s + B.count] * B.size.astype(np.int64)
        left, right, r = B.rep
        same = (left == right) & (r == 0).all(1)
        weight[same] += np.bincount(B.to.min(axis=0), d[b], minlength=B.n).astype(np.int64)[left[same]]
        for (row, key, val), j in zip(parts, P.integer if B.kind else [1]):
            add(key, weight[row] * val.astype(np.int64) * j)
        if B.identity:
            s += B.count
            row, key, val = lone
            add(key, 2 * x[s:s + len(B.lone)][row] * B.lone_size.astype(np.int64)[row] * val.astype(np.int64))
            add(np.zeros(1, np.uint64), x[s + len(B.lone):s + len(B.lone) + 1])
    used = np.zeros(len(T.equalities), dtype=np.int64)
    used[P.eq_ids] = lam
    for (row, key, val), j in zip(T.rest, P.integer):
        live = used[row] != 0
        assert np.isin(key[live], T.keys).all()
        add(key[live], used[row[live]] * val[live].astype(np.int64) * j)
    for e, j in zip(T.energy, P.integer):                     # energy times `unit`; 1.5 = 3/2
        at = np.nonzero(e)[0]
        assert len(at) == 1 and e[at[0]] == 1.5
        total[at] -= 3 * j * (GRID.denominator // 2)
        size[at] += 3 * j * (GRID.denominator // 2)
    assert size.max() < 2.0**62                               # no overflow of the 64-bit sums
    paid = sum(int(a) * int(b) for a, b in zip(np.unique(T.most), [abs(total[1:][T.most[1:] == a]).astype(object).sum() for a in np.unique(T.most)]))
    return (-int(total[0]) - paid) * GRID / P.unit


def real_space(P, x, d):
    """For each block the numbers N_ij(r) for i <= j: x_r + diag d, scaled by the factors of the operators."""
    out = []
    for b, B in enumerate(P.blocks):
        s, nr = P.start[b], len(B.r)
        full = np.zeros(len(B.i) * nr)
        full[B.at] = x[s:s + B.count][B.member] * np.sign(B.sign)
        full = full.reshape(-1, nr)
        origin = np.nonzero((B.r == 0).all(1))[0][0]
        full[B.i == B.j, origin] += d[b]
        scale = float(GRID) / P.unit / (B.factor[B.i] * B.factor[B.j])
        lone = None
        if B.identity:
            s += B.count
            lone = x[s:s + len(B.lone)][B.lone_member] * B.lone_sign * float(GRID) / P.unit / B.factor, x[s + len(B.lone)] * float(GRID) / P.unit
        out.append((full * scale[:, None], lone))
    return out


def matrices(B, full, lone, L, ks):
    """Hermitian matrices N(2 pi k / L) for integer pairs ks, with the identity added at zero momentum."""
    angle = 2 * np.pi / L * ((ks @ B.r.T) % L)
    half = np.cos(angle) @ full.T + 1j * (np.sin(angle) @ full.T)
    out = np.zeros((len(ks), B.n, B.n), dtype=complex)
    out[:, B.j, B.i] = half.conj()
    out[:, B.i, B.j] = half
    return out


def wedge(L):
    """One momentum per star of the L x L cell (odd or even L)."""
    return np.array([(a, b) for a in range(L // 2 + 1) for b in range(a + 1)])


def positive(P, x, d, L, room=2e-12, ks=None):
    """True if X(k) + diag d is positive at every momentum of the L x L cell: every Cholesky factorisation of the
    computed matrix minus `room` succeeds, and `room` covers all rounding errors."""
    ks = wedge(L) if ks is None else ks
    for B, (full, lone) in zip(P.blocks, real_space(P, x, d)):
        n = B.n + 1
        most = np.zeros((B.n, B.n))
        most[B.i, B.j] = abs(full).sum(1)
        trace, most = np.trace(most), np.linalg.norm(most + most.T)
        # The entries are sums of at most r terms with cosines and scales good to a few units, off by (r + 40) units of
        # the sum of sizes; a Cholesky factorisation that ends proves positivity up to 8 (n + 4) units of the trace (Rump).
        error = UNIT * ((len(B.r) + 40) * most + 8 * (n + 4) * trace)
        assert error < room / 4, error
        for at in range(0, len(ks), 32):
            part = ks[at:at + 32]
            N = matrices(B, full, lone, L, part) - room * np.eye(B.n)
            if lone is not None and at == 0:
                assert (part[0] == 0).all()
                size = max(lone[1], 1e-300)
                v = lone[0] / size**.5                         # Schur complement of the identity's own entry
                if (v @ v) * UNIT * 8 * n > room / 4 or lone[1] < 0:
                    return False
                N[0] -= np.outer(v, v)
            try:
                np.linalg.cholesky(N)
            except np.linalg.LinAlgError:
                return False
    return True


def real_order(B):
    """For every vector of the real basis in `lines` one of the operators in it."""
    to = B.to[[g for g, m in enumerate(POINT) if (m == -np.eye(2)).all()][0]]
    return np.array([i for i, j in enumerate(to) if i <= j for _ in range(1 + (i < j))])


def lines(B, full):
    """The matrices as M(k) = sum over rho of C_rho cos(k rho) or C_rho sin(k rho), rho the distance of the two centres,
    in the real basis (O_i + O_i')/sqrt2, i (O_i - O_i')/sqrt2 for operators O_i, O_i' that the inversion exchanges."""
    n, reach = B.n, int(abs(B.r).max())
    w = 2 * reach + 3
    inverse = [g for g, m in enumerate(POINT) if (m == -np.eye(2)).all()][0]
    step = (2 * (B.centre[B.j] - B.centre[B.i])).astype(int)      # -1, 0, 1 halves
    Z = np.zeros((n, n, w, w))
    for sign, i, j in ((1, B.i, B.j), (-1, B.j, B.i)):
        h = sign * step
        m = sign * B.r[None] - (h[:, None] < 0) + reach + 1
        Z[i[:, None], j[:, None], m[..., 0], m[..., 1]] = full
    odd, V, c = np.zeros(n, bool), np.zeros((n, n)), 0
    for i, (j, z) in enumerate(zip(B.to[inverse], B.flip[inverse])):
        if i == j:
            V[i, c], odd[c], c = 1, z < 0, c + 1
        elif i < j:
            V[[i, j], c], V[[i, j], c + 1], odd[c + 1], c = [.5**.5, z * .5**.5], [.5**.5, -z * .5**.5], True, c + 2
    V = sp.csr_matrix(V)
    Z = (V.T @ Z.reshape(n, -1)).reshape(n, n, w * w).transpose(1, 0, 2).reshape(n, -1)
    Z = (V.T @ Z).reshape(n, n, w * w).transpose(1, 0, 2)
    half = np.array([2 * B.centre[col.indices[0]] for col in V.T.tocsr()]).astype(int)      # their centres, in halves
    a, b = np.tril_indices(n)
    h = abs(half[b] - half[a])
    group = h[:, 0] * 4 + h[:, 1] * 2 + (odd[a] != odd[b])
    order = np.argsort(group, kind="stable")
    a, b, group = a[order], b[order], group[order]
    coef = Z[a, b] * np.where(~odd[a] & odd[b], -1, 1)[:, None]
    first = np.searchsorted(group, np.arange(9)).astype(np.int64)
    return coef, first, a, b


def least(P, x, L):
    """Least eigenvalue of the scaled matrices of each block on the L x L cell (at most 0; ordinary double precision)."""
    out = []
    zero = [np.zeros(b.n, dtype=np.int64) for b in P.blocks]
    for B, (full, lone) in zip(P.blocks, real_space(P, x, zero)):
        low = 0.0
        ks = wedge(L)
        for at in range(0, len(ks), 32):
            N = matrices(B, full, lone, L, ks[at:at + 32])
            if lone is not None and at == 0:
                N[0] -= np.outer(lone[0], lone[0]) / max(lone[1], 1e-300)
            low = min(low, np.linalg.eigvalsh(N).min())
        out.append(low)
    return out


def curvature(B, full):
    """Numbers D_i with M_xx(k) <= diag D for all real k, where M_ij(k) = sum_r N_ij(r) e^(ik(r + c_j - c_i)), c the centres.

    For a vector v with v'Dv = 1 the function v'M_xx v is a trigonometric polynomial of degree at most reach + 1/2 in each
    direction. On the grid of step 2 pi / L it lies between -low and up, so its distance from the middle (up - low) / 2 is at
    most (up + low) / 2 there, and at most that over cos^2(pi (reach + 1/2) / L) everywhere. D is the same for all images of an
    operator: so M_yy <= diag D as well, and a quarter of the grid is enough (reflections)."""
    L = 48 if B.n > 100 else 128
    apart = B.r[None, :, 0] + (B.centre[B.j] - B.centre[B.i])[:, None, 0]
    bent = -apart**2 * full
    ks = np.array([(a, b) for a in range(L // 2 + 1) for b in range(L // 2 + 1)])
    parts = [ks[at:at + 32] for at in range(0, len(ks), 32)]
    row = np.max([np.linalg.norm(matrices(B, bent, None, L, part), axis=2).max(0) for part in parts], axis=0)
    row = row[B.to].max(axis=0)
    D = np.maximum(row, 1e-3 * row.max())
    values = np.concatenate([np.linalg.eigvalsh(matrices(B, bent, None, L, part) / np.sqrt(np.outer(D, D))) for part in parts])
    up, low = values.max(), -values.min()
    return 1.001 * ((up - low) / 2 + (up + low) / 2 / np.cos(np.pi * (abs(B.r).max() + 0.5) / L)**2) * D


def reserve(B, full, N):
    """What M(k) must exceed on the grid to be positive between its points too, and the number of steps of that grid.

    A function p on a square of side h is at least its bilinear interpolation from the corners minus
    h^2/8 (max p_xx + max p_yy). So M(k) >= h^2/4 diag D at the corners is enough. The grid has N x N points for the
    large block and more for the small ones, where they cost little."""
    steps = N * (1 if B.n > 100 else 10 if B.kind else 3)
    return curvature(B, full) * (2 * np.pi / steps)**2 / 4 + 1e-11, steps


def valley(B, full, need, L):
    """Least eigenvalue of M(k) - diag need on the L x L grid (ordinary double precision)."""
    ks = wedge(L)
    return min(np.linalg.eigvalsh(matrices(B, full, None, L, ks[at:at + 32]) - np.diag(need)).min() for at in range(0, len(ks), 32))


def everywhere(P, x, lam, N, log=print):
    """Floor for every cell with sides >= width and for the infinite lattice, from positivity at every real momentum."""
    lib = library("dense")
    lib.dense.restype = ctypes.c_int64
    delta = []
    for B, (full, _) in zip(P.blocks, real_space(P, x, [np.zeros(b.n, dtype=np.int64) for b in P.blocks])):
        coef, first, a, b = lines(B, full)
        size = abs(coef).sum(1)
        live = np.zeros(B.n, bool)                                # operators without entries need no test
        live[a[size > 0]] = live[b[size > 0]] = True
        place, keep = np.cumsum(live) - 1, live[a] & live[b]
        first = np.concatenate([[0], np.cumsum(keep)])[first]
        coef, a, b, n = np.ascontiguousarray(coef[keep]), place[a[keep]].astype(np.int32), place[b[keep]].astype(np.int32), int(live.sum())
        w, size = int(round(coef.shape[1]**.5)), size[keep]
        # rounding as in `positive`; the sums over x and y have w terms each
        error = UNIT * ((2 * w + 40) * 2 * np.linalg.norm(size) + 8 * (n + 4) * size[a == b].sum())
        assert error < 1e-11 / 4, error
        g = np.arange(8, dtype=np.int32)
        hx, hy, kind = (g // 4).astype(np.int32), (g // 2 % 2).astype(np.int32), (g % 2).astype(np.int32)
        need, steps = reserve(B, full, N)
        assert steps % 2 == 0
        lift, low = 0 * need, valley(B, full, need, 36)
        if low < -0.2 * need.max():                               # not made for all momenta: the whole reserve is lifted
            lift, low = need, valley(B, full, 0 * need, 36)
        extra, bad, seen = (2.5 if B.identity else 1) * max(-low, 0) + 3e-10, 1, np.zeros(1, dtype=np.int64)
        while bad:
            extra *= 1.2
            # the real basis mixes only images of one operator, for which need and lift agree
            basis = np.nonzero(live)[0]
            shift = np.ascontiguousarray((need - lift)[real_order(B)][basis] - extra)
            bad = lib.dense(n, w // 2, 8, ptr(first), ptr(hx), ptr(hy), ptr(kind), ptr(a), ptr(b), ptr(coef), ptr(shift),
                            steps, 0, steps // 2 + 1, ptr(seen), pointer(cython_lapack, "dpotrf"), pointer(cython_blas, "dgemm"))
            assert seen[0] == (steps // 2 + 1) * (steps // 2 + 2) // 2
            log(f"block of {n}: {seen[0]} momenta, reserve {need.max():.1e}, lift {(lift + extra).max():.1e}, failures {bad}", flush=True)
        delta.append(lift + extra)
    d = lifts(P, x, delta)
    assert positive(P, x, d, N, ks=np.zeros((1, 2), dtype=int))      # zero momentum, with the identity
    return exact_floor(P, x, lam, d)
