"""Fewer rows and variables for the solver. Nothing here has to be trusted: proof.py uses the full tables.

1. `linked`: a Gram entry that contains a moment found nowhere else must have multiplier zero. Such free
   entries are dropped (this is what makes one certificate serve every cell).
2. `reduce`: many moments occur only in ground-state blocks, equalities or entries of eight spins, always
   in the same few combinations. A basis of these combinations replaces them.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.csgraph as graph
from scipy.linalg import lapack, solve_triangular

SPINS = np.uint64(2**63 - 1)


def largest(M):
    return abs(M).max() if M.nnz else 0.0


def linked(rows, held):
    """Rows that can have a nonzero multiplier; held: columns that need not cancel."""
    S = (abs(rows) > 1e-12).astype(float).tocsr()
    alive = np.ones(S.shape[0])
    while True:
        single = (S.T @ alive == 1) & ~held
        drop = (S @ single.astype(float) > 0) & (alive > 0)
        if not drop.any():
            break
        alive[drop] = 0
    # small groups of rows that are linearly independent on their own
    at = np.nonzero(alive)[0]
    M = rows[at][:, ~held].tocsr()
    count, label = graph.connected_components((abs(M) @ abs(M).T), directed=False)
    size = np.bincount(label, minlength=count)
    alive[at[(size[label] == 1) & (np.diff(M.indptr) > 0)]] = 0
    order = np.argsort(label, kind="stable")
    cut = np.concatenate([[0], np.cumsum(size)])
    for a, b in zip(cut[:-1], cut[1:]):
        if not 1 < b - a <= 60:
            continue
        part = M[order[a:b]]
        dense = part[:, np.unique(part.indices)].toarray()
        if dense.size:
            u, s, _ = np.linalg.svd(dense)
            null = u[:, (s > 1e-9 * s[0]).sum():]
            alive[at[order[a:b]][(abs(null) < 1e-9).all(1)]] = 0
    return alive > 0


def proportional(R):
    """Groups of rows that are multiples of each other: first member of each group, group and factor of each row."""
    probe = [R @ np.random.default_rng(i).normal(size=R.shape[1]) for i in (1, 2, 3)]
    live = np.diff(R.indptr) > 0
    base = np.where(live, probe[0], 1)
    ratio = np.stack([np.round(np.where(live, p / base, np.inf), 7) for p in probe[1:]], axis=1)
    _, first, group = np.unique(ratio, axis=0, return_index=True, return_inverse=True)
    group = group.ravel()
    factor = np.where(live, probe[0] / np.where(live, probe[0][first][group], 1), 0)
    return first, group, factor, live


def basis_rows(U):
    """X and rows b with U = X U[b], one connected component of rows at a time."""
    G = (U @ U.T).tocsr()
    count, label = graph.connected_components(G, directed=False)
    order = np.argsort(label, kind="stable")
    cut = np.concatenate([[0], np.cumsum(np.bincount(label, minlength=count))])
    G = G[order][:, order]
    rows, cols, vals, basis = [], [], [], []
    for a, b in zip(cut[:-1], cut[1:]):
        idx = order[a:b]
        if b - a == 1:
            K, chosen = np.ones((1, 1)), np.zeros(1, int)
        else:
            f, pivot, rank, _ = lapack.dpstrf(G[a:b, a:b].toarray(), lower=1, tol=1e-9)
            pivot = pivot - 1
            chosen, rest = pivot[:rank], pivot[rank:]
            K = np.zeros((b - a, rank))
            K[chosen, np.arange(rank)] = 1
            if len(rest):
                F = np.tril(f)[:rank, :rank]
                K[rest] = solve_triangular(F, np.tril(f)[rank:, :rank].T, lower=True, trans=1).T
                Ub, Ur = U[idx[chosen]], U[idx[rest]]
                for _ in range(2):          # refine: the Gram matrix has lost half the digits
                    miss = np.asarray(((Ur - sp.csr_matrix(K[rest]) @ Ub) @ Ub.T).todense())
                    K[rest] += solve_triangular(F, solve_triangular(F, miss.T, lower=True), lower=True, trans=1).T
            K[abs(K) < 1e-12] = 0
        x, y = np.nonzero(K)
        rows.append(idx[x]); cols.append(y + len(basis)); vals.append(K[x, y])
        basis += list(idx[chosen])
    X = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(U.shape[0], len(basis)))
    assert largest(X @ U[basis] - U) < 1e-7
    return X, np.array(basis)


def reduce(P, log=print, spins=8):
    """Changes A, B, c, keys of P in place and sets P.alive (rows of A in use) and P.combine (equalities in terms of the old ones)."""
    m, rows, eqs = len(P.keys), P.A.shape[0], P.B.shape[0]
    held = P.c != 0
    held[0] = True
    keep = linked(sp.vstack([P.A, P.B]).tocsr(), held)
    P.alive, eq = keep[:rows].copy(), np.nonzero(keep[rows:])[0]
    A = (sp.diags(P.alive.astype(float)) @ P.A).tocsr()
    A.eliminate_zeros()
    B = P.B[eq]
    combine = sp.csr_matrix((np.ones(len(eq)), (np.arange(len(eq)), eq)), shape=(len(eq), eqs)).toarray()
    log(f"{rows} entry classes, {P.alive.sum()} linked, {len(eq)} equalities linked", flush=True)
    known = np.zeros(m, bool)                      # moments that stay variables of their own
    known[np.unique(A[P.kinds == 0].indices)] = True
    known |= held
    known &= (P.keys & SPINS) < (np.uint64(1) << np.uint64(18 * (spins // 2 - 1)))
    whole = sp.vstack([A, B]).tocsr()
    R, K = whole[:, ~known].tocsr(), whole[:, known].tocsr()
    R.sum_duplicates(); R.eliminate_zeros()
    if R.nnz:
        first, group, factor, live = proportional(R)
        good = live[first]
        place = np.full(len(first), -1)
        place[good] = np.arange(good.sum())
        U = R[first[good]]
        size = np.sqrt(np.asarray(U.multiply(U).sum(1)).ravel())
        U = (sp.diags(1 / size) @ U).tocsr()
        X, basis = basis_rows(U)
        ok = np.nonzero(place[group] >= 0)[0]
        lift = sp.csr_matrix((factor[ok], (ok, place[group][ok])), shape=(R.shape[0], U.shape[0]))
        new = (lift @ sp.diags(size) @ X).tocsr()
        assert largest(new @ U[basis] - R) < 1e-5
        # Each basis form takes its known part along, so its entry becomes a variable by itself and the factor stays sparse.
        along = (sp.diags(1 / size[basis]) @ K[first[good][basis]]).tocsr()
        K = (K - new @ along).tocsr()
        K.data[abs(K.data) < 1e-10] = 0
        K.eliminate_zeros()
        whole = sp.hstack([K, new]).tocsr()
        c, extra = np.concatenate([P.c[known], np.zeros(len(basis))]), len(basis)
    else:
        whole, c, extra = K, P.c[known], 0
    A, B = whole[:rows], whole[rows:]
    # A variable that only equalities contain is free: keep the combinations of equalities without it.
    seen = np.zeros(whole.shape[1], bool)
    seen[0] = True
    seen[np.unique(A.indices)] = True
    if B.shape[0]:
        F = B[:, ~seen].toarray()
        norm = np.linalg.norm(F, axis=1)
        far = norm > 1e-9
        C = np.eye(len(F))[~far]
        if far.any():
            u, s, _ = np.linalg.svd(F[far] / norm[far, None])
            D = np.zeros((len(u) - (s > 1e-9).sum(), len(F)))
            D[:, far] = u[:, (s > 1e-9).sum():].T / norm[far]
            C = np.concatenate([C, D])
        dense = C @ B[:, seen].toarray()
        dense[abs(dense) < 1e-11] = 0
        # orthonormal combinations of what is left
        u, s, vt = np.linalg.svd(dense, full_matrices=False)
        rank = (s > 1e-9).sum()
        combine = (u[:, :rank] / s[:rank]).T @ C @ combine
        v = vt[:rank]
        v[abs(v) < 1e-13] = 0
        B = sp.csr_matrix(v)
    P.A, P.B, P.c, P.combine = A[:, seen], B, c[seen], combine
    P.keys = P.most = None
    # free entries may show up only now
    held = P.c != 0
    held[0] = True
    keep = linked(sp.vstack([P.A, P.B]).tocsr(), held)[:rows]
    log(f"{m} moments reduced to {P.A.shape[1]} ({extra} combinations), {P.B.shape[0]} equalities; "
        f"{(P.alive & ~keep).sum()} more entries are free", flush=True)
    return P
