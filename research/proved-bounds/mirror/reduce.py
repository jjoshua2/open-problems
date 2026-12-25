"""Fewer variables for the solver: combinations of moments instead of the moments themselves.

Many moments occur only in ground-state blocks, equalities or entries of eight spins, always in the
same few combinations. A basis of these combinations replaces them. The matrices Z that are allowed
stay the same, and proof.py works on the original problem, so nothing here has to be trusted.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.csgraph as graph
from scipy.linalg import lapack, solve_triangular

SPINS = np.uint64(2**63 - 1)


def largest(M):
    return abs(M).max() if M.nnz else 0.0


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
    """Changes P in place; `restore` brings the original back."""
    m = len(P.keys)
    known = np.zeros(m, bool)                      # moments that stay variables of their own
    known[0] = True
    used = []
    for b, A in zip(P.blocks, P.A):
        used.append(np.bincount(b.gather.ravel(), minlength=A.shape[0]) > 0)
        if b.kind == 0:
            known[np.unique(A[used[-1]].indices)] = True
    known |= P.c != 0
    known &= (P.keys & SPINS) < (np.uint64(1) << np.uint64(18 * (spins // 2 - 1)))
    P.big, P.combine = dict(keys=P.keys, A=P.A, B=P.B, c=P.c, most=P.most), None
    if known.all():
        return P
    whole = sp.vstack([sp.diags(u.astype(float)) @ A for u, A in zip(used, P.A)] + [P.B]).tocsr()
    R, K = whole[:, ~known].tocsr(), whole[:, known].tocsr()
    del whole
    R.sum_duplicates(); R.eliminate_zeros()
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
    most = np.asarray(abs(U[basis]) @ P.most[~known]).ravel() + np.asarray(abs(along) @ P.most[known]).ravel()
    at, parts = 0, []
    for M in list(P.A) + [P.B]:
        parts.append(sp.hstack([K[at:at + M.shape[0]], new[at:at + M.shape[0]]]).tocsr())
        at += M.shape[0]
    *P.A, P.B = parts
    P.c = np.concatenate([P.c[known], np.zeros(len(basis))])
    P.most = np.concatenate([P.most[known], most])
    P.keys = np.concatenate([P.keys[known], np.zeros(len(basis), np.uint64)])
    # A variable that only equalities contain is free: keep the combinations of equalities without it.
    seen = np.zeros(len(P.keys), bool)
    seen[0] = True
    for A in P.A:
        seen[np.unique(A.indices)] = True
    if P.B.shape[0]:
        F = P.B[:, ~seen].toarray()
        norm = np.linalg.norm(F, axis=1)
        rows = norm > 1e-9
        C = np.eye(len(F))[~rows]
        if rows.any():
            u, s, _ = np.linalg.svd(F[rows] / norm[rows, None])
            D = np.zeros((len(u) - (s > 1e-9).sum(), len(F)))
            D[:, rows] = u[:, (s > 1e-9).sum():].T / norm[rows]
            C = np.concatenate([C, D])
        B = C @ P.B[:, seen].toarray()
        B[abs(B) < 1e-11] = 0
        rows = np.linalg.norm(B, axis=1) > 1e-9
        P.combine, P.B = C[rows], sp.csr_matrix(B[rows])
        P.A = [A[:, seen] for A in P.A]
        P.c, P.most, P.keys = P.c[seen], P.most[seen], P.keys[seen]
    log(f"{m} moments reduced to {len(P.keys)}, {P.B.shape[0]} equalities", flush=True)
    return P


def restore(P, lam):
    """The original problem again, and the multipliers of its equalities."""
    if P.combine is not None:
        lam = P.combine.T @ lam
    for k, v in P.big.items():
        setattr(P, k, v)
    return lam


def project(P, lam):
    """Multipliers of the reduced equalities from those of the original ones."""
    return lam if P.combine is None else np.linalg.lstsq(P.combine.T, lam, rcond=None)[0]
