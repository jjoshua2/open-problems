import numpy as np

def bdgp(N, xy, bonds, t=1.0, mu=0.0, dx=1.0, dy=-1.0, maf=0.0, nnx=0.0, nny=0.0, stag=None, twist=0.0):
    K = np.zeros((N, N))
    for i, j in bonds:
        K[i, j] -= t; K[j, i] -= t
    if twist:
        K = K + twist * np.eye(N) * 0  # placeholder
    if stag is None:
        stag = np.array([(-1.0) ** (x + y) for x, y in xy])
    D = np.zeros((N, N))
    for i, j in bonds:
        s = dx if xy[i][0] != xy[j][0] else dy
        D[i, j] += s; D[j, i] += s
    nnb = [(i, j) for i in range(N) for j in range(i + 1, N)
           if abs(xy[i][0] - xy[j][0]) == 1 and abs(xy[i][1] - xy[j][1]) == 1]
    for i, j in nnb:
        s = nnx if (xy[i][0] - xy[j][0]) * (xy[i][1] - xy[j][1]) > 0 else nny
        D[i, j] += s; D[j, i] += s
    M = np.zeros((2 * N, 2 * N))
    M[:N, :N] = K - mu * np.eye(N) - maf * np.diag(stag)
    M[N:, N:] = -(K - mu * np.eye(N)) - maf * np.diag(stag)
    M[:N, N:] = D; M[N:, :N] = D.T
    w, v = np.linalg.eigh(M)
    # take N lowest; if degenerate at boundary, fine
    order = np.argsort(w)
    occ = order[:N]
    U = v[:N, occ]; V = v[N:, occ]
    sv = np.linalg.svd(U, compute_uv=False)
    return U, V, w[occ], sv

def pairing_F(U, V, M, tol=1e-7):
    """AGP geminal of the number-projected BdG state with M pairs, robust to singular U.
    Returns ('det', F) with psi = det F[ups, dns], or ('ext', F, P, Q) with
    psi = det [[F[ups,dns], P[ups]], [Q[dns]^T, 0]] (k = M - rank extra columns)."""
    N = U.shape[0]
    Up, sp, Vtp = np.linalg.svd(U)
    rank = int(np.sum(sp > tol * sp[0]))
    k = M - rank
    Uinv_pinv = (Vtp.T[:, :rank] / sp[:rank]) @ Up[:, :rank].T
    F = V @ Uinv_pinv
    if k <= 0:
        return ('det', F)
    P = Up[:, rank:M] if Up.shape[1] >= M else Up[:, rank:]
    # left null vectors of U: Up[:, rank:]
    P = Up[:, rank:]
    Q = V @ Vtp.T[:, rank:]
    return ('ext', F, P, Q)

def amp(conf, N, pf):
    ups = [i for i in range(N) if conf[i] == 1]
    dns = [i for i in range(N) if conf[i] == 2]
    if pf[0] == 'det':
        F = pf[1]
        return np.linalg.det(F[np.ix_(ups, dns)])
    _, F, P, Q = pf
    M = len(ups); k = P.shape[1]
    A = np.zeros((M + k, M + k))
    A[:M, :M] = F[np.ix_(ups, dns)]
    A[:M, M:] = P[ups, :]
    A[M:, :M] = Q[dns, :].T
    return np.linalg.det(A)
