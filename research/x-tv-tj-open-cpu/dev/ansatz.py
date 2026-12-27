import numpy as np

def bdg_pairing(N, xy, bonds, t=1.0, mu=0.0, delta=1.0, maf=0.0, dnext=0.0, nn_bonds_d=None, stag=None):
    """Return F[i,j] (up at i, down at j) from the BdG ground state of
    H = -t hop - mu n -/+ maf staggered, pairing delta on x bonds minus delta on y bonds (+ dnext on diagonals)."""
    K = np.zeros((N, N))
    for i, j in bonds:
        K[i, j] -= t; K[j, i] -= t
    if stag is None:
        stag = np.array([(-1.0) ** (x + y) for x, y in xy])
    D = np.zeros((N, N))
    for i, j in bonds:
        if xy[i][0] != xy[j][0]:
            D[i, j] += delta; D[j, i] += delta
        else:
            D[i, j] -= delta; D[j, i] -= delta
    if dnext and nn_bonds_d:
        for i, j in nn_bonds_d:
            D[i, j] += dnext; D[j, i] += dnext
    M = np.zeros((2 * N, 2 * N))
    M[:N, :N] = K - mu * np.eye(N) - maf * np.diag(stag)
    M[N:, N:] = -(K - mu * np.eye(N)) - maf * np.diag(stag)
    M[:N, N:] = D
    M[N:, :N] = D.T
    w, v = np.linalg.eigh(M)
    occ = w < 0
    U = v[:N, occ]; V = v[N:, occ]
    # F = V U^{-1}: solve U^T F^T = V^T
    F = np.linalg.solve(U.T, V.T).T
    return F

def conf_to_sites(conf, N):
    ups = [i for i in range(N) if conf[i] == 1]
    dns = [i for i in range(N) if conf[i] == 2]
    return ups, dns

def log_amp(conf, N, F):
    ups, dns = conf_to_sites(conf, N)
    if len(ups) != len(dns):
        return -np.inf, 0.0
    M = F[np.ix_(ups, dns)]
    sgn, ld = np.linalg.slogdet(M)
    return ld, sgn
