"""Real-space singlet BCS pair function f = V U^-1 from the negative-energy BdG states; open or periodic hopping."""
import numpy as np
def hop(L, M, periodic, t=1., t2=0.):
    N = L * M; h = np.zeros((N, N)); ix = lambda x, y: (x % L) * M + y % M
    for x in range(L):
        for y in range(M):
            for dx, dy in ((1, 0), (0, 1)):
                if periodic or (0 <= x + dx < L and 0 <= y + dy < M):
                    i, j = ix(x, y), ix(x + dx, y + dy); h[i, j] -= t; h[j, i] -= t
            for dx, dy in ((1, 1), (1, -1)):
                if t2 and (periodic or (0 <= x + dx < L and 0 <= y + dy < M)):
                    i, j = ix(x, y), ix(x + dx, y + dy); h[i, j] -= t2; h[j, i] -= t2
    return h
def pairing(L, M, periodic, d=1., dxy=.2, p2=0.):
    N = L * M; D = np.zeros((N, N)); ix = lambda x, y: (x % L) * M + y % M
    for x in range(L):
        for y in range(M):
            for dx, dy, w in ((1, 0, d), (0, 1, -d), (2, 2, p2), (2, -2, -p2)):
                if periodic or (0 <= x + dx < L and 0 <= y + dy < M):
                    i, j = ix(x, y), ix(x + dx, y + dy); D[i, j] += w; D[j, i] += w
    return D
def bdg(h, D, mu=0., stag=None):
    N = len(h); A = np.block([[h - mu * np.eye(N), D], [D.T, -(h - mu * np.eye(N))]])
    if stag is not None: A[:N, :N] += np.diag(stag); A[N:, N:] += np.diag(stag)
    e, V = np.linalg.eigh(A); occ = V[:, :N]  # negative energies
    u, v = occ[:N], occ[N:]
    return v @ np.linalg.inv(u), e
