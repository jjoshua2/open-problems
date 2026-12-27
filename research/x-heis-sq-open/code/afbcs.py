import numpy as np, sys
from scipy.linalg import eigh

def bonds(L):
    B = []
    for x in range(L):
        for y in range(L):
            i = x*L + y
            if x+1 < L: B.append((i, (x+1)*L + y, 'x'))
            if y+1 < L: B.append((i, x*L + y + 1, 'y'))
    return B

def pairing(L, delta, haf, t=1.0):
    N = L*L
    h = np.zeros((N, N))
    D = np.zeros((N, N))
    for i, j, d in bonds(L):
        h[i, j] -= t; h[j, i] -= t
        val = delta if d == 'x' else -delta
        D[i, j] += val; D[j, i] += val
    eta = np.array([1 if ((i//L + i%L) & 1) == 0 else -1 for i in range(N)], float)
    # up sees +haf*eta, down sees -haf*eta
    hup = h + np.diag(haf*eta)
    hdn = h - np.diag(haf*eta)
    M = np.block([[hup, D], [D.T, -hdn]])
    w, vec = eigh(M)
    # negative-energy modes
    occ = np.where(w < 0)[0]
    U = vec[:N, occ]
    V = vec[N:, occ]
    # F such that amplitude ~ det F[up, down]
    F = U @ np.linalg.pinv(V)
    return F, w

if __name__ == "__main__":
    L = int(sys.argv[1]); delta = float(sys.argv[2]); haf = float(sys.argv[3])
    F, w = pairing(L, delta, haf)
    np.save(sys.argv[4], F)
    print("saved", F.shape, "min|w|", np.min(np.abs(w)), "finite", np.isfinite(F).all(), "max", np.max(np.abs(F)))
