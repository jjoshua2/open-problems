
import numpy as np, sys, os, json, time
from tjvmc import *

def pair_classes(N, xy):
    """class index for each pair (i,j): (|dx|,|dy|) unordered -> id"""
    keys = {}
    cls = -np.ones((N, N), dtype=int)
    for i in range(N):
        for j in range(i + 1, N):
            dx = abs(xy[i][0] - xy[j][0]); dy = abs(xy[i][1] - xy[j][1])
            k = (min(dx, dy), max(dx, dy)) if True else None
            # keep orientation: dx along x, dy along y (lattice not square -> distinct)
            k = (dx, dy)
            if k not in keys: keys[k] = len(keys)
            cls[i, j] = cls[j, i] = keys[k]
    return cls, keys

def features(S, cls, ncls):
    """S: (n, N) site codes. returns hh, ss, hs features (n, ncls)"""
    n = S.shape[0]; N = S.shape[1]
    H = (S == 0).astype(float)
    Z = np.where(S == 1, 0.5, np.where(S == 2, -0.5, 0.0))
    hh = np.zeros((n, ncls)); ss = np.zeros((n, ncls)); hs = np.zeros((n, ncls))
    for i in range(N):
        for j in range(i + 1, N):
            c = cls[i, j]
            hh[:, c] += H[:, i] * H[:, j]
            ss[:, c] += Z[:, i] * Z[:, j]
            hs[:, c] += H[:, i] * Z[:, j] + H[:, j] * Z[:, i]
    return hh, ss, hs

def sample(nwalk, burn, nsweep, thin, seed):
    """python Metropolis using C++ logpsi_codes; returns site-code samples"""
    rng = np.random.default_rng(seed)
    N = sample.N
    W = []
    LR = []
    for w in range(nwalk):
        while True:
            s = rng.permutation(np.array([1]*sample.NU + [2]*sample.ND + [0]*(N - sample.NU - sample.ND), dtype=np.int8))
            lr, sg = logpsi_codes(s)
            if sg != 0 and np.isfinite(lr): break
        W.append(s); LR.append(lr)
    nbr = sample.NBR
    def sweep():
        for w in range(nwalk):
            for _ in range(N):
                i = rng.integers(N)
                if rng.random() < 0.7: j = nbr[i][rng.integers(len(nbr[i]))]
                else: j = rng.integers(N)
                if i == j or W[w][i] == W[w][j]: continue
                W[w][i], W[w][j] = W[w][j], W[w][i]
                lr, sg = logpsi_codes(W[w])
                if sg != 0 and np.log(rng.random()) < 2 * (lr - LR[w]): LR[w] = lr
                else: W[w][i], W[w][j] = W[w][j], W[w][i]
    for _ in range(burn): sweep()
    out = []
    for _ in range(nsweep):
        for _ in range(thin): sweep()
        for w in range(nwalk): out.append(W[w].copy())
    return np.array(out)

def setup_nbr(N, bonds):
    nbr = [[] for _ in range(N)]
    for i, j in bonds: nbr[i].append(j); nbr[j].append(i)
    sample.NBR = nbr
