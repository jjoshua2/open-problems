import numpy as np, pair

def load(bc, T=None):
    z = np.load(f"mf_{bc}.npz")
    bonds = z["bonds"]; N = z["h"].shape[0]
    e, v = z["e"], z["v"]
    n = N // 2
    if T is None:
        U = v[:, :n]
        f = U @ U.T * N / 2
    else:
        mu = (e[n - 1] + e[n]) / 2
        occ = 1 / (1 + np.exp(np.clip((e - mu) / T, -500, 500)))
        f = (v * occ) @ v.T * N / 2
    return pair.Cell(N, bonds, 1., f)

def start(C, seed, N=576):
    r = np.random.default_rng(seed)
    return np.array([r.permutation(np.repeat([1, -1], N // 2)) for _ in range(C)], np.int32)
