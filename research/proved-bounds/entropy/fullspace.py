"""Independent evaluation of a certificate in the space of all 2^n spin states (floating point).  Coupling paths only serve to read X and L.
usage: python3 fullspace.py certificates/kagome11.npz        (up to 12 sites)"""
import math, sys
import numpy as np
import check
from exact import coupled
from paths import paths


def full(X, m):
    """The 2^m matrix of an operator given by one matrix per total spin."""
    st, out = coupled(m), np.zeros((1 << m,) * 2)
    for q, x in X.items():
        for M in range(q + 1): V = np.array([st[p][M] for p in paths(m).p[q]]); out += V.T @ x @ V
    return out


def place(X, at, n):
    """X on the spins `at` of n spins."""
    order = list(at) + [i for i in range(n) if i not in at]               # axis k of the product belongs to spin order[k]
    back = [order.index(i) for i in range(n)]
    big = np.kron(X, np.eye(1 << (n - len(at)))).reshape((2,) * (2 * n))
    return big.transpose(back + [n + i for i in back]).reshape(1 << n, 1 << n)


def value(cert):
    lat, H, _ = check.geometry(cert)
    P, c = cert["clusters"][0]; n, T = len(P), cert["T"][0]; ix = {p: i for i, p in enumerate(P)}; m = n - len(c)
    swap = np.eye(4)[[0, 2, 1, 3]]                                        # S.S = swap / 2 - 1 / 4
    M = place(full(cert["L"], m), range(m), n)
    for p, q, x in H[0]: M -= float(x) / T * place(swap / 2 - np.eye(4) / 4, [ix[p], ix[q]], n)
    for (_, _, R, Q), X in zip(cert["overlaps"], cert["X"]):
        X = full(X, len(R)) / T
        M -= place(X, [ix[p] for p in R], n) - place(X, [ix[p] for p in Q], n)
    M = sum(place(M, [ix[g[p]] for p in P], n) for g in lat.maps(P, P, n)) / len(lat.maps(P, P, n))
    e, V = np.linalg.eigh(M); V = V * np.exp(e / 2)
    R = np.einsum("aibi->ab", (V @ V.T).reshape(1 << m, 1 << len(c), 1 << m, 1 << len(c)))
    l, V = np.linalg.eigh(full(cert["L"], m))
    d = abs(l[:, None] - l) / 2; d[d < 1e-6] = 1e-6
    return -T * math.log(np.linalg.eigvalsh(V.T @ R @ V * d / np.sinh(d) * np.exp(-(l[:, None] + l) / 2))[-1])


if __name__ == "__main__":
    for name in sys.argv[1:]:
        floor, _ = check.check(name)
        v = value(check.load(name))
        print(f"{name}: all spin states {v:.9f}, check.py {floor:.7f}, difference {v - floor:.1e} (must be >= 0)", flush=True)
