"""Evaluates a small certificate with explicit matrices of 4^n states (c, c' as matrices with sign strings; the t-J space by projection):
the floor -T ln lambda_max(Y) + mu n must agree with check.py.  Coupling paths only serve to read X and L from the certificate.

usage: python3 fullspace.py certificates/small/U8_5.npz"""
import math, sys
from fractions import Fraction as Fr
import numpy as np
import check, models
from check_algebra import modes, vectors
from paths import paths


def main(path):
    cert = check.load(path)
    kind, *par = cert["model"]; par = [float(Fr(x)) for x in par]
    lat, model = getattr(models, kind)(*par)
    space, P, n = model[0], cert["cluster"], len(cert["cluster"])
    T, mu, ix = cert["T"], cert["mu"], {p: i for i, p in enumerate(P)}
    L = check.propose(cert, lat, model, 25)
    c = modes(n)
    num = [[x.T @ x for x in c[j]] for j in range(n)]
    one = np.eye(4 ** n)

    def carried(X, sites):
        """The operator with path matrices X on the given sites, as a 4^n matrix: built on the first places, then carried to its sites."""
        k = len(sites); vec, R = vectors(k, space), paths(k, space)
        small = np.zeros((4 ** k,) * 2)
        for S, v in R.p.items():
            B = np.array([vec[p] for p in v]); small += np.einsum("amx,ab,bmy->xy", B, X[S], B, optimize=True)
        return move(np.kron(small, np.eye(4 ** (n - k))), [ix[s] for s in sites] + [i for i in range(n) if P[i] not in sites])

    def move(O, target):
        """V O V' with V c_j V' = c_target[j]."""
        at = list(range(n))                                                  # at[j]: present place of the modes that started at j
        for j in range(n):
            a, b = at[j], target[j]
            if a != b:
                for spin in (0, 1): d = c[a][spin] - c[b][spin]; V = one - d.T @ d; O = V @ O @ V.T
                at = [b if x == a else a if x == b else x for x in at]
        return O

    K = np.zeros((4 ** n,) * 2)
    for sites, x in cert["weights"]:
        i = [ix[s] for s in sites]; x = float(Fr(x))
        if len(i) == 1: K += x * (par[0] if space == "hubbard" else 0) * num[i[0]][0] @ num[i[0]][1]; continue
        near = lat.r2(*sites) == 1
        hop = sum(c[i[0]][s].T @ c[i[1]][s] + c[i[1]][s].T @ c[i[0]][s] for s in (0, 1))
        K -= x * (1. if near else par[1]) * hop
        if space == "tj":
            plus = [c[j][0].T @ c[j][1] for j in i]; z = [(num[j][0] - num[j][1]) / 2 for j in i]; tot = [num[j][0] + num[j][1] for j in i]
            K += x * par[0] * (z[0] @ z[1] + (plus[0] @ plus[1].T + plus[0].T @ plus[1]) / 2 - tot[0] @ tot[1] / 4)
    for (R, Q), X in zip(cert["overlaps"], cert["X"]): K += carried(X, R) - carried(X, Q)
    A = P[:-1]
    M = (mu * sum(num[j][0] + num[j][1] for j in range(n)) / n - K) / T + carried(L, A)
    group = lat.maps(P, P, n)
    M = sum(move(M, [ix[m[p]] for p in P]) for m in group) / len(group)
    keep = np.arange(4 ** n)
    small = np.arange(4 ** (n - 1))
    if space == "tj":                                                       # no doubly occupied site
        good = lambda k, m: all((k >> (2 * j)) & 3 != 3 for j in range(m))
        keep, small = [np.array([k for k in range(4 ** m) if good(k, m)]) for m in (n, n - 1)]
        M = M[np.ix_(keep, keep)]
    w, v = np.linalg.eigh((M + M.T) / 2)
    E = np.zeros((4 ** n,) * 2); E[np.ix_(keep, keep)] = (v * np.exp(w - w[-1])) @ v.T
    R = np.trace(E.reshape(4 ** (n - 1), 4, 4 ** (n - 1), 4), axis1=1, axis2=3)[np.ix_(small, small)]
    vec, Lf = vectors(n - 1, space), np.zeros((4 ** (n - 1),) * 2)
    for S, u in paths(n - 1, space).p.items(): B = np.array([vec[p] for p in u]); Lf += np.einsum("amx,ab,bmy->xy", B, L[S], B, optimize=True)
    l, V = np.linalg.eigh(Lf[np.ix_(small, small)])
    d = l[:, None] - l[None]
    near = abs(d) < 1e-7
    ker = np.where(near, np.exp(-l)[:, None], d / np.where(near, 1., np.exp(l)[:, None] - np.exp(l)[None]))
    Y = V.T @ R @ V * ker
    value = -T * (math.log(np.linalg.eigvalsh((Y + Y.T) / 2)[-1]) + w[-1])
    print(f"{path}: explicit matrices {value:.9f}, symmetries {len(group)}")
    check.check(path)


if __name__ == "__main__":
    for x in sys.argv[1:]: main(x)
