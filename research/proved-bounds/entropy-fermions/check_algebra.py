"""Compares the path basis with explicit matrices of 4^n (or 3^n) states: exchanges of sites, hopping, spin and density products,
on-site terms, marginals, and the symmetric form of the exchange of two neighbours."""
import sys
import numpy as np
from paths import paths, word, lower, raise_, hopping, spin_spin, density_density, site_operator


def modes(n):
    """Annihilation operators c[j][s] on n sites; mode order: site 1 up, site 1 down, site 2 up, ..."""
    a, z, e = np.array([[0., 1.], [0., 0.]]), np.diag([1., -1.]), np.eye(2)
    out = []
    for k in range(2 * n):
        m = np.eye(1)
        for i in range(2 * n): m = np.kron(m, z if i < k else a if i == k else e)
        out.append(m)
    return [out[2 * j:2 * j + 2] for j in range(n)]


def vectors(n, kind):
    """The state |path, M = S> .. |path, M = -S> as rows: path -> array (2S+1, 4^n)."""
    site = {"e": np.array([1., 0, 0, 0]), "u": np.array([0, 0, 1., 0]), "d": np.array([0, 1., 0, 0]), "2": np.array([0, 0, 0, 1.])}
    level = {((0, 0),): np.array([[1.]])}
    for k in range(n):
        new = {}
        for p, v in level.items():
            N, S2 = p[-1]
            S = S2 / 2
            new[p + ((N, S2),)] = np.array([np.kron(x, site["e"]) for x in v])
            if kind == "hubbard": new[p + ((N + 2, S2),)] = np.array([np.kron(x, site["2"]) for x in v])
            at = lambda M: v[round(S - M)] if abs(M) <= S + 1e-9 else np.zeros(v.shape[1])
            for T in (S + .5, S - .5):
                if T < 0: continue
                rows = []
                for M in np.arange(T, -T - .1, -1):
                    up, dn = np.sqrt(max(S + M + .5, 0) / (2 * S + 1)), np.sqrt(max(S - M + .5, 0) / (2 * S + 1))
                    if T < S: up, dn = -dn, up
                    rows.append(up * np.kron(at(M - .5), site["u"]) + dn * np.kron(at(M + .5), site["d"]))
                new[p + ((N + 1, round(2 * T)),)] = np.array(rows)
        level = new
    return level


def main(n, kind):
    c, vec, P = modes(n), vectors(n, kind), paths(n, kind)
    B = {S: np.array([vec[p] for p in v]) for S, v in P.p.items()}                       # sector -> (path, M, state)
    low = lambda S, O: np.einsum("amx,xy,bmy->ab", B[S], O, B[S], optimize=True) / (S[1] + 1)
    worst = 0.
    full = sum(np.einsum("amx,amy->xy", b, b) for b in B.values())
    print(kind, n, "sites: states", round(np.trace(full)), "basis error", abs(full @ full - full).max())
    # exchange of neighbours: unitary V with V c_j V' = c_j+1
    for j in range(n - 1):
        V = np.eye(4 ** n)
        for s in (0, 1):
            d = c[j][s] - c[j + 1][s]; V = V @ (np.eye(4 ** n) - d.T @ d)                 # reflection of the mode (c_j - c_j+1)/sqrt 2
        assert abs(V @ c[j][0] @ V.T - c[j + 1][0]).max() < 1e-12 and abs(V @ c[j][1] @ V.T - c[j + 1][1]).max() < 1e-12
        for S in P.p:
            x = low(S, V); y = np.zeros_like(x)
            up, lo, ab, one, sign = P.swap(j, S)
            y[up, up], y[lo, lo], y[up, lo], y[lo, up], y[one, one] = ab[:, 0], -ab[:, 0], ab[:, 1], ab[:, 1], sign
            worst = max(worst, abs(x - y).max())
            z = P.turn([(j,)], S, y); worst = max(worst, abs(z - np.diag(1. - 2 * P.odd([(j,)], S))).max(), abs(P.turn([(j, 1)], S, z) - y).max())
    print("  exchanges", worst); worst = 0.
    num = [sum(x.T @ x for x in c[j]) for j in range(n)]
    pair = [c[j][0].T @ c[j][0] @ c[j][1].T @ c[j][1] for j in range(n)]
    spin = [[(c[j][0].T @ c[j][1] + c[j][1].T @ c[j][0]) / 2, (c[j][0].T @ c[j][1] - c[j][1].T @ c[j][0]) / 2, (c[j][0].T @ c[j][0] - c[j][1].T @ c[j][1]) / 2] for j in range(n)]
    for i in range(n):
        for j in range(n):
            if i == j: continue
            w = word([i, j] + [k for k in range(n) if k not in (i, j)])
            hop = sum(c[i][s].T @ c[j][s] + c[j][s].T @ c[i][s] for s in (0, 1))
            ss = spin[i][0] @ spin[j][0] - spin[i][1] @ spin[j][1] + spin[i][2] @ spin[j][2]
            for X, O in ((hopping(kind), hop), (spin_spin(kind), ss), (density_density(kind), num[i] @ num[j])):
                out = {S: np.zeros((k, k)) for S, k in P.dim.items()}
                raise_(P, w, 2, X, out)
                worst = max([worst] + [abs(out[S] - low(S, O)).max() for S in P.p])
    print("  two-site operators", worst); worst = 0.
    for i in range(n):
        w = word([i] + [k for k in range(n) if k != i])
        for f, O in (((0, 1, 2), num[i]), ((0, 0, 1), pair[i])):
            out = {S: np.zeros((k, k)) for S, k in P.dim.items()}
            raise_(P, w, 1, site_operator(kind, f), out)
            worst = max([worst] + [abs(out[S] - low(S, O)).max() for S in P.p])
    print("  on-site operators", worst); worst = 0.
    # marginal on two or three chosen sites of a random state: means of all invariant operators there agree
    rng = np.random.default_rng(1)
    rho = {}
    for S, k in P.dim.items(): a = rng.normal(size=(k, k)); rho[S] = a @ a.T
    norm = sum((S[1] + 1) * np.trace(r) for S, r in rho.items()); rho = {S: r / norm for S, r in rho.items()}
    for sites in ([2, 0], [1, 2], [n - 1, 0, 1]):
        w = word(sites + [k for k in range(n) if k not in sites]); m = len(sites)
        r = lower(P, w, m, rho)
        assert abs(sum((q[1] + 1) * np.trace(x) for q, x in r.items()) - 1) < 1e-12
        X = {q: (lambda a: a + a.T)(rng.normal(size=(k, k))) for q, k in paths(m, kind).dim.items()}
        out = {S: np.zeros((k, k)) for S, k in P.dim.items()}
        raise_(P, w, m, X, out)
        worst = max(worst, abs(sum((S[1] + 1) * np.sum(rho[S] * out[S]) for S in rho) - sum((q[1] + 1) * np.sum(r[q] * X[q]) for q in r)))
    print("  marginals", worst)


if __name__ == "__main__":
    for kind in ("hubbard", "tj"): main(3, kind)
    if len(sys.argv) > 1: main(4, "hubbard"); main(4, "tj")
