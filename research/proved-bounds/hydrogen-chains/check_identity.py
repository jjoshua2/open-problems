"""The identity behind proof.py on explicit states: 2^(2r) dimensional Fock space, matrices for c and c', random positive matrices, random integrals.

    python3 check_identity.py            r = 2 to 6 orbitals, every electron number from 2 on, random states (no symmetry)

Two three-body operators have at most six different orbitals together, so r = 6 covers every case of coinciding indices.
"""
import itertools
import numpy as np
import scipy.sparse as sp
import proof


def fermions(m):
    """Annihilation operators of m modes (Jordan-Wigner)."""
    z, a, one = sp.diags([1.0, -1.0]), sp.csr_matrix([[0.0, 1.0], [0.0, 0.0]]), sp.identity(2)
    out = []
    for j in range(m):
        x = sp.identity(1)
        for i in range(m): x = sp.kron(x, z if i < j else a if i == j else one, format="csr")
        out.append(x)
    return out


def test(r, rng):
    c = fermions(2 * r)
    up, dn = c[:r], c[r:]
    s2 = .5**.5
    E = [[up[p].T @ up[q] + dn[p].T @ dn[q] for q in range(r)] for p in range(r)]
    S = [(s2 if p == q else 1) * s2 * (up[p] @ dn[q] - dn[p] @ up[q]) for p, q in zip(*np.triu_indices(r))]
    T = [[s2 * (up[p] @ dn[q] + dn[p] @ up[q]) for p, q in zip(*np.triu_indices(r, 1))], [up[p] @ up[q] for p, q in zip(*np.triu_indices(r, 1))],
         [dn[p] @ dn[q] for p, q in zip(*np.triu_indices(r, 1))]]
    both = [(p, q) for p in range(r) for q in range(r)]
    moved = [E[p][q] for p, q in both]
    F = [[up[p].T @ up[q] - dn[p].T @ dn[q] for p, q in both], [2**.5 * up[p].T @ dn[q] for p, q in both], [2**.5 * dn[p].T @ up[q] for p, q in both]]
    h = rng.normal(size=(r, r)); h += h.T
    eri = rng.normal(size=(r,) * 4)
    eri = eri + eri.transpose(1, 0, 2, 3); eri = eri + eri.transpose(0, 1, 3, 2); eri = eri + eri.transpose(2, 3, 0, 1)
    raising = sum(up[p].T @ dn[p] for p in range(r))
    commute = lambda x: raising @ x - x @ raising
    triples = np.array(list(itertools.product(range(r), repeat=3)))
    more = np.array([t for t in triples if t[1] < t[2]])
    half, more = (t[np.sort(rng.permutation(len(t))[:n])] for t, n in ((triples, 6 * r), (more, 5 * r)))
    X = [up[a] for a in range(r)] + [(up[a].T @ up[b] + dn[a].T @ dn[b]) @ up[c] for a, b, c in half]
    X = [X, [commute(x) for x in X]]                                      # both components of spin 1/2
    Y = [[dn[a].T @ up[b] @ up[c] for a, b, c in more]]
    for f in (3**-.5, .5, 3**-.5): Y.append([f * commute(y) for y in Y[-1]])     # all four components of spin 3/2

    def energy(v):
        """<v| sum h_pq E_pq + 1/2 sum (pq|ab) (E_pq E_ab - d_qa E_pb) |v>."""
        w = np.array([o @ v for o in moved])
        out = sum(h[p, q] * w[p * r + q] - .5 * sum(eri[p, a, a, q] for a in range(r)) * w[p * r + q] for p, q in both)
        two = .5 * eri.reshape(r * r, r * r) @ w
        return np.vdot(v, out + sum(o @ x for o, x in zip(moved, two))).real

    def psd(n):
        a = rng.normal(size=(n, n)); return a @ a.T / max(n, 1)
    Z = psd(len(S)), psd(len(T[0])), psd(r * r), psd(r * r), psd(len(X[0])), psd(len(Y[0]))
    number = sum(E[p][p] for p in range(r)).diagonal()
    worst, least = 0.0, np.inf
    for N in range(2, 2 * r + 1):
        const, k = proof.collect(N, .3, h, eri, *Z, half=half, more=more)
        Ks, Kt = proof.pair_matrices(k.x)
        for _ in range(2):
            v = rng.normal(size=4**r) * (number == N) + 1j * rng.normal(size=4**r) * (number == N)
            v /= np.linalg.norm(v)
            # averages over spin rotations of scalar operators are the same number; sums over the components of a triplet are scalars
            gram = lambda ops, mat: ((np.conj(ops) @ np.transpose(ops)) * mat).sum().real
            plus = gram([o.T @ v for o in S], Z[0]) + sum(gram([o.T @ v for o in t], Z[1]) for t in T)
            plus += gram([o @ v for o in moved], Z[2]) / 2 + sum(gram([o @ v for o in f], Z[3]) for f in F) / 2
            plus += sum(gram([o @ v for o in x], Z[4]) + gram([o.T @ v for o in x], Z[4]) for x in X) / 2
            plus += sum(gram([o @ v for o in y], Z[5]) + gram([o.T @ v for o in y], Z[5]) for y in Y) / 4
            rest = gram([o @ v for o in S], Ks) + sum(gram([o @ v for o in t], Kt) for t in T)
            left = energy(v) + .3
            worst = max(worst, abs(left - plus - const.x - rest))
            pairs = sum(np.vdot(o @ v, o @ v).real for t in [S] + T for o in t)
            worst = max(worst, abs(pairs - N * (N - 1) / 2))
            least = min(least, left - proof.floor(N, .3, h, eri, *Z, half=half, more=more))
    print(f"{r} orbitals, 2 to {2 * r} electrons: largest error of the identity {worst:.1e}; states lie above the floor by {least:.2f} or more")


if __name__ == "__main__":
    rng = np.random.default_rng(5)
    for r in range(2, 7): test(r, rng)
