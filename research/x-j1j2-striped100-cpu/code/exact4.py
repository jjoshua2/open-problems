"""Exact check on 4x4 with a sparse Hamiltonian: Lanczos assembly vs exact Krylov matrices."""
import itertools, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, jas
L = 4; N = 16; J2 = 1.0
jm = jas.Jas(L, J2, 0)
rng = np.random.default_rng(3)
V = rng.normal(0, 0.08, (N, N)); V = (V + V.T) / 2; np.fill_diagonal(V, 0); jm.setv(V)
cfgs = []
for ups in itertools.combinations(range(N), N // 2):
    s = -np.ones(N, np.int32); s[list(ups)] = 1; cfgs.append(s)
X = np.array(cfgs, np.int32); D = len(X)
o, r = jm.evaluate(X, True)
psi = o[:, 3] * np.exp(o[:, 2] - o[:, 2].max())
# index by bitmask of up spins
def keys(A): return (np.asarray(A) > 0).astype(np.int64) @ (1 << np.arange(N))
K = keys(X); order = np.argsort(K); Ks = K[order]
def lookup(A): return order[np.searchsorted(Ks, keys(A))]
bi, bj, J = jm.b[:, 0], jm.b[:, 1], jm.J
rows, cols, vals = [], [], []
diag = np.zeros(D)
for b in range(len(J)):
    i, j = bi[b], bj[b]
    diag += J[b] * 0.25 * X[:, i] * X[:, j]
    anti = X[:, i] != X[:, j]
    T = X.copy(); T[anti, i] *= -1; T[anti, j] *= -1
    rows.append(lookup(T[anti])); cols.append(np.nonzero(anti)[0]); vals.append(np.full(anti.sum(), 0.5 * J[b]))
rows.append(np.arange(D)); cols.append(np.arange(D)); vals.append(diag)
H = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(D, D))
print("H symmetric", abs(H - H.T).max(), flush=True)
E0 = spla.eigsh(H, k=1, which="SA", return_eigenvectors=False)[0]
Hp = H @ psi; H2p = H @ Hp
E = Hp / psi; W = H2p / psi - E ** 2
print("engine E max diff %.2e  engine W max diff %.2e" % (np.abs(E - o[:, 0]).max(), np.abs(W - o[:, 1]).max()), flush=True)
m = np.sum(psi ** 2 * E) / np.sum(psi ** 2); w = np.median(W)
u = E - m; B = np.stack([np.ones(D), u, W - w + u * u], 1)
Pw = psi ** 2
Sx = (B * Pw[:, None]).T @ B
HB_exact = np.stack([H @ (B[:, k] * psi) / psi for k in range(3)], 1)
Hx = (B * Pw[:, None]).T @ HB_exact
NB = len(J)
Bn = np.empty((D, NB, 3))
for b in range(NB):
    T = X.copy(); anti = X[:, i] != X[:, j]
    anti = X[:, bi[b]] != X[:, bj[b]]
    T[anti, bi[b]] *= -1; T[anti, bj[b]] *= -1
    on, _ = jm.evaluate(T, True)
    un = on[:, 0] - m; vn = on[:, 1] - w
    Bn[:, b] = np.stack([np.ones(D), un, vn + un * un], 1)
anti = X[:, bi] != X[:, bj]
coef = np.where(anti, 0.5 * J, 0) * r
HB = diag[:, None] * B + np.einsum("sb,sbk->sk", coef, Bn)
Ha = (B * Pw[:, None]).T @ HB
rel = lambda A, Bm: np.abs(A - Bm).max() / np.abs(Bm).max()
print("exact H sym rel %.2e   assembled H sym rel %.2e" % (rel(Hx, Hx.T), rel(Ha, Ha.T)))
print("assembled vs exact: H rel %.2e  S rel %.2e" % (rel(Ha, Hx), rel(Sx, Sx)))
import scipy.linalg as sl
def gev(S, Hh, K):
    S, Hh = S[:K, :K], Hh[:K, :K]; Hh = (Hh + Hh.T) / 2
    return sl.eigh(Hh, S, eigvals_only=True)[0] / N
print("E0/N %.8f  host %.8f  one %.8f  two exact %.8f  two assembled %.8f" % (E0 / N, gev(Sx, Hx, 1), gev(Sx, Hx, 2), gev(Sx, Hx, 3), gev(Sx, Ha, 3)))
