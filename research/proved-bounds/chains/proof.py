"""Check a lower bound for a J1-J2 chain.  See README.md for the theorem.  usage: python3 proof.py certificates/NAME.npz

Double precision with an allowance: every matrix entry is a short sum of products, and `slack` exceeds its possible error.
"""
import sys, time
import numpy as np

U = 2.0 ** -52


def norm(M):                                    # an upper bound on the largest singular value
    G = np.abs(M @ M.T).sum(1).max()
    return float(np.sqrt(G) * (1 + 1e-10)) + 1e-14


def floor_of(S, scale):
    """A number e with S + e >= 0 for the exact matrix that S approximates; entries of S are off by at most scale * 2e-13."""
    n = len(S)
    slack = n * scale * 2e-13                     # row sums of the rounding error in S: 4 d^1.5 U |X| per entry, d <= 72
    low = np.linalg.eigvalsh(S)[0]              # a guess; the factorisation below decides
    e = max(0.0, -low) + 4 * slack
    while True:
        try:
            R = np.linalg.cholesky(S + e * np.eye(n))
            rest = np.abs(S + e * np.eye(n) - R @ R.T).sum(1).max()      # residual of the factorisation
            return e + rest + 8 * n * n * U * (norm(S) + e) + slack
        except np.linalg.LinAlgError:
            e *= 2


def check(path, watch=None):
    c = np.load(path)
    K, J2 = int(c["K"]), float(c["J2"])
    F = c["first"]
    assert F.shape == (2, 2) and np.array_equal(np.abs(F) @ np.ones(2), np.ones(2)) and np.array_equal(F @ F.T, np.eye(2))
    LR = [(c[f"L{k}"], c[f"R{k}"]) for k in range(K - 1)]
    d = [2] + [len(L) for L, _ in LR]
    def full(name, k):
        q = c[f"c{name}{k}"]; M = np.zeros((2 * d[k],) * 2)
        i, j = np.nonzero(np.triu(q[:, None] == q))
        M[i, j] = M[j, i] = c[f"{name}{k}"] / 2.0 ** 32
        return M
    X = [None] + [full("X", k) for k in range(1, K)]
    Y = [None] + [full("Y", k) for k in range(1, K)]
    Z = c["Z"] / 2.0 ** 32; assert np.array_equal(Z, Z.T)
    I = np.eye(2)
    # 1. The two ways to grow a block agree.  W_{k+1} := L_k (1 x W_k); delta bounds |W_{k+1} - R_k (W_k x 1)|.
    w, delta, spread = [1.0], [0.0], [0.0]      # w bounds |W_k|
    for k in range(K - 1):
        L, R = LR[k]
        if k == 0:                              # W_1 = F on one site: compare on two sites directly
            new = norm(L @ np.kron(I, F) - R @ np.kron(F, I)) + 1e-12
        else:
            P, Q = LR[k - 1]                    # both ways written on 1 x W_{k-1} x 1
            new = norm(L @ np.kron(I, Q) - R @ np.kron(P, I)) + 1e-12
            new = new * w[k - 1] + norm(L) * delta[k]
        delta.append(new); w.append(norm(L) * w[k])
    # 2. The operators S_k, and how far each is from positive.
    P = np.eye(4)[[0, 2, 1, 3]]; bond = P / 2 - np.eye(4) / 4
    far = np.einsum("af,be,cd->abcdef", I, I, I).reshape(8, 8) / 2 - np.eye(8) / 4
    h = np.kron(bond, I) / 2 + np.kron(I, bond) / 2 + J2 * far
    G = np.kron(np.kron(I, F), I); h = G @ h @ G.T
    V = np.kron(F, I) @ np.kron(I, F).T         # Z on (s, V_1) rewritten on (V_1, s)
    lost, wrong = 0.0, 0.0
    for k in range(K):
        S = h + np.kron(Z, I) - np.kron(I, V @ Z @ V.T) if k == 0 else -np.kron(X[k], I) - np.kron(I, Y[k])
        scale = 10 + (np.abs(Z).max() if k == 0 else np.abs(X[k]).max() + np.abs(Y[k]).max())
        if k + 1 < K:
            L, R = LR[k]
            a, b = np.kron(I, R), np.kron(L, I)
            S = S + a.T @ X[k + 1] @ a + b.T @ Y[k + 1] @ b
            scale += 4 * (np.linalg.norm(X[k + 1], 2) + np.linalg.norm(Y[k + 1], 2))
            wrong += 1.01 * np.linalg.norm(X[k + 1], 2) * delta[k + 1] * (2 * w[k + 1] + delta[k + 1])
        if k == 0:                              # the bound itself: lambda = lowest eigenvalue of the first operator
            top = np.linalg.eigvalsh(S)[0]; S = S - top * np.eye(8)
        if watch: watch(k, S, top)
        lost += floor_of((S + S.T) / 2, scale) * w[k] ** 2
    return top - lost - wrong - 1e-12, lost, wrong, K + 2, d


if __name__ == "__main__":
    for path in sys.argv[1:]:
        t = time.time(); b, lost, wrong, n, d = check(path)
        print(f"{path}: E0/N >= {np.floor(b * 1e9) / 1e9:.9f}  PROVED on rings of {n} or more sites  (deficit {lost:.1e}, mismatch {wrong:.1e}, blocks up to {max(d)}, {time.time() - t:.0f} s)")
