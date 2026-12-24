"""An independent test: with the exact ground state of a 14-site ring, the sum over levels of tr(rho_k S_k), plus the
constant, must equal the ring's energy per site.  usage: python3 check_identity.py CERTIFICATE_WITH_12_LEVELS_OR_FEWER"""
import sys
import numpy as np
from scipy.sparse.linalg import eigsh, LinearOperator
import proof

N, c = 14, np.load(sys.argv[1]); J2 = float(c["J2"]); assert int(c["K"]) <= N - 2
def H(v):
    v = v.reshape((2,) * N); out = 0
    for i in range(N):
        for r, J in ((1, 1), (2, J2)): out = out + J * (np.swapaxes(v, i, (i + r) % N) / 2 - v / 4)
    return out.ravel()
e, v = eigsh(LinearOperator((2**N,) * 2, matvec=H, dtype=float), k=1, which="SA", tol=1e-12); v = v[:, 0]
W, total = c["first"], 0.0
def watch(k, S, top):
    global W, total
    T = v.reshape(2, 2 ** (k + 1), 2, -1)
    T = np.einsum("wi,sitx->swtx", W, T).reshape(len(S), -1)
    total += np.sum((T @ T.T) * S) + (top if k == 0 else 0)
    if k + 1 < int(c["K"]): W = c[f"L{k}"] @ np.kron(np.eye(2), W)
proof.check(sys.argv[1], watch)
print("ring", e[0] / N, "sum over levels", total)
