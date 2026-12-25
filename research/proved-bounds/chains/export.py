"""Round a solution of search.py and store it compactly.  usage: python3 export.py J2 D levels solution.npz certificate.npz"""
import sys
import numpy as np
from search import SDP

J2, D, K = sys.argv[1], sys.argv[2], int(sys.argv[3])
z = np.load(f"state_{J2}_{D}.npz")
s = SDP(float(J2), z["A"], z["q"], K)
lam, Z, X, Y = s.unvec(np.load(sys.argv[4], allow_pickle=True)["v"])
out = dict(J2=J2, K=K, first=np.rint(s.first), Z=np.rint((Z + Z.T) / 2 * 2**32).astype(np.int64))
assert np.abs(s.first - out["first"]).max() < 1e-12
spin = np.array([1, -1])
for k in range(K):
    if k + 1 < K: out[f"L{k}"], out[f"R{k}"] = s.LR[k]
    if k:
        q = s.Q[k]
        for name, M, c in (("X", X[k], (spin[:, None] + q).ravel()), ("Y", Y[k], (q[:, None] + spin).ravel())):
            i, j = np.nonzero(np.triu(c[:, None] == c))
            out[f"{name}{k}"] = np.rint((M + M.T)[i, j] / 2 * 2**32).astype(np.int64)
            out[f"c{name}{k}"] = c
np.savez_compressed(sys.argv[5], **out)
