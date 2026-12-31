"""The screen of scr.py with a second estimator on the same data: mix.py tp176.npz L
The parent's samples, shifted by b with weight w_b^2, are samples of the mixture sum_b w_b^2 |psi_b|^2. The sum's weight against it, (sum w_c psi_c)^2 / sum p_c psi_c^2, is bounded, so rare large ratios psi_b/psi no longer set the error.
Parent: the same mixture, sum p_c r_c^2 e_c / sum p_c r_c^2. All five shifts of scr.py are used."""
import sys, numpy as np
A = np.load(sys.argv[1])["A"]; L = int(sys.argv[2]); A = A[:int(sys.argv[3])] if len(sys.argv) > 3 else A; r, e = A[..., 0], A[..., 1]; ix = {0: 0, 1: 1, -1: 2, 2: 3, -2: 4}; nc = A.shape[1]; Er = e[..., 0].mean()
for nm, w in (("two 1,1", [1, 1]), ("1,s2,1", [1, 2 ** .5, 1]), ("1,1,1", [1, 1, 1]), ("1,2,1", [1, 2, 1])):
    w = np.array(w); p = w ** 2 / (w ** 2).sum(); N = D = P = 0
    for b in range(len(w)):
        R = np.stack([r[..., ix[c - b]] for c in range(len(w))], -1); E = np.stack([e[..., ix[c - b]] for c in range(len(w))], -1) - Er; m = (p * R ** 2).sum(-1); s = (w * R).sum(-1)
        N = N + p[b] * s * (w * R * E).sum(-1) / m; D = D + p[b] * s ** 2 / m; P = P + p[b] * (p * R ** 2 * E).sum(-1) / m
    def f(k): return (N[:, k].sum() / D[:, k].sum() - P[:, k].mean()) / L
    a = np.arange(nc); j = np.array([f(np.delete(a, i)) for i in a]); print(f"{N.size} {nm}: gain {f(a):+.6f} +- {np.sqrt((nc - 1) * j.var()):.6f}  norm {D.mean() / (w ** 2).sum():.3f}  parent {(P.mean() + Er) / L:.6f} (plain {Er / L:.6f})")
