"""How far double precision can move the referee's own certificate floor.   python3 margin.py 3.05

The certificate is the stored double array X itself, so building X costs nothing. Left are: the Fourier transform and the eigenvalues used to test X >= 0
(errors <= 70 u sum_r |X(r)| entrywise, and 10 n u |M| for the eigenvalue solver, u = 2^-53), and the 64-bit sums of the coefficients."""
import sys
import numpy as np
import verify

h = float(sys.argv[1])
d = dict(np.load(f"/tmp/ising_ref/mine/cert_{sys.argv[1]}.npz", allow_pickle=False))
z = {}
for b in range(4):
    for i in range(len(d[f"sector_k{b}"])):
        q = d[f"z{b}_{i}"]
        z[b, i] = q + max(2e-12 - np.linalg.eigvalsh((q + q.T) / 2)[0], 0) * np.eye(len(q))
u, total = 2.0**-53, 0
for kind, X in verify.forms(d, z):
    n = X.shape[1]
    A = np.linalg.norm(abs(X).sum(0))                       # bounds the norm of every Fourier matrix
    low = min(verify.positivity(X)[0], 0)
    e = -low + (70 + 10 * n) * u * A
    cost = e * n * (1 if kind == 0 else 4 * 6 * (4 + h))     # |O| <= 1; kind 1: |[H, O]| <= 2 (terms of H at O), O on at most 6 sites
    total += cost
    print(f"kind {kind} n {n}: bound on the norm {A:.3g}, lowest eigenvalue surely above {-e:.1e}, cost {cost:.1e}")
print(f"h {h}: positivity can cost at most {total:.1e} per site")
