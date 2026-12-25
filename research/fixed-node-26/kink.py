"""The pair polynomials end at r = L/2 with a jump in the third derivative, so E_L has a kink there and its Laplacian a surface term that samples never see.
Size of that hidden term in the local-energy estimator of the dressed state (uHa/e), g(L/2) = 1 assumed, one clock t."""
import numpy as np, sys, os, fn, base42
def cut(s):
    L = fn.L; rc = L / 2; out = []
    for sp in (0, 1):
        f = np.zeros(9)
        for j in range(8): f[j + (1 if j > 0 else 0)] = s.b[sp * 8 + j] * s.rs**(j + (1 if j > 0 else 0) + 3)
        f[1] = (3 * rc**2 * f[0] - s.rs / (3. if sp == 0 else 1.)) / rc**3; out.append(sum(f[l] * rc**l for l in range(9)))
    return out
s = fn.load("nodes/params-26_30.npz") if fn.N == 26 else base42.state(0); A = cut(s); N, U = fn.N, fn.N // 2; K = 5e5 / N / 900; t = float(sys.argv[1]) * 1e-3; ns, na = U * (U - 1), U * U; ring = 2 * np.pi * fn.L / 2 / fn.L**2
print("N", N, "A(rc) same, anti", A, "hidden term", 24 * t * K * K * ring * (ns * A[0] + na * A[1]))
