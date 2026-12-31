"""Own proof of the five 4x4 corners (python3 corners.py, half a minute): H - (c + 2e-7) is factorised, c = the author's total energy.

H comes from my bond list (ed.cell) as a sparse matrix on S^z = 0, projected on the states even and odd under turning all spins.
A Cholesky factorisation that runs through proves A >= - g tr(A), g = (2 n + 10) u / (1 - (2 n + 10) u) (Rump 2006). If the
printed rounding is below 2e-7, the lowest energy is above c.
Control: at c + 3e-6, above the true energy, the factorisation must fail.
"""
import json, os, time
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np, scipy.sparse as sp
from scipy.linalg import lapack
from fractions import Fraction
from ed import cell

n = 16
states = np.array([s for s in range(1 << n) if bin(s).count("1") == n // 2])
rank = -np.ones(1 << n, np.int64); rank[states] = np.arange(len(states))
half = states[states < (1 << (n - 1))]
claimed = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "certificates", "corners.json")))
for name, c in claimed.items():
    bonds, t = cell(4, 4, float(Fraction(name)), False, False), time.time()
    H = sp.csr_matrix((len(states),) * 2)
    for a, b, J in bonds:                       # J S_a.S_b = J (swap / 2 - 1 / 4)
        differ = ((states >> a) ^ (states >> b)) & 1
        swapped = states ^ (differ << a) ^ (differ << b)
        H = H + sp.csr_matrix((np.full(len(states), J / 2), (rank[swapped], np.arange(len(states)))), shape=H.shape) - J / 4 * sp.identity(len(states))
    assert abs(H - H.T).max() == 0
    result = []
    for sign in (1, -1):
        m = len(half); one = np.full(m, 1 / np.sqrt(2)); col = np.arange(m)
        P = sp.csr_matrix((np.r_[one, sign * one], (np.r_[rank[half], rank[(1 << n) - 1 - half]], np.r_[col, col])), shape=(len(states), m))
        D = (P.T @ H @ P).toarray(order="F")
        for shift in ((2e-7, 3e-6) if sign == 1 else (2e-7,)):
            A = D.copy(order="F"); A[col, col] -= c + shift
            trace = np.trace(A)
            info = lapack.dpotrf(A, lower=1, overwrite_a=1, clean=0)[1]
            result.append(f"{'even' if sign == 1 else 'odd'}{' control' if shift > 1e-6 else ''}: {'positive' if info == 0 else 'fails at ' + str(info)}")
            if shift < 1e-6: result.append(f"rounding at most {(2 * m + 10) * 2.0**-53 * trace:.1e}")
    print(f"J2={name}: c = {c:.10f};", "; ".join(result), f"({time.time() - t:.0f} s)", flush=True)
