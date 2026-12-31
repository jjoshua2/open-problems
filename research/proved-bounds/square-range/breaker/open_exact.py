"""Exact energies per site of small open patches against the floors for every open cell (step 8 of the proof): J2 = 1/2 -0.5152214, 11/20 -0.5073493."""
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
for (A, B) in ((2, 2), (3, 3), (3, 4), (3, 5), (4, 4), (3, 6)):
    n = A * B; st = np.arange(1 << n)
    for j2, floor in ((0.5, -0.5152214), (0.55, -0.5073493)):
        H = []
        for x in range(A):
            for y in range(B):
                for dx, dy, j in ((1, 0, 1), (0, 1, 1), (1, 1, j2), (1, -1, j2)):
                    if x + dx < A and 0 <= y + dy < B:
                        a, b = x * B + y, (x + dx) * B + y + dy
                        H.append((np.where(((st >> a) ^ (st >> b)) & 1, st ^ (1 << a | 1 << b), st), j))
        f = lambda v: sum(j * (v.ravel()[q] / 2 - v.ravel() / 4) for q, j in H)
        e = eigsh(LinearOperator((1 << n,) * 2, matvec=f, dtype=float), k=1, which="SA", tol=1e-8)[0][0] / n
        print(f"{A} x {B} open, J2 = {j2}: exact {e:.7f}, floor {floor}", "fine" if e > floor else "<<<<<< BELOW THE FLOOR", flush=True)
