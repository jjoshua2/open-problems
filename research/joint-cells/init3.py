"""Start for the joint 3D fit: the shared numbers that come closest to a few states fitted to single cells.

python init3.py out.npz file:N@rs ...        three-electron terms are taken from the 14-electron states only"""

import os
import sys

import numpy as np

import law3 as law

BASIS = os.environ.get("BASIS", "full")

if __name__ == "__main__":
    rows, y = [], []
    for a in sys.argv[2:]:
        f, c = a.split(":")
        N, rs = int(c.split("@")[0]), float(c.split("@")[1])
        z = np.load(f)
        t = law.flat({k: z[k] for k in law.ORDER}) - law.known(N, rs, BASIS)
        A, s = law.matrix(N, rs, BASIS), law.scale(N, rs)
        use = np.ones(law.n, bool)
        for k in ("f0", "fg", "fs") + (("fv", "ft") if N != 14 else ()):
            use[law.START[k] : law.START[k] + law.SIZE[k]] = False
        rows.append((A / s[:, None])[use])
        y.append((t / s)[use])
    A, y = np.concatenate(rows), np.concatenate(y)
    ridge = np.sqrt(1e-3) * np.diag(np.tile([0.1, 1, 3, 3, 3, 3][: len(law.law(14, 9, BASIS))], A.shape[1] // len(law.law(14, 9, BASIS))))  # prefer the constant term
    Q = np.linalg.lstsq(np.r_[A, ridge], np.r_[y, np.zeros(A.shape[1])], rcond=None)[0]
    np.set_printoptions(precision=3, suppress=True)
    print("rms misfit", np.sqrt(np.mean((A @ Q - y) ** 2)))
    np.savez(sys.argv[1], Q=Q, basis=BASIS, centre=0.0)
