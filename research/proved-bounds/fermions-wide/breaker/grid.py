"""Is Z(k) positive for ALL momenta, so that value + mu (n - n0) holds on every cell and not only on the listed ones? Least eigenvalue on a grid of L x L momenta
(one of every star, boundaries included), and what a cell with exactly these momenta would pay. usage: python3 grid.py WORKDIR L NAME ..."""
import sys, pickle, time
import numpy as np
from fractions import Fraction as Fr
from positive import norm
W, L, names = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
for n in names:
    t0 = time.time(); D = pickle.load(open(f"{W}/{n}.pkl", "rb")); lost = 0; text = []
    for b in D["blocks"]:
        sh, full = b["shifts"], b["full"]; worst = (1.0, None); bad = 0
        for i in range(L // 2 + 1):
            for j in range(i + 1):
                M = full @ np.exp(2j * np.pi * (sh[:, 0] * i + sh[:, 1] * j) / L)
                if b["one"] and i == j == 0: M = np.block([[np.array([[b["alpha"]]]), b["beta"][None]], [b["beta"][:, None], M]])
                M = (M + M.conj().T) / 2
                try: np.linalg.cholesky(M - 1e-9 * np.eye(len(M)))
                except np.linalg.LinAlgError:
                    e = np.linalg.eigvalsh(M)[0]; bad += 1
                    if e < worst[0]: worst = (e, (i, j))
        if bad:
            c = sum(norm(p, m)**2 for p, m in zip(b["polys"], b["middle"])) + b["one"]; lost += max(0, -worst[0]) * c; text.append(f"{b['name']}: {bad} stars, least {worst[0]:.1e} at {worst[1]}")
    print(f"{n}: grid {L} x {L}: {'positive everywhere' if not text else '; '.join(text) + f'; lift {lost:.1e} per site'} ({time.time()-t0:.0f} s)", flush=True)
