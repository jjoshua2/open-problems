"""Total spin of a stored state: <S^2> = N_down - sum over up i, down j of psi(x with i and j swapped) / psi(x), for equal numbers of both spins; 0 for a singlet.
python spin.py state.npz electrons rs configurations [tau]"""
import sys, numpy as np, fn3
a, N, rs, m = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]); tau = float(sys.argv[5]) if len(sys.argv) > 5 else .05; g = fn3.Gas(N, rs); P, x = fn3.load(a, "x"); xs, _ = g.sample(P, x, 5, 10, max(1, -(-m // len(x))), 20, tau); X = xs.reshape(-1, N, 3)[:m]; U = N // 2; o = g.ev(P, X); T = np.zeros(m)
for i in range(U):
    for j in range(U, N): Y = X.copy(); Y[:, [i, j]] = Y[:, [j, i]]; q = g.ev(P, Y); T += q["sign"] * o["sign"] * np.exp(q["val"] - o["val"])
s = U - T; print(f"{a}: <S^2> = {s.mean():.3f} +- {s.std() / np.sqrt(m):.3f}, median {np.median(s):.3f}, range {s.min():.2f} to {s.max():.2f}")
