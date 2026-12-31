"""Local energy averaged along the deterministic part of the walk: q_k = faded E_L at x_k, x_{k+1} = x_k + 2 K dt grad log psi (limited). Linear clocks on q_0..q_n."""
import sys, time, numpy as np, fn, fit
s = fn.load("nodes/params-26_30.npz"); K = fit.K; n = 6; dt = float(sys.argv[1]) * 1e-3; m, c = -31944., 200.
def F(X):
    x = X.copy(); q = []
    for k in range(n + 1):
        o, g = s.ev(x); q.append((o[:, 4] - m) / (1 + o[:, 3] / c)); G = g.reshape(-1, 26, 2); v = (G * G).sum(-1, keepdims=True); x = x + (2 * K * dt * G * 2 / (1 + np.sqrt(1 + 4 * K * dt * v))).reshape(-1, 52)
    return np.stack(q, 1)
if __name__ == "__main__":
    t = time.time(); T = int(sys.argv[2]); x, e = fit.load(thin=1); st = x.shape[1] // T; x, e = x[:, 7::st][:, :T], e[:, 7::st][:, :T]; X = x.reshape(-1, 52).astype(float); f = F(X); G = np.empty((len(X), n + 1, 52), np.float32); h = 1e-4
    for i in range(52): d = np.zeros(52); d[i] = h; G[:, :, i] = (F(X + d) - F(X - d)) / (2 * h)
    np.savez(f"{fit.B}/drift_{sys.argv[1]}.npz", x=x, e=e, F=f, G=G); print("time", time.time() - t, "sd along path", f.std(0).round(0))
    S = fit.Set(x, e, [(f.astype(np.float32), G, [str(k) for k in range(n + 1)])])
    for use in ([0], [0, 1], [0, 2], [0, 1, 2], [0, 1, 2, 4], range(n + 1)):
        i = np.isin(np.arange(n + 1), list(use)); o = S.fit(i, 1e-4); print(list(use), "dE %.2f +- %.2f ESS %.2f" % o[:3], "clocks 1e-3:", (-1e3 * o[3].mean(0)).round(2), flush=True)
