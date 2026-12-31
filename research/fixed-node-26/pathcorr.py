"""How much is missing, and on which time scales?  To first order the energy left at fixed zeros is the time integral of the correlation of the
local energy along drifting random walks: dE = -int_0^inf <E_L(0) E_L(t)> dt (time in 1/(uHa/e)).  A single clock sees only C(0)^2/|C'(0)|."""
import sys, time, numpy as np, fn, fit
s = fn.load("nodes/params-26_30.npz"); K = fit.K; z = np.load(fit.B + "/bankA.npz"); r = np.random.default_rng(int(sys.argv[1])); x = z["x"].reshape(-1, 52).astype(float); x = x[r.choice(len(x), 2400, replace=False)]; dt = 5e-5; T = 240
def lim(g): q = (g.reshape(-1, 26, 2)**2).sum(-1, keepdims=True); f = 2 / (1 + np.sqrt(1 + 4 * K * dt * q)); return 2 * K * dt * (g.reshape(-1, 26, 2) * f).reshape(-1, 52)
o, g = s.ev(x); E = [o[:, 4].copy()]; acc = 0; t = time.time()
for i in range(T):
    d = lim(g); n = np.sqrt(2 * K * dt) * r.normal(size=x.shape); y = x + d + n; p, h = s.ev(y); back = n + d + lim(h); a = np.log(r.random(len(x))) < 2 * (p[:, 0] - o[:, 0]) + ((n * n).sum(1) - (back * back).sum(1)) / (4 * K * dt); a &= p[:, 1] == o[:, 1]
    x[a], o[a], g[a] = y[a], p[a], h[a]; acc += a.mean(); E.append(o[:, 4].copy())
E = np.array(E); np.save(f"{fit.B}/path_{sys.argv[1]}.npy", E); print("acceptance", acc / T, "mean E", E.mean(), "time", time.time() - t)
e = np.clip(E - np.median(E), -8 * 177, 8 * 177); e -= e.mean(); C = np.array([(e[:T + 1 - k] * e[k:]).mean() for k in range(T + 1)]); I = np.concatenate([[0], np.cumsum(.5 * (C[1:] + C[:-1]) * dt)])
for k in (0, 1, 2, 4, 6, 10, 16, 24, 40, 60, 80, 120, 160, 200): print(f"t {1e3 * k * dt:6.2f}e-3  C {C[k]:8.0f}  integral {I[k]:6.1f}")
