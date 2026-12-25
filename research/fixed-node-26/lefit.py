import sys, numpy as np, fit, modes
z = np.load(fit.B + "/le.npz"); x, e = z["x"], z["e"]; X = x.reshape(-1, 52)
import localenergy as le
S = fit.Set(x, e, [modes.pairs(X), (z["F"], z["G"], le.nm)]); P = S.names == "pair"; I = lambda *a: P | np.isin(S.names, a); c = lambda q, *a: [f"{k}|{q}" for k in a]
sm = ["V", "lapUp", "lapUt", "pp", "pt", "tt"]
def go(lab, i, show=True, r=1e-3): o = S.fit(i, r); print(f"{lab:26s} n {i.sum():3d} dE {o[0]:7.2f} +- {o[1]:.2f} ESS {o[2]:.2f}", dict(zip(S.names[i][22:], (1e3 * o[3].mean(0)[22:]).round(2))) if show else "", flush=True)
go("smooth", I(*sm)); go("V + pS", I("V", "pS|400")); go("V + tS", I("V", "tS|400"))
for q in (25, 100, 400, 1600): go(f"smooth + cross {q}", I(*sm, *c(q, "pS", "tS"))); go(f"smooth + all S {q}", I(*sm, *c(q, "pS", "tS", "SS", "lapS")))
go("cross only", I(*c(400, "pS", "tS"))); go("all cuts", I(*S.names), 0)
