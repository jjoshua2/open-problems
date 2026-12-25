import os, numpy as np, fn
B = os.environ.get("BANKS", "/home/user/banks"); s = fn.load("nodes/params-26_30.npz"); K = 5e5 / 26 / 900
def get(X):
    o, a, b = s.parts(X); return o, a, b
Xv = np.load(B + "/base17x.npy")[:, 100::3].reshape(-1, 52); Xm = np.load(B + "/mixed_5000.npy").reshape(-1, 52)
R = {}
for tag, X in (("v", Xv), ("m", Xm)):
    o, a, b = get(X); aa, bb, ab = (a * a).sum(1), (b * b).sum(1), (a * b).sum(1)
    E = o[:, 5] - K * (o[:, 1] + o[:, 3] + aa + bb + 2 * ab)
    R[tag] = dict(E=E, V=o[:, 5], TU=-K * (o[:, 1] + aa), TS=-K * (o[:, 3] + bb), X=-2 * K * ab, d=1 / np.sqrt(bb), U=o[:, 0], S=o[:, 2], a=a, b=b)
v, m = R["v"], R["m"]
print("n", len(Xv), len(Xm), "E", v["E"].mean(), m["E"].mean())
for k in ("V", "TU", "TS", "X"): print(k, "mean v/m %.1f %.1f  sd %.1f  cov with E / var E %.3f" % (v[k].mean(), m[k].mean(), v[k].std(), np.cov(v[k], v["E"])[0, 1] / v["E"].var()))
q = np.quantile(v["d"], np.linspace(0, 1, 11)); q[0] = 0; q[-1] = 99
print("nodal distance deciles (rs)", np.round(q[1:-1], 4))
print("  mean E_L - E    ", np.round([v["E"][(v["d"] >= l) & (v["d"] < h)].mean() - v["E"].mean() for l, h in zip(q, q[1:])], 1))
print("  sd E_L          ", np.round([v["E"][(v["d"] >= l) & (v["d"] < h)].std() for l, h in zip(q, q[1:])], 1))
hm = np.histogram(m["d"], q)[0] / len(Xm); print("  mixed/variational", np.round(hm * 10, 3))
cl = np.clip(v["E"], v["E"].mean() - 1500, v["E"].mean() + 1500); print("sd clipped", cl.std(), "kurtosis", ((v["E"] - v["E"].mean())**4).mean() / v["E"].var()**2)
np.savez(B + "/diag.npz", Xv=Xv, Xm=Xm, **{f"{t}_{k}": R[t][k] for t in R for k in ("E", "V", "d", "U", "S", "a", "b")})
