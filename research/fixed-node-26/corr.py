import os, numpy as np, fn
z = np.load(os.environ.get("BANKS", "/home/user/banks") + "/diag.npz"); L = fn.L; k = 2 * np.pi / L; N = 26
def obs(X):
    R = X.reshape(-1, 26, 2); o = {}; m = len(R)
    d = R[:, :, None] - R[:, None]; d -= L * np.round(d / L); r = np.sqrt((d**2).sum(-1)); sp = np.arange(26) < 13; same = sp[:, None] == sp; iu = np.triu(np.ones((26, 26), bool), 1)
    b = np.linspace(0, L / 2, 16); 
    for nm, msk in (("same", same & iu), ("anti", ~same & iu)): o["g_" + nm] = np.histogram(r[:, msk], b)[0] / m / msk.sum() / (np.pi * np.diff(b**2) / L**2)
    sg = np.where(sp, 1, -1)
    ms = {}
    for a in range(0, 5):
        for c in range(-4, 5):
            if a > 0 or c > 0:
                if a * a + c * c <= 18: ms.setdefault(a * a + c * c, []).append((a, c))
    S, Sg = [], []
    for q in sorted(ms):
        ph = np.exp(1j * k * R @ np.array(ms[q], float).T); S.append((abs(ph.sum(1))**2).mean() / N); Sg.append((abs((ph * sg[None, :, None]).sum(1))**2).mean() / N)
    o["Sq"] = np.array(S); o["Sspin"] = np.array(Sg); o["q"] = np.sqrt(np.array(sorted(ms))) * k
    # six nearest neighbours: orientational order, distances
    r2 = r + 99 * np.eye(26); i6 = np.argsort(r2, 2)[:, :, :6]; dn = np.take_along_axis(d, i6[..., None], 2); rn = np.take_along_axis(r2, i6, 2)
    for n in (2, 3, 4, 5, 6): p = np.exp(1j * n * np.arctan2(dn[..., 1], dn[..., 0])).mean(2); o[f"psi{n}_loc"] = (abs(p)**2).mean(); o[f"psi{n}_glob"] = (abs(p.mean(1))**2).mean()
    o["r_k"] = rn.mean((0, 1)); o["r_k sd"] = rn.std((0, 1)); snn = (sg[None, :, None] * sg[i6]).mean((0, 1)); o["spin_k"] = snn
    return o
def se(X, nb=8):
    p = [obs(X[i::nb] if X is z["Xv"] else np.array_split(X, nb)[i]) for i in range(nb)]; return {k: (np.mean([q[k] for q in p], 0), np.std([q[k] for q in p], 0, ddof=1) / nb**.5) for k in p[0]}
a, b = se(z["Xv"]), se(z["Xm"][::3]); np.set_printoptions(linewidth=170, suppress=True)
print("bins r", np.round((np.linspace(0, L / 2, 16)[1:] + np.linspace(0, L / 2, 16)[:-1]) / 2, 2)); print("q rs", np.round(a["q"][0], 2))
for key in a:
    if key == "q": continue
    print(key, "\n  var ", np.round(a[key][0], 4), "\n  diff", np.round(b[key][0] - a[key][0], 4), "\n  se  ", np.round(np.hypot(a[key][1], b[key][1]), 4))
