"""which kinds of hops carry the gain: kinds.py features.npz [ridge]"""
import sys, numpy as np; sys.path.insert(0, "/tmp/w2"); import fit, lfit
z = np.load(sys.argv[1]); L = int(z["L"]); nc = int(z["ncl"]); F, H_, e, ch = z["f"].astype(float), z["fh"].astype(float), z["e"], z["ch"]; nf = F.shape[1] - 10; m = nf // nc // 128
lab, n = lfit.groups(1, nc, ch=lfit.NM); lab = lab.reshape(nc, 6, 128)[:, :m].ravel(); R, HR = fit.reduce(F[:, :nf], lab, n), fit.reduce(H_[:, :nf], lab, n); one, h1 = F[:, nf], H_[:, nf]; G, HG = F[:, nf + 1:], H_[:, nf + 1:]
med = np.median(G / one[:, None], 0); G, HG = G - med * one[:, None], HG - med * h1[:, None]; K = 16; g = ch % K; print("samples", len(e), "E", e.mean() / L, "kind sums per site", np.round(med / L, 4))
def solve(A, B, e, w):
    mu = A.mean(0); X = A - mu; Y = B - np.outer(e, mu); sd = X.std(0); sd[sd < 1e-6] = 1e9; X = X / sd; Y = Y / sd; S = X.T @ X / len(e); h = X.T @ Y / len(e); return mu, -np.linalg.solve(h - e.mean() * S + np.diag(w), X.T @ (e - e.mean()) / len(e)) / sd
base = None
def cv(name, cols, ridge):
    global base
    A = np.c_[R, one, cols @ np.eye(cols.shape[1]) if 0 else G @ cols] if cols is not None else np.c_[R, one]; B = np.c_[HR, h1, HG @ cols] if cols is not None else np.c_[HR, h1]; w = np.full(A.shape[1], 1e-2); w[:R.shape[1]] = ridge; N, D, N0 = np.zeros((3, K)); w4 = 0
    for j in range(K): t = g == j; mu, c = solve(A[~t], B[~t], e[~t], w); a = 1 + A[t] @ c - mu @ c; b = e[t] + B[t] @ c - e[t] * (mu @ c); N[j], D[j], N0[j] = a @ b, a @ a, t.sum(); w4 += (a ** 4).sum()
    E = lambda k: (N[k].sum() / D[k].sum()) / L; al = np.arange(K); jk = np.array([E(np.delete(al, j)) for j in al]); e0 = np.array([e[g != j].mean() / L for j in al]); d = E(al) - e.mean() / L; s = ((K - 1) * (jk - e0).var()) ** .5
    if name == "response": base = (E(al), jk)
    d2 = E(al) - base[0]; s2 = ((K - 1) * (jk - base[1]).var()) ** .5; print(f"{name:34s} change {d * 1e5:+7.1f} +- {s * 1e5:4.1f}   beyond response {d2 * 1e5:+7.1f} +- {s2 * 1e5:4.1f}  share {D.sum() ** 2 / w4 / len(e):.2f}")
r = float(sys.argv[2]) if len(sys.argv) > 2 else 1; I = np.eye(9); sub = lambda *k: I[:, list(k)].sum(1, keepdims=True)
cv("response", None, r); cv("H (all)", I.sum(1, keepdims=True), r); cv("all kinds separate", I, r); cv("near hops", sub(0, 1, 2, 3), r); cv("far hops", sub(4, 5, 6, 7), r)
for k, nm in enumerate("hole,make doublon,undo doublon,move doublon,far hole,far make,far undo,far move,U".split(",")): cv(nm, I[:, [k]], r)
cv("hole + undo + move, near", I[:, [0, 2, 3]], r); cv("hole + undo + move, near and far", I[:, [0, 2, 3, 4, 6, 7]], r); cv("undo + move", I[:, [2, 3]], r)
