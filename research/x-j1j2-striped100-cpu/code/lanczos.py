"""Two exact Lanczos steps on a striped-Marshall Jastrow.  python lanczos.py host.npz out.npz [chains] [count]"""
import sys, time, numpy as np, scipy.linalg as sl, jas
host, out = sys.argv[1], sys.argv[2]; C = int(sys.argv[3]) if len(sys.argv) > 3 else 32; n = int(sys.argv[4]) if len(sys.argv) > 4 else 40
z = np.load(host); L, J2, orient = int(z["L"]), float(z["J2"]), int(z["orient"]); N = L * L
jm = jas.Jas(L, J2, orient); jm.setv(z["V"])
x = np.concatenate([z["x"]] * (C // len(z["x"]) + 1))[:C]
t0 = time.time()
x, xs, o, f, a = jm.sample(x, 11, 30, n, 3, 0)
E = o[..., 0]; m = E.mean(); 
bi, bj, J = jm.b[:, 0], jm.b[:, 1], jm.J; NB = len(J)
X = xs.reshape(-1, N)
def tables(X):
    S = len(X); o, r = jm.evaluate(X, True)
    # neighbours
    Xn = np.repeat(X[:, None, :], NB, 1)
    for b in range(NB):
        Xn[:, b, bi[b]] = X[:, bi[b]]; 
    # exchange where antiparallel
    anti = X[:, bi] != X[:, bj]
    for b in range(NB):
        msk = anti[:, b]
        Xn[msk, b, bi[b]] = -X[msk, bi[b]]; Xn[msk, b, bj[b]] = -X[msk, bj[b]]
    flat = Xn.reshape(-1, N); on = np.empty((len(flat), 4))
    for k in range(0, len(flat), 2000):
        on[k:k+2000], _ = jm.evaluate(flat[k:k+2000], False)
    on = on.reshape(S, NB, 4)
    return o, r, on, anti
o, r, on, anti = tables(X)
w = np.median(o[:, 1])
u = o[:, 0] - m; v = o[:, 1] - w
un = on[..., 0] - m; vn = on[..., 1] - w
B = np.stack([np.ones_like(u), u, v + u * u], 1)                       # S, 3
Bn = np.stack([np.ones_like(un), un, vn + un * un], 2)                 # S, NB, 3
diag = (np.where(X[:, bi] == X[:, bj], 1, -1) * J / 4).sum(1)
coef = np.where(anti, 0.5 * J, 0) * r                                   # S, NB
HB = diag[:, None] * B + np.einsum("sb,sbk->sk", coef, Bn)              # (H B_k psi)/psi
ch = np.repeat(np.arange(C), n)
Ss = np.stack([B[ch == k].T @ B[ch == k] for k in range(C)]); Hs = np.stack([B[ch == k].T @ HB[ch == k] for k in range(C)])
def solve(keep, K=3):
    Sm, Hm = Ss[keep].sum(0)[:K, :K], Hs[keep].sum(0)[:K, :K]; Hm = (Hm + Hm.T) / 2
    D = 1 / np.sqrt(np.diag(Sm)); e, U = sl.eigh(Hm * D[:, None] * D[None], Sm * D[:, None] * D[None]); return e[0] / N, U[:, 0] * D
al = np.ones(C, bool)
e0 = solve(al, 1)[0]; e1 = solve(al, 2)[0]; e2, p = solve(al)
jk = []
for k in range(C):
    keep = np.arange(C) != k; Sm, Hm = Ss[keep].sum(0), Hs[keep].sum(0); jk.append(p @ Hm @ p / (p @ Sm @ p) / N)
jk = np.array(jk); se = np.sqrt((C - 1) / C * ((jk - jk.mean()) ** 2).sum())
c = p / p[0]
print("host %.6f  one step %.6f  two steps %.6f(%.6f)  t %.4f s %.5f  var/N host %.4f  %ds" % (e0, e1, e2, se, -c[1], c[2], E.var() / N, time.time() - t0), flush=True)
np.savez(out, V=z["V"], L=L, J2=J2, orient=orient, m=m, w=w, t=-c[1], s=c[2], p=p, x=x, e2=e2)
