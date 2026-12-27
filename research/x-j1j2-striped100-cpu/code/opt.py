"""SR optimization of the translation-invariant Jastrow with D2 symmetry.  python opt.py L J2 orient out.npz steps S seed [start.npz]"""
import sys, time, numpy as np, jas
L, J2, orient, out = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
steps, S, seed = int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
N = L * L
I = np.arange(N); x, y = I // L, I % L
dx = np.minimum((x[None] - x[:, None]) % L, (x[:, None] - x[None]) % L); dy = np.minimum((y[None] - y[:, None]) % L, (y[:, None] - y[None]) % L)
if orient == 1: dx, dy = dy, dx          # stripes along x: swap roles so the same classes apply
lab = dx * (L // 2 + 1) + dy
u, cls = np.unique(lab, return_inverse=True); cls = cls.reshape(N, N); K = len(u)
cls[np.arange(N), np.arange(N)] = -1
def table(v):
    V = np.where(cls >= 0, v[np.maximum(cls, 0)], 0.); return V
jm = jas.Jas(L, J2, orient)
# start: small negative on the antiferromagnetic bonds of the stripe
v = np.zeros(K)
if len(sys.argv) > 8:
    z = np.load(sys.argv[8]); v = z["v"].copy()
else:
    for d, val in [((1, 0), -0.15), ((0, 1), 0.05), ((1, 1), -0.1), ((2, 0), 0.05), ((0, 2), -0.03)]:
        dd = d if orient == 0 else d[::-1]
        k = cls[0, (dd[0] % L) * L + dd[1] % L]; v[k] = val
C = 16; T = max(1, S // C)
xx = jm.start(C, seed); t0 = time.time(); hist = []; av = []
rate, eps = 0.05, 1e-3
SS = np.stack([np.where(cls == k, 1., 0.) for k in range(K)])  # K, N, N indicator (pairs counted both ways)
for it in range(steps):
    jm.setv(table(v))
    xx, xs, o, f, a = jm.sample(xx, 1000 * seed + it, 60 if it == 0 else 2, T, 2, 0)
    X = xs.reshape(-1, N).astype(float); e = o[..., 0].ravel()
    # O_k = sum_{i<j in class} s_i s_j = 1/2 sum_{i != j}
    O = np.einsum("ci,kij,cj->ck", X, SS, X) / 2
    m = np.median(e); ok = np.isfinite(e) & (np.abs(e - m) < 30 * np.median(np.abs(e - m)) + 1e-9)
    O, e = O[ok], e[ok]
    Oc = O - O.mean(0); ec = e - e.mean()
    Sm = Oc.T @ Oc / len(e); F = Oc.T @ ec / len(e)
    dv = -np.linalg.solve(Sm + eps * np.diag(np.maximum(np.diag(Sm), 1e-8)) + 1e-10 * np.eye(K), F)
    sc = max(np.abs(v).max(), 0.1); v = v + np.clip(rate * dv, -0.1 * sc, 0.1 * sc)
    hist.append(e.mean() / N)
    if it >= steps * 0.7: av.append(v.copy())
    if it % 10 == 9: print(f"step {it+1}: E/N {np.mean(hist[-10:]):.5f} var/N {e.var()/N:.4f} acc {a.mean():.3f} {time.time()-t0:.0f}s", flush=True)
v = np.mean(av, 0) if av else v
jm.setv(table(v))
xx, xs, o, f, a = jm.sample(xx, 77 + seed, 50, 100, 3, 0)
c = o[..., 0].mean(1) / N
print("measured host E/N %.6f(%.6f) var/N %.4f" % (c.mean(), c.std(ddof=1) / np.sqrt(C), o[..., 0].var() / N), flush=True)
np.savez(out, v=v, V=table(v), x=xx, hist=hist, L=L, J2=J2, orient=orient, cls=cls)
