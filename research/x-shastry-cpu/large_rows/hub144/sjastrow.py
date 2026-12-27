"""Long-range spin Jastrow on top of the projected-pair host: Psi = psi_host * exp(sum_{i<j} v_d(i,j) s_i s_j).
Samples the host, then optimises distance-shell v_d by reweighted stochastic reconfiguration (samples from |psi_host|^2, weights J^2).
python sjastrow.py cell host.npz nsamples seed out.json [open]"""
import sys, json, time, numpy as np, pair, cells
name, fn, ns, seed, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
L, M, b, J = cells.cell(name); N = L * M; openb = name.startswith("sso")
z = np.load(fn); c = pair.Cell(N, b, J, z["f"]); t0 = time.time()
C = 32; per = max(1, ns // C)
x = np.concatenate([z["x"]] * (C // len(z["x"]) + 1))[:C]
x, o, a, xs = c.run(x, pair.HOST, 300 + seed, 200, per, 4, 0, mode=0)
X = xs.reshape(-1, N).astype(np.int32); S = len(X)
mh, seh = pair.mean_se(o[..., 0]); print(name, f"host {mh/N:.6f}({seh/N:.6f}) samples {S} acc {a.mean():.3f} {time.time()-t0:.0f}s", flush=True)
# shells by displacement
xy = np.stack([np.arange(N) // M, np.arange(N) % M], 1)
lab = np.zeros((N, N), np.int64)
for i in range(N):
    d = xy - xy[i]
    if not openb:
        d[:, 0] = np.minimum(d[:, 0] % L, (-d[:, 0]) % L); d[:, 1] = np.minimum(d[:, 1] % M, (-d[:, 1]) % M)
    else:
        d = np.abs(d)
    lab[i] = d[:, 0] * 1000 + d[:, 1]
iu = np.triu_indices(N, 1)
keys = lab[iu]; uk, inv = np.unique(keys, return_inverse=True); K = len(uk)
# O_k = sum_{pairs in shell k} s_i s_j
P = (X[:, iu[0]] * X[:, iu[1]]).astype(np.float64)
O = np.zeros((S, K))
for k in range(K): O[:, k] = P[:, inv == k].sum(1)
# bond ratios of the host
nb = len(c.bi); ob, rb, err = c.probe(X, pair.HOST)
R = rb[..., 0]
bi, bj = c.bi, c.bj
anti = X[:, bi] != X[:, bj]
# Jastrow log-ratio on flipping the two ends of each bond
def jratio(v):
    V = np.zeros((N, N)); V[iu] = v[inv]; V = V + V.T
    F = X @ V                      # F[:, i] = sum_k V_ik s_k
    si = X[:, bi].astype(float); sj = X[:, bj].astype(float)
    fi = F[:, bi] - V[bi, bj] * sj  # drop k = j (k = i is zero)
    fj = F[:, bj] - V[bj, bi] * si
    return -2.0 * si * fi - 2.0 * sj * fj
def energy(v):
    lr = jratio(v); jr = np.exp(np.clip(lr, -50, 50))
    e = np.where(anti, 0.5 * c.J * R * jr - c.J / 4, c.J / 4).sum(1)
    return e
def logJ(v): return O @ v
def stats(v):
    e = energy(v); lw = 2 * (logJ(v) - logJ(v).max()); w = np.exp(lw); w /= w.sum()
    Em = (w * e).sum()
    Om = w @ O
    dO = O - Om
    Sr = (dO * w[:, None]).T @ dO
    F = (dO * (w * (e - Em))[:, None]).sum(0)
    ess = 1.0 / (w * w).sum() / S
    return Em, Sr, F, e, w, ess
v = np.zeros(K); shift = 1e-2; rate = 0.5
hist = []
for it in range(25):
    Em, Sr, F, e, w, ess = stats(v)
    A = Sr + shift * np.diag(np.diag(Sr) + 1e-12) + 1e-10 * np.eye(K)
    dv = -rate * np.linalg.solve(A, F)
    # limit step
    mx = np.abs(dv).max()
    if mx > 0.05: dv *= 0.05 / mx
    v = v + dv
    hist.append(Em / N)
    if it % 5 == 4 or it == 0: print(f"  it {it+1}: E/N {Em/N:.6f} ess {ess:.3f} max|v| {np.abs(v).max():.4f} {time.time()-t0:.0f}s", flush=True)
Em, Sr, F, e, w, ess = stats(v)
# chain error of reweighted energy
ch = e.reshape(C, -1); wc = w.reshape(C, -1)
ech = (wc * ch).sum(1) / wc.sum(1)
print(f"final reweighted E/N {Em/N:.6f} chain-se {ech.std(ddof=1)/np.sqrt(C)/N:.6f} ess {ess:.3f}", flush=True)
shells = [(int(k // 1000), int(k % 1000)) for k in uk]
json.dump(dict(cell=name, host=mh / N, energy=Em / N, se=float(ech.std(ddof=1) / np.sqrt(C) / N), ess=ess, shells=shells, v=v.tolist(), hist=hist), open(out, "w"), indent=1)
np.savez(out.replace(".json", ".npz"), v=v, shells=np.array(shells), f=z["f"], x=x)
# check: v = 0 reproduces the host energy
print("v=0 energy/N %.6f vs host %.6f" % (energy(np.zeros(K)).mean() / N, mh / N), flush=True)
