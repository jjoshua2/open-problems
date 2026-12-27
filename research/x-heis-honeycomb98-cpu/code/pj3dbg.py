import numpy as np, hc, pj, pj2, pj3
cls = pj.jclasses()
bi = np.array([b[0] for b, j in zip(hc.BONDS, hc.JJ) if j != 0], np.int64); bj = np.array([b[1] for b, j in zip(hc.BONDS, hc.JJ) if j != 0], np.int64)
f = np.ascontiguousarray(np.load("../runs/fit_tsp_warm.npz")["f"]); v0=np.zeros(99)
r = np.random.default_rng(4); x = np.array(r.permutation(np.repeat([1, -1], 49)), np.int8)
M, slot, lg, sg = pj2.build_M(f, x)
# pick an antiparallel bond
for b in range(len(bi)):
    if x[bi[b]] != x[bj[b]]:
        i, j = int(bi[b]), int(bj[b]); break
if x[i] < 0: i, j = j, i
y = x.copy(); y[i] = -1; y[j] = 1
My, sy, _, _ = pj2.build_M(f, y)
bad=0; n=0
for l in range(len(bi)):
    p, q = int(bi[l]), int(bj[l])
    if y[p] == y[q]: continue
    e, ok = pj3.ratio_after(M, slot, x, i, j, p, q)
    ref = pj2.ratio_M(My, sy, y, p, q)
    n += 1
    if abs(e-ref) > 1e-8:
        bad += 1
        if bad < 6: print("mismatch", p, q, "e", e, "ref", ref, "spins", y[p], y[q])
print("checked", n, "bad", bad, "exchange", i, j)
