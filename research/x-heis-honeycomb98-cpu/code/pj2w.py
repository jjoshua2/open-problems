import numpy as np, time, hc, pair, pj, pj2
cls = pj.jclasses()
bi = np.array([b[0] for b, j in zip(hc.BONDS, hc.JJ) if j != 0], np.int64); bj = np.array([b[1] for b, j in zip(hc.BONDS, hc.JJ) if j != 0], np.int64)
f = np.ascontiguousarray(np.load("../runs/fit_tsp_warm.npz")["f"])
z = np.load("/workspace/x_heis_honeycomb98/runs/jast_s1b.npz"); vj = z["vj"]

def EW(f, x, cls, v):
    M, slot, lg, sg = pj2.build_M(f, x)
    dg, idx, rat = pj2.neigh_ratios(M, slot, x, bi, bj, cls, v)
    E = dg + 0.5 * rat.sum()
    H2 = dg * E
    for k, b in enumerate(idx):
        y = x.copy(); i, j = bi[b], bj[b]; y[i] = -y[i]; y[j] = -y[j]
        My, sy, _, _ = pj2.build_M(f, y)
        Ey = pj2.el_from_M(My, sy, y, bi, bj, cls, v)
        H2 += 0.5 * rat[k] * Ey
    return E, H2 - E * E

r = np.random.default_rng(4); X = np.array([r.permutation(np.repeat([1, -1], 49)) for _ in range(4)], np.int8)
v0 = np.zeros(99)
for k in range(4):
    E, W = EW(f, X[k], cls, v0)
    Er, Wr = pj.EW(f, X[k], cls, v0, bi, bj)
    Ej, Wj = EW(f, X[k], cls, vj)
    Erj, Wrj = pj.EW(f, X[k], cls, vj, bi, bj)
    print(k, "E", E, Er, "W", W, Wr, "| jast E", Ej, Erj, "W", Wj, Wrj)
t0=time.time()
for k in range(4): EW(f, X[k], cls, vj)
print("EW time", (time.time()-t0)/4)
