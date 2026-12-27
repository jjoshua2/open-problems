import numpy as np, time, hc, pj, pj2, pj3
cls = pj.jclasses()
bi = np.array([b[0] for b, j in zip(hc.BONDS, hc.JJ) if j != 0], np.int64); bj = np.array([b[1] for b, j in zip(hc.BONDS, hc.JJ) if j != 0], np.int64)
f = np.ascontiguousarray(np.load("../runs/fit_tsp_warm.npz")["f"])
z = np.load("/workspace/x_heis_honeycomb98/runs/jast_s1b.npz"); vj = z["vj"]; v0 = np.zeros(99)
r = np.random.default_rng(4); X = np.array([r.permutation(np.repeat([1, -1], 49)) for _ in range(4)], np.int8)
for k in range(4):
    M, slot, lg, sg = pj2.build_M(f, X[k])
    for v, name in ((v0, "plain"), (vj, "jast")):
        E, W = pj3.host_EW(M, slot, X[k], bi, bj, cls, v)
        Er, Wr = pj.EW(f, X[k], cls, v, bi, bj)
        print(k, name, "E", E, Er, "W", W, Wr)
t0=time.time()
for k in range(4):
    M, slot, lg, sg = pj2.build_M(f, X[k]); pj3.host_EW(M, slot, X[k], bi, bj, cls, vj)
print("host EW", (time.time()-t0)/4)
