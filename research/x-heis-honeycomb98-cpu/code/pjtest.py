import numpy as np, time, hc, pair, pj
cls = pj.jclasses(); print("jastrow classes", cls.max()+1)
bi = np.array([b[0] for b, j in zip(hc.BONDS, hc.JJ) if j != 0], np.int64); bj = np.array([b[1] for b, j in zip(hc.BONDS, hc.JJ) if j != 0], np.int64)
f = np.ascontiguousarray(np.load("../runs/fit_tsp_warm.npz")["f"]); v0 = np.zeros(cls.max()+1)
r = np.random.default_rng(1); X = np.array([r.permutation(np.repeat([1, -1], 49)) for _ in range(4)], np.int8)
c = pair.Cell(hc.N, hc.BONDS, hc.JJ, f); o, rr, e = c.probe(X.astype(np.int32), pair.HOST)
t0=time.time()
for k in range(4):
    E, W = pj.EW(f, X[k], cls, v0, bi, bj)
    print(k, "py E", E, "cpp", o[k, 2], "W", W)
print("time per EW", (time.time()-t0)/4)
# jastrow host energy vs old code
z = np.load("/workspace/x_heis_honeycomb98/runs/jast_s1b.npz")
fo = np.ascontiguousarray(z["f"]); vj = z["vj"]
print("old vj len", len(vj))
