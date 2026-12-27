import numpy as np, time, hc, pair, pj
f = np.ascontiguousarray(np.load("../runs/fit_tsp_warm.npz")["f"])
c = pair.Cell(hc.N, hc.BONDS, hc.JJ, f)
r = np.random.default_rng(1); X = np.array([r.permutation(np.repeat([1, -1], 49)) for _ in range(200)], np.int32)
c.probe(X[:2], pair.HOST)
t0=time.time(); o, rr, e = c.probe(X, pair.HOST); print("probe per config", (time.time()-t0)/200, rr.shape)
