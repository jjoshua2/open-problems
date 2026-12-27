import numpy as np, time, hc, pair, pj, pj2
cls = pj.jclasses()
bi = np.array([b[0] for b, j in zip(hc.BONDS, hc.JJ) if j != 0], np.int64); bj = np.array([b[1] for b, j in zip(hc.BONDS, hc.JJ) if j != 0], np.int64)
f = np.ascontiguousarray(np.load("../runs/fit_tsp_warm.npz")["f"])
z = np.load("/workspace/x_heis_honeycomb98/runs/jast_s1b.npz"); vj = z["vj"]
r = np.random.default_rng(2); X = np.array([r.permutation(np.repeat([1, -1], 49)) for _ in range(5)], np.int8)
c = pair.Cell(hc.N, hc.BONDS, hc.JJ, f); o, rr, e = c.probe(X.astype(np.int32), pair.HOST)
v0 = np.zeros(99)
for k in range(5):
    M, slot, lg, sg = pj2.build_M(f, X[k])
    E = pj2.el_from_M(M, slot, X[k], bi, bj, cls, v0)
    Ej = pj2.el_from_M(M, slot, X[k], bi, bj, cls, vj)
    Eref = pj.eloc(f, X[k], cls, vj, bi, bj)
    print(k, "cpp", o[k,2], "M", E, "jast M", Ej, "jast ref", Eref)
t0=time.time()
for k in range(5): pj2.build_M(f, X[k])
print("build M", (time.time()-t0)/5)
