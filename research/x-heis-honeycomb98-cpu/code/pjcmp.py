import numpy as np, time, hc, pair, second, pjrun
f = np.ascontiguousarray(np.load("../runs/fit_tsp_d03.npz")["f"])
z = np.load("../runs/two_tsp_d03.npz"); tw = np.array(z["tw"], float); print("tw", tw)
t, m, q, s, w = tw[0], tw[1], tw[2], tw[3], tw[4]
c = pair.Cell(hc.N, hc.BONDS, hc.JJ, f); nr = second.near(c, -1)
r = np.random.default_rng(8); X = np.array([r.permutation(np.repeat([1, -1], 49)) for _ in range(6)], np.int8)
T = second.table2(c, nr, X.astype(np.int32))
e_cpp, lf = second.energy(c, T, X.astype(np.int32), [t, m, q, s, w, 0.2, 0.0, 1e-9])
v0 = np.zeros(99)
t0=time.time()
for k in range(6):
    e, F0 = pjrun.dressed_eloc(f, X[k], v0, t, s, m, w)
    print(k, "py", e, "cpp", e_cpp[k], "diff", e - e_cpp[k], "F", F0)
print("dressed eloc s", (time.time()-t0)/6)
