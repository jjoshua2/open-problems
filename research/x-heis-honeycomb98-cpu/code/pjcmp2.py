import numpy as np, hc, pair, second, pjrun
f = np.ascontiguousarray(np.load("../runs/fit_tsp_d03.npz")["f"])
z = np.load("../runs/two_tsp_d03.npz"); tw = np.array(z["tw"], float)
t, m, q, s, w = tw[0], tw[1], tw[2], tw[3], tw[4]
c = pair.Cell(hc.N, hc.BONDS, hc.JJ, f); nr = second.near(c, -1)
r = np.random.default_rng(8); X = np.array([r.permutation(np.repeat([1, -1], 49)) for _ in range(6)], np.int8)
T = second.table2(c, nr, X.astype(np.int32))
v0=np.zeros(99)
for k in [0,1]:
    E, W = pjrun.host_EW(f, X[k], v0)
    print("py E W", E, W, "table last", T[k,-1])
    # polynomial from table
    u = T[k,-1,0]-m; v = T[k,-1,2]-w
    F = 1 - t*u + s*(v + u*u)
    print(" F poly", F)
    print(" R", T[k,-1,1], "a", 1/(1+(T[k,-1,1]/q)**2 + (v/1e-9)**2))
