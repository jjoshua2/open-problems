import numpy as np, hc, pair, second, pjrun, pj2, pj3
f = np.ascontiguousarray(np.load("../runs/fit_tsp_d03.npz")["f"])
z = np.load("../runs/two_tsp_d03.npz"); tw = np.array(z["tw"], float)
t, m, q, s, w = tw[:5]
c = pair.Cell(hc.N, hc.BONDS, hc.JJ, f); nr = second.near(c, -1)
r = np.random.default_rng(8); X = np.array([r.permutation(np.repeat([1, -1], 49)) for _ in range(2)], np.int8)
T = second.table2(c, nr, X.astype(np.int32))
print(T.shape)
k=0; x=X[k]
M, slot, _, _ = pj2.build_M(f, x)
v0=np.zeros(99)
for b in range(len(hc.BONDS)):
    i,j=int(hc.BONDS[b][0]), int(hc.BONDS[b][1])
    if x[i]==x[j]: continue
    rr = pj2.ratio_M(M, slot, x, i, j)
    print(b, "J", hc.JJ[b], "ratio", rr, "table", T[k,b], "bond", i, j)
    if b>8: break
