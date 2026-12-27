import numpy as np, hc, pair, second, pjrun, pj2
f = np.ascontiguousarray(np.load("../runs/fit_tsp_d03.npz")["f"])
z = np.load("../runs/two_tsp_d03.npz"); tw = np.array(z["tw"], float)
t, m, q, s, w = tw[:5]
c = pair.Cell(hc.N, hc.BONDS, hc.JJ, f); nr = second.near(c, -1)
rng = np.random.default_rng(8); X = np.array([rng.permutation(np.repeat([1, -1], 49)) for _ in range(2)], np.int8)
T = second.table2(c, nr, X.astype(np.int32))
k=0; x=X[k]
l,g = second.logF(T[k], t, m, q, s, w, 0.2, 0.0, 1e-9)
print("signs", np.unique(g), "F0", np.exp(l[-1])*g[-1])
M, slot, _, _ = pj2.build_M(f, x)
cnt=0
for b in range(len(hc.BONDS)):
    i,j=int(hc.BONDS[b][0]), int(hc.BONDS[b][1])
    if x[i]==x[j]: continue
    rr = pj2.ratio_M(M, slot, x, i, j)
    contrib_ratio = T[k,b,3]
    Fr = np.exp(l[b]-l[-1])*g[b]*g[-1]
    if abs(contrib_ratio - 0.5*hc.JJ[b]*rr) > 1e-8 and cnt<8:
        print("ratio mismatch", b, "J", hc.JJ[b], "T3", contrib_ratio, "0.5Jr", 0.5*hc.JJ[b]*rr, "Fr", Fr, "antipar", x[i]!=x[j])
        cnt+=1
print("done", cnt)
# sum of T3 for J=0
mask = hc.JJ==0
print("J0 bonds", mask.sum(), "max |T3| J0", np.abs(T[k,:-1,3][mask]).max(), "max |T3| J1 antiparallel check")
