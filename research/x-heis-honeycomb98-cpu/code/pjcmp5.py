import numpy as np, hc, pair, second, pjrun, pj2
f = np.ascontiguousarray(np.load("../runs/fit_tsp_d03.npz")["f"])
z = np.load("../runs/two_tsp_d03.npz"); tw = np.array(z["tw"], float)
t, m, q, s, w = tw[:5]
c = pair.Cell(hc.N, hc.BONDS, hc.JJ, f); nr = second.near(c, -1)
rng = np.random.default_rng(8); X = np.array([rng.permutation(np.repeat([1, -1], 49)) for _ in range(2)], np.int8)
T = second.table2(c, nr, X.astype(np.int32))
k=0; x=X[k]; v0=np.zeros(99)
M, slot, _, _ = pj2.build_M(f, x)
E,W = pjrun.host_EW(f, x, v0); u=E-m; F0=1 - t*u + s*(W-w+u*u)
tot=0; tot2=0
for b in range(len(hc.BONDS)):
    i,j=int(hc.BONDS[b][0]), int(hc.BONDS[b][1])
    if x[i]==x[j]:
        tot += hc.JJ[b]*0.25; tot2 += hc.JJ[b]*0.25; continue
    tot += -hc.JJ[b]*0.25; tot2 += -hc.JJ[b]*0.25
    if hc.JJ[b]==0: continue
    y=x.copy(); y[i]=-y[i]; y[j]=-y[j]
    Ey,Wy=pjrun.host_EW(f,y,v0); uy=Ey-m; Fy=1 - t*uy + s*(Wy-w+uy*uy)
    rr = pj2.ratio_M(M, slot, x, i, j)
    tot += 0.5*rr*Fy/F0
    l,g = second.logF(T[k], t, m, q, s, w, 0.2, 0.0, 1e-9)
    tot2 += T[k,b,3]*np.exp(l[b]-l[-1])*g[b]*g[-1]
print("mine", tot, "table", tot2, "dressed", pjrun.dressed_eloc(f, x, v0, t, s, m, w)[0])
e_cpp,_=second.energy(c,T,X.astype(np.int32),[t,m,q,s,w,0.2,0.0,1e-9]); print("cpp", e_cpp[0])
