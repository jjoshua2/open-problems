import numpy as np, hc, pair, second, pjrun
f = np.ascontiguousarray(np.load("../runs/fit_tsp_d03.npz")["f"])
z = np.load("../runs/two_tsp_d03.npz"); tw = np.array(z["tw"], float)
t, m, q, s, w = tw[:5]
c = pair.Cell(hc.N, hc.BONDS, hc.JJ, f); nr = second.near(c, -1)
rng = np.random.default_rng(8); X = np.array([rng.permutation(np.repeat([1, -1], 49)) for _ in range(2)], np.int8)
T = second.table2(c, nr, X.astype(np.int32))
k=0; x=X[k]; v0=np.zeros(99)
l,g = second.logF(T[k], t, m, q, s, w, 0.2, 0.0, 1e-9)
E,W = pjrun.host_EW(f, x, v0); u=E-m; F0=1 - t*u + s*(W-w+u*u)
bad=0
for b in range(len(hc.BONDS)):
    i,j=int(hc.BONDS[b][0]), int(hc.BONDS[b][1])
    if hc.JJ[b]==0 or x[i]==x[j]: continue
    y=x.copy(); y[i]=-y[i]; y[j]=-y[j]
    Ey,Wy=pjrun.host_EW(f,y,v0); uy=Ey-m; Fy=1 - t*uy + s*(Wy-w+uy*uy)
    Ft = np.exp(l[b])*g[b]
    if abs(Fy-Ft)>1e-6*max(1,abs(Fy)):
        bad+=1
        if bad<=6:
            print(b, "Fy", Fy, "Ft", Ft, "table E R W", T[k,b,:3], "py", Ey, Wy, "a?", T[k,b,1])
print("bad", bad)
