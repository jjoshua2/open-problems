import numpy as np, hc, pair, second, pjrun, pj2
f = np.ascontiguousarray(np.load("../runs/fit_tsp_d03.npz")["f"])
z = np.load("../runs/two_tsp_d03.npz"); tw = np.array(z["tw"], float)
t, m, q, s, w = tw[:5]
c = pair.Cell(hc.N, hc.BONDS, hc.JJ, f); nr = second.near(c, -1)
rng = np.random.default_rng(8); X = np.array([rng.permutation(np.repeat([1, -1], 49)) for _ in range(6)], np.int8)
T = second.table2(c, nr, X.astype(np.int32))
e_cpp,_=second.energy(c,T,X.astype(np.int32),[t,m,q,s,w,0.2,0.0,1e-9])
def Fof(E, R, W):
    u=E-m; v=W-w
    a = 1/(1+(R/q)**2 + (v/1e-9)**2)
    ss = s/(1+1e-10*(R/q)**2)
    G = -t*u + ss*v
    return np.exp(min(300, a*G))*(1 + (1-a)*(G + ss*u*u))
def Rof(f, x, v):
    M, slot, _, _ = pj2.build_M(f, x)
    R=0.0
    for b in range(len(hc.BONDS)):
        i,j=int(hc.BONDS[b][0]), int(hc.BONDS[b][1])
        if hc.JJ[b]==0 or x[i]==x[j]: continue
        rr = pj2.ratio_M(M, slot, x, i, j)*np.exp(pjrun.pj3.djast(x, pjrun.CLS, v, i, j))
        R += (0.5*rr)**2
    return R
v0=np.zeros(99)
for k in range(6):
    x=X[k]
    E,W=pjrun.host_EW(f,x,v0); R=Rof(f,x,v0); F0=Fof(E,R,W)
    tot=0.0
    for b in range(len(hc.BONDS)):
        i,j=int(hc.BONDS[b][0]), int(hc.BONDS[b][1])
        if x[i]==x[j]:
            tot += hc.JJ[b]*0.25; continue
        tot += -hc.JJ[b]*0.25
        if hc.JJ[b]==0: continue
        M, slot, _, _ = pj2.build_M(f, x)
        rr = pj2.ratio_M(M, slot, x, i, j)
        y=x.copy(); y[i]=-y[i]; y[j]=-y[j]
        Ey,Wy=pjrun.host_EW(f,y,v0); Ry=Rof(f,y,v0); Fy=Fof(Ey,Ry,Wy)
        tot += 0.5*rr*Fy/F0
    print(k, "mine", tot, "cpp", e_cpp[k], "diff", tot-e_cpp[k])
