import numpy as np, pair, cells, second
E=[]; X=[]
for s in (11,22):
    d=np.load(f"dir_c0_s{s}.npz"); E.append(d["e"]); X.append(d["X"])
e=np.concatenate(E); X=np.concatenate(X); N=144
z = np.load("../wt/research/x-shastry-cpu/runs/ss12_07_second_s1.npz"); tw=np.array(z["tw"],float)
L,M,b,J=cells.cell(str(z["name"])); b=np.array(b); J=np.array(J); c=pair.Cell(N,b,J,z["f"]); nr=second.near(c,-1)
o=np.argsort(e)[::-1]
sel=np.concatenate([o[:6], np.argsort(np.abs(e-np.median(e)))[:4]])
TT=second.table2(c,nr,X[sel])
l,g=second.logF(TT,*tw)
for r,i in enumerate(sel):
    h=TT[r,:-1,3]; fl=h!=0
    lr=l[r,:-1]-l[r,-1]
    ratio=np.exp(np.clip(lr,-50,50))*g[r,:-1]*g[r,-1]
    contrib=np.where(fl, h*ratio, 0)
    host_off=np.where(fl, h, 0)
    diag=(np.where(X[i][b[:,0]]==X[i][b[:,1]],1,-1)*J/4).sum()
    # host amplitude ratio magnitude: h_b = 0.5*J*r_host * sign? just compare
    print("\nE/N", round(e[i],4), "diag/N", round(diag/N,4), "off/N", round(contrib.sum()/N,4), "host off/N", round(host_off.sum()/N,4))
    idx=np.argsort(contrib)
    print(" most negative contribs", np.round(contrib[idx[:5]],2), " most positive", np.round(contrib[idx[::-1][:8]],2))
    print(" their h", np.round(h[idx[::-1][:8]],3), " their Psi ratio", np.round(ratio[idx[::-1][:8]],2), " their dlogF", np.round(lr[idx[::-1][:8]],2))
    print(" sum positive contrib", round(contrib[contrib>0].sum(),2), "sum negative", round(contrib[contrib<0].sum(),2), "count positive", int((contrib>0).sum()))
    print(" ratio quantiles", np.round(np.quantile(ratio[fl],[0,.01,.5,.99,1]),3))
