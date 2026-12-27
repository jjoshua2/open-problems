import numpy as np, pair, cells, second
E=[]; X=[]; OO=[]
for s in (11,22):
    d=np.load(f"dir_c0_s{s}.npz"); E.append(d["e"]); X.append(d["X"]); OO.append(d["o"].reshape(-1,5))
e=np.concatenate(E); X=np.concatenate(X); OO=np.concatenate(OO); N=144
print("quantiles", np.round(np.quantile(e,[0,.0001,.001,.01,.5,.99,.999,.9999,1]),4))
print("count E/N > -0.25:", (e>-0.25).sum(), " > -0.30:", (e>-0.30).sum(), " < -0.50:", (e<-0.5).sum(), " < -0.45:", (e<-0.45).sum())
z = np.load("../wt/research/x-shastry-cpu/runs/ss12_07_second_s1.npz"); tw=np.array(z["tw"],float)
L,M,b,J=cells.cell(str(z["name"])); b=np.array(b); c=pair.Cell(N,b,J,z["f"]); nr=second.near(c,-1)
o=np.argsort(e)[::-1]
sel=o[:12]
TT=second.table2(c,nr,X[sel])
l,g=second.logF(TT,*tw)
for r,i in enumerate(sel):
    x=X[i]
    # dimer bonds: Jd=1 bonds. find bonds with J=1
    dj = np.where(np.isclose(J,1.0))[0]
    par = [(x[b[k,0]]==x[b[k,1]]) for k in dj]
    flipbonds = np.where(TT[r,:-1,3]!=0)[0]
    lr = l[r,:-1]-l[r,-1]
    # amplitude ratio of Psi
    logr = lr + 0  # log|Fnb/F|
    hostlr = None
    print("E/N", round(e[i],4), "|F|", round(abs(np.exp(l[r,-1])*g[r,-1]),3), "hostEL/N", round(TT[r,-1,0]/N,3), "R", round(TT[r,-1,1],1), "W", round(TT[r,-1,2],2),
      "dimer parallel", int(sum(par)), "/", len(dj), "nb logF range", np.round([l[r,flipbonds].min(), np.median(l[r,flipbonds]), l[r,flipbonds].max()],2),
      "stored F", round(OO[i,3],3), "nflip", len(flipbonds))
# correlation of spikes with dimer defects
# sample subset for dimer stats
sub = np.random.default_rng(1).choice(len(e), 3000, replace=False)
dj = np.where(np.isclose(J,1.0))[0]
defects = np.array([np.sum(X[i][b[dj,0]] == X[i][b[dj,1]]) for i in sub])
print("dimer parallel count distribution", np.bincount(defects)[:8])
print("mean E by defects", {int(k): round(float(e[sub][defects==k].mean()),4) for k in np.unique(defects)})
