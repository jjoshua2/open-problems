import sys,numpy as np
from scipy import stats
def fit(C,E,ridge=1e-6):
    A=C-C.mean(0); s=A.std(0)+1e-300; A=A/s; return np.linalg.solve(A.T@A/len(A)+ridge*np.eye(A.shape[1]),A.T@(E-E.mean())/len(A))/s
for f in sys.argv[1:]:
    z=np.load(f); E,C,N=z['E'],z['C'],int(z['N']); T,nc=E.shape; half=np.arange(nc)<nc//2          # split by chain
    def crossfit(ix):
        out=np.empty_like(E)
        for a in(half,~half): c=fit(C[:,a][...,ix].reshape(-1,len(ix)),E[:,a].ravel()); out[:,~a]=E[:,~a]-C[:,~a][...,ix]@c
        return out
    se=lambda y:y.mean(0).std(ddof=1)/np.sqrt(nc)/N
    n=C.shape[2]; z0=C.mean(0); zz=z0.mean(0)/(z0.std(0,ddof=1)/np.sqrt(nc))
    print(f"{f}: N={N} samples {E.size}  E/N {E.mean()/N:.6f}({se(E):.6f})  sd/N {E.std()/N:.5f}  z of <C>: {np.round(zz,1)}")
    k=np.r_[0:n] if N>0 else 0; Y=z0[:,k]; m=Y.mean(0); S=np.cov(Y.T)/nc; T2=m@np.linalg.solve(S,m); p=len(k); Fv=T2*(nc-p)/(p*(nc-1)); pv=stats.f.sf(Fv,p,nc-p)
    W=E.var(0,ddof=1).mean(); Bv=E.mean(0).var(ddof=1); h1,h2=E[:T//4].mean(0),E[T//2:].mean(0); gz=(h1-h2).mean()/((h1-h2).std(ddof=1)/np.sqrt(nc))
    print(f"   zero-mean check: joint p = {pv:.1e}  (R-hat of E {np.sqrt((T-1)/T+Bv/W):.3f}, start against end z {gz:+.1f})")
    for name,ix in(('log|psi| only',[0]),('correlators only',list(range(1,n))),('all',list(range(n)))):
        y=crossfit(ix); print(f"   {name:18s} E/N {y.mean()/N:.6f}({se(y):.6f})  variance / {E.var()/y.var():.2f}   squared error / {(se(E)/se(y))**2:.2f}")
