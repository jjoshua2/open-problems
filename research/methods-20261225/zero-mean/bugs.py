"""Which slips seen in this index does <C_g>=0 expose? 4x4 J1-J2 (J2=.5) and Hubbard 4x2 U=8, exact stationary laws, no sampling."""
import numpy as np, sys, scipy.sparse as sp, scipy.sparse.linalg as sla
sys.path.insert(0,'/tmp/zv')
from exact import spin,hubbard
from scipy.optimize import minimize
def prep(N,H,free,feats,base):
    F=np.stack([f-f.mean() for f in feats.values()],1).astype(float)
    def en(l): p=base*np.exp(np.clip(F@l,-60,60)); p/=np.linalg.norm(p); return p@(H@p)
    lam=minimize(en,np.zeros(F.shape[1]),method='BFGS').x; p=base*np.exp(F@lam); p/=np.linalg.norm(p); s=np.abs(p)>1e-13
    return N,H[s][:,s].tocsr(),p[s],{k:v[s].astype(float) for k,v in free.items()}
def stat(P,w):
    v=np.array(w)
    for _ in range(4000):
        u=P.T@v; u/=u.sum()
        if abs(u-v).sum()<1e-13: break
        v=u
    return v
def run(name,N,H,q,free):
    n=len(q); w=q*q; off=H.copy(); off.setdiag(0); off.eliminate_zeros(); coo=off.tocoo(); nb=np.asarray((off!=0).sum(1)).max(); diag=H.diagonal(); G=np.stack([np.log(np.abs(q))]+list(free.values()),1)
    def law(acc): 
        P=sp.csr_matrix((acc(w[coo.col]/w[coo.row])/nb,(coo.row,coo.col)),(n,n)); return stat(P+sp.diags(1-np.asarray(P.sum(1)).ravel()),w)
    rng=np.random.default_rng(0); r=coo.data*q[coo.col]/q[coo.row]                     # H_xy psi(y)/psi(x)
    def report(tag,v,r=r):
        EL=diag+np.bincount(coo.row,r,n); C=np.stack([np.bincount(coo.row,r*(g[coo.col]-g[coo.row]),n) for g in G.T],1)
        E=v@EL; sdE=np.sqrt(v@(EL-E)**2); m=v@C; cov=(C-m).T@((C-m)*v[:,None]); T=m@np.linalg.pinv(cov)@m
        E0=w@(diag+np.bincount(coo.row,coo.data*q[coo.col]/q[coo.row],n)); b=E-E0
        n1=25*(sdE/b)**2 if abs(b)>1e-12 else np.inf; n2=25/T if T>1e-20 else np.inf
        print(f"  {tag:52s} dE/N {1e3*b/N:9.3f}e-3   samples to 5 sigma: energy {n1:8.1e} (truth known), check {n2:8.1e} (truth not needed)")
    print(name); report('no slip',w)
    report('u drawn from [0, 0.1] (kernel of PR 358)',law(lambda x:np.minimum(1,10*x)))
    report('ratio |psi| instead of |psi|^2',law(lambda x:np.minimum(1,np.sqrt(x))))
    report('Hastings ratio upside down (1 in 10 moves)',law(lambda x:.9*np.minimum(1,x)+.1*np.minimum(1,1/x)))
    noise=np.exp(.3*rng.normal(size=len(coo.row))); report('stale sums: 30% random error in each ratio',law(lambda x:np.minimum(1,x*noise)))
    lost=(coo.row*7+coo.col*2)%10==0; report('one move in ten never proposed one way',law(lambda x:np.where(lost,0,np.minimum(1,x))))
    # local-energy slips, sampler right
    keep=np.ones(len(r)); c=np.arange(len(r))-np.asarray(off.tocsr().indptr)[coo.row]; keep[c>=.75*nb]=0; report('list of connected states cut at 75% (F-134)',w,r*keep)
    report('hopping term twice too large',w,2*r); report('30% random error in each energy ratio',w,r*np.exp(.3*rng.normal(size=len(r))))
run('J1-J2 4x4, J2 = 0.5, trained pair Jastrow',*prep(*spin(4,4,.5)))
run('Hubbard 4x2, U = 8, 3+3, trained Gutzwiller Jastrow',*prep(*hubbard(4,2,8,3,3,False)))
