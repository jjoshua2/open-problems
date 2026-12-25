"""Exact test: which wrong sampling laws p(x) are exposed by <C_g> != 0, and with how many samples, against the energy bias they cause."""
import numpy as np, sys
sys.path.insert(0,'/tmp/zv')
from exact import spin,hubbard
from scipy.optimize import minimize
def study(name,N,H,free,feats,base):
    F=np.stack([f-f.mean() for f in feats.values()],1).astype(float)
    def en(l): p=base*np.exp(np.clip(F@l,-60,60)); p/=np.linalg.norm(p); return p@(H@p)
    lam=minimize(en,np.zeros(F.shape[1]),method='BFGS').x; p=base*np.exp(F@lam); p/=np.linalg.norm(p); s=np.abs(p)>1e-13
    Hs=H[s][:,s].tocsr(); q=p[s]; w=q*q; EL=(Hs@q)/q; E=w@EL; sd=np.sqrt(w@(EL-E)**2)
    G={'log|psi|':np.log(np.abs(q))}|{k:v[s].astype(float) for k,v in free.items()}
    C=np.stack([(Hs@(q*g))/q-g*EL for g in G.values()],1)
    off=Hs.copy(); off.setdiag(0); off.eliminate_zeros(); nflip=np.asarray((off!=0).sum(1)).ravel().astype(float)
    # Metropolis chain with exchange proposals, started from the uniform law, after k sweeps
    n=len(q); coo=off.tocoo(); nb=nflip.max(); import scipy.sparse as sp
    def chain(tgt):
        a=np.minimum(1,tgt[coo.col]/tgt[coo.row])/nb; P=sp.csr_matrix((a,(coo.row,coo.col)),(n,n)); return P+sp.diags(1-np.asarray(P.sum(1)).ravel())
    P=chain(w); u=np.full(n,1/n); laws={}
    for k in range(1,12*N+1):
        u=P.T@u
        if k in(2*N,4*N,8*N): laws[f'burn-in {k//N} sweeps']=u.copy()
    v=np.abs(q)**1.9; laws['|psi|^1.9 (single precision, stale ratio...)']=v/v.sum()
    v=w*nflip; laws['proposal count not corrected']=v/v.sum()
    top=EL>E+4*sd; v=np.where(top,0,w); laws['high E_L > 4 sd never visited']=v/v.sum()
    lo=w<np.quantile(w,.5); v=np.where(lo,0,w); laws['small |psi| half never visited']=v/v.sum()
    print(f'{name}: E/N {E/N:.5f}, sd {sd:.3f}; samples for 5 sigma, by check')
    for k,v in laws.items():
        b=v@EL-E; m=v@C; sC=np.sqrt(v@(C-m)**2); cov=(C-m).T@((C-m)*v[:,None]); T2=m@np.linalg.pinv(cov)@m
        se=np.sqrt(v@(EL-v@EL)**2); nE=25*(se/b)**2 if b else np.inf
        print(f"  {k:44s} bias/N {1e3*b/N:8.3f}e-3  own error reaches bias/5 at {nE:9.2e} | log|psi| {25*(sC[0]/m[0])**2:9.2e}  best single {25/np.max((m/sC)**2):9.2e}  joint {25/T2:9.2e}")
for J2 in(0.,.5): study(f'J1J2 4x4 J2={J2}',*spin(4,4,J2))
study('Hubbard 3x3 U=8 4+4',*hubbard(3,3,8,4,4)); study('Hubbard 4x2 open U=8',*hubbard(4,2,8,3,3,False))
print('\nRepair: weight the wrong law by exp(-a.g) until <C>=0 (Newton with K=<g C>)')
def repair(name,N,H,free,feats,base):
    F=np.stack([f-f.mean() for f in feats.values()],1).astype(float)
    def en(l): p=base*np.exp(np.clip(F@l,-60,60)); p/=np.linalg.norm(p); return p@(H@p)
    lam=minimize(en,np.zeros(F.shape[1]),method='BFGS').x; p=base*np.exp(F@lam); p/=np.linalg.norm(p); s=np.abs(p)>1e-13
    Hs=H[s][:,s].tocsr(); q=p[s]; w=q*q; EL=(Hs@q)/q; E=w@EL
    G=np.stack([np.log(np.abs(q))]+[v[s].astype(float) for v in free.values()],1); G-=w@G
    C=np.stack([(Hs@(q*g))/q-g*EL for g in G.T],1)
    off=Hs.copy(); off.setdiag(0); off.eliminate_zeros(); nf=np.asarray((off!=0).sum(1)).ravel()
    import scipy.sparse as sp
    coo=off.tocoo(); n=len(q); a=np.minimum(1,w[coo.col]/w[coo.row])/nf.max(); P=sp.csr_matrix((a,(coo.row,coo.col)),(n,n)); P=P+sp.diags(1-np.asarray(P.sum(1)).ravel())
    u=np.full(n,1/n); laws={}
    for k in range(1,4*N+1):
        u=P.T@u
        if k in(N,2*N,4*N): laws[f'burn-in {k//N} sweeps']=u.copy()
    v=np.abs(q)**1.9; laws['|psi|^1.9']=v/v.sum(); v=w*nf; laws['proposal count']=v/v.sum()
    print(name)
    tv=lambda v:abs(v-w).sum()/2
    for k,v in laws.items():
        a=np.zeros(G.shape[1]); vv=v.copy()
        for it in range(30):
            m=vv@C; g=G-vv@G; K=(g*vv[:,None]).T@C; st=np.linalg.lstsq(K,m,rcond=1e-10)[0]
            a+=st*min(1,1/(1e-9+np.abs(g@st).max()/3)); z=v*np.exp(np.clip(-(G@a),-50,50)); vv=z/z.sum()
        print(f"  {k:22s} bias/N {1e3*(v@EL-E)/N:8.3f} -> {1e3*(vv@EL-E)/N:8.3f} e-3   distance to psi^2 {tv(v):.4f} -> {tv(vv):.4f}   <C> left {np.abs(vv@C).max():.0e}")
for J2 in(0.,.5): repair(f'J1J2 4x4 J2={J2}',*spin(4,4,J2))
repair('Hubbard 3x3 U=8 4+4',*hubbard(3,3,8,4,4)); repair('Hubbard 4x2 open U=8',*hubbard(4,2,8,3,3,False))
