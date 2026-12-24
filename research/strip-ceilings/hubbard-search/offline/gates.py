"""One layer of two-site gates on disjoint pairs on top of a matrix-product state: energy from cluster densities, gate optimisation."""
from dens import *
from run2 import load
import torch,sys,pickle
from multiprocessing import Pool
torch.set_default_dtype(torch.float64)
PAR=np.array([0,1,1,0])
def rho(v,n):
    """matrix R with <O> = sum O*R for every symmetric O on the cluster"""
    nr=dict(paths(n)); cur={p:np.array([[x/nr[p]]]) for p,x in v.items() if p in nr}
    for i in range(n-1,-1,-1):
        new={}
        for p,x in cur.items():
            a,K2=p[-1]; q=p[:-1]; K=q[-1][1] if q else 0; k=OPS[a][2]
            y=np.einsum('mzM,Mr,zx->mxr',CGT(K,k,K2),x,COMP[a].reshape(k+1,16)).reshape(K+1,-1)
            if q in new: new[q]+=y
            else: new[q]=y
        cur=new
    return cur[()].reshape([4]*(2*n)).transpose([2*i for i in range(n)]+[2*i+1 for i in range(n)]).reshape(4**n,4**n)
class Pattern:
    def __init__(S,h,pairs,n=64,U=8.):
        S.h=h; S.n=n; S.pairs=[tuple(sorted(p)) for p in pairs]; S.of={}; S.U=U
        for g,p in enumerate(S.pairs):
            for i in p: assert i not in S.of; S.of[i]=g
        sup=lambda i: S.pairs[S.of[i]] if i in S.of else (i,)
        S.terms={}      # cluster -> list of ('h',i,j,t) / ('U',i)
        for (i,j),t in h.items(): S.terms.setdefault(tuple(sorted(set(sup(i))|set(sup(j)))),[]).append(('h',i,j,t))
        S.own={}
        for i in range(n): S.own.setdefault(sup(i),[]).append(('U',i))
        # on-site terms join any cluster that holds the pair
        for c,l in S.own.items():
            q=next((x for x in S.terms if set(c)<=set(x)),c); S.terms.setdefault(q,[]).extend(l)
        S.clusters=sorted(S.terms)
def _dens(a):
    ch,cl=a; return cl,cluster(_CH,cl)
def densities(f,pat,proc=4):
    global _CH
    _CH=Chain(load(f)); 
    with Pool(proc) as p: out=dict(p.imap_unordered(_dens,[(None,c) for c in pat.clusters],chunksize=2))
    return out
_ferm={}
def ferm(n):
    if n not in _ferm: _ferm[n]=fermions(n)
    return _ferm[n]
GEN=None
def gens():
    """five generators on two sites"""
    global GEN
    if GEN is None:
        f=ferm(2); n=[[f[i][z].T@f[i][z] for z in (0,1)] for i in (0,1)]; I=np.eye(16); G=[]
        for x in (0,1):
            for y in (0,1):
                K=sum(f[0][z].T@f[1][z]@(n[0][1-z] if x else I-n[0][1-z])@(n[1][1-z] if y else I-n[1][1-z]) for z in (0,1)); G.append(K-K.T)
        K=f[0][0].T@f[0][1].T@f[1][1]@f[1][0]; G.append(K-K.T); GEN=torch.tensor(np.array(G))
    return GEN
@lru_cache(None)
def embed_mask(n,a,b):
    """sign for a two-site operator on cluster positions a<b with sites between"""
    X=np.ones((4,4)+(4,)*(b-a-1)); 
    for i in range(4):
        for j in range(4):
            if (PAR[i]+PAR[j])%2:
                for z in itertools.product(range(4),repeat=b-a-1): X[(i,j)+z]=(-1)**sum(PAR[list(z)]) if z else 1
    return torch.tensor(X)
def embed(G,n,a,b):
    """16x16 gate on positions a<b of an n-site cluster, as a (4^n,4^n) matrix"""
    g=G.reshape(4,4,4,4); L,M,R=4**a,4**(b-a-1),4**(n-b-1); mk=embed_mask(n,a,b).reshape(4,4,M)      # g[a',b',a,b]
    x=torch.einsum('pqrs,prm->pmqrs',g,mk)                                                             # (a',m,b',a,b)
    y=torch.zeros(4,M,4,4,M,4); i=torch.arange(M); y[:,i,:,:,i,:]=x.permute(1,0,2,3,4)
    y=y.reshape(16*M,16*M); return torch.kron(torch.kron(torch.eye(L),y),torch.eye(R))
class Energy:
    def __init__(S,pat,V):
        S.p=pat; S.R={c:torch.tensor(rho(V[c],len(c))) for c in pat.clusters}; S.H={}
        for c in pat.clusters:
            n=len(c); f=ferm(n); H=np.zeros((4**n,4**n))
            for t in pat.terms[c]:
                if t[0]=='h':
                    a,b=c.index(t[1]),c.index(t[2]); x=sum(f[a][z].T@f[b][z] for z in (0,1)); H+=t[3]*(x+x.T)
                else: a=c.index(t[1]); H+=pat.U*(f[a][0].T@f[a][0]@f[a][1].T@f[a][1])
            S.H[c]=torch.tensor(H)
    def __call__(S,th,parts=False):
        G=torch.matrix_exp(torch.einsum('ga,aij->gij',th,gens())); e=0.; out={}
        for c in S.p.clusters:
            n=len(c); O=S.H[c]; gs={S.p.of[i] for i in c if i in S.p.of}
            for g in gs: a,b=(c.index(i) for i in S.p.pairs[g]); U=embed(G[g],n,a,b); O=U.T@O@U
            x=(O*S.R[c]).sum(); e=e+x; out[c]=float(x)
        return (e,out) if parts else e
def optimise(E,th,steps=40,mask=None):
    th=th.clone().requires_grad_(True); o=torch.optim.LBFGS([th],max_iter=steps,history_size=20,line_search_fn='strong_wolfe',tolerance_grad=1e-7,tolerance_change=1e-10)
    def f():
        o.zero_grad(); e=E(th if mask is None else th*mask); e.backward(); return e
    o.step(f); return (th if mask is None else th*mask).detach()
def staggered(Lx=8,Ly=8,seam=True,shift=0):
    """vertical pairs, alternating between neighbouring columns; site = y*Lx+x"""
    P=[]
    for x in range(Lx):
        for y in range((x+shift)%2,Ly,2):
            if y+1<Ly or seam: P.append((y*Lx+x,((y+1)%Ly)*Lx+x))
    return P
