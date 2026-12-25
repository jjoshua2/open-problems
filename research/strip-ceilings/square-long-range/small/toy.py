"""Exact simulation of two open strips (h rows, L columns, ring) joined by circuits: which gates matter. Turned frame, energy S.S units.
lower rows y = 0..h-1 (edge row h-1), upper rows h..2h-1 (edge row h). Site index (x,y) -> x*h + y within a strip. psi[lower, upper]."""
import torch, itertools, sys, time, math, numpy as np
torch.set_default_dtype(torch.float64); C=torch.complex128
X=torch.tensor([[0.,1],[1,0]]); Z=torch.tensor([[1.,0],[0,-1]]); J=torch.tensor([[0.,1],[-1,0]]); I2=torch.eye(2)   # J = iY
def kr(*m):
    r=m[0]
    for x in m[1:]: r=torch.kron(r,x)
    return r
class Toy:
    def __init__(S,h,L,pin=.33):
        S.h,S.L=h,L; S.n=h*L; S.N=2*S.n
        S.bonds=[]
        for x in range(L):
            for y in range(2*h):
                S.bonds.append((S.q(x,y),S.q((x+1)%L,y)))
                if y<2*h-1: S.bonds.append((S.q(x,y),S.q(x,y+1)))
        S.pin=[(S.q(x,y),-pin/2*Z) for x in range(L) for y in (0,2*h-1)]
        S.hb=(-kr(X,X)-kr(J,J)-kr(Z,Z))/4       # -XX+YY-ZZ, YY = -JJ
        d=2**S.n; b=torch.tensor([[(i>>(S.n-1-k))&1 for k in range(S.n)] for i in range(d)]); S.sgn=1.-2*b
        S.par=(b.sum(1)%2==0); st=torch.tensor([(-1.)**(k//h+k%h) for k in range(S.n)]); S.neu=((S.sgn*st).sum(1)==0)
        S.ex=None
    def q(S,x,y):
        """qubit number: lower strip first"""
        return x*S.h+y if y<S.h else S.n+x*S.h+(y-S.h)
    def ap(S,psi,g,qs):
        """g real matrix on the qubits qs"""
        k=len(qs); N=S.N; qs=list(qs); rest=[i for i in range(N) if i not in qs]; pm=qs+rest; inv=[0]*N
        for i,p in enumerate(pm): inv[p]=i
        t=psi.reshape([2]*N).permute(pm).reshape(2**k,-1); return (g@t).reshape([2]*N).permute(inv).reshape(psi.shape)
    def H(S,psi):
        out=0.
        for a,b in S.bonds: out=out+S.ap(psi,S.hb,(a,b))
        for a,g in S.pin: out=out+S.ap(psi,g,(a,))
        return out
    def energy(S,psi,bonds=None):
        """expectation from two-site densities"""
        N=S.N; E=0.; t0=psi.reshape([2]*N)
        for a,b in S.bonds:
            rest=[i for i in range(N) if i not in (a,b)]; t=t0.permute([a,b]+rest).reshape(4,-1); E=E+((t@t.T)*S.hb).sum()
        for a,g in S.pin:
            t=t0.movedim(a,0).reshape(2,-1); E=E+((t*t).sum(1)*torch.diagonal(g)).sum()
        return E/(psi*psi).sum()
    def exact(S):
        import scipy.sparse.linalg as sla
        if S.ex is None:
            f=lambda v: S.H(torch.tensor(v)).reshape(-1).numpy(); op=sla.LinearOperator((2**S.N,)*2,matvec=f,dtype=float); S.ex=float(sla.eigsh(op,k=1,which='SA',tol=1e-7)[0][0])
        return S.ex
    # ---- layers (real) ----
    def long(S,psi,th,flip=False):
        """exp(-i sum th_ij X_i Y_j) (i lower, j upper), or with X and Y exchanged; th (n,n)"""
        n=S.n; d=2**n; M=psi.reshape(d,d)
        if flip: M=M.T; th=th.T
        for k in range(n): M=S.had(M,k)                    # lower to the X basis
        al=S.sgn@th                                        # (d, n) rotation angles on the upper sites
        M=M.reshape(d,d)
        for j in range(n):
            t=M.reshape(d,2**j,2,-1); c=torch.cos(al[:,j])[:,None,None]; s=torch.sin(al[:,j])[:,None,None]
            # exp(-i a Y) = cos - J sin
            a,b=t[:,:,0],t[:,:,1]; M=torch.stack([c*a-s*b,c*b+s*a],2).reshape(d,d)
        for k in range(n): M=S.had(M,k)
        return M.T if flip else M
    def had(S,M,k):
        d=M.shape[0]; t=M.reshape(2**k,2,-1); a,b=t[:,0],t[:,1]; return torch.stack([a+b,a-b],1).reshape(d,-1)/math.sqrt(2)
_ev={}
def even_gens(n):
    """real antisymmetric matrices on n qubits that commute with the parity, as Pauli strings (odd number of J)"""
    if n not in _ev:
        out=[];nm=[]
        for s in itertools.product('IXJZ',repeat=n):
            if s.count('J')%2==1 and (s.count('J')+s.count('X'))%2==0: out.append(kr(*[dict(I=I2,X=X,J=J,Z=Z)[c] for c in s])); nm.append(''.join(s))
        _ev[n]=(torch.stack(out),nm)
    return _ev[n]
def gate(v,n): G,_=even_gens(n); return torch.matrix_exp(torch.einsum('a,abc->bc',v,G))
def theta_matrix(T,par,keys,edge_upper=True):
    """th[(x,y),(x',y')] from par[(d,a,b)]: a, b rows from the seam"""
    n,h,L=T.n,T.h,T.L; ix={k:i for i,k in enumerate(keys)}; rows=[]; idx=torch.full((n,n),-1)
    for x in range(L):
        for y in range(h):
            for u in range(L):
                for v in range(h):
                    d=min((x-u)%L,(u-x)%L); k=(d,h-1-y,v)
                    if k in ix: idx[x*h+y,u*h+v]=ix[k]
    p=torch.cat([par,torch.zeros(1)]); return p[idx]
def minimise(f,x0,it=200,log=None,tol=1e-9):
    x=x0.clone().requires_grad_(True); opt=torch.optim.LBFGS([x],max_iter=it,max_eval=int(it*1.3),history_size=30,line_search_fn='strong_wolfe',tolerance_grad=1e-7,tolerance_change=tol); c=[0]
    def g(): opt.zero_grad(); e=f(x); e.backward(); c[0]+=1; (log and c[0]%log==0 and print('   ',c[0],float(e.detach()),flush=True)); return e
    opt.step(g); return x.detach(),float(f(x.detach())),c[0]
