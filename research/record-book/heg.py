"""Exact finite-cell Hartree-Fock energy of the electron gas at the Gamma point (closed or lowest shells),
2D and 3D cells of the leaderboard: kinetic, exchange and Madelung parts per electron."""
import numpy as np, math
from functools import lru_cache
from math import erfc, pi, sqrt
def cell(dim,lattice,N):
    """cell vectors for r_s = 1 (rows)"""
    if dim==3:
        V=4*pi/3*N
        if lattice=='sc': A=np.eye(3)*V**(1/3)
        elif lattice=='bcc': 
            # crystal cells: cubic supercell n^3 of conventional 2-atom cells -> simple cubic box when N=2 n^3
            n=round((N/2)**(1/3))
            if 2*n**3==N: A=np.eye(3)*V**(1/3)
            else:
                a=(V*2)**(1/3); A=a/2*np.array([[-1,1,1],[1,-1,1],[1,1,-1.]])
        elif lattice=='fcc':
            a=(V*4)**(1/3); A=a/2*np.array([[0,1,1],[1,0,1],[1,1,0.]])
        elif lattice=='rect-3x3x2':
            a=(V/18)**(1/3); A=np.diag([3*a,3*a,2*a])
        else: raise ValueError(lattice)
    else:
        S=pi*N
        if lattice=='square': A=np.eye(2)*sqrt(S)
        elif lattice=='triangular':
            a=sqrt(S*2/sqrt(3)); A=a*np.array([[1,0],[0.5,sqrt(3)/2]])
        else: raise ValueError(lattice)
    return A
def madelung(A):
    """potential at an electron from its own images and the neutralizing background (3D: 1/r; 2D: 1/r)"""
    d=len(A); V=abs(np.linalg.det(A)); B=2*pi*np.linalg.inv(A).T
    from scipy.special import erfc as erfcv
    kap=(sqrt(pi)/V**(1/d))
    n=np.arange(-8,9); G=np.array(np.meshgrid(*[n]*d,indexing='ij')).reshape(d,-1).T
    R=G@A; r=np.linalg.norm(R,axis=1); r=r[r>1e-9]
    K=G@B; k=np.linalg.norm(K,axis=1); k=k[k>1e-9]
    real=np.sum(erfcv(kap*r)/r)
    if d==3:
        rec=4*pi/V*np.sum(np.exp(-k**2/4/kap**2)/k**2); bg=-pi/(kap**2*V)
    else:
        rec=2*pi/V*np.sum(erfcv(k/2/kap)/k); bg=-2*sqrt(pi)/(kap*V)
    return real+rec+bg-2*kap/sqrt(pi)
@lru_cache(None)
def hf(dim,lattice,N,nu,nd):
    """returns (T0, Vx) with E_HF/N = T0/rs^2 + Vx/rs, and shell gap info"""
    A=cell(dim,lattice,N); V=abs(np.linalg.det(A)); B=2*pi*np.linalg.inv(A).T
    m=int(4+ (max(nu,nd))**(1/dim)); n=np.arange(-m,m+1)
    K=(np.array(np.meshgrid(*[n]*dim,indexing='ij')).reshape(dim,-1).T)@B
    k2=(K**2).sum(1); o=np.argsort(k2,kind='stable'); K=K[o]; k2=k2[o]
    T=0; X=0; closed=True
    for ns in (nu,nd):
        if ns==0: continue
        T+=0.5*k2[:ns].sum()
        if abs(k2[ns]-k2[ns-1])<1e-9*k2[ns]: closed=False
        k=K[:ns]; D=k[:,None]-k[None]; q2=(D**2).sum(-1); np.fill_diagonal(q2,np.inf)
        X+=-0.5*((4*pi/V/q2) if dim==3 else (2*pi/V/np.sqrt(q2))).sum()
    return T/N, X/N+0.5*madelung(A), closed
@lru_cache(None)
def lowest(lattice,N,nu,nd):
    """hf() with the best filling of a 3D open shell. The kinetic energy leaves the filling free, the exchange energy does not: at 27 electrons in the bcc cell
    the best filling lies 0.0101/rs Ha per electron below the first one that comes to hand. Swaps from random starts, which all end at the same energy"""
    T,X,closed=hf(3,lattice,N,nu,nd)
    if closed: return T,X
    A=cell(3,lattice,N); V=abs(np.linalg.det(A)); B=2*pi*np.linalg.inv(A).T; n=np.arange(-6,7); rng=np.random.default_rng(0)
    K=np.array(np.meshgrid(n,n,n,indexing='ij')).reshape(3,-1).T@B; k2=(K**2).sum(1); o=np.argsort(k2,kind='stable'); K=K[o]; k2=k2[o]; E=0
    for ns in filter(None,(nu,nd)):
        core=np.flatnonzero(k2<k2[ns-1]*(1-1e-9)); shell=np.flatnonzero(abs(k2-k2[ns-1])<=1e-9*k2[ns-1]); i=np.concatenate([core,shell]); c=len(core)
        q=((K[i][:,None]-K[i][None])**2).sum(-1); np.fill_diagonal(q,np.inf); W=4*pi/V/q; h=-W[c:,:c].sum(1); J=-W[c:,c:]; best=np.inf
        for _ in range(100):
            s=np.zeros(len(shell),bool); s[rng.choice(len(shell),ns-c,replace=False)]=True
            while not s.all():
                g=h+J@s; a=np.flatnonzero(s); b=np.flatnonzero(~s); d=g[b][None]-g[a][:,None]-J[np.ix_(a,b)]; k=np.unravel_index(d.argmin(),d.shape)
                if d[k]>-1e-12: break
                s[a[k[0]]]=False; s[b[k[1]]]=True
            best=min(best,h@s+.5*s@J@s)
        E+=best-.5*W[:c,:c].sum()
    return T,E/N+.5*madelung(A)
if __name__=='__main__':
    print('sc madelung check (V=1): ', madelung(np.eye(3)), 'expected -2.8372975')
    print('square madelung (A=1):', madelung(np.eye(2)), 'expected -3.9002649')
    for a in [(3,'sc',14,7,7),(3,'sc',54,27,27),(2,'square',26,13,13),(3,'fcc',130,65,65),(3,'bcc',27,27,0),(3,'fcc',137,137,0),(3,'bcc',64,32,32),(3,'bcc',64,64,0),(3,'sc',246,123,123),(3,'sc',128,64,64),(3,'rect-3x3x2',36,18,18)]:
        print(a,hf(*a))
