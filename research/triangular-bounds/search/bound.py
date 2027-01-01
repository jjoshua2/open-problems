import numpy as np, math
from upper import OPS,rot,partners,on
U=2.0**-53
def gam(n): return 1.01*n*U
class E:
    """Matrix X with a bound e on the spectral-norm distance to the exact matrix it stands for."""
    __slots__=('X','e','f')
    def __init__(s,X,e): s.X=X; s.e=e; s.f=float(np.linalg.norm(X))*(1+1e-9)
def step(A,eps,X,O,no):
    """sum_{s,t} A_s^T X O_{st} A_t for the exact isometry within 2*eps of A. no >= spectral norm of O (<=1), O has
    entries that are exact floats. Spectral-norm error: rounding of the matrix products (bounded in Frobenius
    norm by gamma*|A|_F^2*|X|_F), replacement of the isometry, and the error already in X."""
    l=A.shape[1]; B=on(O,A) if O is not None else A
    if X is None: Y=A[0].T@B[0]+A[1].T@B[1]; xf=1.; xe=0.
    else: Y=A[0].T@(X.X@B[0])+A[1].T@(X.X@B[1]); xf=X.f; xe=X.e
    a2=float(np.sum(A*A))*(1+1e-9)
    e=no*(xe*(1+5*eps)+5*eps*(xf+xe))+3*gam(l+6)*a2*xf
    return E(Y,e*(1+1e-9))
def comb(c,Ms):
    """sum c_i M_i, coefficients known to relative precision 4U."""
    X=0;e=0;s=0
    for a,M in zip(c,Ms):
        if a==0: continue
        X=X+a*M.X; e+=abs(a)*M.e*(1+1e-9); s+=abs(a)*M.f
    return E(X,e+16*U*s)
def orthonormal(A):
    l,r=A.shape[1:]; Q=np.linalg.qr(A.astype(np.float64).reshape(2*l,r))[0]; g=np.sign(np.sum(Q*A.reshape(2*l,r),0)); g[g==0]=1; Q=Q*g
    G=Q.T@Q; G[np.arange(r),np.arange(r)]-=1
    eps=(float(np.linalg.norm(G))+gam(2*l+4)*float(np.sum(Q*Q)))*(1+1e-9); assert eps<1e-6
    return Q.reshape(2,l,r),eps
def certified_energy(AL,f,poisson=400,tol=3e-8,log=print):
    """Rigorous upper bound for the energy per site of the product of identical infinite strips.
    AL: one tensor (2,l,r) per row (any real numbers; turned into isometries here). f: (2,2) trial edge moments
    (top row, bottom row; x and z), any numbers."""
    W=len(AL); T=[orthonormal(a) for a in AL]; m=T[0][0].shape[1]; I=np.eye(m)
    f=np.asarray(f,float); field={0:-f[0],W-1:-f[1]}
    def column(X):
        for A,eps in T: X=step(A,eps,X,None,1.)
        return X
    # operator strings that leave a column to the right
    Lo=None; H=None
    for turn in range(2):
        H=None
        for y,(A,eps) in enumerate(T):
            S=[step(A,eps,None,O,.5) for O in OPS]; terms=[]
            if H is not None: terms.append((1.,step(A,eps,H,None,1.)))
            if turn:
                if y in field: terms+=[(field[y][a],S[a]) for a in (0,1)]
                for d,de in partners(W,y):
                    M=rot(de)
                    for b in range(3): terms.append((1.,step(A,eps,comb(M[:,b],Lo[d-1]),OPS[b],.5)))
                H=comb([t[0] for t in terms],[t[1] for t in terms])
            n=[S]
            for d in range(1,W):
                n.append([step(A,eps,Lo[d-1][a],None,1.) if Lo is not None and Lo[d-1] is not None else None for a in range(3)] if Lo is not None and Lo[d-1] is not None else None)
            Lo=n
    def mean(h,tol):
        """For every density matrix rho left unchanged by the column map T: tr(rho h) = c + tr(rho R) with
        R = h - c + T(Y) - Y for ANY Y and c, hence |tr(rho h) - c| <= |R|. Y only has to be a good guess."""
        X=h.X.copy(); Y=np.zeros_like(X); c=0.
        for k in range(poisson):
            t=float(np.trace(X))/m; X=X-t*I; c+=t
            if np.linalg.norm(X)<tol: break
            Y+=X; Z=X
            for A,_ in T: Z=A[0].T@(Z@A[0])+A[1].T@(Z@A[1])
            X=Z
        Y=E(Y,0.); Z=column(Y); R=h.X-c*I+Z.X-Y.X
        err=(float(np.linalg.norm(R))+h.e+Z.e+8*U*(h.f+abs(c)*m+Z.f+Y.f))*(1+1e-9)
        log(f'  mean value {c:.9f} within {err:.2e} after {k} steps'); return c,err
    e,de=mean(H,tol)
    # edge moments of the invariant state (only their distance from f matters, and only to second order)
    dist=[]
    for y,ref in ((W-1,f[0]),(0,f[1])):
        s=0.
        for a in (0,1):
            X=None
            for q,(A,eps) in enumerate(T):
                if q==y: X=step(A,eps,None,OPS[a],.5)
                elif q>y: X=step(A,eps,X,None,1.)
            c,err=mean(X,1e-4); s+=(abs(c-ref[a])+err)**2
        dist.append(math.sqrt(s)*(1+1e-9))
    # -mt.mb = -(mt.fb + mb.ft) + ft.fb - (mt-ft).(mb-fb)
    total=e+de+float(f[0]@f[1])+1e-15+dist[0]*dist[1]
    log(f'  energy per column {e+f[0]@f[1]:.9f}, error {de:.1e}, edge term {dist[0]*dist[1]:.1e}')
    return total/W*(1-1e-15)+1e-15 if total<0 else total/W*(1+1e-15)+1e-15
