import numpy as np, math, time
from strip import OPS,rot,on
U=2.0**-53
def gam(n): return 1.01*n*U
def nf(X): return float(np.linalg.norm(X))*(1+1e-9)
def product(A,B):
    """A@B rounded to float64, with a bound on the Frobenius norm of the total error far below the usual one: the leading
    parts of A and B are short enough for their product to be exact."""
    n=A.shape[-1]; k=(52-math.ceil(math.log2(n+1)))//2
    sa=2.0**(k-math.frexp(float(np.abs(A).max())+1e-300)[1]); sb=2.0**(k-math.frexp(float(np.abs(B).max())+1e-300)[1])
    A1=np.rint(A*sa)/sa; B1=np.rint(B*sb)/sb; A2=A-A1; B2=B-B1      # A1, B1: multiples of 1/sa, 1/sb; A2, B2 exact
    C=A1@B1; L=A1@B2+A2@B
    a1,a2,b,b2=nf(A1),nf(A2),nf(B),nf(B2)
    return C+L, U*nf(C+L)*1.01+gam(n+4)*(a1*b2+a2*b)
def isometry(A):
    """float64 matrix Q (2l x r) near A and eps with ||Q-V|| <= eps for the exact isometry V in the polar form of Q"""
    l,r=A.shape[1:]; M=A.astype(np.float64).reshape(2*l,r); Q=np.linalg.qr(M)[0]; Q=Q*np.where(np.sum(Q*M,0)<0,-1.,1.)
    for last in (0,1):
        G,e=product(Q.T,Q); G=G.copy(); G[np.arange(r),np.arange(r)]-=1
        if not last: Q=Q-.5*Q@G
    d=nf(G)+e+2*U*math.sqrt(r); assert d<1e-6
    return Q.reshape(2,l,r),d      # | (Q^T Q)^(1/2) - 1 | <= | Q^T Q - 1 |
class Channel:
    """The strip state. A column maps the bond density rho to T(rho) = sum V rho V^T, sites emitted from right to left."""
    def __init__(S,AL,C,iters=4000,log=print):
        S.W=len(AL); S.A,S.eps=map(list,zip(*[isometry(a) for a in AL])); S.m=S.A[0].shape[1]; S.cache={}
        R=np.asarray(C,np.float64)@np.asarray(C,np.float64).T; R/=np.trace(R); best=1e9; bad=0
        A32=[a.astype(np.float32) for a in S.A]; r=R.astype(np.float32)
        for k in range(200):
            q=r
            for a in reversed(A32): q=a[0]@q@a[0].T+a[1]@q@a[1].T
            q/=np.trace(q); d=np.linalg.norm(q-r); r=(q+q.T)/2
            if d<1e-7: break
        R=r.astype(np.float64); R/=np.trace(R); hist=[]
        for k in range(iters):
            q=R
            for a in reversed(S.A): q=a[0]@q@a[0].T+a[1]@q@a[1].T
            q=(q+q.T)/2; q/=np.trace(q); d=np.linalg.norm(q-R)
            if d<2e-16*4 or (k>40 and d>=best): break
            best=min(best,d); R=q
        w,u=np.linalg.eigh(R); X=u*np.sqrt(np.clip(w,0,None)); R,e0=product(X,X.T); R=(R+R.T)/2
        # exact initial density: X X^T / trace. R is within e0 (Frobenius) of X X^T.
        t=float(np.trace(R)); dt=abs(t-1)+4*U*math.sqrt(S.m)+math.sqrt(S.m)*e0; S.R=R
        q=R; err=0.; s=math.sqrt(2*S.m)
        for a,ep in zip(reversed(S.A),reversed(S.eps)):
            Y0,e1=product(a[0],q); Y1,e2=product(a[1],q); Z0,e3=product(Y0,a[0].T); Z1,e4=product(Y1,a[1].T); q=Z0+Z1
            err+=math.sqrt(S.m)*(e1+e2+e3+e4+2*U*nf(q))*1.01+3*ep
        S.start=math.sqrt(S.m)*e0+dt           # trace norm |R - rho_0|
        S.drift=(math.sqrt(S.m)*(nf(q-R)+2*U*nf(q))+err+2*S.start)*1.01     # trace norm |T(rho_0) - rho_0|
        log(f'strip state: isometry error {max(S.eps):.1e}, change of the bond density per column {S.drift:.1e} (trace norm), {k} steps')
    def half(S,right,items,stop):
        """Contract the strip from one side up to position stop. items: the open sites (None) and inserted operators met on
        the way, in that order. Left: matrices of spectral norm <= 1 and a bound on their spectral-norm error. Right:
        trace norm <= 1, bond density rho_0 at the end of the last column, trace-norm error. One matrix per value of
        the legs 2*bra+ket, first site met first. Exchanging bra and ket transposes the matrix, so half of them suffice."""
        key=(right,tuple((p,None if o is None else o.tobytes()) for p,o in items),stop)
        if key in S.cache: return S.cache[key]
        W=S.W; m=S.m; sm=math.sqrt(m); last,op=items[-1]; inner=last-1 if right else last+1
        if stop!=inner: X,err=S.half(right,items,inner); todo=range(last-1,stop,-1) if right else range(last+1,stop); steps=[(p,False,None) for p in todo]
        else:
            first=len(items)==1
            if first and right: X,err=S.R[None],S.start; steps=[(p,False,None) for p in range((last//W+1)*W-1,last,-1)]
            elif first: X,err=np.eye(m)[None],0.; steps=[]
            else: X,err=S.half(right,items[:-1],last)
            steps=(steps if first else [])+[(last,op is None,op)]
        def times(X,B,nX,nB):
            if len(swap)>4: return X@B,gam(m+3)*nX*nB
            r=[product(x,B) for x in X]; return np.stack([q[0] for q in r]),max(q[1] for q in r)
        big=lambda X: max(nf(x) for x in X)
        sg=1.     # an inserted i*Sy is antisymmetric: the transposed partner then carries a minus sign
        for _,o in items:
            if o is not None: assert np.array_equal(o,o.T) or np.array_equal(o,-o.T); sg*=1. if np.array_equal(o,o.T) else -1.
        n=round(math.log(len(X),4)); swap=np.zeros(1,int)
        for _ in range(n): swap=(4*swap[:,None]+np.array([0,2,1,3])).ravel()
        keep=np.nonzero(swap>=np.arange(len(swap)))[0]; where=np.empty(len(swap),int); where[keep]=np.arange(len(keep)); lo=np.minimum(np.arange(len(swap)),swap)
        X=X[keep].copy(); nX=big(X); cnt=len(swap)
        def expand(get,out):     # fill in the matrices that are transposes of the ones kept
            for i in range(cnt): out[i]=get(where[i],False) if swap[i]>=i else sg*get(where[swap[i]],True).T
        for p,opened,o in steps:
            a=S.A[p%W]; b=on(o,a) if o is not None else a
            if right: a,b=b.transpose(0,2,1),a.transpose(0,2,1)      # the same formula, with the roles of bra and ket exchanged
            f=max(nf(a[0]),nf(a[1]),nf(b[0]),nf(b[1])); e=0.
            pairs=[(s,t) for s in (0,1) for t in (0,1) if opened or s==t]; out={q:np.empty((len(X),m,m)) for q in pairs} if opened else None
            for i in range(0,len(X),16):       # small portions, to save memory
                Z={}; Xi=X[i:i+16]
                for t in (0,1):
                    Y,e1=times(Xi,b[t],nX,f); nY=big(Y); Y=Y.transpose(0,2,1)
                    for s in ((0,1) if opened else (t,)):
                        V,e2=times(Y,a[s],nY,f); V=V.transpose(0,2,1); e=max(e,e1+e2)
                        if opened: out[s,t][i:i+16]=V
                        else: Z[t]=V
                if not opened: X[i:i+16]=Z[0]+Z[1]
            if opened:
                X=np.empty((cnt,4,m,m))
                for s,t in pairs:      # the transposed partner of (i; s,t) is (swap i; t,s)
                    u,v=(s,t) if not right else (t,s)
                    expand(lambda j,flip: out[v,u][j] if flip else out[u,v][j],X[:,2*s+t])
                del out; X=X.reshape(-1,m,m)
            else: e=2*e
            nX=big(X); err=err*(1+1e-6)+3*S.eps[p%W]+(sm if right else 1.)*(e*(1+1e-6)+4*U*nX)
        if not opened:
            full=np.empty((cnt,m,m)); expand(lambda j,flip: X[j],full); X=full
        if len(X)<=16:
            if len(S.cache)>=16: S.cache.pop(next(iter(S.cache)))
            S.cache[key]=(X,err)
        return X,err
    def rdm(S,open_,ins=()):
        """Reduced density of the open sites (x,y), with single-site operators inserted at the sites of ins: a tensor with
        one leg 2*bra+ket per open site, and a bound on the error of every entry, for bond density rho_0 at the right end
        of the last column."""
        W=S.W; pos=[x*W+y for x,y in open_]; items=sorted([(p,None) for p in pos]+[(x*W+y,o) for (x,y),o in ins],key=lambda q:q[0])
        so=sorted(pos); n=len(so); m=S.m; j=[p for p,_ in items].index(so[n//2])
        shift=(items[0][0]//W)*W; it=[(p-shift,o) for p,o in items]    # columns are equivalent
        L,eL=S.half(False,it[:j],it[j][0]); R,eR=S.half(True,it[j:][::-1],it[j][0]-1)
        k=n-n//2; e=(eL+eR+eL*eR+gam(m*m+3)*max(map(nf,L))*max(map(nf,R)))*1.01; Lf=L.reshape(len(L),-1)
        M=np.concatenate([Lf@R[i:i+16].transpose(0,2,1).reshape(-1,m*m).T for i in range(0,len(R),16)],1).reshape([4]*n)
        M=M.transpose(list(range(n-k))+list(range(n-k,n))[::-1])       # the legs of R were added right to left
        return M.transpose([so.index(p) for p in pos]),e
