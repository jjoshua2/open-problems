from u1 import *
import torch
T64=torch.float64
class St:
    def __init__(S,strip,dt=np.float32,tol=2e-6):
        S.W=strip.W; S.dt=dt; S.A=[({c:(r,m.astype(dt)) for c,(r,m) in a[0].items()},{c:(r,m.astype(dt)) for c,(r,m) in a[1].items()}) for a in strip.AL]
        C={c:(r,m.astype(dt)) for c,(r,m) in strip.C[-1].items()}; R=mul(C,T(C)); n=S.trace(R); R=acc({},R,1/n)
        for k in range(300):
            q=R
            for a in reversed(S.A): q=combR(a,q,a)
            q=add(q,T(q)); q=acc({},q,1/S.trace(q)); d=math.sqrt(sum(np.sum((m-R[c][1])**2) if c in R else np.sum(m**2) for c,(r,m) in q.items())); R=q
            if d<tol: break
        S.R=R; S.k=k; S.cache={}
    def trace(S,X): return float(sum(np.trace(m) for c,(r,m) in X.items() if r==c))
    def half(S,right,items,stop):
        """items: (position, None=open | op name), met in order. Bra index = rows. One block matrix per value of the open legs 2*bra+ket."""
        key=(right,tuple(items),stop)
        if key in S.cache: return S.cache[key]
        W=S.W; last,op=items[-1]; A=S.A
        if len(items)==1:
            X=[S.R if right else None]
            if right:
                for p in range((last//W+1)*W-1,last,-1): X=[combR(A[p%W],x,A[p%W]) for x in X]
        else: X=S.half(right,items[:-1],last+1 if right else last-1)
        a=A[last%W]; Y=[]
        if op is not None: b=app(op,a); Y=[combR(a,x,b) if right else comb(None,a,x,b) for x in X]
        else:
            for x in X:
                for s in (0,1):
                    for t in (0,1):
                        if right: Y.append(mul(mul(a[s],x),T(a[t])))
                        else: Y.append(mul(T(a[s]),a[t] if x is None else mul(x,a[t])))
        rng=range(last-1,stop-1,-1) if right else range(last+1,stop+1)
        for p in rng: Y=[combR(A[p%W],x,A[p%W]) if right else comb(None,A[p%W],x,A[p%W]) for x in Y]
        if len(Y)<=16:
            S.cache[key]=Y
        return Y
    def rdm(S,open_,ins=()):
        W=S.W; items=sorted([(x*W+y,None) for x,y in open_]+[(x*W+y,o) for (x,y),o in ins],key=lambda q:q[0]); so=sorted(x*W+y for x,y in open_); n=len(so)
        j=[p for p,_ in items].index(so[n//2]); sh=items[0][0]//W*W; it=[(p-sh,o) for p,o in items]; cut=it[j][0]
        L=S.half(False,it[:j],cut-1); R=S.half(True,it[j:][::-1],cut)
        sig=lambda X: next(((c,r) for c,(r,m) in sorted(X.items()) if m.size),None)
        def groups(X):
            g={}
            for i,x in enumerate(X):
                if not x: continue
                k={r-c for c,(r,m) in x.items()}; assert len(k)==1; g.setdefault(k.pop(),[]).append(i)
            return g
        gl,gr=groups(L),groups(R); M=np.zeros((len(L),len(R)))
        for k in gl:
            if k not in gr: continue
            for c in {c for i in gl[k] for c in L[i]}&{c for i in gr[k] for c in R[i]}:
                il=[i for i in gl[k] if c in L[i]]; ir=[i for i in gr[k] if c in R[i]]
                P=np.stack([L[i][c][1].ravel() for i in il])@np.stack([R[i][c][1].ravel() for i in ir]).T; M[np.ix_(il,ir)]+=P
        k=n-n//2; M=M.reshape([4]*n).transpose(list(range(n-k))+list(range(n-k,n))[::-1])
        return torch.tensor(M.transpose([so.index(x*W+y) for x,y in open_]).copy(),dtype=T64)
