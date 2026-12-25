"""Certified smallest eigenvalue of a spin cluster: symmetry blocks, floating-point Cholesky, Rump's a-priori error bound."""
import numpy as np, itertools, time, sys
from fractions import Fraction
# --- rigorous smallest-eigenvalue bound for a spin cluster -------------------------------------------------
def symmetries(P):
    """Permutations of the sites induced by rotations/reflections of the triangular lattice that map P to itself."""
    n=len(P); idx={p:i for i,p in enumerate(P)}; tot=(sum(p[0] for p in P),sum(p[1] for p in P)); out=set()
    for f in point_group():
        G=[f(p) for p in P]; dx=tot[0]-sum(p[0] for p in G); dy=tot[1]-sum(p[1] for p in G)
        if dx%n or dy%n: continue
        G=[(a+dx//n,b+dy//n) for a,b in G]
        if all(q in idx for q in G): out.add(tuple(idx[q] for q in G))
    return sorted(out)
def point_group():
    def mk(ref,r):
        def f(p):
            x,y=p
            if ref: x,y=y,x
            for _ in range(r): x,y=-y,x+y
            return x,y
        return f
    return [mk(a,r) for a in (0,1) for r in range(6)]
def pattern(op):
    """Canonical form of a product of spin pairs under translations and the 12 lattice rotations/reflections."""
    best=None
    for f in point_group():
        q=[[f(p) for p in pr] for pr in op]; m=min(a for pr in q for a in pr)
        k=tuple(sorted(tuple(sorted((a[0]-m[0],a[1]-m[1]) for a in pr)) for pr in q))
        if best is None or k<best: best=k
    return best
def cholesky_ok(A):
    """In-place Cholesky of the symmetric float64 matrix A (lower triangle used), ordinary arithmetic only
    (dot products, one square root and one division per entry). True if it runs to completion."""
    n=len(A); nb=96
    for j in range(0,n,nb):
        e=min(n,j+nb)
        for a in range(j,n,2048) if j else ():
            A[a:a+2048,j:e]-=A[a:a+2048,:j]@A[j:e,:j].T
        for k in range(j,e):
            if k>j: A[k:,k]-=A[k:,j:k]@A[k,j:k]
            d=A[k,k]
            if not d>0: return False
            A[k:,k]/=np.sqrt(d)
    return True
def certify(P,terms,D,mu,log=print):
    """terms: list of (integer weight, product of spin pairs). Proves  sum w/D * op  >=  mu  (mu a Fraction)."""
    n=len(P)  # Sz = 0 (or 1/2) states contain every total spin, so that sector alone decides the smallest eigenvalue
    G=symmetries(P); T={}
    for w,op in terms: T[tuple(sorted(tuple(sorted(p)) for p in op))]=T.get(tuple(sorted(tuple(sorted(p)) for p in op)),0)+w
    # commuting symmetries of order two that leave the operator unchanged (at most two), plus the flip of all spins
    ident=tuple(range(n)); gens=[]; mul=lambda g,h: tuple(g[h[i]] for i in range(n))
    for h in G:
        if h!=ident and mul(h,h)==ident and len(gens)<2 and all(mul(h,g)==mul(g,h) and h!=g for g in gens):
            if all(T.get(tuple(sorted(tuple(sorted((h[a],h[b]))) for a,b in op)),None)==w for op,w in T.items()): gens.append(h)
    # S_i.S_j = P_ij/2 - 1/4 with P_ij the exchange of two spins: write 16 D H as c0 + sum c_p * permutation
    c0=0; perm={}
    for op,w in T.items():
        if len(op)==1: perm[op]=perm.get(op,0)+8*w; c0-=4*w
        else:
            assert len(op)==2 and len({*op[0],*op[1]})==4
            perm[op]=perm.get(op,0)+4*w; c0+=w
            for q in op: perm[(q,)]=perm.get((q,),0)-2*w
    m16=mu*16*D; assert m16.denominator==1; c0-=int(m16)
    st=np.array(sorted(sum(1<<i for i in c) for c in itertools.combinations(range(n),n//2)),np.int64); N=len(st)
    pos=np.full(1<<n,-1,np.int32); pos[st]=np.arange(N)
    moves=[]
    for g in gens:
        a=np.zeros_like(st)
        for i in range(n): a|=((st>>i)&1)<<g[i]
        moves.append(pos[a])
    if n%2==0: moves.append(pos[((1<<n)-1)^st])
    images=np.arange(N)[None]
    for mv in moves: images=np.concatenate([images,mv[images]])
    rep=images.min(0); which=images.argmin(0); total=0
    for signs in itertools.product((1,-1),repeat=len(moves)):
        chi=np.array([1])
        for sg in signs: chi=np.concatenate([chi,sg*chi])
        reps=np.nonzero(rep==np.arange(N))[0]
        fixed=images[:,reps]==reps; stab=fixed.sum(0); good=(fixed*chi[:,None]).sum(0)==stab
        reps=reps[good]; stab=stab[good]; K=len(reps); total+=K
        num=np.full(N,-1,np.int64); num[reps]=np.arange(K); col=np.arange(K); S=st[reps]
        A=None; A=np.zeros((K,K)); A[col,col]=float(c0)*stab
        for op,c in perm.items():
            if c==0: continue
            t=S
            for i,j in op: t=np.where(((t>>i)^(t>>j))&1,t^((1<<i)|(1<<j)),t)
            k=pos[t]; r=num[rep[k]]; ok=r>=0
            np.add.at(A,(r[ok],col[ok]),(c*chi[which[k]]*1.)[ok]*stab[r[ok]])
        # all entries are integers; exact as long as they stay below 2^53
        absum=(abs(c0)+sum(abs(c) for c in perm.values()))*len(images); assert absum<2**52
        assert all(np.array_equal(A[i:i+512],A[:,i:i+512].T) for i in range(0,K,512))
        # Rump (2006): if floating-point Cholesky of a symmetric float matrix M completes, then
        # M >= -g/(1-g) * trace(M), g = (K+2)u/(1-(K+2)u). So factorise M = A - delta with integer delta above that.
        tr=int(np.trace(A)); gm=Fraction(K+2,2**53)/(1-Fraction(K+2,2**53)); delta=int(gm/(1-gm)*tr)+1
        A[col,col]-=delta
        # A >= -(rounding allowance) + delta >= 0  ->  scaled block >= 0
        assert cholesky_ok(A), 'not positive definite'
        log('block',K,'positive, allowance',delta)
    assert total==N
    return True
def covers(P,terms,D,target):
    """Exact check that averaging the cluster operator over all translations, rotations and reflections gives the
    model: for every pattern of spins the integer weights add up to 3*D*J (3 bonds a site) or to zero."""
    s={}
    for w,op in terms:
        k=pattern([[P[i] for i in p] for p in op]); s[k]=s.get(k,0)+w
    want={pattern([[(0,0),v]]):Fraction(3*D)*J for v,J in target.items()}
    return all(s.get(k,0)==want.get(k,0) for k in set(s)|set(want))
