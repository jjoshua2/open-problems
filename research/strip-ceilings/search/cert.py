# ---------- trusted evaluation ----------
import numpy as np, math, itertools, time
from functools import lru_cache
U=2.0**-53
def gam(n): return 1.01*n*U
def nf(X): return float(np.linalg.norm(X))*(1+1e-8)
def product(A,B):
    """A@B rounded to float64, with a bound on the Frobenius norm of the total error far below the usual one: the leading
    parts of A and B are short enough for their product to be exact."""
    n=A.shape[-1]; k=(52-math.ceil(math.log2(n+1)))//2
    sa=2.0**(k-math.frexp(float(np.abs(A).max())+1e-300)[1]); sb=2.0**(k-math.frexp(float(np.abs(B).max())+1e-300)[1])
    A1=np.rint(A*sa)/sa; B1=np.rint(B*sb)/sb; A2=A-A1; B2=B-B1
    C=A1@B1; L=A1@B2+A2@B
    a1,a2,b,b2=nf(A1),nf(A2),nf(B),nf(B2); C+=L
    return C,2*U*nf(C)+gam(n+4)*(a1*b2+a2*b)
def isometry(blocks):
    """columns k of a site: {j: block}, made orthonormal, with a bound on the distance to an exact isometry"""
    js=sorted(blocks); M=np.concatenate([blocks[j].astype(np.float64) for j in js]); Q=np.linalg.qr(M)[0]; Q=Q*np.where(np.sum(Q*M,0)<0,-1.,1.); r=Q.shape[1]
    for last in (0,1):
        G,e=product(Q.T,Q); G=G.copy(); G[np.arange(r),np.arange(r)]-=1
        if not last: Q=Q-.5*Q@G
    d=nf(G)+e+2*U*math.sqrt(r); assert d<1e-6; out={}; i=0
    for j in js: n=len(blocks[j]); out[j]=Q[i:i+n].copy(); i+=n
    return out,d
# exact coupling numbers, rounded once
import mpmath as mp
mp.mp.dps=40
@lru_cache(None)
def cgx(a,ma,b,mb,c,mc):
    """<a ma; b mb|c mc>, all arguments doubled"""
    if ma+mb!=mc or not abs(a-b)<=c<=a+b or max(abs(ma)-a,abs(mb)-b,abs(mc)-c)>0 or (a+b+c)%2 or (a-ma)%2 or (b-mb)%2: return mp.mpf(0)
    F=lambda x: math.factorial(x//2); s=0; q=mp.mpf((c+1)*F(a+b-c)*F(a-b+c)*F(-a+b+c)*F(c+mc)*F(c-mc)*F(a-ma)*F(a+ma)*F(b-mb)*F(b+mb))/F(a+b+c+2)
    for k in range(0,a+b+c+4,2):
        d=[k,a+b-c-k,a-ma-k,b+mb-k,c-b+ma+k,c-a-mb+k]
        if min(d)<0: continue
        s+=mp.mpf((-1)**(k//2))/math.prod(F(x) for x in d)
    return mp.sqrt(q)*s
def ms(a): return range(-a,a+1,2)
@lru_cache(None)
def spin(s,t,mu): return cgx(1,t,2,mu,1,s)*mp.sqrt(3)/2          # component mu of the spin vector, bra s, ket t
@lru_cache(None)
def weight(op,r,h,a,b,c,d):
    """number that multiplies  A[a,c]^T L^r(a,b) A[b,d]  in L'^h(c,d), see README"""
    x=mp.mpf(0); mh=h        # one component of the result is enough: compare with tau at mh
    num=mp.mpf(0); den=mp.mpf(0)
    for mc in ms(c):
        md=mc-mh            # tau^h(c,d)_mh = <d md; h mh|c mc>/sqrt(c+1)
        if abs(md)>d: continue
        t=cgx(d,md,h,mh,c,mc)
        if t==0: continue
        den+=t*t/(c+1); y=mp.mpf(0)
        for s in (1,-1):
            ma=mc-s
            if abs(ma)>a: continue
            for u in (1,-1):
                mb=md-u
                if abs(mb)>b: continue
                if op=='I':
                    if s!=u or r!=h: continue
                    o=mp.mpf(1); m=mh
                else:
                    mu=s-u; m=mh-mu
                    if abs(m)>r: continue
                    o=spin(s,u,mu)*cgx(r,m,2,mu,h,mh)
                if ma-mb!=m: continue
                y+=o*cgx(b,mb,r,m,a,ma)/mp.sqrt(a+1)*cgx(a,ma,1,s,c,mc)/mp.sqrt(c+1)*cgx(b,mb,1,u,d,md)/mp.sqrt(d+1)
        num+=y*t/mp.sqrt(c+1)
    if den==0: return 0.
    return float(num/den*mp.sqrt(mp.sqrt((a+1)*(b+1)*(c+1)*(d+1))))
KAPPA=math.sqrt(1.25)*(1+1e-12)      # size of the spin vector (1/4+1/2+1/2)^(1/2)
SIZE=1.5*(1+1e-9)                    # (1+KAPPA^2)^(1/2): identity or vector at every spin
class Channel:
    """The strip state: spins emitted from right to left. Everything is stored by total spin; see README for the normalisation.
    rho: density on the bond that closes a period, {k: block}, sum of traces 1, exactly stationary for the channel with resets."""
    RESET=1e-8
    def __init__(S,AL,log=print):
        S.W=len(AL); S.cache={}; S.A=[]; S.eps=[]
        for a in AL:
            out={}; e=0.
            for k in sorted({k for j,k in a}):
                b,d=isometry({j:m for (j,q),m in a.items() if q==k}); e=max(e,d)
                for j,m in b.items(): out[j,k]=m
            S.A.append(out); S.eps.append(e)
        S.D=[{k:m.shape[1] for (j,k),m in a.items()} for a in S.A]; assert max(k for d in S.D for k in d)<=9; S.full=max(sum((k+1)*m for k,m in d.items()) for d in S.D)
        D=S.D[-1]; full=sum((k+1)*m for k,m in D.items()); p=S.RESET
        def T(q,A,exact=False):
            e=0.
            for y in reversed(range(S.W)):
                n={}; le=0.
                for (j,k),a in A[y].items():
                    if exact: X,e1=product(a,q[k]); Z,e2=product(X,a.T); le+=e1*1.01+e2
                    else: Z=a@q[k]@a.T
                    if j in n: n[j]=n[j]+Z; le+=U*nf(n[j])
                    else: n[j]=Z
                if exact: e+=le*1.01*math.sqrt(max(map(len,n.values())))+3.1*S.eps[y]      # trace norm, which no later site increases; the density has trace norm below 1.01
                q=n
            return q,e
        A32=[{k:m.astype(np.float32) for k,m in a.items()} for a in S.A]; q={k:np.eye(m,dtype=np.float32)*np.float32((k+1)/full) for k,m in D.items()}
        for it in range(200):
            n,_=T(q,A32); t=sum(np.trace(m) for m in n.values()); d=math.sqrt(sum(float(np.sum((n[k]/t-q[k])**2)) for k in q)); q={k:(m+m.T)/2/t for k,m in n.items()}
            if d<3e-7: break
        q={k:m.astype(np.float64) for k,m in q.items()}
        for it2 in range(400):
            n,_=T(q,S.A); t=sum(np.trace(m) for m in n.values()); n={k:(1-p)*(m+m.T)/2/t+p*(k+1)/full*np.eye(len(m)) for k,m in n.items()}
            t=sum(np.trace(m) for m in n.values()); n={k:m/t for k,m in n.items()}; d=math.sqrt(sum(float(np.sum((n[k]-q[k])**2)) for k in q)); q=n
            if d<1e-14: break
        S.rho={k:(m+m.T)/2 for k,m in q.items()}; n,e=T(S.rho,S.A,True)
        # Y = rho - (1-p) T(rho) must be positive: it is close to p (k+1)/full on every block
        gap=min(p*(k+1)/full-nf(S.rho[k]-(1-p)*(n[k]+n[k].T)/2-p*(k+1)/full*np.eye(len(n[k])))-e-8*U for k in S.rho); assert gap>0,('not stationary enough',gap,e)
        S.trace=sum(math.fsum(np.diag(m)) for m in S.rho.values()); assert abs(S.trace-1)<1e-9; S.start=abs(S.trace-1)+1e-12
        log(f'strip: at most {S.full} states, isometry error {max(S.eps):.1e}, stationary after {it}+{it2} rounds, positivity margin {gap:.1e} of {p/full:.1e}')
    def step(S,right,y,op,X,err,n):
        """One site. X: {rank: {(a,b): (na,nb,paths)}}; err: bound on the error of the whole stack of paths, root of the sum of squares, in
        spectral norm (left) or trace norm (right). n: spins met so far with this one; the exact stack then has size at most SIZE^n."""
        A=S.A[y]; nb={}; le=0.; out={}
        for (j,k) in A: nb.setdefault(k if right else j,[]).append(j if right else k)
        Y={}
        for r,E in X.items():
            for (a,b),m in E.items():
                na,n2,cnt=m.shape; M=m.transpose(0,2,1).reshape(na*cnt,n2)
                for d in nb.get(b,()):
                    a2=A[d,b].T if right else A[b,d]; C,e=product(M,a2); Y[r,a,b,d]=(C.reshape(na,cnt,-1),e)
        Z={}
        for (r,a,b,d),(C,e) in Y.items():
            for c in nb.get(a,()):
                for h in ([r] if op=='I' else [x for x in (r-2,r,r+2) if x>=0]):
                    if not abs(c-d)<=h<=c+d: continue
                    v=weight('I' if op=='I' else 'S',*((h,r,c,d,a,b) if right else (r,h,a,b,c,d)))
                    if v==0: continue
                    Z.setdefault((h,a,c,d,r),[]).append((v,C,e))
        for (h,a,c,d,r),l in Z.items():
            s=sum(v*C for v,C,e in l); e0=sum(abs(v)*e for v,C,e in l)+(len(l)+2)*U*sum(abs(v)*nf(C) for v,C,e in l)
            a1=A[c,a] if right else A[a,c].T; q,e1=product(a1,s.reshape(len(s),-1)); q=q.reshape(len(a1),s.shape[1],-1).transpose(0,2,1); le+=e0*1.0001+e1
            g=out.setdefault((h,r),{}); 
            if (c,d) in g: g[c,d]=g[c,d]+q; le+=U*nf(g[c,d])
            else: g[c,d]=q
        N={}; S.order={h:sorted(r for q,r in out if q==h) for h in {h for h,r in out}}
        for h in sorted(S.order):      # paths: ordered by previous rank
            rs=S.order[h]; ks=sorted({k for r in rs for k in out[h,r]}); N[h]={}
            for k in ks: N[h][k]=np.concatenate([out[h,r][k] if k in out[h,r] else np.zeros((S.dim(y,right,k[0]),S.dim(y,right,k[1]),X[r][next(iter(X[r]))].shape[2])) for r in rs],2)
        f=math.sqrt(10.)*(math.sqrt(S.full) if right else 1.)     # full Frobenius norm <= sqrt(k+1) x reduced one, k <= 9; trace norm <= sqrt(states) x Frobenius
        return N,(err*(KAPPA if op=='S' else 1.)+le*f)*(1+1e-6)+3*S.eps[y]*SIZE**n      # the last term: exact isometries instead of A
    def dim(S,y,right,k): return S.D[y-1][k] if right else S.D[y][k]
    def half(S,right,sites,stop):
        """all paths over the given sites, contracted up to (not including) position stop. Paths: a rank after every site, reached with S or the identity."""
        key=(right,tuple(sites),stop)
        if key in S.cache: return S.cache[key]
        W=S.W; last=sites[-1]; cnt=len(sites)
        if len(sites)==1:
            if right:
                X={0:{(k,k):m[:,:,None] for k,m in S.rho.items()}}; err=S.start; lab={0:[()]}
                for p in range((last//W+1)*W-1,last,-1): X,err=S.step(True,p%W,'I',X,err,0)
            else: D=S.D[(last-1)%W]; X={0:{(k,k):np.eye(m)[:,:,None] for k,m in D.items()}}; err=0.; lab={0:[()]}
        else: X,err,lab=S.half(right,sites[:-1],last)
        X1,e1=S.step(right,last%W,'I',X,err,cnt); X2,e2=S.step(right,last%W,'S',X,err,cnt); order=S.order; N={}; L={}; err=e1+e2
        for h in sorted(set(X1)|set(X2)):
            parts=[]; L[h]=[]
            if h in X1: parts.append((X1[h],len(lab[h]))); L[h]+=[q+((h,'I'),) for q in lab[h]]
            if h in X2: rs=order[h]; n=sum(len(lab[r]) for r in rs); parts.append((X2[h],n)); L[h]+=[q+((h,'S'),) for r in rs for q in lab[r]]
            ks=sorted({k for q,_ in parts for k in q}); N[h]={}
            for k in ks:
                sh=next(q[k].shape for q,_ in parts if k in q); N[h][k]=np.concatenate([q[k] if k in q else np.zeros((sh[0],sh[1],n)) for q,n in parts],2)
            assert all(v.shape[2]==len(L[h]) for v in N[h].values()),(h,[v.shape for v in N[h].values()],len(L[h]))
        for p in (range(last-1,stop,-1) if right else range(last+1,stop)): N,err=S.step(right,p%W,'I',N,err,cnt)
        S.cache[key]=(N,err,L); return N,err,L
    def density(S,key):
        """reduced density of the sites (ascending positions), one leg 2*bra+ket per site, and a trace-norm error"""
        n=len(key); nl=n//2; cut=key[nl]; L,eL,pL=S.half(False,key[:nl],cut); R,eR,pR=S.half(True,key[nl:][::-1],cut-1)
        OL,OR=path_ops(pL,False),path_ops(pR,True); rho=np.zeros((2**nl,2**(n-nl),2**nl,2**(n-nl))); e2=0.
        for h in L:
            if h not in R: continue
            ks=[k for k in L[h] if k in R[h]]; x=np.concatenate([L[h][k].reshape(-1,L[h][k].shape[2]) for k in ks]).T; y=np.concatenate([R[h][k].reshape(-1,R[h][k].shape[2]) for k in ks])
            E,e=product(np.ascontiguousarray(x),np.ascontiguousarray(y)); e2+=e
            cl=np.array([2.**(nl-2*sum(o=='S' for _,o in q)) for q in pL[h]]); cr=np.array([2.**(n-nl-2*sum(o=='S' for _,o in q)) for q in pR[h]]); E=E/cl[:,None]/cr
            x=np.tensordot(OL[h],E,([0],[0])); rho+=np.einsum('abmj,jcdm->acbd',x,OR[h],optimize=True)      # bra left, bra right, ket left, ket right
        # the first term comes from the errors of the expectation values, the second from rounding when they are put together, the third from the resets
        err=2.**n*(eL*SIZE**(n-nl)+SIZE**nl*eR+eL*eR+e2)*1.001+2.**(n/2)*1e-11+2*S.RESET*(key[-1]//S.W+1)
        for q in [q for q in S.cache if len(q[1])>1]: del S.cache[q]
        g=[i for i in range(n)]; X=rho.reshape([2]*(2*n)).transpose([v for i in g for v in (i,n+i)]).reshape([4]*n)
        return X,err
@lru_cache(None)
def u_(r,h): return np.array([[[float(cgx(r,m,2,mu,h,q)) for q in ms(h)] for mu in (-2,0,2)] for m in ms(r)])
SP=np.array([[[float(spin(s,t,mu)) for mu in (-2,0,2)] for t in (1,-1)] for s in (1,-1)])
def path_ops(paths,right):
    """the spin operator of every path, {rank: (paths, bra, ket, component)}; sites in ascending order"""
    memo={}
    def op(q):
        if q in memo: return memo[q]
        if q==(): x=np.ones((1,1,1))
        else:
            h,o=q[-1]; X=op(q[:-1]); r=q[-2][0] if len(q)>1 else 0; d=len(X)
            if o=='I': x=np.einsum('abm,st->'+('satbm' if right else 'asbtm'),X,np.eye(2)).reshape(2*d,2*d,-1)
            elif right: x=np.einsum('abn,stu,mun->satbm',X,SP,u_(h,r)).reshape(2*d,2*d,-1)
            else: x=np.einsum('abm,stu,mun->asbtn',X,SP,u_(r,h)).reshape(2*d,2*d,-1)
        memo[q]=x; return x
    return {h:np.stack([op(q) for q in l]) for h,l in paths.items() if l}
OPS=[np.array([[0,.5],[.5,0]]),np.array([[.5,0],[0,-.5]]),np.array([[0,.5],[-.5,0]])]
SDOT=sum(s*np.outer(o.reshape(4),o.reshape(4)) for s,o in zip((1.,1.,-1.),OPS)); TRACE=np.array([1.,0,0,1.])
def orthogonal(G):
    for _ in range(60): G=1.5*G-.5*G@(G.T@G)
    d=nf(G.T@G-np.eye(len(G)))+gam(2*len(G))*len(G); assert d<1e-10; return G,d
def superop(G):
    n=round(math.log2(len(G))); X=np.einsum('ab,cd->acbd',G,G).reshape([2]*(4*n)); p=[]
    for b in (0,2*n):
        for i in range(n): p+=[b+i,b+n+i]
    return X.transpose(p).reshape([4]*(2*n))
def contract(arrs,idx,path):
    """pairwise contraction (every index occurs twice) with a running bound on the Frobenius norm of the rounding error"""
    T=[(a,e,tuple(i)) for (a,e),i in zip(arrs,idx)]
    for p in path:
        x=[T[i] for i in p]; T=[t for i,t in enumerate(T) if i not in p]; q=x[0]
        for r in x[1:]:
            sh=[i for i in q[2] if i in r[2]]; A,B=q[0],r[0]; C=np.tensordot(A,B,([q[2].index(i) for i in sh],[r[2].index(i) for i in sh])); a,b=nf(A),nf(B)
            q=(C,q[1]*b+a*r[1]+q[1]*r[1]+gam(4**len(sh)+2)*a*b,tuple(i for i in q[2] if i not in sh)+tuple(i for i in r[2] if i not in sh))
        T.append(q)
    assert len(T)==1 and T[0][2]==(); return float(T[0][0]),T[0][1]
def certified_upper(AL,gates,plain,cones,log=print):
    """energy per site of the state: strips with tensors AL, gates applied across the seams. plain: pairs inside a strip; cones: networks (see README)"""
    ch=Channel(AL,log); W=ch.W; G=[]
    for g in gates: g,d=orthogonal(g); x=superop(g); G.append((x,3*d*len(g)))
    need=sorted({tuple(q[1]) for c,_ in cones for q,_ in c if q[0]=='R'}|{(p,q) for _,p,q in plain},key=lambda k:(-len(k),k)); D={}; t=time.time()
    for k in need:
        got=None
        for q in D:
            for s in (-W,0,W):
                if got is None and {p+s for p in k}<=set(q): got=(q,s)
        if got:
            X,e=D[got[0]]; keep={p+got[1] for p in k}
            for i in reversed(range(len(got[0]))):
                if got[0][i] not in keep: X=X[(slice(None),)*i+(0,)]+X[(slice(None),)*i+(3,)]
            D[k]=(X,e+1e-12)
        else: D[k]=ch.density(k); len(k)>2 and log(f'density of {len(k)} spins, error {D[k][1]:.1e}, trace {float(np.einsum(D[k][0],list(range(len(k))),*[z for i in range(len(k)) for z in (TRACE,[i])],[])) if len(k)<9 else 0:.12f}, {time.time()-t:.0f} s')
    tot=0.; err=0.
    for _,p,q in plain: X,e=D[p,q]; tot+=float(np.sum(X*SDOT)); err+=.75*e+1e-14
    for terms,path in cones:
        a=[]; es=0.
        for name,i in terms:
            if name=='SS': a.append((SDOT,0.))
            elif name=='TR': a.append((TRACE,0.))
            elif name[0]=='G': a.append(G[name[1]])
            else: X,e=D[tuple(name[1])]; a.append((X,0.)); es+=e
        v,e=contract(a,[i for _,i in terms],path); tot+=v; err+=e+.75*es*(1+1e-6)
    return tot/W,err/W+1e-14
