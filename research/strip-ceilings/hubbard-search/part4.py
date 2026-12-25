
# ============================================ PROOF, PART TWO: THE SEAM (trusted) ============================================
# A seam joins row three of a strip A with row zero of the next strip B, which is an independent copy of the same state. Gate p acts on the sites
# (a1,a2,b1,b2) in this order: a in row three of A, b in row zero of B, columns 2p and 2p+1.
I4=np.eye(4)
def kron(*x):
    o=x[0]
    for y in x[1:]: o=np.kron(o,y)
    return o
def on(n,i,m,before=I4,after=I4): return kron(*[before if j<i else after if j>i else m for j in range(n)])
class V:
    """matrix with a bound on the Frobenius norm of its error"""
    def __init__(S,a,e=0.): S.a=np.asarray(a,DT); S.e=e; S.n=nf(S.a)
    def __matmul__(S,o): return V(S.a@o.a,(S.n*o.e+S.e*o.n+S.e*o.e+gam(S.a.shape[1])*S.n*o.n)*(1+1e-9))
    def re(S,shape,perm=None): x=S.a.reshape(shape); return V(np.ascontiguousarray(x if perm is None else x.transpose(perm)),S.e)
    def mat(S,r): return V(S.a.reshape(r,-1),S.e)
    def signs(S,s): return V(S.a*s,S.e)
    T=property(lambda S: V(S.a.T,S.e))
def dot(x,y): return float(np.vdot(x.a,y.a)),(x.n*y.e+x.e*y.n+x.e*y.e+gam(x.a.size)*x.n*y.n)*(1+1e-9)
P2=np.array([(-1.)**(PAR[i]+PAR[j]) for i in range(4) for j in range(4)]); ODD=(1-P2)/2
SG=1-2*np.array([[(ODD[i]*ODD[k]+ODD[j]*ODD[l])%2 for k in range(16) for l in range(16)] for i in range(16) for j in range(16)])          # [(b b'),(a a')]: sign for moving the pair a past the pair b, in bra and ket
@lru_cache(None)
def cgt(k1,k2,K): return np.array([[[cg(k1,m1,k2,m2,K,M) for M in ms(K)] for m2 in ms(k2)] for m1 in ms(k1)])
size2=lambda a,k: 1./(k+1) if a!='D' else 8./(k+1)          # the squares of the elements of every component of a site operator add up to this
def density(vals,n):
    """The scalar operators on n sites have the orthogonal basis O_p of all paths p. R = sum over p of <O_p> O_p / |O_p|^2, so that <O> = sum of O*R; also a bound on the Frobenius norm of the error"""
    cur={}; e2=0.
    for p,(v,e) in vals.items():
        w=1.; K=0
        for a,K2 in p: k=SOP[a][0]; w*=(K2+1)/(K+1)*size2(a,k); K=K2
        cur[p]=np.array([[v/w]]); e2+=e**2/w
    for i in range(n):
        new={}
        for p,x in cur.items():
            a,K2=p[-1]; q=p[:-1]; K=q[-1][1] if q else 0; k=SOP[a][0]; y=np.einsum('mzM,Mr,zx->mxr',cgt(K,k,K2),x,COMP[a].reshape(k+1,16)).reshape(K+1,-1)
            if q in new: new[q]+=y
            else: new[q]=y
        cur=new
    return cur[()].reshape([4]*(2*n)).transpose([2*i for i in range(n)]+[2*i+1 for i in range(n)]).reshape(4**n,4**n),math.sqrt(e2)
def coefficients(O,n,last=None):
    """numbers g_p with (scalar part of O) = sum of g_p O_p; last: the operator on the last site, if only those paths are wanted"""
    X=O.reshape([4]*(2*n)).transpose([z for i in range(n) for z in (i,n+i)]).reshape([16]*n); cur={((),0,0,1.):X.reshape(1,-1)}
    for i in range(n):
        new={}
        for (p,q,K,w),x in cur.items():
            x=x.reshape(K+1,16,-1)
            for a in (range(10) if last is None or i<n-1 else [last]):
                k,q2=SOP[a][:2]; y=np.einsum('mxr,zx->mzr',x,COMP[a].reshape(k+1,16))
                if y.any():
                    for K2 in range(abs(K-k),K+k+1,2): new[p+((a,K2),),q+q2,K2,w*(K2+1)/(K+1)*size2(a,k)]=np.einsum('mzr,mzM->Mr',y,cgt(K,k,K2))
        cur=new
    return {p:float(x[0,0])/w for (p,q,K,w),x in cur.items() if K==0 and q==0 and x.size==1}
def mirrored(R,n):
    """density of the mirror image: the sites in reversed order, with the signs of the reordered electrons"""
    p=np.zeros((4,)*n,int); s=np.zeros((4,)*n,int)
    for i in range(n): b=PAR.reshape([4 if j==i else 1 for j in range(n)]); s=s+p*b; p=p+b
    s=(-1.)**s.reshape(-1); return (s[:,None]*R*s[None,:]).reshape([4]*(2*n)).transpose([*range(n-1,-1,-1),*range(2*n-1,n-1,-1)]).reshape(4**n,4**n)
def orthogonal(g):
    """the gate made orthogonal to rounding, and its distance to the exact orthogonal polar factor, which defines the state"""
    g=np.asarray(g,DT); one=np.eye(256,dtype=DT)
    for _ in range(3): g=g@(DT(1.5)*one-DT(.5)*(g.T@g))
    d=nf(g.T@g-one)+gam(256)*nf(g)**2; assert d<1e7*EPS; return V(g),d
def seam_energy(G,P):
    """Energy (value, error) of all terms that touch row three of A or row zero of B; also {cluster: {path: derivative with respect to its value, averaged over the mirror}}"""
    n=W//2; tot=[]; err=0.; cl=[(0,1,2,3)] if W==4 else [(2*p,2*p+1,2*p+2,2*p+3) for p in range(n-1)]+[(0,1,W-2,W-1)]; vals={c:P.cluster(c) for c in cl}; P.memo.clear(); vals.update(P.vertical()); R={}; OA={}; OB={}; eps=0.; slack=[0.]
    rev=lambda c: tuple(sorted(4*W-1-x for x in c)); tiny=1e4*EPS          # tiny: rounding in `density` and in partial traces
    for c,v in vals.items():
        x,e=density(v,len(c)); eps=max(eps,2*e); x=(x+x.T)/2 if len(c)==4 else x+x.T; R[c]=V(x,tiny); R[rev(c)]=V(mirrored(x,len(c)),tiny); OA[rev(c)]=0.; OB[c]=0.          # symmetric like the true density; three sites: with the conjugate operators
    pair={}
    for p in range(n):
        for D_,c0,lst in ((OB,(2*p,2*p+1),cl),(OA,(3*W+2*p,3*W+2*p+1),[rev(c) for c in cl])):
            c=next(c for c in lst if c0 in (c[:2],c[2:])); pair[c0]=(D_,c,c0==c[:2]); R[c0]=V(np.einsum('abcb->ac' if c0==c[:2] else 'abac->bc',R[c].a.reshape(16,16,16,16)),4*tiny)
    def grow(c,O):          # derivative with respect to a density: collected in the larger clusters
        slack[0]+=O.e*8; O=O.a.reshape(int(math.isqrt(O.a.size)),-1)
        if c in pair: D_,c,first=pair[c]; O=np.kron(O,np.eye(16)) if first else np.kron(np.eye(16),O)
        else: D_=OB if c in OB else OA
        D_[c]=D_[c]+O
    def plus(c,O,s): grow(c,V(s*(O.a+O.a.T),2*O.e))
    gv=[orthogonal(g) for g in G]
    def dress(g,o): return g[0].T@V(o)@g[0]
    def put(f,v,g,size): nonlocal err; tot.append(f*v[0]); err+=abs(f)*(v[1]+3*sum(x[1] for x in g)*size)          # size: bound on the norm of the operator
    f4=[[on(4,i,AN[z],before=PJ) for z in (0,1)] for i in range(4)]; num=[AN[z].T@AN[z] for z in (0,1)]
    H=sum(-(f4[i][z].T@f4[j][z]+f4[j][z].T@f4[i][z]) for i,j in ((0,1),(2,3),(0,2),(1,3)) for z in (0,1))+8*sum(on(4,i,num[0]@num[1]) for i in range(4))          # norm at most 8 + 32
    for p in range(n):
        c=(2*p,2*p+1); a=tuple(3*W+x for x in c); g=gv[p]; ra,rb=R[a],R[c]; h=dress(g,H).re((16,)*4,(0,2,1,3)).mat(256); X=h@rb.re((256,1)); put(1.,dot(X.re((16,16)),ra),[g],40.); grow(a,X.re((16,16))); grow(c,(h.T@ra.re((256,1))).re((16,16)))
        for k in (0,1):
            for z in (0,1):
                # c+ on row two of A, first in the order, with its Jordan-Wigner string, times the annihilator inside the plaquette
                h=dress(g,f4[k][z]).re((16,)*4,(0,2,1,3)).mat(256); X=(h@rb.re((256,1))).re((16,16)); c3=(2*W+c[k],*a); m=AN[z].T@PJ; Y=R[c3].re((4,16,4,16),(1,3,0,2)).mat(256)@V(m.reshape(16,1)); put(-2.,dot(X,Y.re((16,16))),[g],1.)
                plus(c3,V(np.kron(m,X.a),2*X.e),-1.); plus(c,(h.T@Y).re((16,16)),-1.)
                # c+ in row zero of B inside the plaquette, with its string to the right, times the annihilator on row one, last in the order
                h=dress(g,on(4,2+k,AN[z].T@PJ,after=PJ)).re((16,)*4,(1,3,0,2)).mat(256); X=(h@ra.re((256,1))).re((16,16)); c3=(*c,W+c[k]); m=AN[z]; Y=R[c3].re((16,4,16,4),(0,2,1,3)).mat(256)@V(m.reshape(16,1)); put(-2.,dot(X,Y.re((16,16))),[g],1.)
                plus(c3,V(np.kron(X.a,m),2*X.e),-1.); plus(a,(h.T@Y).re((16,16)),-1.)
        if n>1:          # ring hops between this plaquette and the next one, in row three of A and in row zero of B
            q=(p+1)%n; lo,hi=min(p,q),max(p,q); i,j=(1,0) if p<q else (0,1); cb=(2*lo,2*lo+1,2*hi,2*hi+1); ca=tuple(3*W+x for x in cb); A,B=(R[x].re((16,)*4,(0,2,1,3)).mat(256) for x in (ca,cb))          # [(first first'),(second second')]
            for row in (0,2):
                for z in (0,1):
                    X=dress(gv[lo],on(4,row+i,AN[z].T@PJ,after=PJ)).re((16,)*4,(0,2,1,3)).mat(256); Y=dress(gv[hi],on(4,row+j,AN[z],before=PJ)).re((16,)*4,(0,2,1,3)).mat(256)          # [(a a'),(b b')]
                    T1=(X.T@A).signs(SG); T2=B@Y.T; put(-2.,dot(T1,T2),[gv[lo],gv[hi]],1.); back=lambda O: O.re((16,)*4,(0,2,1,3)).mat(256); plus(cb,back(T1@Y),-1.); plus(ca,back(X@T2.signs(SG)),-1.)
    grad={}; dg=9*slack[0]          # error of a derivative: every |O_p| is at least 1/9
    for c,v in vals.items():
        last='D' if len(c)==3 else None; f=1. if last is None else 2.; a=coefficients(OB[c],len(c),last); b=coefficients(mirrored(OA[rev(c)],len(c)),len(c),last)
        grad[c]={p:(a.get(p,0.)+b.get(p,0.))/2 for p in v}; err+=sum(f*(abs(a.get(p,0.))+abs(b.get(p,0.))+dg)*e for p,(_,e) in v.items())*1.001
    return math.fsum(tot),(err+1e5*eps**2)*(1+1e-9)+1e3*EPS,grad          # the energy is linear in the values of A and in those of B: the last term bounds the product of both errors
