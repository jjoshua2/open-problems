from eng2 import *
import itertools
# ---------- hop -(c+_i c_j) summed over spin, as site operators: channel operator u, closing operator v
U4,U5,V6,V7=math.sqrt(2),None,None,None
def hop_ops():
    """matrix elements in the Jordan-Wigner form (c+P) x c; basis e, up, dn, d"""
    cd={(1,1):np.zeros((4,4)),}; ann=[np.array([[0,1,0,0],[0,0,0,0],[0,0,0,1],[0,0,0,0]],float),np.array([[0,0,1,0],[0,0,0,-1],[0,0,0,0],[0,0,0,0]],float)]; P=np.diag([1.,-1,-1,1])
    comp=[]
    idx={0:[(0,0)],1:[(1,1),(2,-1)],2:[(3,0)]}
    for s1,s2,k in OPS:
        T=np.zeros((k+1,4,4))
        for i,m in idx[s1]:
            for j,n in idx[s2]:
                for z,mu in enumerate(ms(k)): T[z,i,j]=tau(k,mu,JS[s1],m,JS[s2],n)
        comp.append(T)
    H=-sum(np.kron(a.T@P,a) for a in ann); X=H.reshape(4,4,4,4).transpose(0,2,1,3).reshape(16,16); c={}
    for a in (4,5):
        for b in (6,7):
            y=np.einsum('xy,ax,by->ab',X,comp[a].reshape(2,16),comp[b].reshape(2,16)); g=np.array([[cg(1,m1,1,m2,0,0) for m2 in ms(1)] for m1 in ms(1)]); c[a,b]=float((y*g).sum())*4      # divided by the squared norm 1/4 of the coupled product
    return c
_c=hop_ops(); V6=_c[4,6]/U4; V7=_c[4,7]/U4; U5=_c[5,6]/V6; assert abs(U5*V7-_c[5,7])<1e-12
CT=(1,1)
def dagger_charge(key):
    q=0
    for s,a,K in key:
        q+=OPS[a][0]-OPS[a][1]
        if q: return q
    return 0
def build(W,strings,cut=1e-9,U=8.,t=1.):
    """strings {((site,a,K),...): coefficient}: everything that touches row zero (sites 0..W-1), at most reaching one site of row one, which it closes.
    Returns the sites 0..2W-1 of h."""
    Q=[Site() for _ in range(2*W)]; first=[{} for _ in range(W)]
    for key,c in strings.items():
        if len(key)==1: s,a,_=key[0]; Q[s].e[a]+=c/math.sqrt(JS[a]+1); continue
        q=OPS[key[-1][1]][1]-OPS[key[-1][1]][0] if key[-1][0]>=W else dagger_charge(key)      # a string that reaches row one must end with an annihilator
        if q>=0: first[key[0][0]][key]=c if q>0 else c/2
    V={}; lost=0.; width=[0]
    for k in range(W):
        ps={}; op={}; st={}; en={}; rows={}
        for t0,(R,v) in V.items():
            for r,i in R.items():
                if r[0][0]==k:
                    _,a,K2=r[0]
                    if len(r)==1: en.setdefault(t0,{}).setdefault(a,0); en[t0][a]=en[t0][a]+v[:,i]
                    else: rows.setdefault((t0[0]+OPS[a][0]-OPS[a][1],K2),{}).setdefault(('op',t0,a),{})[r[1:]]=v[:,i]
                else: rows.setdefault(t0,{}).setdefault(('pass',t0,-1),{})[r]=v[:,i]
        for key,c in first[k].items(): _,a,K=key[0]; rows.setdefault((OPS[a][0]-OPS[a][1],K),{}).setdefault(('start',None,a),{})[key[1:]]=np.array([c])
        V={}
        for t1,bl in rows.items():
            cols={r:i for i,r in enumerate(sorted({r for d in bl.values() for r in d}))}; off={}; m=0
            for b,d in bl.items(): x=len(next(iter(d.values()))); off[b]=(m,m+x); m+=x
            M=np.zeros((m,len(cols)))
            for b,d in bl.items():
                for r,x in d.items(): M[off[b][0]:off[b][1],cols[r]]=x
            if k==W-1:      # one channel per site of row one
                assert t1==CT; u=np.stack([M[:,cols[((W+x,6,0),)]]/V6 for x in range(W)],1); assert np.allclose(np.stack([M[:,cols[((W+x,7,0),)]]/V7 for x in range(W)],1),u,atol=1e-6)
            else:
                u,s,v=np.linalg.svd(M,full_matrices=False); nk=int(np.sum(s>max(cut,1e-12*s[0]))); lost+=float(np.sum(s[nk:]**2))
                if nk==0: continue
                V[t1]=(cols,s[:nk,None]*v[:nk]); u=u[:,:nk]
            for (kind,t0,a),(x,y) in off.items():
                w=u[x:y]
                if kind=='start': st.setdefault(t1,[]).append((a,w[0]))
                else: op.setdefault(t0,{}).setdefault(t1,[]).append((a,w))
        Q[k].op=op; Q[k].st=st; Q[k].en={t0:list(d.items()) for t0,d in en.items()}; width.append(sum(len(v[1]) for v in V.values()))
    unit=lambda i: np.eye(W)[i]
    for x in range(W):
        S=Q[W+x]; S.cut=True; S.p0=slice(1,None); S.p1=slice(0,W-1); S.op={CT:{CT:[(-1,None)]}}; S.e=[0.,0.,U]
        c=unit(0)*1.                                            # the string from row zero ends here (its hopping is in the string)
        if x>0: c=c+t*unit(W-1)                                 # ring neighbour
        if x==W-1 and W>2: c=c+t*unit(1)                        # ring closes
        S.en={CT:[(6,V6*c),(7,V7*c)]}; S.st={CT:[(4,U4*unit(W-1)),(5,U5*unit(W-1))]}
    return Q,width,lost
@lru_cache(None)
def mirror_sign(J1,J):
    """factor between the channel operator of the mirror image and the closing operator of the hop across the middle, without (-1)^N"""
    eta=lambda j,m: (-1)**((j-m)//2)/math.sqrt(j+1)
    return nu(J1,J)**2*sum(eta(J1,M+s)*eta(J,M)*tau(1,s,J1,M+s,J,M)*tau(1,s,J,-M,J1,-M-s) for s in (1,-1) for M in ms(J) if abs(M+s)<=J1)
class Half:
    def __init__(S,Q,W,N):
        S.Q=Q; S.W=W; S.n=2*W; S.N=N; S.rng=np.random.default_rng(5); S.L=[None]*(S.n+1); S.R=[None]*(S.n+1); S.L[0]=Env()
    bar=lambda S,r: (S.N-r[0],r[1])
    def mirror(S,L):
        R=Env(); E=L.X.get(CT,{}); G=L.Y.get(CT,{})
        def m(E): return {(S.bar(r),S.bar(r1)): np.ascontiguousarray(x[:,::-1].transpose(1,0,2))*F((-1)**S.bar(r1)[0]*mirror_sign(r[1],r1[1])) for (r1,r),x in E.items()}
        # L.X[(r1,r)] (m_r1,c,m_r): creation from r to r1. mirror: bra bar(r), ket bar(r1)
        R.X={CT:m(G)}; R.Y=R.X if L.Y is L.X else {CT:m(E)}; R.H={S.bar(r):h.T for r,h in L.H.items()}; return R
    def start(S,A,C):
        """A: left-orthonormal tensors of the sites 0..n-1; C: matrices on the middle bond, {r: (m_r, m_bar(r))}"""
        S.A=[{q:np.ascontiguousarray(v,F) for q,v in a.items()} for a in A]; S.C={r:np.ascontiguousarray(c,F) for r,c in C.items()}
        for k in range(S.n): S.L[k+1]=left_env(S.Q[k],S.L[k],S.A[k])
    def middle(S,kry):
        """lowest matrix on the middle bond, with left and right bases that are mirror images"""
        L=S.L[S.n]; R=S.mirror(L); X,Y=L.X[CT],R.X[CT]
        def f(C):
            O={}
            for (r1,r),x in X.items():
                if r in C and (r1,r) in Y:
                    y=Y[r1,r]; nc=x.shape[1]
                    a=(x.reshape(-1,x.shape[2])@C[r]).reshape(len(x),-1)@y.reshape(-1,y.shape[2]); add(O,r1,a)
                    if r1 in C: b=(C[r1]@y.reshape(-1,y.shape[2]).T).reshape(len(x)*nc,-1); add(O,r,x.reshape(-1,x.shape[2]).T@b)
            for r,c in C.items():
                if r in L.H: add(O,r,L.H[r]@c)
                if r in R.H: add(O,r,c@R.H[r])
            return O
        for r in S.dims(S.n):
            if S.bar(r) in S.dims(S.n) and r not in S.C: S.C[r]=np.zeros((S.dims(S.n)[r],S.dims(S.n)[S.bar(r)]),F)
        e,C=lanczos(f,S.C,kry)
        p=sum(float(np.vdot(C[r],C[S.bar(r)].T)) for r in C); s=1. if p>0 else -1.; S.parity=p
        C={r:(c+F(s)*C[S.bar(r)].T)/2 for r,c in C.items()}; x=F(1/math.sqrt(vdot(C,C))); S.C={r:c*x for r,c in C.items()}; return e
    def dims(S,k):
        """multiplets of every sector on bond k"""
        return {r:v.shape[1] for (l,r),v in S.A[k-1].items()} if k else {(0,0):1}
    def size(S,k): d=S.dims(k); return sum(d.values()),sum(v*(j+1) for (n,j),v in d.items())
    def split(S,T,right,D,P=None,p=0):
        """T = orthonormal tensor x matrix. Keeps the D largest singular directions and adds the p strongest of P"""
        i=1 if right else 0; g=grp(T,i); US={}; key=(lambda o,q: (o,q)) if right else (lambda o,q: (q,o)); get=(lambda D_,o,q: D_[o,q]) if right else (lambda D_,o,q: D_[q,o].T)
        for q,oth in g.items():
            oth.sort(); M=np.concatenate([get(T,o,q) for o in oth]); G=(M.T.astype(float)@M.astype(float)) if M.shape[0]>=M.shape[1] else None
            if G is not None: w,v=np.linalg.eigh(G); w=np.sqrt(np.maximum(w[::-1],0)); v=v[:,::-1]
            else: _,w,v=np.linalg.svd(M,full_matrices=False); v=v.T; w=w.astype(float)
            US[q]=(oth,M,w,v)
        a=np.sort(np.concatenate([w for _,M,w,v in US.values()]))[::-1]; cut=max(a[D] if len(a)>D else -1.,1e-6*a[0]); tot=float(np.sum(a**2)); new={}; C={}; kept=0.
        for q,(oth,M,w,v) in US.items():
            m=int(np.sum(w>cut)); kept+=float(np.sum(w[:m]**2))
            if m: u=M@(v[:,:m]/w[:m]).astype(F); u=polish(u); new[q]=(oth,u); C[q]=u.T@M
        S.err=1-kept/tot; ex={}
        if P:
            gp=grp(P,i); cand={}
            for q,oth in gp.items():
                oth.sort(); o0=new[q][0] if q in new else []; al=sorted(set(oth)|set(o0)); dim={o:(get(T,o,q) if key(o,q) in T else get(P,o,q)).shape[0] for o in al}; nc=get(P,oth[0],q).shape[1]
                M=np.concatenate([get(P,o,q) if o in oth else np.zeros((dim[o],nc),F) for o in al]); u0=None
                if q in new:
                    u0=np.zeros((len(M),new[q][1].shape[1]),F); pos={}; x=0
                    for o in al: pos[o]=x; x+=dim[o]
                    x=0
                    for o in o0: u0[pos[o]:pos[o]+dim[o]]=new[q][1][x:x+dim[o]]; x+=dim[o]
                    for _ in (0,1): M=M-u0@(u0.T@M)
                w,v=np.linalg.eigh(M.T.astype(float)@M.astype(float)); w=np.sqrt(np.maximum(w[::-1],0)); cand[q]=(al,dim,u0,M,w,v[:,::-1])
            a=np.sort(np.concatenate([c[4] for c in cand.values()]))[::-1]; cu=max(a[p] if len(a)>p else -1.,1e-3*a[0],1e-9) if len(a) else 1.
            for q,(al,dim,u0,M,w,v) in cand.items():
                m=min(int(np.sum(w>cu)),len(M)-(0 if u0 is None else u0.shape[1]))
                if m>0:
                    x=M@(v[:,:m]/w[:m]).astype(F)
                    if u0 is None: new[q]=(al,polish(x)); ex[q]=m
                    else: x=x-u0@(u0.T@x); x=polish(x); x=x-u0@(u0.T@x); new[q]=(al,np.concatenate([u0,x],1)); C[q]=np.concatenate([C[q],np.zeros((m,C[q].shape[1]),F)])
                elif u0 is not None: new[q]=(al,u0)
        A={}
        for q,(oth,u) in new.items():
            x=0
            for o in oth:
                d=(get(T,o,q) if key(o,q) in T else get(P,o,q)).shape[0]; y=u[x:x+d]; x+=d
                if y.any(): A[key(o,q)]=np.ascontiguousarray(y if right else y.T)
        return A,C,ex
    def fill(S,N,A,side,ex):
        """zero blocks where new sectors and grown bonds allow more"""
        dl={}; dr={}
        for D_ in (A,N):
            for (l,r),v in D_.items(): dl[l]=v.shape[0]; dr[r]=v.shape[1]
        (dr if side else dl).update(ex); have={q[side] for q in N}|set(ex)
        for l in dl:
            for r in nxt(l):
                if r in dr and (l,r) not in N and (r if side else l) in have: N[l,r]=np.zeros((dl[l],dr[r]),F)
    def complement(S,B,right,reach,p):
        """random orthonormal states of a neighbouring site outside the present bond space"""
        O={}; dl={}; dr={}
        for (l,r),v in B.items(): dl[l]=v.shape[0]; dr[r]=v.shape[1]
        have,oth=(dl,dr) if right else (dr,dl); tot=sum(have.values())
        for q in {q for o in oth for q in (prv(o) if right else nxt(o))}:
            if q[1]<0 or q not in reach: continue
            os=[o for o in (nxt(q) if right else prv(q)) if o in oth]; full=sum(oth[o] for o in os); h=have.get(q,0); m=min(full-h,max(2,math.ceil(1.3*p*h/tot)))
            if m<=0: continue
            x=S.rng.normal(size=(full,m)).astype(F)
            if h:
                b=np.concatenate([(B[q,o].T if right else B[o,q]) if ((q,o) if right else (o,q)) in B else np.zeros((oth[o],h),F) for o in os])
                for _ in (0,1): x=x-b@(b.T@x)
            x=polish(np.linalg.qr(x)[0]); a=0
            for o in os: O[(q,o) if right else (o,q)]=np.ascontiguousarray(x[a:a+oth[o]].T if right else x[a:a+oth[o]]); a+=oth[o]
        return O
    def cycle(S,D,p,kry,lo=None,log=None):
        """from the middle to the lower end and back"""
        n=S.n; lo=(3 if S.W>=4 else 1) if lo is None else lo; E=[]; S.R[n]=S.mirror(S.L[n]); old=[S.A[k] for k in range(n)]
        T={(l,r):a@S.C[r] for (l,r),a in S.A[n-1].items() if r in S.C}; err=0.
        for right in (False,True):
            for k in (range(n-1,lo,-1) if not right else range(lo,n)):
                h=Heff(S.Q[k],S.L[k],S.R[k+1],T); e,T=lanczos(h.apply,T,kry); E.append(e); P=None
                if p and not right:
                    B=S.A[k-1]; O=S.complement(B,False,{l for r in {r for _,r in T} for l in prv(r)},p)
                    if O: E1=left_env(S.Q[k-1],S.L[k-1],B,O); ls={q[1] for q in O}; P=Heff(S.Q[k],E1,S.R[k+1],T,{(l,r) for r in {r for _,r in T} for l in prv(r) if l in ls},'L').apply(T)
                elif p and right:
                    reach={r for l in {l for l,_ in T} for r in nxt(l)}
                    if k<n-1:
                        B=S.B[k+1]; O=S.complement(B,True,reach,p)
                        if O: E1=right_env(S.Q[k+1],S.R[k+2],B,O)
                    else:      # the neighbour is the mirror image of this site
                        B=S.last; O=S.complement(B,False,{S.bar(r) for r in reach},p)
                        if O: E1=S.mirror(left_env(S.Q[n-1],S.Lold,B,O)); O={(S.bar(r),S.bar(l)):0 for l,r in O}
                    if O: rs={q[0] for q in O}; P=Heff(S.Q[k],S.L[k],E1,T,{(l,r) for l in {l for l,_ in T} for r in nxt(l) if r in rs},'R').apply(T)
                A,C,ex=S.split(T,right,D,P,p); err=max(err,S.err)
                if not right:
                    if k==n-1: S.last=S.A[k]; S.Lold=S.L[k]; S.B=[None]*n
                    S.B[k]=A; S.R[k]=right_env(S.Q[k],S.R[k+1],A); T={(l,r):v@C[r].T for (l,r),v in S.A[k-1].items() if r in C}; S.fill(T,S.A[k-1],1,ex)
                else:
                    S.A[k]=A; S.L[k+1]=left_env(S.Q[k],S.L[k],A)
                    if k<n-1: T={(l,r):C[l]@v for (l,r),v in S.B[k+1].items() if l in C}; S.fill(T,S.B[k+1],0,ex); S.R[k+1]=None
                x=T if k<n-1 or not right else C; x=1/math.sqrt(vdot(x,x))
                if k<n-1 or not right: T={q:v*F(x) for q,v in T.items()}
        # middle bond: C maps the new left basis to the old right one; express the latter by the new mirror images
        V={(0,0):np.ones((1,1),F)}
        for k in range(n):
            N={}
            for (l,r),a in S.A[k].items():
                if (l,r) in old[k] and l in V: add(N,r,a.T@(V[l]@old[k][l,r]))
            V=N
        S.C={r:c@V[S.bar(r)].T for r,c in C.items() if S.bar(r) in V}
        for r in list(S.C): S.C.setdefault(S.bar(r),np.zeros((S.dims(n)[S.bar(r)],S.dims(n)[r]),F)) if S.bar(r) in S.dims(n) else None
        S.C={r:c for r,c in S.C.items() if r in S.dims(n) and S.bar(r) in S.dims(n)}; S.R=[None]*(n+1); S.maxerr=err
        return min(E),S.middle(8)
def polish(u):
    """nearly orthonormal columns made orthonormal"""
    for _ in (0,1,2): g=u.T@u; u=u@(1.5*np.eye(len(g),dtype=F)-.5*g)
    return u
