
# ============================================ SEARCH (not trusted, single precision) ============================================
# The Hamiltonian of a strip is h + h^T. h holds the strings of site operators whose first charge is positive (and half of the neutral ones), written as a
# matrix-product operator with channels t = (charge, rank). Only the two lower rows are stored; the upper two are their mirror image k -> 31-k.
F=np.float32; O0=(0,0)
nxt=lambda l: [(l[0],l[1]),(l[0]+1,l[1]+1),(l[0]+1,l[1]-1),(l[0]+2,l[1])] if l[1]>0 else [(l[0],0),(l[0]+1,1),(l[0]+2,0)]
prv=lambda r: [(r[0],r[1]),(r[0]-1,r[1]+1),(r[0]-1,r[1]-1),(r[0]-2,r[1])] if r[1]>0 else [(r[0],0),(r[0]-1,1),(r[0]-2,0)]
class Site:
    """op[t0][t1] = [(a,matrix)], or (-1,None) where channels p0 of t0 go on as channels p1 of t1; st[t1] = [(a,row)]: strings that start here; en[t0] = [(a,column)]:
    strings that end here; e: energies of the three multiplets"""
    def __init__(S): S.op={}; S.st={}; S.en={}; S.e=[0.,0.,0.]; S.p0=S.p1=slice(None); S.cut=False; S.memo={}
    def _get(S,key,items,t0,t1,s1,s2,j):
        if key not in S.memo:
            x=None
            for a,M in items:
                f=weight(t0,a,t1,s1,s2,j)
                if abs(f)>1e-12: x=(f if M is None else f*M)+(0 if x is None else x)
            S.memo[key]=x if x is None else np.asarray(x,F)
        return S.memo[key]
    def w(S,t0,t1,s1,s2,j): return S._get((t0,t1,s1,s2,j),S.op[t0][t1],t0,t1,s1,s2,j)
    def wst(S,t1,s1,s2,j): return S._get((None,t1,s1,s2,j),S.st[t1],O0,t1,s1,s2,j)
    def wen(S,t0,s1,s2,j): return S._get((t0,None,s1,s2,j),S.en[t0],t0,O0,s1,s2,j)
class Env:
    """X[t][(b1,b)]: blocks of h, left (m1,channels,m), right (channels,m,m1); Y the same for h^T when bra and ket differ; H[b] the scalar part"""
    def __init__(S): S.X={}; S.H={}; S.Y=S.X
def add(d,k,x):
    if k in d: d[k]+=x
    else: d[k]=x
def left_x(S,X,A,Ab):
    ga,gb=grp(A,1),grp(Ab,0); by={}; N={}; Z={}
    for t0,E in X.items():
        if t0 in S.op or t0 in S.en:
            for l1,l in E:
                if l1 in gb: by.setdefault(l,[]).append((t0,l1))
    for r,ls in ga.items():
        acc={}; end={}
        for l in ls:
            a=A[l,r]; s2=r[0]-l[0]
            for t0,l1 in by.get(l,()):
                m=X[t0][l1,l]; Y=None
                for r1 in gb[l1]:
                    s1=r1[0]-l1[0]; j=(l1[1],l[1],r1[1],r[1]); todo=[(t1,w) for t1 in S.op.get(t0,()) if r1[0]-r[0]==t1[0] for w in (S.w(t0,t1,s1,s2,j),) if w is not None]; e=S.wen(t0,s1,s2,j) if t0 in S.en and r1==r else None
                    if not todo and e is None: continue
                    if Y is None: Y=(m.reshape(-1,m.shape[2])@a).reshape(m.shape[0],m.shape[1],-1)
                    for t1,w in todo: add(acc,(t1,l1,r1),Y[:,S.p0]*w if w.ndim==0 else np.matmul(w.T,Y))
                    if e is not None: add(end,l1,np.tensordot(e,Y,([0],[1])))
        for (t1,l1,r1),z in acc.items():
            b=Ab[l1,r1]; y=(b.T@z.reshape(len(z),-1)).reshape(b.shape[1],z.shape[1],-1); d=N.setdefault(t1,{})
            if S.cut:      # room for the new channel at the end
                if (r1,r) not in d: d[r1,r]=np.zeros((y.shape[0],y.shape[1]+1,y.shape[2]),F)
                d[r1,r][:,:-1]+=y
            else: add(d,(r1,r),y)
        for l1,z in end.items(): add(Z,r,Ab[l1,r].T@z)
    for t1 in S.st:
        for (l,r),a in A.items():
            for r1 in gb.get(l,()):
                if r1[0]-r[0]!=t1[0]: continue
                w=S.wst(t1,r1[0]-l[0],r[0]-l[0],(l[1],l[1],r1[1],r[1]))
                if w is None: continue
                y=Ab[l,r1].T@a; d=N.setdefault(t1,{})
                if (r1,r) not in d: d[r1,r]=np.zeros((y.shape[0],len(w),y.shape[1]),F)
                for c in np.nonzero(w)[0]: d[r1,r][:,c]+=w[c]*y
    return N,Z
def right_x(S,X,B,Bb):
    ga,gb=grp(B,0),grp(Bb,1); by={}; N={}; Z={}; src={}
    for t0 in S.op:
        for t1 in S.op[t0]: src.setdefault(t1,[]).append(t0)
    for t1,E in X.items():
        if t1 in src or t1 in S.st:
            for r1,r in E:
                if r1 in gb: by.setdefault(r,[]).append((t1,r1))
    for l,rs in ga.items():
        for r in rs:
            acc={}; s2=r[0]-l[0]
            for t1,r1 in by.get(r,()):
                m=X[t1][r1,r]
                for l1 in gb[r1]:
                    s1=r1[0]-l1[0]; j=(l1[1],l[1],r1[1],r[1]); b=Bb[l1,r1]; todo=[(t0,w) for t0 in src.get(t1,()) if l1[0]-l[0]==t0[0] for w in (S.w(t0,t1,s1,s2,j),) if w is not None]; e=S.wst(t1,s1,s2,j) if t1 in S.st and l1==l else None
                    if not todo and e is None: continue
                    Y=(m.reshape(-1,m.shape[2])@b.T).reshape(m.shape[0],m.shape[1],-1)
                    for t0,w in todo: add(acc,(t0,l1),Y[S.p1]*w if w.ndim==0 else np.tensordot(w,Y,([1],[0])))
                    if e is not None: add(Z,l,B[l,r]@np.tensordot(e,Y,([0],[0])))
            for (t0,l1),z in acc.items():
                y=np.matmul(B[l,r],z); d=N.setdefault(t0,{})
                if S.cut:      # room for the channel that ends here
                    if (l1,l) not in d: d[l1,l]=np.zeros((y.shape[0]+1,)+y.shape[1:],F)
                    d[l1,l][S.p0]+=y
                else: add(d,(l1,l),y)
    for t0 in S.en:
        for (l,r),a in B.items():
            for l1 in gb.get(r,()):
                if l1[0]-l[0]!=t0[0]: continue
                w=S.wen(t0,r[0]-l1[0],r[0]-l[0],(l1[1],l[1],r[1],r[1]))
                if w is None: continue
                y=a@Bb[l1,r].T; d=N.setdefault(t0,{})
                if (l1,l) not in d: d[l1,l]=np.zeros((len(w),)+y.shape,F)
                for c in np.nonzero(w)[0]: d[l1,l][c]+=w[c]*y
    return N,Z
def left_env(S,L,A,Ab=None):
    N=Env()
    if Ab is None:
        N.X,Z=left_x(S,L.X,A,A); N.Y=N.X; N.H={r:z+z.T for r,z in Z.items()}
        for (l,r),a in A.items():
            x=L.H[l]@a if l in L.H else 0.; e=S.e[r[0]-l[0]]
            if e: x=x+F(e)*a
            if not np.isscalar(x): add(N.H,r,a.T@x)
        return N
    N.X,Z1=left_x(S,L.X,A,Ab); N.Y,Z2=left_x(S,L.X,Ab,A)
    for r,z in Z1.items(): add(N.H,r,z)
    for r,z in Z2.items(): add(N.H,r,z.T.copy())
    for (l,r),a in A.items():
        if (l,r) in Ab and l in L.H: add(N.H,r,Ab[l,r].T@(L.H[l]@a))
    return N
def right_env(S,R,B,Bb=None):
    N=Env()          # scalar part as (ket, bra)
    if Bb is None:
        N.X,Z=right_x(S,R.X,B,B); N.Y=N.X; N.H={l:z+z.T for l,z in Z.items()}
        for (l,r),b in B.items():
            x=b@R.H[r] if r in R.H else 0.; e=S.e[r[0]-l[0]]
            if e: x=x+F(e)*b
            if not np.isscalar(x): add(N.H,l,x@b.T)
        return N
    N.X,Z1=right_x(S,R.X,B,Bb); N.Y,Z2=right_x(S,R.X,Bb,B)
    for l,z in Z1.items(): add(N.H,l,z)
    for l,z in Z2.items(): add(N.H,l,z.T.copy())
    for (l,r),b in B.items():
        if (l,r) in Bb and r in R.H: add(N.H,l,b@R.H[r]@Bb[l,r].T)
    return N
class Heff:
    """effective Hamiltonian of one site between L and R, on the ket blocks kk. kb: bra blocks, if they differ; side: the end where the bra bond differs"""
    def __init__(S,Q,L,R,kk,kb=None,side=None):
        S.L,S.R,S.side,S.e=L,R,side,Q.e; kk=list(kk); S.kb=kb=set(kk if kb is None else kb); S.fw=S.plan(Q,L.X,R.X,kk,kb,False); S.bw=S.plan(Q,L.Y,R.Y,kb,kk,True,None if side or kb!=set(kk) else S.fw)
    def plan(S,Q,LX,RX,low,high,back,same=None):
        """h leads from block (l,r) of low to (l1,r1) of high. For every (l1,r): X_left(l1,l) T(l,r), weights, X_right(r1,r); h^T is the transpose"""
        if same is None:
            jobs={}; ends=[]; starts=[]; lo,hi=grp(low,0),grp(high,0); P0={}; P1={}
            for t0,E in LX.items():
                for l1,l in E:
                    if l not in lo or l1 not in hi: continue
                    for r in lo[l]:
                        for r1 in hi[l1]:
                            j=(l1[1],l[1],r1[1],r[1]); s1,s2=r1[0]-l1[0],r[0]-l[0]
                            for t1 in Q.op.get(t0,()):
                                if r1[0]-r[0]!=t1[0] or (r1,r) not in RX.get(t1,()): continue
                                w=Q.w(t0,t1,s1,s2,j)
                                if w is None: continue
                                a,b=(t0,l1,l),(t1,r1,r); jobs.setdefault((l1,r),[]).append((a,b,w))
                                if a not in P0: P0[a]=np.ascontiguousarray(E[l1,l][:,Q.p0])
                                if b not in P1: P1[b]=np.ascontiguousarray(RX[t1][r1,r][Q.p1])
                            if t0 in Q.en and r1==r and S.side!='R':
                                w=Q.wen(t0,s1,s2,j)
                                if w is not None: ends.append((l1,l,r,np.tensordot(E[l1,l],w,([1],[0]))))
            if S.side!='L':
                for t1 in Q.st:
                    for l,r in low:
                        for r1 in hi.get(l,()):
                            if (r1,r) not in RX.get(t1,()): continue
                            w=Q.wst(t1,r1[0]-l[0],r[0]-l[0],(l[1],l[1],r1[1],r[1]))
                            if w is not None: starts.append((l,r1,r,np.tensordot(w,RX[t1][r1,r],([0],[0]))))
        else: jobs,ends,starts,P0,P1=same; jobs={k:[x for g in v for x in g[1]] for k,v in jobs.items()}
        out={}      # grouped by the matrix that multiplies last
        for k,v in jobs.items(): g={}; [g.setdefault(x[0 if back else 1],[]).append(x) for x in v]; out[k]=list(g.items())
        return out,ends,starts,P0,P1
    def apply(S,T,n=200):
        O={}; jobs,ends,starts,P0,P1=S.fw
        def slot(q,shape):
            if q not in O: O[q]=np.zeros(shape,F)
            return O[q]
        for (l1,r),groups in jobs.items():
            use=sorted({x[0] for _,g in groups for x in g}); m1=P0[use[0]].shape[0]; tgt=[(slot((l1,b[1]),(m1,P1[b].shape[2])),P1[b].reshape(-1,P1[b].shape[2]),g) for b,g in groups]; src=[(a,P0[a],T[a[2],r]) for a in use]; mr=src[0][2].shape[1]
            for i in range(0,m1,n):          # in slices, to keep the intermediate results in the cache
                Y={a:X[i:i+n].reshape(-1,X.shape[2])@t for a,X,t in src}; k=min(n,m1-i)
                for o,X,g in tgt:
                    Z=None
                    for a,_,w in g:
                        y=Y[a]*w if w.ndim==0 else np.matmul(w.T,Y[a].reshape(k,-1,mr))
                        if Z is None: Z=y
                        else: Z+=y
                    o[i:i+n]+=Z.reshape(k,-1)@X
        for l1,l,r,m in ends: add(O,(l1,r),m@T[l,r])
        for l,r1,r,m in starts: add(O,(l,r1),T[l,r]@m)
        jobs,ends,starts,P0,P1=S.bw
        for (l1,r),groups in jobs.items():
            use=sorted({x[1] for _,g in groups for x in g}); src=[(b,P1[b].reshape(-1,P1[b].shape[2]).T,T[l1,b[1]]) for b in use]; m1=len(src[0][2]); mr=P1[use[0]].shape[1]; tgt=[(slot((a[2],r),(P0[a].shape[2],mr)),P0[a],g) for a,g in groups]
            for i in range(0,m1,n):
                Y={b:t[i:i+n]@X for b,X,t in src}; k=min(n,m1-i)
                for o,X,g in tgt:
                    Z=None
                    for _,b,w in g:
                        y=Y[b]*w if w.ndim==0 else np.matmul(w,Y[b].reshape(k,-1,mr))
                        if Z is None: Z=y
                        else: Z+=y
                    o+=X[i:i+n].reshape(-1,X.shape[2]).T@Z.reshape(-1,mr)
        for l1,l,r,m in ends: add(O,(l,r),m.T@T[l1,r])
        for l,r1,r,m in starts: add(O,(l,r),T[l,r1]@m.T)
        for (l,r),t in T.items():
            if (l,r) not in S.kb: continue
            if S.side!='R' and l in S.L.H: add(O,(l,r),S.L.H[l]@t)
            if S.side!='L' and r in S.R.H: add(O,(l,r),t@S.R.H[r])
            e=S.e[r[0]-l[0]]
            if e and S.side is None: add(O,(l,r),F(e)*t)
        return O
def vdot(a,b): return float(sum(np.vdot(a[k],b[k]).astype(float) for k in a if k in b))
def lanczos(f,x,k,gaps=None,key=None):
    """Lowest vector of f in the space of x, f x, ... with k vectors. For k = 1: a step along the residual that saves the second product, for the level spacing found
    earlier on this site, times a factor `mu` that is corrected from site to site with the energy the last step has reached"""
    n=math.sqrt(vdot(x,x)); V=[{q:m/F(n) for q,m in x.items()}]; T=np.zeros((k,k))
    for i in range(k):
        w=f(V[i])
        for q in V[i]:
            if q not in w: w[q]=np.zeros_like(V[i][q])
        T[i,i]=vdot(V[i],w)
        if i==0 and gaps is not None and 'last' in gaps: e0,b,g0,g=gaps.pop('last'); gaps['mu']=min(max((2*g+(T[0,0]-e0)*(g/b)**2)/g0,1.),1.5)
        if i==k-1 and k>1: break
        for _ in (0,1):
            for v in V:
                c=F(vdot(v,w))
                for q in w: w[q]-=c*v[q] if q in v else 0
        b=math.sqrt(vdot(w,w))
        if b<1e-6: k=i+1; break
        V.append({q:m/F(b) for q,m in w.items()})
        if k==1: g=gaps[key]*gaps.get('mu',1.); gaps['last']=(T[0,0],b,gaps[key],g); T=np.array([[T[0,0],b],[b,T[0,0]+g]]); k=2; break
        T[i,i+1]=T[i+1,i]=b
    else: k=len(V)
    if gaps is not None and k>1 and 'last' not in gaps: gaps[key]=T[1,1]-T[0,0]
    e,c=np.linalg.eigh(T[:k,:k]); c=c[:,0]; return float(e[0]),{q:sum(F(x)*v[q] for x,v in zip(c,V)) for q in V[0]}
def strip_hamiltonian(strings,cut):
    """sites 0..2W-1 of h: `strings` {((site,a,rank),...): coefficient} is everything that touches row zero; a string that reaches row one ends there with an
    annihilator. Singular values below `cut` are dropped. Rows one and two have the plain hopping and repulsion."""
    Q=[Site() for _ in range(2*W)]; first=[{} for _ in range(W)]
    for key,c in strings.items():
        if len(key)==1: s,a,_=key[0]; Q[s].e[a]+=c/math.sqrt(JS[a]+1); continue
        q=0
        for s,a,_ in key:
            q+=OPS[a][0]-OPS[a][1]
            if q: break
        if key[-1][0]>=W: q=OPS[key[-1][1]][1]-OPS[key[-1][1]][0]
        if q>=0: first[key[0][0]][key]=c if q>0 else c/2
    V={}
    for k in range(W):
        op={}; st={}; en={}; rows={}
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
            if k==W-1: u=np.stack([M[:,cols[((W+x,6,0),)]]/D6 for x in range(W)],1)      # one channel for every site of row one
            else:
                u,s,v=np.linalg.svd(M,full_matrices=False); nk=int(np.sum(s>max(cut,1e-12*s[0])))
                if nk==0: continue
                V[t1]=(cols,s[:nk,None]*v[:nk]); u=u[:,:nk]
            for (kind,t0,a),(x,y) in off.items():
                if kind=='start': st.setdefault(t1,[]).append((a,u[x]))
                else: op.setdefault(t0,{}).setdefault(t1,[]).append((a,u[x:y]))
        Q[k].op=op; Q[k].st=st; Q[k].en={t0:list(d.items()) for t0,d in en.items()}
    unit=lambda i: np.eye(W)[i]
    for x in range(W):          # channel i: a creator on the i-th of the last W sites
        S=Q[W+x]; S.cut=True; S.p0=slice(1,None); S.p1=slice(0,W-1); S.op={CT:{CT:[(-1,None)]}}; S.e=[0.,0.,8.]; c=unit(0)+(unit(W-1) if x else 0)+(unit(1) if x==W-1 and W>2 else 0)
        S.en={CT:[(6,D6*c),(7,D7*c)]}; S.st={CT:[(4,C4*unit(W-1)),(5,C5*unit(W-1))]}
    return Q
@lru_cache(None)
def mirror_sign(J1,J):
    """factor between the reduced blocks of the annihilator on the mirror image and those of the creator, without (-1)^N"""
    eta=lambda j,m: (-1)**((j-m)//2)/math.sqrt(j+1)
    return nu(J1,J)**2*sum(eta(J1,M+s)*eta(J,M)*tau(1,s,J1,M+s,J,M)*tau(1,s,J,-M,J1,-M-s) for s in (1,-1) for M in ms(J) if abs(M+s)<=J1)
def polish(x):
    """nearly orthonormal columns made orthonormal"""
    for _ in (0,1,2): g=x.T@x; x=x@(1.5*np.eye(len(g),dtype=F)-.5*g)
    return x
class Half:
    """A: left-orthonormal tensors of the sites 0..2W-1; C: matrices on the middle bond, C[r] joins sector r with the mirror image of sector bar(r)"""
    def __init__(S,Q,N): S.Q=Q; S.n=2*W; S.N=N; S.rng=np.random.default_rng(5); S.gaps={}
    bar=lambda S,r: (S.N-r[0],r[1])
    def start(S,A,C):
        S.A=[{q:np.ascontiguousarray(v,F) for q,v in a.items()} for a in A]; S.C={r:np.ascontiguousarray(c,F) for r,c in C.items()}; S.L=[Env()]
        for k in range(S.n): S.L.append(left_env(S.Q[k],S.L[k],S.A[k]))
    def mirror(S,L):
        """right environment of the middle bond"""
        def m(E): return {(S.bar(r),S.bar(r1)): np.ascontiguousarray(x[:,::-1].transpose(1,0,2))*F((-1)**S.bar(r1)[0]*mirror_sign(r[1],r1[1])) for (r1,r),x in E.items()}
        R=Env(); R.X={CT:m(L.Y.get(CT,{}))}; R.Y=R.X if L.Y is L.X else {CT:m(L.X.get(CT,{}))}; R.H={S.bar(r):h.T for r,h in L.H.items()}; return R
    def middle(S,kry):
        """lowest matrices C for the present bases"""
        L=S.L[S.n]; R=S.mirror(L); X,Y=L.X[CT],R.X[CT]
        def f(C):
            O={}
            for (r1,r),x in X.items():
                if r in C and (r1,r) in Y:
                    y=Y[r1,r]; add(O,r1,(x.reshape(-1,x.shape[2])@C[r]).reshape(len(x),-1)@y.reshape(-1,y.shape[2]))
                    if r1 in C: add(O,r,x.reshape(-1,x.shape[2]).T@(C[r1]@y.reshape(-1,y.shape[2]).T).reshape(len(x)*x.shape[1],-1))
            for r,c in C.items():
                if r in L.H: add(O,r,L.H[r]@c)
                if r in R.H: add(O,r,c@R.H[r])
            return O
        d=S.dims(S.n)
        for r in d:
            if S.bar(r) in d and r not in S.C: S.C[r]=np.zeros((d[r],d[S.bar(r)]),F)
        e,C=lanczos(f,S.C,kry); s=1. if sum(float(np.vdot(C[r],C[S.bar(r)].T)) for r in C)>0 else -1.
        C={r:(c+F(s)*C[S.bar(r)].T)/2 for r,c in C.items()}; x=F(1/math.sqrt(vdot(C,C))); S.C={r:c*x for r,c in C.items()}; return e
    def dims(S,k): return {r:v.shape[1] for (l,r),v in S.A[k-1].items()} if k else {(0,0):1}
    def size(S,k): d=S.dims(k); return sum(d.values()),sum(v*(j+1) for (_,j),v in d.items())
    def split(S,T,right,D,P=None,p=0):
        """T = orthonormal tensor times matrix. Keeps the D largest singular directions and adds the p strongest ones of P"""
        i=1 if right else 0; key=(lambda o,q: (o,q)) if right else (lambda o,q: (q,o)); get=(lambda X,o,q: X[o,q]) if right else (lambda X,o,q: X[q,o].T); US={}; new={}; C={}; ex={}; A={}
        for q,oth in grp(T,i).items():
            oth.sort(); M=np.concatenate([get(T,o,q) for o in oth])
            if M.shape[0]>=M.shape[1]: w,v=np.linalg.eigh(M.T.astype(float)@M.astype(float)); w=np.sqrt(np.maximum(w[::-1],0)); v=v[:,::-1]
            else: _,w,v=np.linalg.svd(M,full_matrices=False); v=v.T; w=w.astype(float)
            US[q]=(oth,M,w,v)
        a=np.sort(np.concatenate([w for _,M,w,v in US.values()]))[::-1]; cut=max(a[D] if len(a)>D else -1.,1e-6*a[0]); kept=0.
        for q,(oth,M,w,v) in US.items():
            m=int(np.sum(w>cut)); kept+=float(np.sum(w[:m]**2))
            if m: x=polish(M@(v[:,:m]/w[:m]).astype(F)); new[q]=(oth,x); C[q]=x.T@M
        S.lost=1-kept/float(np.sum(a**2)); US.clear(); dim=lambda o,q: (get(T,o,q) if key(o,q) in T else get(P,o,q)).shape[0]
        if P:
            cand={}
            for q,oth in grp(P,i).items():
                oth.sort(); o0=new[q][0] if q in new else []; al=sorted(set(oth)|set(o0)); nc=get(P,oth[0],q).shape[1]; M=np.concatenate([get(P,o,q) if o in oth else np.zeros((dim(o,q),nc),F) for o in al]); u0=None
                if q in new:
                    u0=np.zeros((len(M),new[q][1].shape[1]),F); pos={}; x=0
                    for o in al: pos[o]=x; x+=dim(o,q)
                    x=0
                    for o in o0: d=dim(o,q); u0[pos[o]:pos[o]+d]=new[q][1][x:x+d]; x+=d
                    for _ in (0,1): M=M-u0@(u0.T@M)
                w,v=np.linalg.eigh(M.T.astype(float)@M.astype(float)); cand[q]=(al,u0,M,np.sqrt(np.maximum(w[::-1],0)),v[:,::-1])
            a=np.sort(np.concatenate([c[3] for c in cand.values()]))[::-1]; cu=max(a[p] if len(a)>p else -1.,1e-3*a[0],1e-9)
            for q,(al,u0,M,w,v) in cand.items():
                m=min(int(np.sum(w>cu)),len(M)-(0 if u0 is None else u0.shape[1]))
                if m>0:
                    x=M@(v[:,:m]/w[:m]).astype(F)
                    if u0 is None: new[q]=(al,polish(x)); ex[q]=m
                    else: x=x-u0@(u0.T@x); x=polish(x); x=x-u0@(u0.T@x); new[q]=(al,np.concatenate([u0,x],1)); C[q]=np.concatenate([C[q],np.zeros((m,C[q].shape[1]),F)])
                elif u0 is not None: new[q]=(al,u0)
        for q,(oth,x) in new.items():
            a=0
            for o in oth:
                d=dim(o,q); y=x[a:a+d]; a+=d
                if y.any(): A[key(o,q)]=np.ascontiguousarray(y if right else y.T)
        return A,C,ex
    def fill(S,N,A,side,ex):
        """zero blocks where new sectors allow more"""
        dl={}; dr={}
        for X in (A,N):
            for (l,r),v in X.items(): dl[l],dr[r]=v.shape
        (dr if side else dl).update(ex); have={q[side] for q in N}|set(ex)
        for l in dl:
            for r in nxt(l):
                if r in dr and (l,r) not in N and (r if side else l) in have: N[l,r]=np.zeros((dl[l],dr[r]),F)
    def complement(S,B,right,reach,p):
        """random orthonormal states of a neighbouring site outside the present bond space"""
        O={}; dl={}; dr={}
        for (l,r),v in B.items(): dl[l],dr[r]=v.shape
        have,oth=(dl,dr) if right else (dr,dl); tot=sum(have.values())
        for q in sorted({q for o in oth for q in (prv(o) if right else nxt(o))}):
            if q[1]<0 or q not in reach: continue
            os_=[o for o in (nxt(q) if right else prv(q)) if o in oth]; full=sum(oth[o] for o in os_); h=have.get(q,0); m=min(full-h,max(2,math.ceil(1.3*p*h/tot)))
            if m<=0: continue
            x=S.rng.normal(size=(full,m)).astype(F)
            if h:
                b=np.concatenate([(B[q,o].T if right else B[o,q]) if ((q,o) if right else (o,q)) in B else np.zeros((oth[o],h),F) for o in os_])
                for _ in (0,1): x=x-b@(b.T@x)
            x=polish(np.linalg.qr(x)[0]); a=0
            for o in os_: O[(q,o) if right else (o,q)]=np.ascontiguousarray(x[a:a+oth[o]].T if right else x[a:a+oth[o]]); a+=oth[o]
        return O
    def cycle(S,D,p,kry,lo=3):
        """one sweep from the middle down to site lo and back; environments are dropped as soon as they are not needed"""
        n=S.n; lo=min(lo,n-3); L=S.L; Q=S.Q; S.gaps.pop('last',None); S.gaps['mu']=1.2; R=[None]*(n+1); R[n]=S.mirror(L[n]); L[n]=None; B=[None]*n; E=[]; unit=lambda T: {q:v*F(1/math.sqrt(vdot(T,T))) for q,v in T.items()}; S.maxlost=0.
        T=unit({(l,r):a@S.C[r] for (l,r),a in S.A[n-1].items() if r in S.C})
        for k in range(n-1,lo,-1):
            e,T=lanczos(Heff(Q[k],L[k],R[k+1],T).apply,T,kry,S.gaps,(k,0)); E.append(e); P=None; ls={l for r in {r for _,r in T} for l in prv(r)}; O=S.complement(S.A[k-1],False,ls,p) if p else {}
            if O: new={q[1] for q in O}; P=Heff(Q[k],left_env(Q[k-1],L[k-1],S.A[k-1],O),R[k+1],T,{(l,r) for r in {r for _,r in T} for l in prv(r) if l in new},'L').apply(T)
            B[k],C,ex=S.split(T,False,D,P,p); S.maxlost=max(S.maxlost,S.lost); R[k]=right_env(Q[k],R[k+1],B[k]); T={(l,r):v@C[r].T for (l,r),v in S.A[k-1].items() if r in C}; S.fill(T,S.A[k-1],1,ex); T=unit(T)
            if k<n-1: L[k]=None
        old=None; V={r:np.eye(m,dtype=F) for r,m in S.dims(lo).items()}      # V: overlap of the new and the old bond states
        for k in range(lo,n):
            e,T=lanczos(Heff(Q[k],L[k],R[k+1],T).apply,T,kry,S.gaps,(k,1)); E.append(e); P=None; rs={r for l in {l for l,_ in T} for r in nxt(l)}; O={}
            if p and k<n-1:
                O=S.complement(B[k+1],True,rs,p)
                if O: X=right_env(Q[k+1],R[k+2],B[k+1],O)
            elif p:          # the neighbour is the mirror image of this site; the middle bond grows to its full size at once
                p=max(p,D-sum(S.dims(n).values())); O=S.complement(S.A[k],False,{S.bar(r) for r in rs},p)
                if O: X=S.mirror(left_env(Q[k],old,S.A[k],O)); O={(S.bar(r),S.bar(l)):0 for l,r in O}
            if O: new={q[0] for q in O}; P=Heff(Q[k],L[k],X,T,{(l,r) for l in {l for l,_ in T} for r in nxt(l) if r in new},'R').apply(T); X=None
            A,C,ex=S.split(T,True,D,P,p); S.maxlost=max(S.maxlost,S.lost); N={}
            for (l,r),a in A.items():
                if (l,r) in S.A[k] and l in V: add(N,r,a.T@(V[l]@S.A[k][l,r]))
            V=N; S.A[k]=A
            if k==n-2: old=L[n-1]
            L[k+1]=left_env(Q[k],L[k],A); R[k+1]=None
            if k<n-1: T={(l,r):C[l]@v for (l,r),v in B[k+1].items() if l in C}; S.fill(T,B[k+1],0,ex); T=unit(T); B[k+1]=None
        d=S.dims(n); S.C={r:c@V[S.bar(r)].T for r,c in C.items() if S.bar(r) in V}          # C joined the new states with the mirror images of the old ones
        for r in list(S.C):
            if S.bar(r) in d: S.C.setdefault(S.bar(r),np.zeros((d[S.bar(r)],d[r]),F))
        S.C={r:c for r,c in S.C.items() if r in d and S.bar(r) in d}; return min(E),S.middle(8)
