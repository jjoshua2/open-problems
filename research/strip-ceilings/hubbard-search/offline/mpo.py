"""Matrix-product states with SU(2) x U(1) symmetry for a Hamiltonian made of arbitrary symmetric few-site terms.
A term is (sites, {path: coefficient}), path = ((a1,K1),(a2,K2),...) as in dens.py: site operators T_a coupled one after another."""
from dens import *
import dens
F=np.float32
class Mpo:
    """channels per bond, by (q,K); built from left to right with a truncated singular value decomposition at every bond"""
    def __init__(S,n,terms,cut=1e-9):
        S.n=n; T={}
        for sites,co in terms:
            for p,c in co.items():
                if abs(c)>1e-13: key=tuple((s,a,K) for s,(a,K) in zip(sites,p)); T[key]=T.get(key,0.)+c
        first=[{} for _ in range(n)]
        for key,c in T.items(): first[key[0][0]][key]=c
        # Wpass[t] (nc,nc'), Wop[t,t2] = [(a,matrix)], Wstart[a] = {t2: row}, Wend[a] = {t: column}, loc[a]
        S.Wpass=[]; S.Wop=[]; S.Wstart=[]; S.Wend=[]; S.loc=[]; V={}; S.nc=[{}]; S.lost=0.
        for k in range(n):
            ps={}; op={}; st={}; en={}; lo={}; rows={}      # rows[t1] = {(kind,t0,a): {right string: column vector}}
            for t0,(R,v) in V.items():
                for r,i in R.items():
                    if r[0][0]==k:
                        _,a,K2=r[0]
                        if len(r)==1: en.setdefault(a,{})[t0]=v[:,i]
                        else: rows.setdefault((t0[0]+QOP[a],K2),{}).setdefault(('op',t0,a),{})[r[1:]]=v[:,i]
                    else: rows.setdefault(t0,{}).setdefault(('pass',t0,None),{})[r]=v[:,i]
            for key,c in first[k].items():
                _,a,K=key[0]
                if len(key)==1: lo[a]=lo.get(a,0.)+c
                else: rows.setdefault((QOP[a],K),{}).setdefault(('start',None,a),{})[key[1:]]=np.array([c])
            V={}
            for t1,bl in rows.items():
                cols={r:i for i,r in enumerate(sorted({r for d in bl.values() for r in d}))}; off={}; m=0
                for b,d in bl.items(): x=len(next(iter(d.values()))); off[b]=(m,m+x); m+=x
                M=np.zeros((m,len(cols)))
                for b,d in bl.items():
                    for r,x in d.items(): M[off[b][0]:off[b][1],cols[r]]=x
                u,s,v=np.linalg.svd(M,full_matrices=False); nk=int(np.sum(s>max(cut,1e-12*s[0]))); S.lost+=float(np.sum(s[nk:]**2))
                if nk==0: continue
                V[t1]=(cols,s[:nk,None]*v[:nk])
                for (kind,t0,a),(x,y) in off.items():
                    w=u[x:y,:nk]
                    if kind=='pass': ps[t0]=w
                    elif kind=='op': op.setdefault((t0,t1),[]).append((a,w))
                    else: st.setdefault(a,{})[t1]=w[0]
            S.nc.append({t:v.shape[0] for t,(R,v) in V.items()})
            S.Wpass.append(ps); S.Wop.append(op); S.Wstart.append(st); S.Wend.append(en); S.loc.append(lo)
        assert not V
    def width(S): return [sum(d.values()) for d in S.nc]
SGN=lambda q,s: (-1)**(q*s)
class E2:
    """environment: X[t][(l1,l)] = (m1,nc,m) on the left, (nc,m,m1) on the right; H[l]"""
    def __init__(S): S.X={}; S.H={}
def loc_diag(H,k):
    """energy of the three site multiplets from single-site scalars"""
    return [H.loc[k].get(s,0.)*(1/math.sqrt(JS[s]+1)) for s in (0,1,2)]
def eleft(H,k,L,A,Ab=None):
    Ab=A if Ab is None else Ab; same=Ab is A; N=E2(); g=group(A,0); gb=group(Ab,0)
    def add(d,key,x):
        if key in d: d[key]+=x
        else: d[key]=x
    ps,op,st,en=H.Wpass[k],H.Wop[k],H.Wstart[k],H.Wend[k]; lo=loc_diag(H,k); tgt={}
    for t in ps: tgt.setdefault(t,[]).append(t)
    for (t0,t1) in op: tgt.setdefault(t0,[]).append(t1)
    ends={}
    for a,d in en.items():
        for t,c in d.items(): ends.setdefault(t,[]).append((a,c.astype(F)))
    for t,E in L.X.items():
        q,K=t; todo=set(tgt.get(t,()))
        if not todo and t not in ends: continue
        for (l1,l),m in E.items():
            if l not in g or l1 not in gb: continue
            for r in g[l]:
                a0=A[l,r]; s2=r[0]-l[0]; Y=None; J=None
                for r1 in gb[l1]:
                    s1=r1[0]-l1[0]; b=Ab[l1,r1]
                    for t1 in todo:
                        if r1[0]-r[0]!=t1[0] or not abs(r1[1]-r[1])<=t1[1]<=r1[1]+r[1]: continue
                        w=None
                        if t1==t and s1==s2 and t in ps:
                            c=Wp(K,s1,l1[1],l[1],r1[1],r[1])*SGN(q,s1)
                            if abs(c)>1e-12: w=c*ps[t]
                        for a,mat in op.get((t,t1),()):
                            o=OPS[a]
                            if o[0]==s1 and o[1]==s2:
                                c=Wg(K,s1,s2,o[2],t1[1],l1[1],l[1],r1[1],r[1])
                                if abs(c)>1e-12: w=c*mat if w is None else w+c*mat
                        if w is None: continue
                        if Y is None: Y=(m.reshape(-1,m.shape[2])@a0).reshape(m.shape[0],m.shape[1],-1)
                        Z=np.matmul(w.T.astype(F),Y); y=(b.T@Z.reshape(len(b),-1)).reshape(b.shape[1],Z.shape[1],-1)
                        add(N.X.setdefault(t1,{}),(r1,r),y)
                    if r1==r and t in ends:
                        for a,c in ends[t]:
                            o=OPS[a]
                            if o[0]==s1 and o[1]==s2:
                                w=Wg(K,s1,s2,o[2],0,l1[1],l[1],r1[1],r[1])
                                if abs(w)>1e-12: add(N.H,r,F(w)*(b.T@(np.tensordot(m,c,([1],[0]))@a0)))
    for a,d in st.items():
        s1,s2,k2=OPS[a]
        for (l,r),a0 in A.items():
            if r[0]-l[0]!=s2: continue
            for r1 in gb.get(l,()):
                if r1[0]-l[0]!=s1: continue
                w=Wg(0,s1,s2,k2,k2,l[1],l[1],r1[1],r[1])
                if abs(w)<1e-12: continue
                y=F(w)*(Ab[l,r1].T@a0)
                for t1,row in d.items(): add(N.X.setdefault(t1,{}),(r1,r),y[:,None,:]*row.astype(F)[None,:,None])
    for (l,r),a0 in A.items():
        if (l,r) not in Ab: continue
        x=None; u=lo[r[0]-l[0]]
        if l in L.H: x=L.H[l]@a0
        if u and same: x=F(u)*a0+(0 if x is None else x)
        if x is not None: add(N.H,r,Ab[l,r].T@x)
    return N
def eright(H,k,R,B,Bb=None):
    Bb=B if Bb is None else Bb; same=Bb is B; N=E2(); g=group(B,1); gb=group(Bb,1)
    def add(d,key,x):
        if key in d: d[key]+=x
        else: d[key]=x
    ps,op,st,en=H.Wpass[k],H.Wop[k],H.Wstart[k],H.Wend[k]; lo=loc_diag(H,k); src={}
    for t in ps: src.setdefault(t,[]).append(t)
    for (t0,t1) in op: src.setdefault(t1,[]).append(t0)
    sts={}
    for a,d in st.items():
        for t,c in d.items(): sts.setdefault(t,[]).append((a,c.astype(F)))
    for t,E in R.X.items():
        todo=set(src.get(t,()))
        if not todo and t not in sts: continue
        for (r1,r),m in E.items():       # (nc,m_r,m_r1)
            if r not in g or r1 not in gb: continue
            for l1 in gb[r1]:
                b=Bb[l1,r1]; s1=r1[0]-l1[0]; Y=None
                for l in g[r]:
                    s2=r[0]-l[0]; a0=B[l,r]
                    for t0 in todo:
                        if l1[0]-l[0]!=t0[0] or not abs(l1[1]-l[1])<=t0[1]<=l1[1]+l[1]: continue
                        w=None
                        if t0==t and s1==s2 and t in ps:
                            c=Wp(t[1],s1,l1[1],l[1],r1[1],r[1])*SGN(t[0],s1)
                            if abs(c)>1e-12: w=c*ps[t]
                        for a,mat in op.get((t0,t),()):
                            o=OPS[a]
                            if o[0]==s1 and o[1]==s2:
                                c=Wg(t0[1],s1,s2,o[2],t[1],l1[1],l[1],r1[1],r[1])
                                if abs(c)>1e-12: w=c*mat if w is None else w+c*mat
                        if w is None: continue
                        if Y is None: Y=np.matmul(m,b.T)                # (nc,m_r,m_l1)
                        Z=np.tensordot(w.astype(F),Y,([1],[0]))        # (nc0,m_r,m_l1)
                        add(N.X.setdefault(t0,{}),(l1,l),np.matmul(a0,Z))
                    if l1==l and t in sts:
                        for a,c in sts[t]:
                            o=OPS[a]
                            if o[0]==s1 and o[1]==s2:
                                w=Wg(0,s1,s2,o[2],t[1],l1[1],l[1],r1[1],r[1])
                                if abs(w)>1e-12: add(N.H,l,F(w)*(a0@np.tensordot(c,m,([0],[0]))@b.T))      # (ket,bra)
    for a,d in en.items():
        s1,s2,k2=OPS[a]
        for (l,r),a0 in B.items():
            if r[0]-l[0]!=s2: continue
            for l1 in gb.get(r,()):
                if r[0]-l1[0]!=s1: continue
                w=Wg(k2,s1,s2,k2,0,l1[1],l[1],r[1],r[1])
                if abs(w)<1e-12: continue
                y=F(w)*(a0@Bb[l1,r].T)
                for t0,col in d.items(): add(N.X.setdefault(t0,{}),(l1,l),y[None,:,:]*col.astype(F)[:,None,None])
    for (l,r),a0 in B.items():
        if (l,r) not in Bb: continue
        x=None; u=lo[r[0]-l[0]]
        if r in R.H: x=a0@R.H[r]
        if u and same: x=F(u)*a0+(0 if x is None else x)
        if x is not None: add(N.H,l,x@Bb[l,r].T)
    return N
class Heff2:
    """one-site problem. bra bonds may differ on one side (sketch): then identity on that side does not connect."""
    def __init__(S,H,k,L,R,kk,kb=None,side=None):
        S.k=k; S.L=L; S.R=R; kk=list(kk); S.kb=kb=set(kk if kb is None else kb); S.sideL=side!='L'; S.sideR=side!='R'; S.lo=loc_diag(H,k)
        ps,op,st,en=H.Wpass[k],H.Wop[k],H.Wstart[k],H.Wend[k]; by={}
        S.Le={}; S.Rs={}
        if S.sideR:
            for a,d in en.items():
                for t,c in d.items():
                    for key,m in L.X.get(t,{}).items(): x=np.tensordot(m,c.astype(F),([1],[0])); S.Le[a,key]=S.Le[a,key]+x if (a,key) in S.Le else x
        if S.sideL:
            for a,d in st.items():
                for t,c in d.items():
                    for key,m in R.X.get(t,{}).items(): x=np.tensordot(c.astype(F),m,([0],[0])); S.Rs[a,key]=S.Rs[a,key]+x if (a,key) in S.Rs else x      # (m_r,m_r1)
        gb={}
        for (l1,r1) in kb: gb.setdefault(l1,[]).append(r1)
        trans=[(t,t,None) for t in ps]+[(t0,t1,x) for (t0,t1),x in op.items()]; bytr={}
        for t0,t1,x in trans: bytr.setdefault(t0,{}).setdefault(t1,[]).append(x)
        # plan: for every ket block and right target group
        S.plan=[]
        S.LX={t:{q:m.reshape(-1,m.shape[2]) for q,m in E.items()} for t,E in L.X.items()}; S.RX={t:{q:m.reshape(-1,m.shape[2]) for q,m in E.items()} for t,E in R.X.items()}
        adjL={}
        for t,E in L.X.items():
            for (l1,l) in E: adjL.setdefault(l,[]).append((t,l1))
        for (l,r) in kk:
            s2=r[0]-l[0]; jobs={}
            for t0,l1 in adjL.get(l,()):
                if l1 not in gb or t0 not in bytr: continue
                for r1 in gb[l1]:
                    s1=r1[0]-l1[0]
                    for t1,xs in bytr[t0].items():
                        if r1[0]-r[0]!=t1[0] or t1 not in R.X or (r1,r) not in R.X[t1]: continue
                        w=None
                        for x in xs:
                            if x is None:
                                if s1==s2:
                                    c=Wp(t0[1],s1,l1[1],l[1],r1[1],r[1])*SGN(t0[0],s1)
                                    if abs(c)>1e-12: w=c*ps[t0] if w is None else w+c*ps[t0]
                            else:
                                for a,mat in x:
                                    o=OPS[a]
                                    if o[0]==s1 and o[1]==s2:
                                        c=Wg(t0[1],s1,s2,o[2],t1[1],l1[1],l[1],r1[1],r[1])
                                        if abs(c)>1e-12: w=c*mat if w is None else w+c*mat
                        if w is not None: jobs.setdefault((l1,r1,t1),[]).append((t0,w.T.astype(F)))
            ends=[(l1,r,F(Wg(OPS[a][2],s1,s2,OPS[a][2],0,l1[1],l[1],r[1],r[1])),a) for (a,(l1,l0)) in S.Le if l0==l and OPS[a][1]==s2 and (l1,r) in kb for s1 in (OPS[a][0],) if r[0]-l1[0]==s1] if S.sideR else []
            sts=[(l,r1,F(Wg(0,OPS[a][0],s2,OPS[a][2],OPS[a][2],l[1],l[1],r1[1],r[1])),a) for (a,(r1,r0)) in S.Rs if r0==r and OPS[a][1]==s2 and (l,r1) in kb and r1[0]-l[0]==OPS[a][0]] if S.sideL else []
            S.plan.append(((l,r),jobs,[e for e in ends if abs(e[2])>1e-12],[e for e in sts if abs(e[2])>1e-12]))
        S.scalar=S.sideL and S.sideR
    def apply(S,T):
        O={}
        def add(key,x):
            if key in O: O[key]+=x
            else: O[key]=x
        for (l,r),jobs,ends,sts in S.plan:
            t=T[l,r]; mr=t.shape[1]; Y={}
            for (l1,r1,t1),src in jobs.items():
                Z=None
                for t0,w in src:
                    y=Y.get((t0,l1))
                    if y is None: x=S.LX[t0][l1,l]@t; y=Y[t0,l1]=x.reshape(-1,w.shape[1],mr)
                    if w.shape==(1,1): z=y*w[0,0]
                    else: z=np.matmul(w,y)
                    Z=z if Z is None else Z+z
                add((l1,r1),Z.reshape(len(Z),-1)@S.RX[t1][r1,r])
            for l1,r1,w,a in ends: add((l1,r1),w*(S.Le[a,(l1,l)]@t))
            for l1,r1,w,a in sts: add((l1,r1),w*(t@S.Rs[a,(r1,r)]))
            if (l,r) in S.kb:
                u=S.lo[r[0]-l[0]]
                if u and S.scalar: add((l,r),F(u)*t)
                if S.sideR and l in S.L.H: add((l,r),S.L.H[l]@t)
                if S.sideL and r in S.R.H: add((l,r),t@S.R.H[r])
        return O
class MState(State):
    """State with a general Mpo; same sweeps"""
    def setup(S,H):
        S.H=H; n=H.n; S.L=[None]*(n+1); S.R=[None]*(n+1); S.L[0]=E2(); S.R[n]=E2(); assert S.c==0
        for k in range(n-1,0,-1): S.R[k]=eright(H,k,S.R[k+1],S.A[k])
    def shift_left(S,k,D,p,P=None):
        A,C,ex=S.split(k,False,D,P,p); S.A[k]=A; T=S.A[k-1]; N={}
        for (l,r),v in T.items():
            if r in C: N[l,r]=v@C[r].T
        S.fill(N,k-1,1,ex); S.A[k-1]=N; S.R[k]=eright(S.H,k,S.R[k+1],A)
    def shift_right(S,k,D,p,P=None):
        A,C,ex=S.split(k,True,D,P,p); S.A[k]=A; T=S.A[k+1]; N={}
        for (l,r),v in T.items():
            if l in C: N[l,r]=C[l]@v
        S.fill(N,k+1,0,ex); S.A[k+1]=N; S.L[k+1]=eleft(S.H,k,S.L[k],A)
    def heff(S,k): return Heff2(S.H,k,S.L[k],S.R[k+1],S.A[k])
    def sketch_env(S,k,right,O):
        if right:
            E=eright(S.H,k+1,S.R[k+2],S.A[k+1],O); kb={(l,r) for l in {l for l,_ in S.A[k]} for r in nxt2(l) if r in {q[0] for q in O}}
            return Heff2(S.H,k,S.L[k],E,S.A[k],kb,'R').apply(S.A[k])
        E=eleft(S.H,k-1,S.L[k-1],S.A[k-1],O); kb={(l,r) for r in {r for _,r in S.A[k]} for l in prv(r) if l in {q[1] for q in O}}
        return Heff2(S.H,k,E,S.R[k+1],S.A[k],kb,'L').apply(S.A[k])
nxt2=nxt
def bare(h,U,n,mu=None):
    """terms of a Hubbard Hamiltonian"""
    f=fermions(2); x=sum(f[0][z].T@f[1][z] for z in (0,1)); c2={p:c for p,c in coefs(x+x.T,2).items() if abs(c)>1e-12}; out=[(tuple(sorted(k)),{p:c*t for p,c in c2.items()}) for k,t in h.items()]
    c1=coefs(np.diag([0,0,0,1.]),1); cn=coefs(np.diag([0,1.,1,2]),1)
    for i in range(n): out.append(((i,),{p:U*c1[p]+(mu[i]*cn[p] if mu is not None else 0.) for p in c1}))
    return out
