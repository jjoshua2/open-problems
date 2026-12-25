"""Uniform matrix-product state on an infinite strip with full spin symmetry (NumPy, proposal only, nothing here is trusted).
Spins are doubled integers. A site tensor is {(j,k): matrix}, |j-k|=1, a bond matrix {k: matrix}. In this normalisation AL is orthonormal over j for every k,
AR over k for every j, and the only trace of the magnetic quantum numbers is the number w(op,r,h;a,b,c,d) below.
An environment is {r: {(a,b): array (na,nb,states of rank r)}}; a = bra, b = ket."""
import numpy as np, math, time, itertools
from functools import lru_cache
from math import factorial as f_
@lru_cache(None)
def cg(a,b,c):
    """<a ma; b mb | c mc>, doubled spins, shape (a+1,b+1,c+1), m descending"""
    out=np.zeros((a+1,b+1,c+1))
    if not abs(a-b)<=c<=a+b or (a+b+c)%2: return out
    F=lambda x: f_(x//2)
    for i in range(a+1):
        for j in range(b+1):
            m,n=a-2*i,b-2*j; M=m+n
            if abs(M)>c: continue
            p=math.sqrt((c+1)*F(a+b-c)*F(a-b+c)*F(-a+b+c)/F(a+b+c+2))*math.sqrt(F(c+M)*F(c-M)*F(a-m)*F(a+m)*F(b-n)*F(b+n)); s=0.
            for k in range(0,(a+b+c)//2+2):
                q=[2*k,a+b-c-2*k,a-m-2*k,b+n-2*k,c-b+m+2*k,c-a-n+2*k]
                if min(q)<0: continue
                s+=(-1)**k/math.prod(F(x) for x in q)
            out[i,j,(c-M)//2]=p*s
    return out
tau=lru_cache(None)(lambda a,b,r: cg(b,r,a).transpose(2,0,1)/math.sqrt(a+1))       # (a,b,rank)
tt=lru_cache(None)(lambda j,k: cg(j,1,k)/math.sqrt(k+1))                            # (j,spin,k)
OP={'S':cg(1,2,1).transpose(2,0,1)*math.sqrt(3)/2,'I':np.eye(2)}                    # (bra spin, ket spin, component)
@lru_cache(None)
def w(op,r,h,a,b,c,d):
    if op=='I':
        if r!=h: return 0.
        x=np.einsum('abm,asc,bsd,cdm->',tau(a,b,r),tt(a,c),tt(b,d),tau(c,d,r))
    else: x=np.einsum('abm,asc,stu,btd,muv,cdv->',tau(a,b,r),tt(a,c),OP['S'],tt(b,d),cg(r,2,h),tau(c,d,h))
    x*=((a+1)*(b+1)*(c+1)*(d+1))**.25; return x if abs(x)>1e-12 else 0.
def path_op(n,ranks):
    """dense operator on n spins for a vector at every spin with ranks after each spin (last one 0)"""
    X=np.ones((1,1,1)); r=0
    for h in ranks: X=np.einsum('abm,stu,muv->asbtv',X,OP['S'],cg(r,2,h)); s=X.shape; X=X.reshape(s[0]*s[1],s[2]*s[3],s[4]); r=h
    return X[:,:,0]
def dots(n,prs):
    S=[np.array([[0,.5],[.5,0]]),np.array([[0,-.5j],[.5j,0]]),np.diag([.5,-.5])]; M=np.eye(2**n,dtype=complex)
    for i,j in prs:
        Q=0
        for s in S:
            K=np.ones((1,1))
            for k in range(n): K=np.kron(K,s if k in (i,j) else np.eye(2))
            Q=Q+K
        M=M@Q
    return M.real
_p2=path_op(2,(2,0)); C2=float(np.vdot(_p2,dots(2,[(0,1)]))/np.vdot(_p2,_p2)); assert np.allclose(C2*_p2,dots(2,[(0,1)]))
_P4=np.stack([path_op(4,(2,h,2,0)).ravel() for h in (0,2,4)],1); PAIR4={}
for q in (((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))):
    c=np.linalg.lstsq(_P4,dots(4,q).ravel(),rcond=None)[0]; assert np.allclose(_P4@c,dots(4,q).ravel()); PAIR4[q]=c
class Mpo:
    """terms: {(positions ascending, first in the first period; pairing as a tuple of pairs): coefficient}"""
    def __init__(S,W,terms):
        S.W=W; tr=[{} for _ in range(W)]; rank={'S':0,'E':0}
        def put(y,a,b,op,c,new): 
            if new: tr[y%W][a,b,op]=c
            else: tr[y%W][a,b,op]=tr[y%W].get((a,b,op),0.)+c
        for y in range(W): put(y,'S','S','I',1.,1); put(y,'E','E','I',1.,1)
        def walk(pos,rk,c):
            pre='S'
            for i,p in enumerate(pos):
                if i==len(pos)-1: put(p,pre,'E','S',c,0); break
                key=(pos[:i+1],rk[:i+1]); st=(key,0); rank[st]=rk[i]; put(p,pre,st,'S',1.,1)
                for a in range(1,pos[i+1]-p): n=(key,a); rank[n]=rk[i]; put(p+a,st,n,'I',1.,1); st=n
                pre=st
        for (pos,q),c in terms.items():
            if len(pos)==2: walk(pos,(2,),c*C2)
            else:
                for h,z in zip((0,2,4),PAIR4[q]):
                    if abs(z)>1e-12: walk(pos,(2,h,2),c*z)
        S.st=[]                       # states on the bond after row y, by rank
        for y in range(W):
            g={}
            for (a,b,o) in tr[y]: g.setdefault(rank[b],set()).add(b)
            S.st.append({r:{b:i for i,b in enumerate(sorted(v,key=lambda q:(q!='S',q=='E',repr(q))))} for r,v in g.items()})
        S.T=[]
        for y in range(W):
            t={}
            for (a,b,o),c in tr[y].items():
                r,h=rank[a],rank[b]; M=t.setdefault((o,r,h),np.zeros((len(S.st[y-1][r]),len(S.st[y][h])),np.float32)); M[S.st[y-1][r][a],S.st[y][h][b]]+=c
            S.T.append(t)
        S.count=[{r:len(v) for r,v in s.items()} for s in S.st]
def T(A): return {k:m.T for k,m in A.items()}
def dot(A,B): return float(sum(np.vdot(m,B[k]) for k,m in A.items() if k in B))
def mm(a,b): return np.tensordot(a,b,1)
def times(X,M):          # last axis times a small matrix, using only its nonzero columns
    return X@M
class Strip:
    def __init__(S,W,mpo,dims,seed=0,dt=np.float32):
        """dims: per bond {spin: multiplicity}"""
        S.W=W; S.H=mpo; S.dt=dt; g=np.random.default_rng(seed); S.D=[dict(d) for d in dims]; S.AL=[]
        for y in range(W):
            a={}
            for k,m in S.D[y].items():
                js=[j for j in (k-1,k+1) if j in S.D[y-1]]; M=g.standard_normal((sum(S.D[y-1][j] for j in js),m)); assert len(M)>=m; M=np.linalg.qr(M)[0]; i=0
                for j in js: a[j,k]=M[i:i+S.D[y-1][j]].astype(dt); i+=S.D[y-1][j]
            S.AL.append(a)
        S.canon()
    def canon(S,n=60):
        """C and AR from AL"""
        R={k:np.eye(m)/m/len(S.D[-1]) for k,m in S.D[-1].items()}; keep=[None]*S.W
        for it in range(n):
            for y in reversed(range(S.W)):
                keep[y]=R; q={}
                for (j,k),m in S.AL[y].items(): m=m.astype(np.float64); q[j]=q.get(j,0)+m@R[k]@m.T
                R=q
            t=sum(np.trace(m) for m in R.values()); R={k:m/t for k,m in R.items()}
        S.C=[]
        for y in range(S.W):
            c={}
            for k,m in keep[y].items(): e,u=np.linalg.eigh((m+m.T)/2); c[k]=((u*np.sqrt(np.clip(e,1e-14,None)))@u.T).astype(S.dt)
            n_=math.sqrt(dot(c,c)); S.C.append({k:m/S.dt(n_) for k,m in c.items()})
        S.AR=[S.isoR(y,{(j,k):S.AL[y][j,k]@S.C[y][k] for j,k in S.AL[y]},S.C[y-1]) for y in range(S.W)]; S.boot()
    def boot(S):
        S.L=S.empty(); S.R=S.empty()
        for _ in range(2): S.left(); S.right()
    def empty(S):
        out={}
        for r,s in S.H.st[-1].items(): out[r]={(a,b):np.zeros((m,n,len(s)),S.dt) for a,m in S.D[-1].items() for b,n in S.D[-1].items() if abs(a-b)<=r<=a+b}
        return out
    def advL(S,y,L,A,B=None):
        B=A if B is None else B; out={}; X={}
        for r,E in L.items():
            for (a,b),m in E.items():
                for d in (b-1,b+1):
                    if (b,d) in A: X[r,a,b,d]=np.tensordot(A[b,d],m,([0],[1])).transpose(1,0,2)       # (a,d,n)
        Bk={}
        for (a,c) in B: Bk.setdefault(a,[]).append(c)
        for (o,r,h),M in S.H.T[y].items():
            if r not in L: continue
            Z={}
            for (r_,a,b,d),x in X.items():
                if r_!=r: continue
                xm=None
                for c in Bk.get(a,()):
                    if not abs(c-d)<=h<=c+d: continue
                    v=w(o,r,h,a,b,c,d)
                    if v==0: continue
                    if xm is None: xm=x@M
                    k=(a,c,d)
                    if k in Z: Z[k]+=S.dt(v)*xm
                    else: Z[k]=S.dt(v)*xm
            e=out.setdefault(h,{})
            for (a,c,d),z in Z.items():
                q=np.tensordot(B[a,c],z,([0],[0]))
                if (c,d) in e: e[c,d]+=q
                else: e[c,d]=q
        return out
    def advR(S,y,R,A,B=None):
        B=A if B is None else B; out={}; X={}
        for h,E in R.items():
            for (c,d),m in E.items():
                for b in (d-1,d+1):
                    if (b,d) in A: X[h,c,d,b]=np.tensordot(A[b,d],m,([1],[1])).transpose(1,0,2)       # (c,b,n)
        Bk={}
        for (a,c) in B: Bk.setdefault(c,[]).append(a)
        for (o,r,h),M in S.H.T[y].items():
            if h not in R: continue
            Z={}
            for (h_,c,d,b),x in X.items():
                if h_!=h: continue
                xm=None
                for a in Bk.get(c,()):
                    if not abs(a-b)<=r<=a+b: continue
                    v=w(o,r,h,a,b,c,d)
                    if v==0: continue
                    if xm is None: xm=x@M.T
                    k=(a,c,b)
                    if k in Z: Z[k]+=S.dt(v)*xm
                    else: Z[k]=S.dt(v)*xm
            e=out.setdefault(r,{})
            for (a,c,b),z in Z.items():
                q=np.tensordot(B[a,c],z,([1],[0]))
                if (a,b) in e: e[a,b]+=q
                else: e[a,b]=q
        return out
    def shift(S,X,C,name):
        i=S.H.st[-1][0][name]; e=sum(float(np.einsum('ab,bc,ac->',X[0][k,k][:,:,i],c,c,optimize=True)) for k,c in C.items())
        for k in C: X[0][k,k][np.arange(len(C[k])),np.arange(len(C[k])),i]-=S.dt(e)
        return e
    def left(S):
        L=S.L
        for y in range(S.W): L=S.advL(y,L,S.AL[y])
        S.fix(L,'S'); e=S.shift(L,S.C[-1],'E'); S.L=L; return e
    def right(S):
        S.Rs=[None]*S.W; R=S.R
        for y in reversed(range(S.W)): S.Rs[y]=R; R=S.advR(y,R,S.AR[y])
        S.fix(R,'E'); S.shift(R,{k:c.T for k,c in S.C[-1].items()},'S'); S.R=R
    def fix(S,X,name):
        i=S.H.st[-1][0][name]
        for k in S.D[-1]: X[0][k,k][:,:,i]=np.eye(S.D[-1][k],dtype=S.dt)
    def hac(S,y,L,R):
        it=[(o,r,h,M) for (o,r,h),M in S.H.T[y].items()]; D0,D1=S.D[y-1],S.D[y]; cut=lambda a,c: a in D0 and c in D1
        RM={}
        for h,E in R.items():
            for (c,d),m in E.items(): RM[h,c,d]=m.reshape(len(m),-1).T            # (d n', c)
        def f(x):
            X={}
            for r,E in L.items():
                for (a,b),m in E.items():
                    for d in (b-1,b+1):
                        if (b,d) in x: X[r,a,b,d]=np.tensordot(m,x[b,d],([1],[0])).transpose(0,2,1)      # (a,d,n)
            Z={}
            for o,r,h,M in it:
                for (r_,a,b,d),q in X.items():
                    if r_!=r: continue
                    qm=None
                    for c in (a-1,a+1):
                        if not cut(a,c) or not abs(c-d)<=h<=c+d or (h,c,d) not in RM: continue
                        v=w(o,r,h,a,b,c,d)
                        if v==0: continue
                        if qm is None: qm=q@M
                        k=(h,a,c,d)
                        if k in Z: Z[k]+=S.dt(v)*qm
                        else: Z[k]=S.dt(v)*qm
            out={}
            for (h,a,c,d),z in Z.items():
                q=z.reshape(len(z),-1)@RM[h,c,d]
                if (a,c) in out: out[a,c]+=q
                else: out[a,c]=q
            return out
        return f
    def hc(S,L,R):
        RM={(r,a,b):m.reshape(len(m),-1).T for r,E in R.items() for (a,b),m in E.items()}
        def f(x):
            out={}
            for r,E in L.items():
                if r not in R: continue
                for (a,b),m in E.items():
                    if (a,b) not in R[r]: continue
                    q=np.tensordot(m,x[b],([1],[0])).transpose(0,2,1).reshape(len(m),-1)@RM[r,a,b]
                    if a in out: out[a]+=q
                    else: out[a]=q
            return out
        return f
    def isoL(S,y,AC,C):
        out={}
        for k,c in C.items():
            js=[j for j in (k-1,k+1) if (j,k) in AC]; U=polar(np.concatenate([AC[j,k]@c.T for j in js])); i=0
            for j in js: n=len(AC[j,k]); out[j,k]=U[i:i+n]; i+=n
        return out
    def isoR(S,y,AC,Cl):
        out={}
        for j,c in Cl.items():
            ks=[k for k in (j-1,j+1) if (j,k) in AC]; U=polar(np.concatenate([AC[j,k].T@c for k in ks])); i=0
            for k in ks: n=AC[j,k].shape[1]; out[j,k]=U[i:i+n].T; i+=n
        return out
    def sweep(S,k=5,kc=5):
        S.right(); S.left(); L=S.L
        for y in range(S.W):
            R=S.Rs[y]; AC=ground(S.hac(y,L,R),{(j,q):m@S.C[y][q] for (j,q),m in S.AL[y].items()},k)
            C=ground(S.hc(S.advL(y,L,S.AL[y]),R),S.C[y],kc); Cl=ground(S.hc(L,S.advR(y,R,S.AR[y])),S.C[y-1],kc)
            S.AL[y]=S.isoL(y,AC,C); S.AR[y]=S.isoR(y,AC,Cl); S.C[y]=C; S.C[y-1]=Cl; L=S.advL(y,L,S.AL[y])
        S.fix(L,'S'); S.shift(L,S.C[-1],'E'); S.L=L
    def energy(S,n=3):
        for _ in range(n): e=S.left()
        return e
    def size(S,y=-1): return sum(S.D[y].values()),sum((k+1)*m for k,m in S.D[y].items())
    def expand(S,m,kmax=9):
        """grow every bond to m multiplets along the directions that two-site moves reach"""
        W=S.W; S.right(); S.left(); L=S.L; add=[]
        for y in range(W):
            n=(y+1)%W; D0,D,D2=S.D[y-1],S.D[y],S.D[n]; BL,BR,NN={},{},{}
            for q in {j+s for j in D0 for s in (-1,1)}&{k+s for k in D2 for s in (-1,1)}:
                if q<0 or q>kmax: continue
                k=D.get(q,0); js=[j for j in (q-1,q+1) if j in D0]; ks=[p for p in (q-1,q+1) if p in D2]
                A=np.concatenate([S.AL[y][j,q] if k and (j,q) in S.AL[y] else np.zeros((D0[j],k),S.dt) for j in js]); B=np.concatenate([S.AR[n][q,p].T if k and (q,p) in S.AR[n] else np.zeros((D2[p],k),S.dt) for p in ks])
                NL=np.linalg.qr(A,mode='complete')[0][:,k:] if k else np.eye(len(A),dtype=S.dt); NR=np.linalg.qr(B,mode='complete')[0][:,k:] if k else np.eye(len(B),dtype=S.dt)
                if not NL.shape[1] or not NR.shape[1]: continue
                i=0
                for j in js: BL[j,q]=NL[i:i+D0[j]]; i+=D0[j]
                i=0
                for p in ks: BR[q,p]=NR[i:i+D2[p]].T; i+=D2[p]
            a=S.advL(y,L,{(j,q):x@S.C[y][q] for (j,q),x in S.AL[y].items()},BL); b=S.advR(n,S.Rs[n],S.AR[n],BR); G={}
            for r,E in a.items():
                for (c,d),x in E.items():
                    if r in b and (c,d) in b[r]:
                        z=b[r][c,d]; q=x.reshape(len(x),-1)@z.reshape(len(z),-1).T; G[c]=G[c]+q if c in G else q
            sv=[]; F={}
            for q,g in G.items(): u,z,v=np.linalg.svd(g,full_matrices=False); F[q]=(u,v); sv+=[(-float(t),q) for t in z]
            sv.sort(); room=max(0,min(m-sum(D.values()),max(4,sum(D.values())))); take={}
            for t,q in sv[:room]:
                if t<-1e-12: take[q]=take.get(q,0)+1
            add.append(({(j,q):x@F[q][0][:,:take[q]] for (j,q),x in BL.items() if q in take},{(q,p):F[q][1][:take[q]]@x for (q,p),x in BR.items() if q in take},take)); L=S.advL(y,L,S.AL[y])
        old=S.D; S.D=[{q:old[y].get(q,0)+add[y][2].get(q,0) for q in sorted(set(old[y])|set(add[y][2]))} for y in range(W)]; nL,nR=[],[]
        for y in range(W):
            X,Y={},{}
            for j in S.D[y-1]:
                for k in (j-1,j+1):
                    if k not in S.D[y]: continue
                    a0,b0=old[y-1].get(j,0),old[y].get(k,0); x=np.zeros((S.D[y-1][j],S.D[y][k]),S.dt); z=x.copy()
                    if (j,k) in S.AL[y]: x[:a0,:b0]=S.AL[y][j,k]; z[:a0,:b0]=S.AR[y][j,k]
                    if (j,k) in add[y][0]: x[:a0,b0:]=add[y][0][j,k]
                    if (j,k) in add[y-1][1]: z[a0:,:b0]=add[y-1][1][j,k]
                    X[j,k]=x; Y[j,k]=z
            nL.append(X); nR.append(Y)
        C=[]
        for y in range(W):
            c={}
            for k,m_ in S.D[y].items():
                M=np.zeros((m_,m_),S.dt); b0=old[y].get(k,0)
                if b0: M[:b0,:b0]=S.C[y][k]
                c[k]=M
            C.append(c)
        S.AL,S.AR,S.C=nL,nR,C; S.pad()
    def pad(S):
        for nm in 'LR':
            X=S.__dict__[nm]; N=S.empty()
            for r in N:
                for k,m in N[r].items():
                    if r in X and k in X[r]: q=X[r][k]; m[:q.shape[0],:q.shape[1]]=q
            S.__dict__[nm]=N
        S.right(); S.left(); S.right(); S.left()
    def truncate(S,m):
        U,V,N,D=[],[],[],[]
        for y in range(S.W):
            f={}; sv=[]
            for q,c in S.C[y].items(): u,z,v=np.linalg.svd(c); f[q]=(u,z,v.T); sv+=[(-float(t),q) for t in z]
            sv.sort(); k={}
            for t,q in sv[:m]: k[q]=k.get(q,0)+1
            U.append({q:f[q][0][:,:k[q]] for q in k}); V.append({q:f[q][2][:,:k[q]] for q in k}); N.append({q:np.diag(f[q][1][:k[q]]).astype(S.dt) for q in k}); D.append({q:k[q] for q in sorted(k)})
        S.AL=[{(j,k):U[y-1][j].T@a@U[y][k] for (j,k),a in S.AL[y].items() if j in U[y-1] and k in U[y]} for y in range(S.W)]; S.AR=[{(j,k):V[y-1][j].T@a@V[y][k] for (j,k),a in S.AR[y].items() if j in V[y-1] and k in V[y]} for y in range(S.W)]
        S.C=N; S.D=D; ro=lambda X,U: {r:{(a,b):np.einsum('xa,xyn,yb->abn',U[a],m_,U[b],optimize=True) for (a,b),m_ in E.items() if a in U and b in U} for r,E in X.items()}
        S.L=ro(S.L,U[-1]); S.R=ro(S.R,V[-1]); S.pad()
    def setH(S,H):
        same=H.st==S.H.st; S.H=H
        if not same: S.L=S.empty(); S.R=S.empty(); [(S.left(),S.right()) for _ in range(4)]
        S.left(); S.right()
    def u1(S):
        """the same state with magnetic blocks, for the density code: AL as ({right charge: (left charge, matrix)} for spin up, down), and C"""
        out=[]
        for y in range(S.W):
            a=S.AL[y]; D0,D1=S.D[y-1],S.D[y]; site=({},{})
            for m in range(-max(D0),max(D0)+1):
                for i,s in enumerate((1,-1)):
                    rows=[j for j in D0 if j>=abs(m) and (j-m)%2==0]; cols=[k for k in D1 if k>=abs(m+s) and (k-m-s)%2==0]
                    if not rows or not cols: continue
                    site[i][m+s]=(m,np.block([[a[j,k]*S.dt(cg(j,1,k)[(j-m)//2,i,(k-m-s)//2]) if (j,k) in a else np.zeros((D0[j],D1[k]),S.dt) for k in cols] for j in rows]))
            out.append(site)
        D=S.D[-1]; C={}
        for m in range(-max(D),max(D)+1):
            ks=[k for k in D if k>=abs(m) and (k-m)%2==0]
            if ks:
                M=np.zeros((sum(D[k] for k in ks),)*2,S.dt); i=0
                for k in ks: M[i:i+D[k],i:i+D[k]]=S.C[-1][k]/S.dt(math.sqrt(k+1)); i+=D[k]
                C[m]=(m,M)
        class P: pass
        p=P(); p.W=S.W; p.AL=out; p.C=[C]; return p
def polar(M):
    try: u,_,v=np.linalg.svd(M,full_matrices=False)
    except np.linalg.LinAlgError: u,_,v=np.linalg.svd(M.astype(np.float64),full_matrices=False)
    return (u@v).astype(M.dtype)
TAU=2.      # 0: lowest vector of the small space; otherwise imaginary time step
def ground(f,x,k):
    sc=lambda a,s: {q:m*m.dtype.type(s) for q,m in a.items()}
    x=sc(x,1/math.sqrt(dot(x,x))); V=[x]; al=[]; be=[]
    for i in range(k):
        g=f(V[-1]); g={q:g[q] if q in g else np.zeros_like(x[q]) for q in x}; al.append(dot(V[-1],g))
        for v in V:
            s=dot(v,g)
            for q in g: g[q]-=g[q].dtype.type(s)*v[q]
        b=math.sqrt(dot(g,g))
        if b<1e-7 or i==k-1: break
        be.append(b); V.append(sc(g,1/b))
    n=len(al); t=np.diag(al)
    for i in range(n-1): t[i,i+1]=t[i+1,i]=be[i]
    e,u=np.linalg.eigh(t)
    if TAU: u=((u*np.exp(-TAU*(e-e[0])))@u[0])[:,None]
    r=sc(V[0],float(u[0,0]))
    for i in range(1,n):
        for q in r: r[q]+=r[q].dtype.type(u[i,0])*V[i][q]
    nn=math.sqrt(dot(r,r)); return sc(r,(1 if dot(r,x)>=0 else -1)/nn)
if __name__=='__main__':
    # check: Heisenberg chain with a period of 4 against the exact 1/4 - ln 2
    W=4; H=Mpo(W,{((y,y+1),((0,1),)):1. for y in range(W)}); d=[{1:2,3:1} if y%2==0 else {0:1,2:2} for y in range(W)]; S=Strip(W,H,d); t=time.time()
    for m in (6,12,24,48):
        S.expand(m); [S.sweep() for _ in range(8)]; print(m,S.size(),S.energy()/W,f'{time.time()-t:.1f}s')
    print('exact',.25-math.log(2))
