"""Mirror-symmetric matrix-product state of a four-row strip (ring of W sites): only the two lower rows are stored.
Bond label (N,J): electrons and twice the spin to the left. Site multiplets: e (0 electrons), s (1), d (2). Symmetric gauge: both left and
right orthonormality are plain matrix statements. All operators are in Jordan-Wigner form along the chain.
Hamiltonian: h + h^T, where h holds strings of site operators coupled to total spin zero; channel = (charge, twice the rank)."""
import numpy as np, math, time, sys, pickle
from functools import lru_cache
F=np.float32; JS=(0,1,0)
OPS=[(0,0,0),(1,1,0),(2,2,0),(1,1,2),(1,0,1),(2,1,1),(0,1,1),(1,2,1),(2,0,0),(0,2,0)]      # (bra, ket, twice the rank); unit norm over all components
ms=lambda j: range(-j,j+1,2)
@lru_cache(None)
def cg(a,ma,b,mb,c,mc):
    if ma+mb!=mc or not abs(a-b)<=c<=a+b or (a+b+c)%2 or abs(ma)>a or abs(mb)>b or abs(mc)>c: return 0.
    f=lambda x: math.factorial(x//2); p=(c+1)*f(a+b-c)*f(a-b+c)*f(-a+b+c)/f(a+b+c+2)*f(a+ma)*f(a-ma)*f(b+mb)*f(b-mb)*f(c+mc)*f(c-mc); s=0.
    for k in range(0,a+b-c+1,2):
        d=[k,a+b-c-k,a-ma-k,b+mb-k,c-b+ma+k,c-a-mb+k]
        if min(d)>=0: s+=(-1)**(k//2)/math.prod(map(f,d))
    return s*math.sqrt(p)
nu=lambda a,b: ((a+1)*(b+1))**.25
def tau(k,mu,a,ma,b,mb): return cg(b,mb,k,mu,a,ma)/math.sqrt(a+1)
@lru_cache(None)
def recouple(k1,s1,s2,k2,K,a1,a2,b1,b2):
    """factor of A[a1,b1]^T X(a1,a2) A[a2,b2] in the block (b1,b2) of [X^k1 x T^k2(s1,s2)]^K"""
    if not (abs(k1-k2)<=K<=k1+k2 and (k1+k2+K)%2==0 and abs(a1-a2)<=k1<=a1+a2 and abs(b1-b2)<=K<=b1+b2): return 0.
    t=0.
    for M in ms(K):
        for mb2 in ms(b2):
            mb1=mb2+M; x0=tau(K,M,b1,mb1,b2,mb2)
            if x0==0: continue
            for mu1 in ms(k1):
                c0=cg(k1,mu1,k2,M-mu1,K,M)
                if c0==0: continue
                for m2 in ms(JS[s2]):
                    ma2=mb2-m2; ma1=ma2+mu1; m1=mb1-ma1
                    if abs(ma2)>a2 or abs(ma1)>a1 or abs(m1)>JS[s1]: continue
                    t+=x0*c0*tau(k1,mu1,a1,ma1,a2,ma2)*nu(a1,a2)*tau(k2,M-mu1,JS[s1],m1,JS[s2],m2)*cg(a1,ma1,JS[s1],m1,b1,mb1)*cg(a2,ma2,JS[s2],m2,b2,mb2)
    return t/nu(b1,b2)
def factor(t0,a,t1,s1,s2,j):
    """recoupling factor of site operator a (or -1: identity with the parity string) between channels; j = twice the spins (l1,l,r1,r)"""
    if a<0: return recouple(t0[1],s1,s2,0,t0[1],j[0],j[1],j[2],j[3])*math.sqrt(JS[s1]+1)*(-1)**(t0[0]*s1) if s1==s2 and t0==t1 else 0.
    o=OPS[a]; return recouple(t0[1],s1,s2,o[2],t1[1],j[0],j[1],j[2],j[3]) if o[0]==s1 and o[1]==s2 else 0.
nxt=lambda l: [(l[0],l[1]),(l[0]+1,l[1]+1),(l[0]+1,l[1]-1),(l[0]+2,l[1])] if l[1]>0 else [(l[0],0),(l[0]+1,1),(l[0]+2,0)]
prv=lambda r: [(r[0],r[1]),(r[0]-1,r[1]+1),(r[0]-1,r[1]-1),(r[0]-2,r[1])] if r[1]>0 else [(r[0],0),(r[0]-1,1),(r[0]-2,0)]
O0=(0,0)
class Site:
    """op[t0][t1] = [(a,matrix)]; a pass that keeps channels lo0.. of t0 as channels 0.. of t1 is (-1,None); st[t1]=[(a,row)]; en[t0]=[(a,column)]; e: energy of e, s, d"""
    def __init__(S): S.op={}; S.st={}; S.en={}; S.e=[0.,0.,0.]; S.p0=slice(None); S.p1=slice(None); S.cut=False; S.memo={}
    def w(S,t0,t1,s1,s2,j):
        key=(t0,t1,s1,s2,j)
        if key not in S.memo:
            x=None
            for a,M in S.op[t0][t1]:
                f=factor(t0,a,t1,s1,s2,j)
                if abs(f)>1e-12: x=(f if M is None else f*M)+(0 if x is None else x)
            S.memo[key]=x if x is None else F(x) if np.isscalar(x) else x.astype(F)
        return S.memo[key]
    def wst(S,t1,s1,s2,j):
        key=(None,t1,s1,s2,j)
        if key not in S.memo:
            x=None
            for a,v in S.st[t1]:
                f=factor(O0,a,t1,s1,s2,j)
                if abs(f)>1e-12: x=f*v+(0 if x is None else x)
            S.memo[key]=None if x is None else x.astype(F)
        return S.memo[key]
    def wen(S,t0,s1,s2,j):
        key=(t0,None,s1,s2,j)
        if key not in S.memo:
            x=None
            for a,v in S.en[t0]:
                f=factor(t0,a,O0,s1,s2,j)
                if abs(f)>1e-12: x=f*v+(0 if x is None else x)
            S.memo[key]=None if x is None else x.astype(F)
        return S.memo[key]
class Env:
    """X[t][(b1,b)]: left (m1,channels,m), right (channels,m,m1); Y the same for h^T when bra and ket bonds differ; H[b] scalar part"""
    def __init__(S): S.X={}; S.H={}; S.Y=S.X
def grp(A,i):
    g={}
    for q in A: g.setdefault(q[i],[]).append(q[1-i])
    return g
def add(d,k,x):
    if k in d: d[k]+=x
    else: d[k]=x
def cat(x): return x.reshape(len(x),-1)
def core_left(S,X,A,Ab):
    g,gb=grp(A,0),grp(Ab,0); acc={}; end={}; N={}; Z={}
    for t0,E in X.items():
        T1=S.op.get(t0,{}); en=t0 in S.en
        if not T1 and not en: continue
        for (l1,l),m in E.items():
            if l not in g or l1 not in gb: continue
            for r in g[l]:
                s2=r[0]-l[0]; Y=None; J=None
                for r1 in gb[l1]:
                    s1=r1[0]-l1[0]; j=(l1[1],l[1],r1[1],r[1])
                    for t1 in T1:
                        if r1[0]-r[0]!=t1[0]: continue
                        w=S.w(t0,t1,s1,s2,j)
                        if w is None: continue
                        if Y is None: Y=(m.reshape(-1,m.shape[2])@A[l,r]).reshape(m.shape[0],m.shape[1],-1)
                        add(acc,(t1,l1,r1,r),Y[:,S.p0]*w if w.ndim==0 else np.matmul(w.T,Y))
                    if en and r1==r:
                        w=S.wen(t0,s1,s2,j)
                        if w is not None:
                            if Y is None: Y=(m.reshape(-1,m.shape[2])@A[l,r]).reshape(m.shape[0],m.shape[1],-1)
                            add(end,(l1,r),np.tensordot(w,Y,([0],[1])))
    for (t1,l1,r1,r),z in acc.items():
        y=(Ab[l1,r1].T@cat(z)).reshape(Ab[l1,r1].shape[1],z.shape[1],-1); d=N.setdefault(t1,{})
        if S.cut:      # room for the new channel at the end
            if (r1,r) not in d: d[r1,r]=np.zeros((y.shape[0],y.shape[1]+1,y.shape[2]),F)
            d[r1,r][:,:-1]+=y
        else: add(d,(r1,r),y)
    for (l1,r),z in end.items(): add(Z,r,Ab[l1,r].T@z)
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
def core_right(S,X,B,Bb):
    g,gb=grp(B,1),grp(Bb,1); acc={}; N={}; Z={}; src={}
    for t0 in S.op:
        for t1 in S.op[t0]: src.setdefault(t1,[]).append(t0)
    for t1,E in X.items():
        T0=src.get(t1,()); st=t1 in S.st
        if not T0 and not st: continue
        for (r1,r),m in E.items():
            if r not in g or r1 not in gb: continue
            for l1 in gb[r1]:
                s1=r1[0]-l1[0]; Y=None; b=Bb[l1,r1]
                for l in g[r]:
                    s2=r[0]-l[0]; j=(l1[1],l[1],r1[1],r[1])
                    for t0 in T0:
                        if l1[0]-l[0]!=t0[0]: continue
                        w=S.w(t0,t1,s1,s2,j)
                        if w is None: continue
                        if Y is None: Y=(m.reshape(-1,m.shape[2])@b.T).reshape(m.shape[0],m.shape[1],-1)
                        add(acc,(t0,l1,l,r),Y[S.p1]*w if w.ndim==0 else np.tensordot(w,Y,([1],[0])))
                    if st and l1==l:
                        w=S.wst(t1,s1,s2,j)
                        if w is not None:
                            if Y is None: Y=(m.reshape(-1,m.shape[2])@b.T).reshape(m.shape[0],m.shape[1],-1)
                            add(Z,l,B[l,r]@np.tensordot(w,Y,([0],[0])))
    for (t0,l1,l,r),z in acc.items():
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
        N.X,Z=core_left(S,L.X,A,A); N.Y=N.X; N.H={r:z+z.T for r,z in Z.items()}
        for (l,r),a in A.items():
            x=L.H[l]@a if l in L.H else 0.; u=S.e[r[0]-l[0]]
            if u: x=x+F(u)*a
            if not np.isscalar(x): add(N.H,r,a.T@x)
        return N
    N.X,Z1=core_left(S,L.X,A,Ab); N.Y,Z2=core_left(S,L.X,Ab,A)
    for r,z in Z1.items(): add(N.H,r,z)
    for r,z in Z2.items(): add(N.H,r,z.T.copy())
    for (l,r),a in A.items():
        if (l,r) in Ab and l in L.H: add(N.H,r,Ab[l,r].T@(L.H[l]@a))
    return N
def right_env(S,R,B,Bb=None):
    """scalar part as (ket, bra)"""
    N=Env()
    if Bb is None:
        N.X,Z=core_right(S,R.X,B,B); N.Y=N.X; N.H={l:z+z.T for l,z in Z.items()}
        for (l,r),b in B.items():
            x=b@R.H[r] if r in R.H else 0.; u=S.e[r[0]-l[0]]
            if u: x=x+F(u)*b
            if not np.isscalar(x): add(N.H,l,x@b.T)
        return N
    N.X,Z1=core_right(S,R.X,B,Bb); N.Y,Z2=core_right(S,R.X,Bb,B)
    for l,z in Z1.items(): add(N.H,l,z)
    for l,z in Z2.items(): add(N.H,l,z.T.copy())
    for (l,r),b in B.items():
        if (l,r) in Bb and r in R.H: add(N.H,l,b@R.H[r]@Bb[l,r].T)
    return N
class Heff:
    """one-site problem; kb: bra blocks (default: the ket blocks). side 'R' or 'L': the bra bond on that side is a sketch"""
    CHUNK=48
    def __init__(S,Q,L,R,kk,kb=None,side=None):
        S.L,S.R,S.side,S.e=L,R,side,Q.e; kk=list(kk); S.kb=kb=set(kk if kb is None else kb); S.p0,S.p1=Q.p0,Q.p1; S.fw=S.plan(Q,L.X,R.X,kk,kb,False); S.bw=S.plan(Q,L.Y,R.Y,kb,kk,True,None if kb!=set(kk) or side else S.fw)
    def plan(S,Q,LX,RX,low,high,back,same=None):
        """strings lead from block (l,r) of low to (l1,r1) of high. Jobs by (l1,r): forward X(l1,l) T(l,r), mixed, times X(r1,r); backward the transpose"""
        if same is None:
            jobs={}; ends=[]; starts=[]; lo,hi=grp(low,0),grp(high,0); P0={}; P1={}
            for t0,E in LX.items():
                T1=[t for t in Q.op.get(t0,{}) if t in RX]
                for (l1,l) in E:
                    if l not in lo or l1 not in hi: continue
                    for r in lo[l]:
                        for r1 in hi[l1]:
                            j=(l1[1],l[1],r1[1],r[1]); s1,s2=r1[0]-l1[0],r[0]-l[0]
                            for t1 in T1:
                                if r1[0]-r[0]!=t1[0] or (r1,r) not in RX[t1]: continue
                                w=Q.w(t0,t1,s1,s2,j)
                                if w is None: continue
                                a,b=(t0,l1,l),(t1,r1,r); jobs.setdefault((l1,r),[]).append((a,b,w))
                                if a not in P0: P0[a]=np.ascontiguousarray(E[l1,l][:,S.p0] if Q.cut else E[l1,l])
                                if b not in P1: P1[b]=np.ascontiguousarray(RX[t1][r1,r][S.p1] if Q.cut else RX[t1][r1,r])
                            if t0 in Q.en and r1==r and S.side!='R':
                                w=Q.wen(t0,s1,s2,j)
                                if w is not None: ends.append((l1,l,r,np.tensordot(E[l1,l],w,([1],[0]))))
            if S.side!='L':
                for t1 in Q.st:
                    if t1 not in RX: continue
                    for (l,r) in low:
                        for r1 in hi.get(l,()):
                            if (r1,r) not in RX[t1]: continue
                            w=Q.wst(t1,r1[0]-l[0],r[0]-l[0],(l[1],l[1],r1[1],r[1]))
                            if w is not None: starts.append((l,r1,r,np.tensordot(w,RX[t1][r1,r],([0],[0]))))
        else: jobs,ends,starts,P0,P1=same; jobs={k:[x for g in v for x in g[1]] for k,v in jobs.items()}
        i=1 if back else 0; out={}      # group by the result of the mixing
        for k,v in jobs.items():
            g={}
            for x in v: g.setdefault(x[1-i],[]).append(x)
            out[k]=[(q,x) for q,x in g.items()]
        return out,ends,starts,P0,P1
    def apply(S,T):
        O={}; n=S.CHUNK; jobs,ends,starts,P0,P1=S.fw
        def slot(q,shape):
            if q not in O: O[q]=np.zeros(shape,F)
            return O[q]
        for (l1,r),groups in jobs.items():
            use=sorted({x[0] for _,g in groups for x in g}); m1=P0[use[0]].shape[0]; tgt=[(slot((l1,b[1]),(m1,P1[b].shape[2])),P1[b].reshape(-1,P1[b].shape[2]),g) for b,g in groups]; src=[(a,P0[a],T[a[2],r]) for a in use]; mr=src[0][2].shape[1]
            for i in range(0,m1,n):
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
            u=S.e[r[0]-l[0]]
            if u and S.side is None: add(O,(l,r),F(u)*t)
        return O
def vdot(a,b): return float(sum(np.vdot(a[k],b[k]).astype(float) for k in a if k in b))
def lanczos(f,x,k):
    n=math.sqrt(vdot(x,x)); V=[{q:m/F(n) for q,m in x.items()}]; T=np.zeros((k,k))
    for i in range(k):
        w=f(V[i])
        for q in V[i]:
            if q not in w: w[q]=np.zeros_like(V[i][q])
        T[i,i]=vdot(V[i],w)
        if i==k-1: break
        for _ in (0,1):
            for v in V: c=F(vdot(v,w)); w={q:m-c*v[q] for q,m in w.items()}
        b=math.sqrt(vdot(w,w))
        if b<1e-6: k=i+1; break
        T[i,i+1]=T[i+1,i]=b; V.append({q:m/F(b) for q,m in w.items()})
    e,u=np.linalg.eigh(T[:k,:k]); u=u[:,0]; return float(e[0]),{q:sum(F(c)*v[q] for c,v in zip(u,V)) for q in V[0]}
