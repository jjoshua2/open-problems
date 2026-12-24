"""Finite matrix-product states with SU(2) spin and U(1) charge symmetry for Hubbard clusters.
Sector of a bond: (N,J), J twice the spin. Site multiplets: 0 (empty), 1 (one electron), 2 (two); the pair (l,r) fixes the site state.
Left environments: channel C_i (creation operator of an open site i) as arrays (m',ch,m); right ones as (ch,m,m'), for the block (r',r), N'=N+1."""
import numpy as np, math, time, sys, itertools
from functools import lru_cache
from fractions import Fraction
F=np.float32
# ---------- Clebsch-Gordan coefficients, doubled spins
@lru_cache(None)
def cg(a,ma,b,mb,c,mc):
    if ma+mb!=mc or not abs(a-b)<=c<=a+b or (a+b+c)%2 or abs(ma)>a or abs(mb)>b or abs(mc)>c: return 0.
    f=math.factorial; h=lambda x: x//2
    p=(c+1)*f(h(a+b-c))*f(h(a-b+c))*f(h(-a+b+c))/f(h(a+b+c)+1)
    p*=f(h(a+ma))*f(h(a-ma))*f(h(b+mb))*f(h(b-mb))*f(h(c+mc))*f(h(c-mc)); s=0.
    for k in range(0,h(a+b-c)+1):
        d=[k,h(a+b-c)-k,h(a-ma)-k,h(b+mb)-k,h(c-b+ma)+k,h(c-a-mb)+k]
        if min(d)>=0: s+=(-1)**k/math.prod(map(f,d))
    return s*math.sqrt(p)
ms=lambda j: range(-j,j+1,2)
def nu(a,b): return ((a+1)*(b+1))**.25
def tau(k,mu,a,ma,b,mb): return cg(b,mb,k,mu,a,ma)/math.sqrt(a+1)      # <a ma| T_mu |b mb>, unit norm over all components
NS=(0,1,2); JS=(0,1,0)
# local operators as components: C_mu = c+_mu; on the basis e; up, dn; d = c+_up c+_dn |e>
def loc(op,s1,m1,s2,m2,mu):
    """<s1 m1| op_mu |s2 m2>"""
    if op=='C':
        if s2==0 and s1==1: return float(m1==mu)
        if s2==1 and s1==2: return (1. if mu==1 else -1.) if m2==-mu else 0.      # c+_up |dn> = d, c+_dn |up> = -d
        return 0.
    if op=='D':       # adjoint tensor: D_- = c_up, D_+ = -c_dn
        return (1. if mu==-1 else -1.)*loc('C',s2,m2,s1,m1,-mu)
    if op=='S':       # S_+1 = -S+/sqrt2, S_0 = Sz, S_-1 = S-/sqrt2
        if s1!=1 or s2!=1: return 0.
        if mu==0: return m1/2 if m1==m2 else 0.
        return (-1. if mu==2 else 1.)/math.sqrt(2) if m1==m2+mu else 0.
    if op=='n': return float(s1==s2 and m1==m2)*NS[s1] if mu==0 else 0.
    if op=='1': return float(s1==s2 and m1==m2) if mu==0 else 0.
RANK={'C':1,'D':1,'S':2,'n':0,'1':0}
@lru_cache(None)
def W(k1,op,K,a1,a2,s1,s2,b1,b2):
    """coefficient of A[a1,s1,b1]^T X(a1,a2) A[a2,s2,b2] in the reduced block (b1,b2) of [X^{k1} x op^{k2}]^K; without fermion signs"""
    k2=RANK[op]; t=0.
    for M in ms(K):
        for mb2 in ms(b2):
            mb1=mb2+M
            if abs(mb1)>b1: continue
            x0=tau(K,M,b1,mb1,b2,mb2)
            if x0==0: continue
            for mu1 in ms(k1):
                mu2=M-mu1
                if abs(mu2)>k2: continue
                c0=cg(k1,mu1,k2,mu2,K,M)
                if c0==0: continue
                for m2 in ms(JS[s2]):
                    ma2=mb2-m2
                    if abs(ma2)>a2: continue
                    ma1=ma2+mu1; m1=mb1-ma1
                    if abs(ma1)>a1 or abs(m1)>JS[s1]: continue
                    t+=x0*c0*tau(k1,mu1,a1,ma1,a2,ma2)*nu(a1,a2)*loc(op,s1,m1,s2,m2,mu2)*cg(a1,ma1,JS[s1],m1,b1,mb1)*cg(a2,ma2,JS[s2],m2,b2,mb2)
    return t/nu(b1,b2)
R2=math.sqrt(2)
def w_pass(l1,l,r1,r): s=r[0]-l[0]; return W(1,"1",1,l1[1],l[1],s,s,r1[1],r[1])            # C_i on the left goes on
def w_new(l,r1,r): return W(0,'C',1,l[1],l[1],r1[0]-l[0],r[0]-l[0],r1[1],r[1])*(-1)**l[0]          # C on this site opens
def w_end(l1,l,r): return R2*W(1,'D',0,l1[1],l[1],r[0]-l1[0],r[0]-l[0],r[1],r[1])*(-1)**l[0]      # C_i on the left, D on this site: hop c+_i c_n
nxt=lambda l: [(l[0],l[1]),(l[0]+1,l[1]+1),(l[0]+1,l[1]-1),(l[0]+2,l[1])] if l[1]>0 else [(l[0],0),(l[0]+1,1),(l[0]+2,0)]
prv=lambda r: [(r[0],r[1]),(r[0]-1,r[1]+1),(r[0]-1,r[1]-1),(r[0]-2,r[1])] if r[1]>0 else [(r[0],0),(r[0]-1,1),(r[0]-2,0)]
up=lambda l: [(l[0]+1,l[1]+1),(l[0]+1,l[1]-1)] if l[1]>0 else [(l[0]+1,1)]
class Model:
    """hop: {(i,j): t} means + t (c+_i c_j + h.c.), i<j. U: per site. mu: potential per site"""
    def __init__(S,n,hop,U,mu=None):
        S.n=n; S.U=[U]*n if np.isscalar(U) else list(U); S.mu=[0.]*n if mu is None else list(mu); S.nb=[{} for _ in range(n)]
        for (i,j),t in hop.items():
            assert i!=j; i,j=min(i,j),max(i,j); S.nb[i][j]=S.nb[i].get(j,0.)+t
        S.ch=[[]]          # open sites on the bond left of site n
        for k in range(n): S.ch.append([i for i in S.ch[-1] if any(j>k for j in S.nb[i])]+([k] if S.nb[k] else []))
        S.last=[[S.nb[i].get(k,0.) for i in S.ch[k]] for k in range(n)]      # couplings of the open sites to site k
class Env: pass
def group(A,side):
    g={}
    for l,r in A: g.setdefault(l if side==0 else r,[]).append(r if side==0 else l)
    return g
def leftcore(H,k,L,A,Ab):
    """environment on bond k+1 from the one on bond k and the site tensor A (ket), Ab (bra)"""
    ci,co=H.ch[k],H.ch[k+1]; keep=[ci.index(i) for i in co if i!=k]; nc=len(co); N=Env(); N.C={}; N.H={}
    gk=group(A,0); gb=group(Ab,0); last=np.array(H.last[k],F); hasnew=k in co
    def add(d,key,x):
        if key in d: d[key]+=x
        else: d[key]=x
    X={}
    for (l1,l),m in L.C.items():
        if l not in gk or l1 not in gb: continue
        P=m[:,keep] if len(keep)<len(ci) else m; E=np.tensordot(m,last,([1],[0])) if last.any() else None
        for r in gk[l]:
            a=A[l,r]; Q=None
            for r1 in gb[l1]:
                if r1[0]==r[0]+1 and keep and abs(r1[1]-r[1])==1:
                    w=w_pass(l1,l,r1,r)
                    if w:
                        if Q is None: Q=P.reshape(-1,P.shape[2])@a
                        b=Ab[l1,r1]; y=(b.T@Q.reshape(len(b),-1)).reshape(b.shape[1],len(keep),-1); y*=F(w)
                        z=N.C.get((r1,r))
                        if z is None: z=N.C[r1,r]=np.zeros((b.shape[1],nc,a.shape[1]),F)
                        z[:,:len(keep)]+=y
                if r1==r and E is not None:
                    w=w_end(l1,l,r)
                    if w: add(X,r,F(w)*(Ab[l1,r].T@(E@a)))
    if hasnew:
        for l in gk:
            for r in gk[l]:
                for r1 in gb.get(l,()):
                    if r1[0]==r[0]+1 and abs(r1[1]-r[1])==1:
                        w=w_new(l,r1,r)
                        if w:
                            z=N.C.get((r1,r))
                            if z is None: z=N.C[r1,r]=np.zeros((Ab[l,r1].shape[1],nc,A[l,r].shape[1]),F)
                            z[:,-1]+=F(w)*(Ab[l,r1].T@A[l,r])
    for (l,r),a in A.items():
        if (l,r) not in Ab: continue
        x=None; s=r[0]-l[0]; u=H.mu[k]*s+H.U[k]*(s==2)
        if l in L.H: x=L.H[l]@a
        if u: x=F(u)*a+(0 if x is None else x)
        if x is not None: add(N.H,r,Ab[l,r].T@x)
    return N,X
def leftH(H,k,L,A,Ab=None):
    """with another bra tensor Ab, orthogonal to A: C for a raised bra, D for a raised ket"""
    if Ab is None:
        N,X=leftcore(H,k,L,A,A)
        for r,x in X.items(): N.H[r]=x+x.T+(N.H[r] if r in N.H else 0)
        N.D=N.C; return N
    N,X=leftcore(H,k,L,A,Ab); M,Y=leftcore(H,k,L,Ab,A); N.D=M.C
    for r in set(X)|set(Y): N.H[r]=sum(z for z in (N.H.get(r),X.get(r),Y[r].T if r in Y else None) if z is not None)
    return N
def rightH(H,k,R,B,Bb=None):
    if Bb is None:
        N,X=rightcore(H,k,R,B,B)
        for r,x in X.items(): N.H[r]=x+x.T+(N.H[r] if r in N.H else 0)
        N.D=N.C; return N
    N,X=rightcore(H,k,R,B,Bb); M,Y=rightcore(H,k,R,Bb,B); N.D=M.C
    for r in set(X)|set(Y): N.H[r]=sum(z for z in (N.H.get(r),X[r].T if r in X else None,Y.get(r)) if z is not None)
    return N
def rightcore(H,k,R,B,Bb):
    """environment on bond k from the one on bond k+1"""
    ci,co=H.ch[k],H.ch[k+1]; keep=[ci.index(i) for i in co if i!=k]; N=Env(); N.C={}; N.H={}
    gk=group(B,1); gb=group(Bb,1); last=np.array(H.last[k],F); hasnew=k in co; nk=len(keep); lastnz=np.nonzero(last)[0]; full=keep==list(range(len(ci)))
    def add(d,key,x):
        if key in d: d[key]+=x
        else: d[key]=x
    def slot(l1,l,m1,m):
        z=N.C.get((l1,l))
        if z is None: z=N.C[l1,l]=np.zeros((len(ci),m,m1),F)
        return z
    X={}
    for (r1,r),m in R.C.items():      # (ch, m_r, m_r1)
        if r not in gk or r1 not in gb: continue
        for l1 in gb[r1]:
            b=Bb[l1,r1]; Q=None
            for l in gk[r]:
                if l1[0]==l[0]+1 and nk and abs(l1[1]-l[1])==1:
                    w=w_pass(l1,l,r1,r)
                    if w:
                        if Q is None: Q=np.matmul(m[:nk],b.T)      # (ch, m_r, m_l1)
                        a=B[l,r]; y=(a@Q.transpose(1,0,2).reshape(a.shape[1],-1)).reshape(len(a),nk,-1).transpose(1,0,2)*F(w)
                        z=slot(l1,l,len(b),len(a))
                        if full: z+=y
                        else: z[keep]+=y
                if l1==l and hasnew:
                    w=w_new(l,r1,r)
                    if w: add(X,l,F(w)*(b@m[-1].T@B[l,r].T))
    if len(lastnz):
        for r in gk:
            for l in gk[r]:
                for l1 in gb.get(r,()):
                    if l1[0]==l[0]+1 and abs(l1[1]-l[1])==1:
                        w=w_end(l1,l,r)
                        if w:
                            y=F(w)*(B[l,r]@Bb[l1,r].T); z=slot(l1,l,len(Bb[l1,r]),len(B[l,r]))
                            for i in lastnz: z[i]+=last[i]*y
    for (l,r),b in B.items():
        if (l,r) not in Bb: continue
        x=None; s=r[0]-l[0]; u=H.mu[k]*s+H.U[k]*(s==2)
        if r in R.H: x=b@R.H[r]
        if u: x=F(u)*b+(0 if x is None else x)
        if x is not None: add(N.H,l,x@Bb[l,r].T)
    return N,X
prv1=lambda r: [(r[0]-1,r[1]+1),(r[0]-1,r[1]-1)] if r[1]>0 else [(r[0]-1,1)]
class Heff:
    """one-site problem on site k: apply(theta). The bra bonds may differ from the ket bonds (sketches)."""
    def __init__(S,H,k,L,R,kk,kb=None):
        S.H=H; S.k=k; S.L=L; S.R=R; S.sq=kb is None; kk=list(kk); S.kb=kb=set(kk if S.sq else kb)
        ci,co=H.ch[k],H.ch[k+1]; keep=[ci.index(i) for i in co if i!=k]; nk=len(keep); S.nk=nk; new=k in co; last=np.array(H.last[k],F); full=len(keep)==len(ci); la=last.any()
        f=lambda C: {q:(m if full else m[:,keep]).reshape(-1,m.shape[2]) for q,m in C.items()} if nk else {}
        g=lambda C: {q:np.tensordot(m,last,([1],[0])) for q,m in C.items()} if la else {}
        h=lambda C: {q:m[:nk].reshape(-1,m.shape[2]) for q,m in C.items()} if nk else {}; o=lambda C: {q:m[-1] for q,m in C.items()} if new else {}
        S.P,S.E,S.Q,S.N=f(L.C),g(L.C),h(R.C),o(R.C)
        S.P2,S.E2=(S.P,S.E) if L.D is L.C else (f(L.D),g(L.D)); S.Q2,S.N2=(S.Q,S.N) if R.D is R.C else (h(R.D),o(R.D)); S.terms=[]
        # forward: ket (l,r) -> bra (l1,r1), charge raised; backward: ket (l1,r1) -> bra (l,r)
        for (l,r) in kk:
            for l1 in up(l):
                if (l1,l) in S.P:
                    for r1 in up(r):
                        if (l1,r1) in kb and (r1,r) in S.Q:
                            w=w_pass(l1,l,r1,r)
                            if w: S.terms.append((0,l1,l,r1,r,F(w)))
                if (l1,l) in S.E and (l1,r) in kb and S.sqR(r):
                    w=w_end(l1,l,r)
                    if w: S.terms.append((2,l1,l,r,r,F(w)))
            if S.sqL(l):
                for r1 in up(r):
                    if (r1,r) in S.N and (l,r1) in kb:
                        w=w_new(l,r1,r)
                        if w: S.terms.append((4,l,l,r1,r,F(w)))
        for (l1,r1) in kk:
            for l in prv1(l1):
                if (l1,l) in S.P2:
                    for r in prv1(r1):
                        if (l,r) in kb and (r1,r) in S.Q2:
                            w=w_pass(l1,l,r1,r)
                            if w: S.terms.append((1,l1,l,r1,r,F(w)))
                if (l1,l) in S.E2 and (l,r1) in kb and S.sqR(r1):
                    w=w_end(l1,l,r1)
                    if w: S.terms.append((3,l1,l,r1,r1,F(w)))
            if S.sqL(l1):
                for r in prv1(r1):
                    if (r1,r) in S.N2 and (l1,r) in kb:
                        w=w_new(l1,r1,r)
                        if w: S.terms.append((5,l1,l1,r1,r,F(w)))
        S.terms.sort(key=lambda t: (t[0],str(t[1:])))
    def sqL(S,l): return S.L.D is S.L.C          # the bra bond on that side equals the ket bond
    def sqR(S,r): return S.R.D is S.R.C
    def apply(S,T):
        H,k=S.H,S.k; O={}; memo={}; nk=S.nk
        def add(key,x):
            if key in O: O[key]+=x
            else: O[key]=x
        for (kind,l1,l,r1,r,w) in S.terms:
            if kind==0:
                q=(0,l1,l,r); Y=memo.get(q)
                if Y is None: t=T[l,r]; Y=memo[q]=(S.P[l1,l]@t).reshape(-1,nk*t.shape[1])                 # (m_l1, ch m_r)
                x=Y@S.Q[r1,r]; x*=w; add((l1,r1),x)
            elif kind==1:
                q=(1,l1,r1,r); Y=memo.get(q)
                if Y is None: t=T[l1,r1]; R=S.Q2[r1,r]; Y=memo[q]=(t@R.T).reshape(len(t)*nk,-1)          # (m_l1 ch, m_r)
                x=S.P2[l1,l].T@Y; x*=w; add((l,r),x)
            elif kind==2: add((l1,r1),w*(S.E[l1,l]@T[l,r]))
            elif kind==3: add((l,r),w*(S.E2[l1,l].T@T[l1,r1]))
            elif kind==4: add((l1,r1),w*(T[l,r]@S.N[r1,r]))
            else: add((l,r),w*(T[l1,r1]@S.N2[r1,r].T))
        for (l,r),t in T.items():
            if (l,r) in S.kb:
                s=r[0]-l[0]; u=H.mu[k]*s+H.U[k]*(s==2)
                if l in S.L.H and S.sqR(r): add((l,r),S.L.H[l]@t)
                if r in S.R.H and S.sqL(l): add((l,r),t@S.R.H[r])
                if u and S.sq: add((l,r),F(u)*t)
        return O
def vdot(a,b): return float(sum(np.vdot(a[k],b[k]).astype(float) for k in a if k in b))
def lanczos(f,x,k):
    """lowest vector of the Krylov space of k applications"""
    n=math.sqrt(vdot(x,x)); V=[{q:m/F(n) for q,m in x.items()}]; T=np.zeros((k,k))
    for i in range(k):
        w=f(V[i])
        for q in V[i]:
            if q not in w: w[q]=np.zeros_like(V[i][q])
        T[i,i]=vdot(V[i],w)
        if i==k-1: break
        for v in V: c=vdot(v,w); w={q:m-F(c)*v[q] for q,m in w.items()}
        for v in V[-2:]: c=vdot(v,w); w={q:m-F(c)*v[q] for q,m in w.items()}
        b=math.sqrt(vdot(w,w))
        if b<1e-6: k=i+1; break
        T[i,i+1]=T[i+1,i]=b; V.append({q:m/F(b) for q,m in w.items()})
    e,u=np.linalg.eigh(T[:k,:k]); u=u[:,0]; x={q:sum(F(c)*v[q] for c,v in zip(u,V)) for q in V[0]}
    return float(e[0]),float(T[0,0]),x
# ================================================= state and sweeps
def one(): return {}
class State:
    """A[k][(l,r)]; the centre site holds the norm. Bonds left of the centre have orthonormal columns, right of it orthonormal rows."""
    def __init__(S,H,N,seed=0,m=1,wN=2,Jmax=2,ref=None):
        S.H=H; n=H.n; rng=np.random.default_rng(seed); S.rng=rng; S.N=N
        S.sec=[]
        ref=[N*k/n for k in range(n+1)] if ref is None else ref
        for k in range(n+1): S.sec.append({(a,j):m for a in range(max(0,N-2*(n-k)),min(2*k,N)+1) for j in range(a%2,min(Jmax,a,2*k-a,N-a,2*(n-k)-(N-a))+1,2) if abs(a-ref[k])<=wN})
        S.sec[0]={(0,0):1}; S.sec[n]={(N,0):1}; S.A=[]
        for k in range(n): S.A.append({(l,r):rng.normal(size=(S.sec[k][l],S.sec[k+1][r])).astype(F) for l in S.sec[k] for r in nxt(l) if r in S.sec[k+1]})
        S.clean()
        S.L=[None]*(n+1); S.R=[None]*(n+1); e=Env(); e.C=e.D={}; e.H={}; S.L[0]=e; S.R[n]=e
        for k in range(n-1,0,-1): S.shift_left(k,None,0)
        S.c=0; S.norm()
    def clean(S):
        """drop sectors that cannot be reached"""
        n=S.H.n
        for _ in range(3):
            for k in range(n):
                ok={r for (l,r) in S.A[k]}
                if k<n-1: S.A[k+1]={q:v for q,v in S.A[k+1].items() if q[0] in ok}
            for k in range(n-1,0,-1):
                ok={l for (l,r) in S.A[k]}; S.A[k-1]={q:v for q,v in S.A[k-1].items() if q[1] in ok}
    def norm(S):
        c=S.A[S.c]; x=math.sqrt(vdot(c,c)); S.A[S.c]={q:v/F(x) for q,v in c.items()}
    def dims(S,k):
        """(multiplets, states) on the bond left of site k"""
        d={l:v.shape[0] for (l,r),v in S.A[k].items()}; return sum(d.values()),sum(v*(l[1]+1) for l,v in d.items())
    def split(S,k,right,D,P=None,p=0):
        """factorise the centre tensor of site k; keep D multiplets; P: directions to add. returns bond matrices {q: C}"""
        T=S.A[k]; g=group(T,1 if right else 0); out={}; US={}
        for q,oth in g.items():
            oth.sort(); M=np.concatenate([T[(l,q)] if right else T[(q,l)].T for l in oth],0); US[q]=(oth,)+svd(M)
        if D is not None:
            w=np.sort(np.concatenate([s for _,u,s,v in US.values()]))[::-1]; cut=w[D] if len(w)>D else -1.; cut=max(cut,1e-7*w[0])
        else: cut=1e-7*max(s[0] for _,u,s,v in US.values())
        tot=0.; kept=0.; new={}; C={}
        for q,(oth,u,s,v) in US.items():
            m=int(np.sum(s>cut)); tot+=float(np.sum(s.astype(float)**2)); kept+=float(np.sum(s[:m].astype(float)**2)); 
            if m: new[q]=(oth,u[:,:m]); C[q]=(s[:m,None]*v[:m])
        S.err=1-kept/tot; ex={}
        if P:      # new directions, orthogonal to the kept ones; the p strongest
            gp=group(P,1 if right else 0); cand={}
            for q,oth in gp.items():
                oth.sort(); o0=new[q][0] if q in new else []; al=sorted(set(oth)|set(o0)); dim={}
                for l in al:
                    x=T.get((l,q) if right else (q,l)); y=P.get((l,q) if right else (q,l)); dim[l]=(x if x is not None else y).shape[0 if right else 1]
                cols=next(iter(P[(l,q) if right else (q,l)] for l in oth)).shape[1 if right else 0]
                M=np.concatenate([(P[(l,q)] if right else P[(q,l)].T) if l in oth else np.zeros((dim[l],cols),F) for l in al],0)
                if q in new:
                    u0=new[q][1]; pos=0; U=np.zeros((len(M),u0.shape[1]),F); a=0; loc={}
                    for l in al: loc[l]=a; a+=dim[l]
                    b=0
                    for l in o0: U[loc[l]:loc[l]+dim[l]]=u0[b:b+dim[l]]; b+=dim[l]
                    for _ in (0,1): M=M-U@(U.T@M)
                else: U=None
                u,s,v=svd(M); cand[q]=(al,dim,U,u,s)
            w=np.sort(np.concatenate([c[4] for c in cand.values()]))[::-1]
            if len(w):
                cu=max(w[p] if len(w)>p else -1.,1e-6*w[0],1e-9)
                for q,(al,dim,U,u,s) in cand.items():
                    room=len(u)-(0 if U is None else U.shape[1]); m=min(int(np.sum(s>cu)),room)
                    if m>0:
                        x=u[:,:m]
                        if U is not None: x=x-U@(U.T@x); x=np.linalg.qr(x)[0]; new[q]=(al,np.concatenate([U,x],1)); C[q]=np.concatenate([C[q],np.zeros((m,C[q].shape[1]),F)],0)
                        else: new[q]=(al,x); ex[q]=m
                    elif U is not None: new[q]=(al,U)
        A={}
        for q,(oth,u) in new.items():
            a=0
            for l in oth:
                d=(T[(l,q) if right else (q,l)] if ((l,q) if right else (q,l)) in T else P[(l,q) if right else (q,l)]).shape[0 if right else 1]
                x=u[a:a+d]; a+=d
                if x.any(): A[(l,q) if right else (q,l)]=np.ascontiguousarray(x if right else x.T)
        return A,C,ex
    def shift_left(S,k,D,p,P=None):
        """move the centre from site k to k-1"""
        A,C,ex=S.split(k,False,D,P,p); S.A[k]=A; T=S.A[k-1]; N={}
        for (l,r),v in T.items():
            if r in C: N[l,r]=v@C[r].T
        S.fill(N,k-1,1,ex); S.A[k-1]=N; S.R[k]=rightH(S.H,k,S.R[k+1],A)
    def shift_right(S,k,D,p,P=None):
        A,C,ex=S.split(k,True,D,P,p); S.A[k]=A; T=S.A[k+1]; N={}
        for (l,r),v in T.items():
            if l in C: N[l,r]=C[l]@v
        S.fill(N,k+1,0,ex); S.A[k+1]=N; S.L[k+1]=leftH(S.H,k,S.L[k],A)
    def fill(S,N,k,side,ex):
        """zero blocks where the new sectors and the grown bonds allow more"""
        dl={}; dr={}
        for (l,r),v in S.A[k].items(): dl[l]=v.shape[0]; dr[r]=v.shape[1]
        for (l,r),v in N.items(): dl[l]=v.shape[0]; dr[r]=v.shape[1]
        (dr if side else dl).update(ex); have={q[side] for q in N}|set(ex)
        for l in dl:
            for r in nxt(l):
                if r in dr and (l,r) not in N and (r if side else l) in have: N[l,r]=np.zeros((dl[l],dr[r]),F)
    def sketch(S,k,right,p):
        """image of the two-site Hamiltonian on random states outside the present bond space, projected on the centre side"""
        H=S.H; rng=S.rng
        if right:      # centre on k, neighbour k+1 has orthonormal rows
            B=S.A[k+1]; dr={r:v.shape[1] for (l,r),v in B.items()}; dl={}
            for (l,r),v in B.items(): dl[l]=v.shape[0]
            cur={r for (l,r) in S.A[k]}; reach={r for l in {l for l,_ in S.A[k]} for r in nxt(l)}; tot=sum(dl.values()); O={}
            for l in {l for r in dr for l in prv(r)}:
                if l[1]<0 or l not in reach: continue
                rs=[r for r in nxt(l) if r in dr]; full=sum(dr[r] for r in rs); have=dl.get(l,0); m=min(full-have,max(2,math.ceil(1.3*p*have/tot)))
                if m<=0: continue
                x=rng.normal(size=(full,m)).astype(F)
                if have:
                    b=np.concatenate([B[l,r].T if (l,r) in B else np.zeros((dr[r],have),F) for r in rs],0)
                    for _ in (0,1): x=x-b@(b.T@x)
                x=np.linalg.qr(x)[0]; a=0
                for r in rs: O[l,r]=np.ascontiguousarray(x[a:a+dr[r]].T); a+=dr[r]
            if not O: return None
            return S.sketch_env(k,True,O)
        B=S.A[k-1]; dl={l:v.shape[0] for (l,r),v in B.items()}; dr={r:v.shape[1] for (l,r),v in B.items()}; reach={l for r in {r for _,r in S.A[k]} for l in prv(r) if l[1]>=0}; tot=sum(dr.values()); O={}
        for r in {r for l in dl for r in nxt(l)}:
            if r not in reach: continue
            ls=[l for l in prv(r) if l in dl and l[1]>=0]; full=sum(dl[l] for l in ls); have=dr.get(r,0); m=min(full-have,max(2,math.ceil(1.3*p*have/tot)))
            if m<=0: continue
            x=rng.normal(size=(full,m)).astype(F)
            if have:
                b=np.concatenate([B[l,r] if (l,r) in B else np.zeros((dl[l],have),F) for l in ls],0)
                for _ in (0,1): x=x-b@(b.T@x)
            x=np.linalg.qr(x)[0]; a=0
            for l in ls: O[l,r]=x[a:a+dl[l]]; a+=dl[l]
        if not O: return None
        return S.sketch_env(k,False,O)
    def heff(S,k): return Heff(S.H,k,S.L[k],S.R[k+1],S.A[k])
    def sketch_env(S,k,right,O):
        H=S.H
        if right:
            E=rightH(H,k+1,S.R[k+2],S.A[k+1],O); kb={(l,r) for l in {l for l,_ in S.A[k]} for r in nxt(l) if r in {q[0] for q in O}}
            return Heff(H,k,S.L[k],E,S.A[k],kb).apply(S.A[k])
        E=leftH(H,k-1,S.L[k-1],S.A[k-1],O); kb={(l,r) for r in {r for _,r in S.A[k]} for l in prv(r) if l in {q[1] for q in O}}
        return Heff(H,k,E,S.R[k+1],S.A[k],kb).apply(S.A[k])
    def sweep(S,D,p,kry=3,log=None):
        """right and back; returns the energy at the last centre"""
        n=S.H.n; E=[]; S.maxerr=0.
        for right in (True,False):
            for k in (range(n-1) if right else range(n-1,0,-1)):
                h=S.heff(k); e,e0,S.A[k]=lanczos(h.apply,S.A[k],kry); E.append(e)
                P=S.sketch(k,right,p) if p else None
                (S.shift_right if right else S.shift_left)(k,D,p,P); S.maxerr=max(S.maxerr,S.err); S.c=k+1 if right else k-1; S.norm()
        S.E=E; return E[-1]
def svd(M):
    try: return np.linalg.svd(M,full_matrices=False)
    except np.linalg.LinAlgError: u,s,v=np.linalg.svd(M.astype(np.float64),full_matrices=False); return u.astype(M.dtype),s.astype(M.dtype),v.astype(M.dtype)
