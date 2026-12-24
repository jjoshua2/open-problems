"""Cluster expectation values of a symmetric matrix-product state: all scalar operators on two to four sites, as coefficients of
paths ((T_a1 T_a2)^K2 T_a3)^K3 T_a4)^0. Site operators T_a: ten multiplets, unit norm. Everything in double precision."""
from hub import *
import hub
F8=np.float64
# (s', s, 2k): bra and ket multiplet, rank
OPS=[(0,0,0),(1,1,0),(2,2,0),(1,1,2),(1,0,1),(2,1,1),(0,1,1),(1,2,1),(2,0,0),(0,2,0)]
QOP=[a-b for a,b,_ in OPS]
@lru_cache(None)
def Wg(k1,s1,s2,k2,K,a1,a2,b1,b2):
    """A[a1,b1]^T X^{k1}(a1,a2) A[a2,b2] x this = block (b1,b2) of [X^{k1} x T^{k2}(s1,s2)]^K"""
    if not (abs(k1-k2)<=K<=k1+k2 and (k1+k2+K)%2==0 and abs(a1-a2)<=k1<=a1+a2 and abs(b1-b2)<=K<=b1+b2): return 0.
    t=0.; M=0
    # rotation invariance: use one component M of the result; sum over it replaced by all for safety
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
                    t+=x0*c0*tau(k1,mu1,a1,ma1,a2,ma2)*nu(a1,a2)*tau(k2,mu2,JS[s1],m1,JS[s2],m2)*cg(a1,ma1,JS[s1],m1,b1,mb1)*cg(a2,ma2,JS[s2],m2,b2,mb2)
    return t/nu(b1,b2)
@lru_cache(None)
def Wp(k,s,a1,a2,b1,b2):
    """a site outside the operator: identity on multiplet s (without the parity sign)"""
    return Wg(k,s,s,0,k,a1,a2,b1,b2)*math.sqrt(JS[s]+1)
class Chain:
    """all tensors left-orthonormal, with the density of every bond"""
    def __init__(S,st):
        n=st.H.n; S.n=n; S.A=[{q:v.astype(F8) for q,v in a.items()} for a in st.A]
        assert st.c==0
        for k in range(n-1):
            g=group(S.A[k],1); N={}; C={}
            for r,ls in g.items():
                M=np.concatenate([S.A[k][l,r] for l in ls],0); u,s,v=np.linalg.svd(M,full_matrices=False); m=int(np.sum(s>1e-12)); a=0
                if not m: continue
                C[r]=s[:m,None]*v[:m]
                for l in ls: d=len(S.A[k][l,r]); N[l,r]=u[a:a+d,:m]; a+=d
            S.A[k]=N; S.A[k+1]={(l,r):C[l]@v for (l,r),v in S.A[k+1].items() if l in C}
        x=math.sqrt(vdot(S.A[-1],S.A[-1])); S.A[-1]={q:v/x for q,v in S.A[-1].items()}
        S.R=[None]*(n+1); S.R[n]={r:np.eye(v.shape[1]) for (l,r),v in S.A[-1].items()}
        for k in range(n-1,-1,-1):
            N={}
            for (l,r),v in S.A[k].items():
                if r in S.R[k+1]: N[l]=N.get(l,0)+v@S.R[k+1][r]@v.T
            S.R[k]=N
        S.gl=[group(a,0) for a in S.A]; S.gr=[group(a,1) for a in S.A]
    # environments: {(q,K): (labels, {(b1,b2): (m1,nc,m2)})}
    def lpass(S,k,X):
        out={}; A=S.A[k]; g=S.gl[k]
        for (q,K),(lab,E) in X.items():
            N={}
            for (l1,l),m in E.items():
                if l not in g or l1 not in g: continue
                for r in g[l]:
                    s=r[0]-l[0]; Y=None
                    for r1 in g[l1]:
                        if r1[0]-l1[0]!=s: continue
                        w=Wp(K,s,l1[1],l[1],r1[1],r[1])*(-1)**(q*s)
                        if abs(w)<1e-14: continue
                        if Y is None: Y=m.reshape(-1,m.shape[2])@A[l,r]
                        b=A[l1,r1]; y=w*(b.T@Y.reshape(len(b),-1)).reshape(b.shape[1],len(lab),-1)
                        N[r1,r]=N[r1,r]+y if (r1,r) in N else y
            out[q,K]=(lab,N)
        return out
    def lput(S,k,X,first=False):
        """apply all ten site operators"""
        A=S.A[k]; g=S.gl[k]; parts={}
        if first: X={(0,0):([()],{(l,l):np.eye(A[l,g[l][0]].shape[0])[:,None,:] for l in g})}
        for (q,K),(lab,E) in X.items():
            for a,(s1,s2,k2) in enumerate(OPS):
                for K2 in range(abs(K-k2),K+k2+1,2):
                    q2=q+s1-s2; N={}
                    for (l1,l),m in E.items():
                        if l not in g or l1 not in g: continue
                        for r in g[l]:
                            if r[0]-l[0]!=s2: continue
                            Y=None
                            for r1 in g[l1]:
                                if r1[0]-l1[0]!=s1: continue
                                w=Wg(K,s1,s2,k2,K2,l1[1],l[1],r1[1],r[1])
                                if abs(w)<1e-14: continue
                                if Y is None: Y=m.reshape(-1,m.shape[2])@A[l,r]
                                b=A[l1,r1]; y=w*(b.T@Y.reshape(len(b),-1)).reshape(b.shape[1],len(lab),-1)
                                N[r1,r]=N[r1,r]+y if (r1,r) in N else y
                    if N: parts.setdefault((q2,K2),[]).append(([(x+((a,K2),)) for x in lab],N))
        return S.merge(parts)
    def merge(S,parts):
        out={}
        for t,ps in parts.items():
            lab=[x for p in ps for x in p[0]]; keys={k for p in ps for k in p[1]}; N={}
            for key in keys:
                sh=next(p[1][key].shape for p in ps if key in p[1]); N[key]=np.concatenate([p[1][key] if key in p[1] else np.zeros((sh[0],len(p[0]),sh[2])) for p in ps],1)
            out[t]=(lab,N)
        return out
    def rpass(S,k,X):
        out={}; A=S.A[k]; g=S.gr[k]
        for (q,K),(lab,E) in X.items():
            N={}
            for (r1,r),m in E.items():      # (m1,nc,m2)
                if r not in g or r1 not in g: continue
                for l in g[r]:
                    s=r[0]-l[0]; Y=None
                    for l1 in g[r1]:
                        if r1[0]-l1[0]!=s: continue
                        w=Wp(K,s,l1[1],l[1],r1[1],r[1])*(-1)**(q*s) if abs(l1[1]-l[1])<=K<=l1[1]+l[1] else 0.
                        if abs(w)<1e-14: continue
                        if Y is None: Y=m.reshape(-1,m.shape[2])@A[l,r].T
                        b=A[l1,r1]; y=w*(b@Y.reshape(b.shape[1],-1)).reshape(len(b),len(lab),-1)
                        N[l1,l]=N[l1,l]+y if (l1,l) in N else y
            out[q,K]=(lab,N)
        return out
    def rput(S,k,X,first=False):
        """site operators from the right: a channel (q,K) on the left bond, continued by T_a into the channel of X"""
        A=S.A[k]; g=S.gr[k]; parts={}
        if first: X={(0,0):([()],{(r,r):S.R[k+1][r][:,None,:] for r in g if r in S.R[k+1]})}
        for (q,K),(lab,E) in X.items():
            for a,(s1,s2,k2) in enumerate(OPS):
                for K0 in range(abs(K-k2),K+k2+1,2):
                    N={}
                    for (r1,r),m in E.items():
                        if r not in g or r1 not in g: continue
                        for l in g[r]:
                            if r[0]-l[0]!=s2: continue
                            Y=None
                            for l1 in g[r1]:
                                if r1[0]-l1[0]!=s1: continue
                                w=Wg(K0,s1,s2,k2,K,l1[1],l[1],r1[1],r[1])
                                if abs(w)<1e-14: continue
                                if Y is None: Y=m.reshape(-1,m.shape[2])@A[l,r].T
                                b=A[l1,r1]; y=w*(b@Y.reshape(b.shape[1],-1)).reshape(len(b),len(lab),-1)
                                N[l1,l]=N[l1,l]+y if (l1,l) in N else y
                    if N: parts.setdefault((q-(s1-s2),K0),[]).append((lab_ext(lab,a,K),N))
        return S.merge(parts)
def lab_ext(lab,a,K): return [((a,K),)+x for x in lab]
def close(L,R):
    """{path: value}"""
    out={}
    for t in L:
        if t not in R: continue
        la,E=L[t]; lb,G=R[t]; v=np.zeros((len(la),len(lb)))
        for key in E:
            if key in G: x,y=E[key],G[key]; v+=x.transpose(1,0,2).reshape(len(la),-1)@y.transpose(1,0,2).reshape(len(lb),-1).T
        for i,p in enumerate(la):
            for j,q in enumerate(lb): out[p+q]=v[i,j]
    return out
# ---------- cluster operators as paths: explicit matrices in the Jordan-Wigner order of the cluster; site basis e, up, dn, d
def comp(a):
    s1,s2,k=OPS[a]; idx={0:[(0,0)],1:[(1,1),(2,-1)],2:[(3,0)]}; T=np.zeros((k+1,4,4))
    for i,m in idx[s1]:
        for j,n in idx[s2]:
            for z,mu in enumerate(ms(k)): T[z,i,j]=tau(k,mu,JS[s1],m,JS[s2],n)
    return T
COMP=[comp(a) for a in range(10)]
@lru_cache(None)
def paths(n):
    """[(path, norm^2)] of all scalars on n sites; path = ((a1,K1),(a2,K2),...)"""
    ps=[((),0,0,1.)]
    for i in range(n):
        new=[]
        for p,q,K,w in ps:
            for a,(s1,s2,k) in enumerate(OPS):
                for K2 in range(abs(K-k),K+k+1,2): new.append((p+((a,K2),),q+s1-s2,K2,w*(K2+1)/((K+1)*(k+1))))
        ps=new
    return [(p,w) for p,q,K,w in ps if q==0 and K==0]
@lru_cache(None)
def CGT(k1,k2,K): return np.array([[[cg(k1,m1,k2,m2,K,M) for M in ms(K)] for m2 in ms(k2)] for m1 in ms(k1)])
def coefs(O,n):
    """path coefficients of a rotation- and number-conserving matrix O on n sites: O = sum c_p O_p. O: (4^n,4^n)"""
    X=O.reshape([4]*(2*n)).transpose([z for i in range(n) for z in (i,n+i)]).reshape([16]*n); cur={((),0,0):X.reshape(1,-1)}      # (component of K, rest)
    for i in range(n):
        new={}
        for (p,q,K),x in cur.items():
            x=x.reshape(K+1,16,-1)
            for a,(s1,s2,k) in enumerate(OPS):
                y=np.einsum('mxr,zx->mzr',x,COMP[a].reshape(k+1,16)); 
                if not y.any(): continue
                for K2 in range(abs(K-k),K+k+1,2): new[p+((a,K2),),q+s1-s2,K2]=np.einsum('mzr,mzM->Mr',y,CGT(K,k,K2))
        cur=new
    nr=dict(paths(n)); return {p:float(x[0,0])/nr[p] for (p,q,K),x in cur.items() if K==0 and q==0 and x.size==1}
def expect(ch,sites,O):
    """energy of a cluster operator from scratch (test)"""
    v=cluster(ch,sites); return sum(c*v[p] for p,c in coefs(O,len(sites)).items())
def cluster(ch,sites):
    n=len(sites); h=(n+1)//2; X=None
    for i,s in enumerate(sites[:h]):
        X=ch.lput(s,X,first=i==0)
        for k in range(s+1,sites[i+1] if i<h-1 else s+1): X=ch.lpass(k,X)
    if n==1: return {p:sum(np.vdot(m[:,j],ch.R[sites[0]+1][b2]) for (b1,b2),m in E.items() if b1==b2 and b2 in ch.R[sites[0]+1]) for t,(lab,E) in X.items() if t==(0,0) for j,p in enumerate(lab)}
    Y=None
    for i in range(n-1,h-1,-1):
        s=sites[i]; Y=ch.rput(s,Y,first=i==n-1)
        for k in range(s-1,sites[i-1],-1): Y=ch.rpass(k,Y)
    return close(X,Y)
def fermions(n):
    """annihilators [site][spin] on the cluster"""
    c={0:np.array([[0,1,0,0],[0,0,0,0],[0,0,0,1],[0,0,0,0]],float),1:np.array([[0,0,1,0],[0,0,0,-1],[0,0,0,0],[0,0,0,0]],float)}; P=np.diag([1.,-1,-1,1]); out=[]
    for i in range(n):
        o=[]
        for s in (0,1):
            m=np.eye(1)
            for j in range(n): m=np.kron(m,P if j<i else c[s] if j==i else np.eye(4))
            o.append(m)
        out.append(o)
    return out
