"""Energy of the state in double precision, with a bound on every rounding error.
Left objects: matrices of operators between the states of a left block; right objects: their duals (partial traces of the density, with
operators to the right). Layout {(q,K): (labels, {(b1,b): (m1,channels,m)}, errors)}: one error bound per channel, in operator norm
(left) or trace norm (right). Labels are paths ((operator, rank after it), ...) from left to right."""
from half import *
import half
from fractions import Fraction
u=2.0**-53
def gam(n): return 1.01*(n+12)*u          # a product with inner length n, its scalar factor and up to eight additions
nf=lambda x: float(np.linalg.norm(x))*(1+1e-10)
nc_=lambda m: np.sqrt(np.einsum('acb,acb->c',m,m))*(1+1e-10)      # norm of every channel
# site operators: rank, charge, sum over components of |coupling coefficient| x norm, {(bra, ket): (elementary operator, coefficient)}
SOP={a:(k,s1-s2,(1.,math.sqrt(2),math.sqrt(3))[k],{(s1,s2):(a,1.)}) for a,(s1,s2,k) in enumerate(OPS)}
SOP[-1]=(0,0,1.,{(s,s):(-1,1.) for s in (0,1,2)}); SOP['C']=(1,1,1.,{(1,0):(4,U4),(2,1):(5,U5)}); SOP['D']=(1,-1,2.,{(0,1):(6,V6),(1,2):(7,V7)})      # (C D)^0 = - sum over spin of c+ c
ALL=range(10); WERR=1e-13
class Proof:
    def __init__(S,A,C,N,W,log=lambda *a:None):
        S.W=W; S.n=n=2*W; S.N=N; S.log=log; S.A=[]; S.iso=[]; S.memo={}
        for a in A:
            out={}; d=0.
            for r,ls in grp(a,1).items():
                ls.sort(); M=np.concatenate([a[l,r].astype(np.float64) for l in ls])
                for _ in (0,1): M=M@(1.5*np.eye(M.shape[1])-.5*(M.T@M))
                G=M.T@M; d=max(d,nf(G-np.eye(len(G)))+gam(len(M))*nf(M)**2); x=0
                for l in ls: m=len(a[l,r]); out[l,r]=M[x:x+m].copy(); x+=m
            S.A.append(out); S.iso.append(d)
        assert max(S.iso)<1e-7
        S.gl=[grp(a,0) for a in S.A]; S.gr=[grp(a,1) for a in S.A]; S.nA=[{q:nf(v) for q,v in a.items()} for a in S.A]
        S.dim=[{(0,0):1}]+[{r:v.shape[1] for (l,r),v in a.items()} for a in S.A]; S.Jm=max(j for d in S.dim for _,j in d); S.st=[sum(m*(j+1) for (_,j),m in d.items()) for d in S.dim]
        C={r:c.astype(np.float64) for r,c in C.items() if r in S.dim[n] and (N-r[0],r[1]) in S.dim[n]}; t=sum(float(np.vdot(C[r],C[N-r[0],r[1]].T)) for r in C); sg=1. if t>0 else -1.
        C={r:(c+sg*C[N-r[0],r[1]].T)/2 for r,c in C.items()}; x=1/math.sqrt(math.fsum(float(np.vdot(c,c)) for c in C.values())); S.C={r:c*x for r,c in C.items()}      # exactly (anti)symmetric under the mirror; norm one up to 1e-12
        S.Rk=[None]*(n+1); S.Rk[n]={(0,0):([()],{(r,r):(c@c.T)[:,None,:] for r,c in S.C.items()},np.array([sum(gam(c.shape[1])*nf(c)**2*math.sqrt(len(c)*(r[1]+1)) for r,c in S.C.items())+1e-12]))}
        for k in range(n-1,-1,-1): S.Rk[k]=S.step(True,k,S.Rk[k+1],1.,[-1])
        log('state: multiplets',[sum(d.values()) for d in S.dim],'isometry error %.1e'%max(S.iso),'trace-1 %.1e'%(S.Rk[0][0,0][1][O0,O0][0,0,0]-1),'density error %.1e'%S.Rk[0][0,0][2][0])
    def step(S,right,k,X,size,ops,keep=None):
        """One site: every channel meets every operator of ops. size: bound on the norm of the exact input channels. keep(q,K): channels wanted"""
        A=S.A[k]; nA=S.nA[k]; nb=S.gr[k] if right else S.gl[k]; parts={}; Y={}; D=S.dim[k if right else k+1]; out={}
        f=(lambda c1,c: 1.001*math.sqrt(min(D[c1]*(c1[1]+1),D[c]*(c[1]+1)))) if right else (lambda c1,c: 1.001*math.sqrt(S.Jm+1)); d=3*S.iso[k]      # reduced Frobenius norm to trace or operator norm
        for (q,K),(lab,E,er) in X.items():
            for a in ops:
                k2,q2=SOP[a][:2]
                for K1 in range(abs(K-k2),K+k2+1,2):
                    t=(q-q2,K1) if right else (q+q2,K1)
                    if keep is None or keep(*t): parts.setdefault(t,[]).append(((q,K),a,[x if a==-1 else ((a,K),)+x if right else x+((a,K1),) for x in lab]))
        for t,ps in parts.items():
            off=[0]
            for p in ps: off.append(off[-1]+len(p[2]))
            acc={}; ae={}; err=np.zeros(off[-1]); N={}
            for (t0,a,_),o in zip(ps,off):
                left,rt=(t,t0) if right else (t0,t); tab=SOP[a][3]; ket={s2:s1 for s1,s2 in tab}; nc=len(X[t0][0]); err[o:o+nc]=SOP[a][2]*(X[t0][2]*(1+d)+d*size)
                for (b1,b),m in X[t0][1].items():
                    if b not in nb or b1 not in nb: continue
                    for c in nb[b]:
                        s2=(b[0]-c[0]) if right else (c[0]-b[0])
                        if s2 not in ket: continue
                        s1=ket[s2]
                        for c1 in nb[b1]:
                            if (b1[0]-c1[0] if right else c1[0]-b1[0])!=s1 or not abs(c1[1]-c[1])<=t[1]<=c1[1]+c[1]: continue
                            e,co=tab[s1,s2]; w=co*factor(left,e,rt,s1,s2,(c1[1],c[1],b1[1],b[1]) if right else (b1[1],b[1],c1[1],c[1]))
                            if abs(w)<1e-14: continue
                            y=Y.get((t0,b1,b,c))
                            if y is None:
                                a2=(c,b) if right else (b,c); y=(m.reshape(-1,m.shape[2])@(A[a2].T if right else A[a2])).reshape(m.shape[0],nc,-1); y=Y[t0,b1,b,c]=(y,gam(m.shape[2])*nA[a2]*nc_(m)+WERR*nc_(y))
                            q=(o,b1,c1,c)
                            if q in acc: acc[q]+=w*y[0]; ae[q]+=abs(w)*y[1]
                            else: acc[q]=w*y[0]; ae[q]=abs(w)*y[1]
            for (o,b1,c1,c),z in acc.items():
                a1=(c1,b1) if right else (b1,c1); y=((A[a1] if right else A[a1].T)@z.reshape(len(z),-1)).reshape(-1,z.shape[1],z.shape[2])
                if (c1,c) not in N: N[c1,c]=np.zeros((D[c1],off[-1],D[c]))
                N[c1,c][:,o:o+z.shape[1]]+=y; err[o:o+z.shape[1]]+=f(c1,c)*(gam(len(z))*nA[a1]*nc_(z)+ae[o,b1,c1,c])
            out[t]=([x for p in ps for x in p[2]],N,err)
        return out
    def join(S,X,sX,Y,sY):
        """{path: (value, error)}"""
        out={}
        for t in X:
            if t not in Y: continue
            (la,E,eX),(lb,G,eY)=X[t],Y[t]; v=np.zeros((len(la),len(lb))); e=(t[1]+1)*1.001*(np.outer(eX,sY+eY)+sX*eY[None,:])
            for q in E:
                if q in G: x,y=E[q].transpose(1,0,2).reshape(len(la),-1),G[q].transpose(1,0,2).reshape(len(lb),-1).T; v+=x@y; e+=gam(x.shape[1])*np.outer(nc_(E[q]),nc_(G[q]))
            for i,p in enumerate(la):
                for j,r in enumerate(lb): out[p+r]=(v[i,j],e[i,j])
        return out
    def ident(S,k): return {(0,0):([()],{(l,l):np.eye(m)[:,None,:] for l,m in S.dim[k].items()},np.zeros(1))}
    def stack(S,X,Z):
        """channels of X, then those of Z (one type of channel)"""
        if X is None: return Z
        (t,(la,E,e)),(t2,(lb,G,g))=*X.items(),*Z.items(); assert t==t2; N={}
        for q in {*E,*G}: s=(E[q] if q in E else G[q]).shape; N[q]=np.concatenate([E[q] if q in E else np.zeros((s[0],len(la),s[2])),G[q] if q in G else np.zeros((s[0],len(lb),s[2]))],1)
        return {t:(la+lb,N,np.concatenate([e,g]))}
    def pick(S,X,i): t,(la,E,e)=next(iter(X.items())); return {t:(la[i],{q:np.ascontiguousarray(m[:,i]) for q,m in E.items()},e[i])}
    def rows(S,U=8.):
        """energy (value, error) of rows one and two: their ring hops, interactions and the hops between them"""
        W,n=S.W,S.n; tot=[]; err=0.; X=None; one=slice(0,1)
        def put(f,v): tot.append(f*v[0]); return abs(f)*v[1]
        for k in range(W,n):
            x=k-W; R=S.Rk[k+1]; err+=put(2*U,S.join(S.ident(k),1.,S.step(True,k,R,1.,[2]),1.)[(2,0),])
            for i in ([x-1] if x else [])+([0] if x==W-1 and W>2 else []):      # ring hops from site i of row one that end here; two rows, and the Hermitian conjugate
                err+=put(4,S.join(S.step(False,k,S.pick(X,slice(i,i+1)),1.,['D'],keep=lambda q,K: K==0),2.,R,1.)[('C',1),('D',0)])
            Z=S.step(False,k,S.ident(k),1.,['C']); X=S.stack(X if X is None else S.step(False,k,X,1.,[-1]),Z)
        E,eX=X[CT][1:]; loc=0.; bar=lambda r: (S.N-r[0],r[1])
        for (r1,r),m in E.items():      # hop from site x of row one to its neighbour in row two, the mirror image of site W-1-x of row one
            q=(bar(r),bar(r1))
            if q not in E or r not in S.C or r1 not in S.C: continue
            y=(m.reshape(-1,m.shape[2])@S.C[r]).reshape(m.shape[0],-1); z=np.ascontiguousarray(E[q][:,::-1].transpose(1,0,2)); z=z.reshape(-1,z.shape[2]); g=y@z; tot.append(2*(-1)**r[0]*mirror_sign(r1[1],r[1])*float(np.vdot(S.C[r1],g)))
            loc+=(gam(m.shape[2])+gam(z.shape[0])+gam(g.size)+WERR)*nf(m)*nf(S.C[r])*nf(z)*nf(S.C[r1])
        return math.fsum(tot),err+4*sum(eX+eX[::-1]+eX*eX[::-1])+8*loc+1e-12
    def vertical(S):
        """{(c0,c1,W+x): values of (pair operator on c0, c1) x annihilator on W+x} for the column pairs (c0,c1) and x in c0, c1"""
        W,n=S.W,S.n; Y=None; out={}
        for k in range(n-1,W-1,-1): Z=S.step(True,k,S.Rk[k+1],1.,['D']); Y=S.stack(Y if Y is None else S.step(True,k,Y,2.,[-1]),Z)      # channel i belongs to x = W-1-i
        for c0 in range(W-2,-1,-2):
            for i in (0,1): out[c0,c0+1,W+c0+1-i]=S.join(S.ident(c0),1.,S.step(True,c0,S.step(True,c0+1,S.pick(Y,slice(i,i+1)),2.,ALL),4.,ALL,keep=lambda q,K: (q,K)==O0),8.)
            if c0:
                Y=S.pick(Y,slice(2,None)); Y={t:(la,{q:m for q,m in E.items()},e) for t,(la,E,e) in Y.items()}
                for k in (c0+1,c0): Y=S.step(True,k,Y,2.,[-1])
        return out
    def cluster(S,sites):
        """expectation values of all scalar operators on four sites of row zero"""
        key=('L',sites[:2],sites[2])
        if key not in S.memo:
            X=S.step(False,sites[0],S.ident(sites[0]),1.,ALL)
            for k in range(sites[0]+1,sites[1]): X=S.step(False,k,X,2.,[-1])
            X=S.step(False,sites[1],X,2.,ALL)
            for k in range(sites[1]+1,sites[2]): X=S.step(False,k,X,3.,[-1])
            S.memo[key]=X
        X=S.memo[key]; key=('R',sites[2:])
        if key not in S.memo:
            Y=S.step(True,sites[3],S.Rk[sites[3]+1],1.,ALL)
            for k in range(sites[3]-1,sites[2],-1): Y=S.step(True,k,Y,2.,[-1])
            S.memo[key]=S.step(True,sites[2],Y,2.,ALL)
        return S.join(X,3.,S.memo[key],3.)
