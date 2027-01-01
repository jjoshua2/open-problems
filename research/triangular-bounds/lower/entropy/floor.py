"""Floor on the ground-state energy per site of the spin-1/2 triangular magnet, J1 = 1 and J2 = 0 or 1/8, from the entropy
condition S(c|B) >= 0 on 16 or 18 sites; for the infinite lattice and for QMBL's periodic cells.  The argument is in README.md.
    OPENBLAS_NUM_THREADS=4 python floor.py c16_J2_0.npz [--cells-only]        (about 5 minutes, 3 GB)"""
import os
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'): os.environ.setdefault(v,'4')
import numpy as np, ctypes, math, time, sys
from fractions import Fraction
START=time.time()
def say(*a,**k): print(f'[{time.time()-START:6.1f} s]',*a,file=sys.stderr,flush=True)
# Site (x, y) = x*a1 + y*a2; neighbours differ by +-(1,0), +-(0,1), +-(1,-1), second neighbours by +-(1,1), +-(2,-1), +-(1,-2).
NEIGHBOURS=((1,0),(0,1),(1,-1)); SECOND=((1,1),(2,-1),(1,-2)); J2=Fraction(0)          # J2: coupling of the second neighbours, in units of J1
def affine(a,b,c,d,e,f): return lambda p:(a*p[0]+b*p[1]+e,c*p[0]+d*p[1]+f)
# The cluster C in use: its sites (c is the last one, B are the others), the six symmetries it has (made from a turn by 120 degrees and a mirror), and its
# overlaps with its images: (sites R, lattice symmetry h) with R and h(R) inside C.  CLASSES and PAIRS say how the numbers on each overlap are stored.
SITES=[]; MOVES=[]; OVERLAPS=[]; CLASSES=[]; PAIRS=[]
def use(sites,turn_,mirror_,overlaps,classes_and_pairs):
    global turn,mirror
    turn,mirror=affine(*turn_),affine(*mirror_); SITES[:]=sites; MOVES[:]=[lambda p:p,turn,lambda p:turn(turn(p)),mirror,lambda p:mirror(turn(p)),lambda p:mirror(turn(turn(p)))]
    OVERLAPS[:]=[([p for p in SITES if p not in out],affine(*h)) for out,h in overlaps]; PATHS.clear(); CLASSES[:],PAIRS[:]=classes_and_pairs()
u=2.0**-53; f32=np.float32
def gam(n): return 1.01*n*u
def nf(X): return float(np.linalg.norm(X))*(1+1e-9)

class Paths:
    """Spin-coupling paths of N spins 1/2 (partial spins 0, S_1, S_12, ... , times two), listed per total spin S (times two) with
    equal last parts next to each other.  A rotation-invariant operator is one matrix per S; the exchange of two spins that are
    neighbours in the order is made of 2 x 2 blocks (Young's orthogonal form)."""
    def __init__(s,N):
        s.N=N; r={0:[(0,)]}
        for _ in range(N):
            q={}
            for S in sorted(r):
                for p in r[S]:
                    for d in (-1,1):
                        if S+d>=0: q.setdefault(S+d,[]).append(p+(S+d,))
            r=q
        s.p={S:sorted(v,key=lambda p:p[::-1]) for S,v in sorted(r.items())}; s.dim={S:len(v) for S,v in s.p.items()}; s.at={S:{p:i for i,p in enumerate(v)} for S,v in s.p.items()}; s.sw={}; s.ct={}
    def swap(s,j,S):
        if (j,S) not in s.sw:
            i=[];k=[];d=[];f=[]
            for a,p in enumerate(s.p[S]):
                if p[j]==p[j+2] and p[j+1]>p[j]:
                    if p[j]==0: f.append(a)
                    else: i.append(a); k.append(s.at[S][p[:j+1]+(p[j]-1,)+p[j+2:]]); d.append(p[j]+1)
            d=np.array(d,float)[:,None]; s.sw[j,S]=(np.array(i,int),np.array(k,int),1/d,np.sqrt((d-1)*(d+1))/d,np.array(f,int))
        return s.sw[j,S]
    def apply(s,w,S,V):
        """The exchanges w, one after the other, applied to the columns of V.  Rounding: at most 5 len(w) u |V|_F."""
        if HELPER is not None: return s.apply_c(w,S,V)
        V=V.copy(); q=[s.swap(j,S) for j in w]
        for a in range(0,V.shape[1],64):
            x=V[:,a:a+64].copy()
            for i,k,c,o,f in q:
                y=x[i]; z=x[k]; x[i]=o*z-c*y; x[k]=o*y+c*z
                if len(f): x[f]=-x[f]
            V[:,a:a+64]=x
        return V
    def apply_c(s,w,S,V):
        """The same arithmetic in C (exchange.c), several threads."""
        V=np.array(V,order='C'); dt=V.dtype.type; ptr=lambda x:x.ctypes.data_as(ctypes.c_void_p)
        for j in w:
            if (j,S,dt) not in s.ct: i,k,c,o,f=s.swap(j,S); s.ct[j,S,dt]=[i.astype(np.int32),k.astype(np.int32),c[:,0].astype(dt),o[:,0].astype(dt),f.astype(np.int32)]
        q=[s.ct[j,S,dt] for j in w]; A=ctypes.c_void_p*len(w); i,k,c,o,f=[A(*[x[t].ctypes.data for x in q]) for t in range(5)]; n=np.array([len(x[0]) for x in q],np.int64); m=np.array([len(x[4]) for x in q],np.int64)
        if len(w): (HELPER.swaps32 if dt==f32 else HELPER.swaps64)(ptr(V),ctypes.c_long(V.shape[0]),ctypes.c_long(V.shape[1]),ctypes.c_int(len(w)),i,k,c,o,ptr(n),f,ptr(m))
        return V
    def cut(s,n):          # the paths of S, sorted by the spin of the first n sites: S -> [(that spin, slice)]
        if n not in s.ct:
            dim=paths(n).dim; o={}
            for S,v in s.p.items():
                o[S]=[]; a=0
                while a<len(v): k=dim[v[a][n]]; o[S].append((v[a][n],slice(a,a+k))); a+=k
            s.ct[n]=o
        return s.ct[n]
PATHS={}
HELPER=None; _so=os.path.join(os.path.dirname(os.path.abspath(__file__)),'exchange.so')          # optional, see README.md
if os.path.exists(_so): HELPER=ctypes.CDLL(_so)
def paths(n):
    if n not in PATHS: PATHS[n]=Paths(n)
    return PATHS[n]
def word(order):
    """Exchanges of neighbours that bring a list into the given order (order[k] = old place of the k-th entry)."""
    cur=list(range(len(order))); w=[]
    for k,x in enumerate(order):
        i=cur.index(x)
        while i>k: cur[i-1],cur[i]=cur[i],cur[i-1]; w.append(i-1); i-=1
    return w
def moved(sites,f): return word([sites.index(f(p)) for p in sites])           # the permutation of the sites by the map f
def front(R): return word([SITES.index(p) for p in R]+[i for i,p in enumerate(SITES) if p not in R])   # brings these sites to the front

def loewdin(Y,k=3):
    for _ in range(k): w,q=np.linalg.eigh(Y.T@Y); Y=Y@((q/np.sqrt(w))@q.T)
    return Y
def gram(A,m=128):
    """A^T A summed over chunks of rows, and a bound on its rounding error in Frobenius norm."""
    o=np.zeros((A.shape[1],)*2)
    for i in range(0,len(A),m): x=A[i:i+m]; o+=x.T@x
    return o,gam(min(m,len(A))+len(A)//m+2)*nf(A)**2*1.01
def polar(V):
    """Bound on |V - V'|_F, V' the matrix with orthonormal columns nearest to V."""
    g,e=gram(V); g[np.arange(len(g)),np.arange(len(g))]-=1; return 1.01*(nf(g)+e)
class Basis:
    """Orthonormal basis of the paths of all spins of C adapted to the symmetries of C.  blocks: (S, dimension g of the representation, columns, [U_1..U_g],
    [bounds on |U_p - exact|_F]).  An operator with these symmetries is sum_p U_p Z U_p^T with one matrix Z per block."""
    def __init__(s):
        N=len(SITES); R=s.R=paths(N); wr=moved(SITES,turn); wm=moved(SITES,mirror); s.blocks=[]; rng=np.random.default_rng(0)
        cyc=lambda f:tuple(len(o) for o in {frozenset([p,f(p),f(f(p))]) for p in SITES})
        def fixed(cy,k):       # spin configurations with k spins up that a permutation with these cycle lengths leaves alone
            p=[1]+[0]*k
            for l in cy: p=[p[i]+(p[i-l] if i>=l else 0) for i in range(k+1)]
            return p[k]
        for S,n in R.dim.items():
            tot=0; ap=lambda w,V:R.apply(w,S,V); lw=5*(2*len(wr)+len(wm))*u; k=(N-S)//2; a,b,c=(fixed(q,k)-(fixed(q,k-1) if k else 0) for q in ((1,)*N,cyc(turn),cyc(mirror)))
            for kind,d in enumerate(((a+2*b+3*c)//6,(a+2*b-3*c)//6,(a-b)//3)):       # A1, A2, E: multiplicities from the characters
                if d==0: continue
                def P(V):      # projector on A1, on A2, or on the mirror-even partner of E
                    x=ap(wr,V); y=ap(wr,x); Y=(V+x+y)/3 if kind<2 else (2*V-x-y)/3; z=ap(wm,Y); return (Y-z)/2 if kind==1 else (Y+z)/2
                Y=loewdin(P(rng.normal(size=(n,d)).astype(f32)).astype(float)); Y=loewdin(P(Y),2); d1=nf(Y-P(Y))+(lw+8*u)*d**.5; g,e=gram(Y); eta=nf(g-np.eye(d))+e+2*d1; assert eta<1e-3
                L=[Y]; E=[d1+.51*eta*1.01]
                if kind==2: L.append((ap(wr,Y)+Y/2)*(2/3**.5)); E.append(1.8*d1+.51*eta*1.01+(lw+8*u)*1.3*d**.5)
                s.blocks.append((S,len(L),d,L,E)); tot+=len(L)*d
            assert tot==n
    def turned(s,R,dt=float):       # the same basis with the sites of a region brought to the front, and the error bounds
        w=front(R); return [[s.R.apply(w,S,x).astype(dt) for x in L] for S,g,d,L,E in s.blocks],[[e+5*len(w)*u*d**.5*1.01 for e in E] for S,g,d,L,E in s.blocks]
def lift(bas,n,V,EV,X,out,err):
    """out[block] += (1/g) sum_p V_p^T X V_p for X on the first n sites; err[block] += bound on the error."""
    cut=bas.R.cut(n); nx=max(nf(x) for x in X.values())
    for b,(S,g,d,_,_) in enumerate(bas.blocks):
        for v,ev in zip(V[b],EV[b]):
            Y=np.empty_like(v)
            for q,l in cut[S]: np.matmul(X[q],v[l],out=Y[l])
            out[b]+=(v.T@Y)/g; err[b]+=(gam(len(v)+20)*nf(v)*(nf(Y)+1.01*nx)+2.01*ev*nx)/g
def lift32(bas,n,V,X,out):
    cut=bas.R.cut(n)
    for b,(S,g,d,_,_) in enumerate(bas.blocks):
        for v in V[b]:
            Y=np.empty_like(v)
            for q,l in cut[S]: np.matmul(X[q],v[l],out=Y[l])
            out[b]+=(v.T@Y)*f32(1/g)

# ---------- data: operators on regions in a compact form ----------
def classes(sites,irreps,beta,seed):
    """For every spin and symmetry class of a region: eigenvectors of its Heisenberg model and weights exp(-beta E/4)."""
    rp=paths(len(sites)); rng=np.random.default_rng(seed); out={}; ix={p:i for i,p in enumerate(sites)}
    ex=[]
    for x,y in sites:
        for a,b in NEIGHBOURS:
            if (x+a,y+b) in ix: o=list(range(len(sites))); i,j=ix[x,y],ix[x+a,y+b]; o[i],o[j]=j,i; ex.append(word(o))
    for S,n in rp.dim.items():
        I=np.eye(n); H=sum(.5*rp.apply(w,S,I) for w in ex); D={}
        for k,(g,pr) in enumerate(irreps):
            Pm=np.zeros((n,n))
            for co,f in pr:
                w=tuple(moved(sites,f))
                if w not in D: D[w]=rp.apply(list(w),S,I)
                Pm+=co*D[w]
            d=int(round(np.trace(Pm))); om=rng.normal(size=(n,d))
            if d: Y=loewdin(Pm@om); h=Y.T@H@Y; e,v=np.linalg.eigh((h+h.T)/2); v=v*np.where(v.T@rng.normal(size=d)<0,-1.,1.); out[S,k]=(g,Y@v,e)
    e0=min(float(e[0]) for _,_,e in out.values()); Z=sum((S+1)*g*np.exp(-beta*(e-e0)).sum() for (S,k),(g,B,e) in out.items())
    return {k:(g,B,(np.exp(-beta*(e-e0))/Z)**.25) for k,(g,B,e) in out.items()}
def plan(cl,pairs):
    """Which numbers are stored: for (class, class') in pairs the coefficients between their vectors, by decreasing weight."""
    key=[];ref=[]
    for (S,k),(g,B,w) in cl.items():
        for a,b in pairs:
            if a==k and (S,b) in cl:
                w2=cl[S,b][2]; t=((S+1)*g)**.5*w[:,None]*w2; i,j=np.triu_indices(len(w)) if a==b else [x.ravel() for x in np.indices(t.shape)]; ref.append((S,a,b,i,j,t)); key.append(t[i,j])
    return ref,np.argsort(-np.concatenate(key),kind='stable')
def unpack(sites,cl,pairs,val):
    """Operator on the region: (1/weights) x stored numbers, both orders (an average over the symmetries of C follows)."""
    ref,o=plan(cl,pairs); v=np.empty(len(o)); v[o]=val; a=0; rp=paths(len(sites)); X={S:np.zeros((n,n)) for S,n in rp.dim.items()}
    for S,k,k2,i,j,t in ref: M=np.zeros(t.shape); M[i,j]=v[a:a+len(i)]/t[i,j]; a+=len(i); g,B,_=cl[S,k]; x=g*B@M@cl[S,k2][1].T; X[S]+=x+x.T if k!=k2 else x+x.T-g*(B*np.diag(M))@B.T
    return X
def pack(X,cl,pairs):
    ref,o=plan(cl,pairs); return np.concatenate([(t*(cl[S,k][1].T@X[S]@cl[S,k2][1]))[i,j] for S,k,k2,i,j,t in ref])[o]
def times(a,b): return [(x*y,(lambda p,f=f,g=g:f(g(p)))) for x,f in a for y,g in b]
def parity(s,f): return [(.5,MOVES[0]),(s*.5,f)]
half=lambda p:(-p[0],-p[1])
def keeps(sites): return next(f for f in MOVES[1:] if {f(p) for p in sites}==set(sites))
def two(sites,f): m=keeps(sites); return [(1,times(parity(s,m),parity(t,f))) for s in (1,-1) for t in (1,-1)]
# ---------- the proof ----------
def geometry_ok():
    """Exact checks: MOVES and the maps in OVERLAPS are symmetries of the lattice (they keep neighbours), MOVES keep C, every region and its image lie
    in C, and B shares no site with its image under the half turn about c."""
    steps=set(NEIGHBOURS)|{(-a,-b) for a,b in NEIGHBOURS}; C=set(SITES); (X,Y),B=SITES[-1],SITES[:-1]
    def symmetry(f): o=f((0,0)); d=lambda p:(f(p)[0]-o[0],f(p)[1]-o[1]); a,b=d((1,0)),d((0,1)); return {d(p) for p in steps}==steps and all(d((x,y))==(x*a[0]+y*b[0],x*a[1]+y*b[1]) for x,y in SITES)
    return len(C)==len(SITES) and all(symmetry(f) and {f(p) for p in SITES}==C for f in MOVES) and all(symmetry(h) and len(set(R))==len(R) and {*R,*map(h,R)}<=C for R,h in OVERLAPS) and not {(2*X-x,2*Y-y) for x,y in B}&set(B)
def bonds():
    """Neighbour pairs of C with weights that add up to 3 (first neighbours) and 3 J2 (second), moved by the symmetries of C into the regions: per
    region (site, site, weight)."""
    out=[[] for _ in OVERLAPS]
    for J,steps in ((Fraction(1),NEIGHBOURS),(J2,SECOND)):
        B=[(p,(p[0]+a,p[1]+b)) for p in SITES for a,b in steps if (p[0]+a,p[1]+b) in SITES]; done=set()
        for b in B if J else []:
            if frozenset(b) in done: continue
            im=[(f(b[0]),f(b[1])) for f in MOVES]; j,x=next((j,x) for j,(R,_) in enumerate(OVERLAPS) for x in im if set(x)<=set(R)); o={frozenset(y) for y in im}; done|=o; out[j].append((x[0],x[1],3*J*Fraction(len(o),len(B))))
    assert sum(w for o in out for *_,w in o)==3*(1+J2) and 0<=J2<=Fraction(1,4)
    return out
def exponent(bas,X,T):
    """-K/T in the blocks and a bound on the error in norm.  K = average over the symmetries of C of the bonds and of sum_j (X_j on R_j minus X_j on h_j(R_j)):
    for ANY matrices X_j the average of K over all symmetries of the lattice is the Hamiltonian per site."""
    A=[np.zeros((d,d)) for S,g,d,_,_ in bas.blocks]; err=[1e-14]*len(A)
    for (R,h),x,bo in zip(OVERLAPS,X,bonds()):
        rp=paths(len(R)); kept=set(map(h,R))==set(R); Y={}; Z={}; e=0.
        for S,n in rp.dim.items():
            a=(x[S]+x[S].T)/2; H=np.zeros((n,n)); I=np.eye(n)
            for p,q,wt in bo: o=list(range(len(R))); i,j=R.index(p),R.index(q); o[i],o[j]=j,i; H+=float(wt)*(.5*rp.apply(word(o),S,I)-.25*I)
            if kept: w=moved(R,h); b=rp.apply(w,S,rp.apply(w,S,a).T); e=max(e,(gam(10*len(w)+20)*nf(a))/T); a=a-b
            Y[S]=-(a+H)/T; Y[S]=(Y[S]+Y[S].T)/2; Z[S]=x[S]/T; Z[S]=(Z[S]+Z[S].T)/2; e=max(e,(gam(20)*nf(a)+4*gam(400)*n**.5)/T)
        for sites,op in [(R,Y)]+([] if kept else [([h(p) for p in R],Z)]): lift(bas,len(R),*bas.turned(sites),op,A,err)
        err=[z+2*e for z in err]
    return A,err
def eigen(A):
    """A = V' diag(w) V'^T + E, V' orthogonal: w, V, bound on |E|_F, bound on |V-V'|_F."""
    w,V=np.linalg.eigh(A); n=len(w); o=polar(V); Y=V*w; return w,V,nf(A-Y@V.T)+gam(n+4)*nf(Y)*n**.5*1.01+2*u*nf(A)+2.1*o*float(abs(w).max()),o
def partial_trace(bas,E,top,cut):
    """R = tr_c of sum_p U_p V exp(w-top) V^T U_p^T, and a bound on the error in norm (E: list of (w, V, bound on |V-V'|))."""
    R={q:np.zeros((n,n)) for q,n in paths(len(SITES)-1).dim.items()}; ct=bas.R.cut(len(SITES)-1); es={}
    for (S,g,d,L,EU),(w,V,o) in zip(bas.blocks,E):
        x=es.setdefault(S,[0.,0.,0.]); j=int(np.searchsorted(w,top+math.log(cut))); x[2]=max(x[2],cut if j else 0.)
        if j==d: continue
        f=V[:,j:]*np.exp((w[j:]-top)/2); fr=nf(f)
        for U,eu in zip(L,EU):
            Y=np.zeros((len(U),d-j))
            for a in range(0,d,128): Y+=U[:,a:a+128]@f[a:a+128]
            ny=nf(Y); e=eu+o+16*u*fr+gam(130+d//128)*nf(U)*fr*1.01; x[0]+=e*e; x[1]+=gam(d+8)*ny*ny*1.01
            for q,l in ct[S]: y=Y[l]; R[q]+=(S+1)/(q+1)*(y@y.T)
    return {q:(x+x.T)/2 for q,x in R.items()},2.0001*max(2.01*x**.5+x+y+z for x,y,z in es.values())+16*u*max(nf(x) for x in R.values())
def cholesky_ok(A):
    """In-place Cholesky of the symmetric A, ordinary arithmetic only.  True if it runs to completion."""
    n=len(A); nb=96
    for j in range(0,n,nb):
        e=min(n,j+nb)
        if j: A[j:,j:e]-=A[j:,:j]@A[j:e,:j].T
        for k in range(j,e):
            if k>j: A[k:,k]-=A[k:,j:k]@A[k,j:k]
            d=A[k,k]
            if not d>0: return False
            A[k:,k]/=np.sqrt(d)
    return True
def largest(Y):
    """Rigorous upper bound on the largest eigenvalue of the symmetric Y (Cholesky with Rump's error bound)."""
    n=len(Y); x=np.random.default_rng(1).normal(size=n); V=[]; al=[]; be=[0.]
    for k in range(min(n,60)):          # Lanczos: only a guess
        x=x-sum((v*(v@x) for v in V),np.zeros(n)); x=x-sum((v*(v@x) for v in V),np.zeros(n)); b=np.linalg.norm(x)
        if b<1e-12*(1+nf(Y)): break
        be.append(b); x=x/b; V.append(x); x=Y@x; al.append(V[-1]@x)
    m=len(al); t=np.diag(al)+np.diag(be[2:m+1],1)+np.diag(be[2:m+1],-1); guess=float(np.linalg.eigvalsh(t)[-1]); step=1e-7*abs(guess)+1e-300
    while True:
        t=guess+step; M=-Y; i=np.arange(n); M[i,i]+=t; tr=float(np.trace(M)); g=gam(n+4)
        if cholesky_ok(M): return t+(g/(1-g)*tr+4*u*(abs(t)+float(abs(Y[i,i]).max())))*1.01
        step*=4
def certify(bas,A0,err0,T,w,V,cut=1e-15):
    """Rigorous floor from L = V' diag(w) V'^T (w, V: dictionaries over the spins of B)."""
    o={q:polar(V[q]) for q in V}; L={}; el=0.
    for q in V: Y=V[q]*w[q]; L[q]=Y@V[q].T; L[q]=(L[q]+L[q].T)/2; el=max(el,gam(len(Y)+4)*nf(Y)*len(Y)**.5*1.01+2.1*o[q]*float(abs(w[q]).max()))
    A=[a.copy() for a in A0]; err=[e+el for e in err0]; lift(bas,len(SITES)-1,[L_ for *_,L_,_ in bas.blocks],[e for *_,e in bas.blocks],L,A,err); E=[]; delta=0.
    for b,a in enumerate(A): x,W,e,oo=eigen((a+a.T)/2); delta=max(delta,e+err[b]+4*u*nf(a)); E.append((x,W,oo))
    top=max(float(x[-1]) for x,_,_ in E); R,eps=partial_trace(bas,E,top,cut); lam=0.; tops={}
    for q,r in R.items():
        l=w[q]; n=len(l); x=V[q].T@(r@V[q]); e=eps+2.1*o[q]*nf(r)+2*gam(n)*n**.5*nf(V[q])*nf(r)*1.01; d=abs(l[:,None]-l[None])/2; k=np.where(d<1e-4,1-d*d/6,d/np.sinh(np.where(d<1e-4,1.,d)))*np.exp(-(l[:,None]+l[None])/2)
        y=x*k; y=(y+y.T)/2; i=np.arange(n); y[i,i]+=e*np.exp(-l)*(1+1e-12)+1e-11*nf(y); tops[q]=largest(y); lam=max(lam,tops[q])
    v=-T*(math.log(lam)+top+delta); say('floor',v,' error in the exponent %.1e, after it %.1e'%(delta,eps),' largest eigenvalue per spin',{q:round(math.log(x)+top,5) for q,x in tops.items()}); return v-1e-12

# ---------- search for a good L (nothing here is trusted) ----------
def density(bas,A,U,cut):
    """tr_c exp(A) / trace, with its eigenvectors: spin -> (eigenvalues, vectors); and ln trace."""
    dt=A[0].dtype.type; ct=bas.R.cut(len(SITES)-1); E=[np.linalg.eigh((a+a.T)/2) for a in A]; top=max(float(w[-1]) for w,_ in E); z=top+math.log(sum((S+1)*g*np.exp(w.astype(float)-top).sum() for (w,_),(S,g,*_) in zip(E,bas.blocks))); R={q:np.zeros((n,n),dt) for q,n in paths(len(SITES)-1).dim.items()}
    for (w,V),(S,g,d,_,_),us in zip(E,bas.blocks,U):
        j=int(np.searchsorted(w,top+math.log(cut)))
        if j==d: continue
        f=V[:,j:]*np.exp((w[j:].astype(float)-z)/2).astype(dt)
        for x in us:
            Y=x@f
            for q,l in ct[S]: y=Y[l]; R[q]+=dt((S+1)/(q+1))*(y@y.T)
    return {q:np.linalg.eigh(x) for q,x in R.items()},z
def log_of(ev,clip):
    c=clip*max(float(w[-1]) for w,_ in ev.values()); return {q:np.log(np.maximum(w.astype(float),c)) for q,(w,_) in ev.items()}
def shield(bas,A0,rounds=(4,8),heavy=20,settle=((1.3,0.),)+((2.9,.5),)*3+((1.,0.),)*4,clip=1e-6,memory=6):
    """Iterates L -> ln tr_c exp(-K/T + average of L) from L = 0.  First in single precision with Anderson acceleration, started again after a few rounds
    because its metric comes from the first round.  Then L <- L + step (new L - L) + momentum (L - last L): large steps for the slow directions (operators on
    the inner sites), at last in double precision, and plain rounds at the end for the others, which matter because the floor is a largest eigenvalue."""
    n=len(SITES)-1; dims=paths(n).dim; mix=lambda V,l:(V*l)@V.T; L={q:np.zeros((d,d),f32) for q,d in dims.items()}; U=[[x.astype(f32) for x in L_] for *_,L_,_ in bas.blocks]; A32=[a.astype(f32) for a in A0]
    for r in rounds:
        hist=[]
        for k in range(r):
            A=[a.copy() for a in A32]; lift32(bas,n,U,L,A); ev,z=density(bas,A,U,1e-9); ln=log_of(ev,clip); new={q:mix(V,ln[q].astype(f32)) for q,(w,V) in ev.items()}; top=max(l[-1] for l in ln.values())
            if k==0: L=new; H={q:V[:,ln[q]>ln[q][0]]*(np.exp((ln[q][ln[q]>ln[q][0]]-top)/4)*(q+1)**.25).astype(f32) for q,(w,V) in ev.items()}
            else:
                D={q:new[q]-L[q] for q in L}; vec=np.concatenate([(H[q].T@(D[q]@H[q])).ravel() for q in D]); hist=(hist+[(L,D,vec)])[-memory:]; G=np.array([[float(np.dot(a[2],b[2])) for a in hist] for b in hist])
                co=np.linalg.solve(G+1e-7*np.trace(G)/len(G)*np.eye(len(G)),np.ones(len(G))); co/=co.sum(); L={q:sum(f32(x)*(a[q]+b[q]) for x,(a,b,_) in zip(co,hist)) for q in L}
            say('round',k+1,'value %.6f'%(-TEMP*z),'' if k==0 else 'change %.2f'%np.linalg.norm(vec))
    last=L; hist=None
    for k in range(heavy):
        A=[a.copy() for a in A32]; lift32(bas,n,U,L,A); ev,z=density(bas,A,U,1e-9); ln=log_of(ev,clip); a,b=(1.3,0.) if k==0 else (2.9,.5); L,last={q:L[q]+f32(a)*(mix(V,ln[q].astype(f32))-L[q])+f32(b)*(L[q]-last[q]) for q,(w,V) in ev.items()},L; say('heavy-ball round',k+1,'value %.6f'%(-TEMP*z))
    del U,A32,A,ev,new; U=[L_ for *_,L_,_ in bas.blocks]; E=[e for *_,e in bas.blocks]; L={q:(x+x.T).astype(float)/2 for q,x in L.items()}; last=L
    for step,momentum in settle:
        A=[a.copy() for a in A0]; lift(bas,n,U,E,L,A,[0.]*len(A)); ev,z=density(bas,A,U,1e-13); ln=log_of(ev,clip); L,last={q:L[q]+step*(mix(V,ln[q])-L[q])+momentum*(L[q]-last[q]) for q,(_,V) in ev.items()},L; say('double precision, value %.6f'%(-TEMP*z))
    ev={q:np.linalg.eigh(x) for q,x in L.items()}; return {q:w for q,(w,_) in ev.items()},{q:V for q,(_,V) in ev.items()}

# ---------- QMBL's periodic cells ----------
def cell(n):
    """Periods of QMBL's periodic triangular cells, as in qrec_verify.hamiltonians.triangular_cluster."""
    L=round(n**.5)
    if L*L==n: return (L,0),(0,L)
    m=round((n/3)**.5); assert 3*m*m==n; return (m,m),(-m,2*m)
def index(n):
    (a,b),(c,d)=cell(n); det=a*d-b*c; assert det==n; reps={}
    def key(x,y):  # reduce modulo the two periods, exactly
        u=(x*d-y*c)//det; w=(a*y-b*x)//det; return x-u*a-w*c,y-u*b-w*d
    pts=sorted({key(x,y) for x in range(-2,3*max(map(abs,(a,b,c,d)))) for y in range(-2,3*max(map(abs,(a,b,c,d))))}); assert len(pts)==n
    ix={p:i for i,p in enumerate(pts)}; return pts,lambda x,y: ix[key(x,y)]
def fits(n):
    """The argument holds on the periodic cell: the 12 rotations and reflections keep its periods, the sites of C stay different, and B, c and the
    image of B under the half turn about c have no site in common."""
    _,ix=index(n); steps=[(1,0),(0,1),(1,-1),(-1,0),(0,-1),(-1,1)]; ops=[(a,b) for a in steps for b in steps if {(x*a[0]+y*b[0],x*a[1]+y*b[1]) for x,y in steps}==set(steps)]; assert len(ops)==12
    if any(ix(p[0]*a[0]+p[1]*b[0],p[0]*a[1]+p[1]*b[1])!=ix(0,0) for a,b in ops for p in cell(n)): return False
    (X,Y),B=SITES[-1],SITES[:-1]; s=[ix(x,y) for x,y in SITES]; t=[ix(2*X-x,2*Y-y) for x,y in B]
    near={ix(a,b) for a,b in steps}|{ix(a,b) for x,y in SECOND for a,b in ((x,y),(-x,-y))}; return len(set(s))==len(SITES) and not set(t)&set(s) and len(near|{ix(0,0)})==13

# ---------- the clusters ----------
def classes16():
    R1=[(1/3,MOVES[0]),(1/3,MOVES[1]),(1/3,MOVES[2])]; RE=[(2/3,MOVES[0]),(-1/3,MOVES[1]),(-1/3,MOVES[2])]
    star=[(g,times(times(r,parity(s,mirror)),parity(t,half))) for g,r,s in ((1,R1,1),(1,R1,-1),(2,RE,1)) for t in (1,-1)]     # even k, odd k under the half turn
    return [star,two(*OVERLAPS[1])]+[[(1,[(1.,MOVES[0])])]]*2,[[(0,1),(2,3),(4,5)],[(0,1),(2,3)],[(0,0)],[(0,0)]]
def classes18():
    def by(*g):            # classes of the parities under g; X_j is odd under the last one
        c=[[(1.,MOVES[0])]]
        for m in g: c=[times(x,parity(s,affine(*m))) for x in c for s in (1,-1)]
        return [(1,x) for x in c]
    return [by((-1,-1,0,1,5,0),(1,1,0,-1,-2,4)),by((1,0,-1,-1,0,5),(-1,0,1,1,2,-1)),by((0,1,1,0,-1,1)),by((-1,0,0,-1,3,5))],[[(0,1),(2,3)],[(0,1),(2,3)],[(0,1)],[(0,1)]]
CLUSTERS={
 # a site, its first and second neighbours and three of its third neighbours
 16:([(0,0),(-1,1),(0,-1),(1,0),(-1,0),(1,-1),(0,1),(-2,0),(2,-2),(0,2),(-1,-1),(2,-1),(-1,2),(-2,1),(1,-2),(1,1)],(-1,-1,1,0,0,0),(1,1,0,-1,0,0),
     [(((-2,0),(2,-2),(0,2)),(1,0,-1,-1,0,0)),(((0,2),(0,1),(-1,2),(1,1)),(1,0,-1,-1,0,-1)),(((0,2),(2,-1),(-1,2),(-2,1),(1,1)),(0,-1,-1,0,-1,0)),(((2,-2),(0,2),(2,-1),(-1,2),(1,-2),(1,1)),(-1,-1,0,1,-1,0))],classes16),
 # a triangle of side 6 without its corners
 18:([(2,2),(1,2),(2,1),(1,3),(1,1),(3,1),(3,2),(0,3),(2,0),(2,3),(0,2),(3,0),(1,4),(0,1),(4,0),(0,4),(1,0),(4,1)],(-1,-1,1,0,5,0),(0,1,1,0,0,0),[(((0,1),(4,0),(1,0),(4,1)),(1,1,0,-1,-2,4)),(((3,1),(3,2),(3,0),(4,0),(4,1)),(-1,0,1,1,2,-1)),(((2,0),(3,0),(4,0),(1,0),(4,1)),(0,1,1,0,-1,1)),(((1,1),(2,0),(0,2),(3,0),(0,1),(4,0),(1,0),(4,1)),(-1,0,0,-1,3,5))],classes18)}
def load(name):
    """Data file -> T, J2 and the operators X_j on the overlaps."""
    global J2
    z=np.load(name); use(*CLUSTERS[int(z['cluster'])]); J2=Fraction(int(z['J2'][0]),int(z['J2'][1])); T=int(z['T'])/2**20
    return T,J2,[{S:T*x for S,x in unpack(R,classes(R,c,float(z['beta']),5+j),p,float(z['step'])*z[f'X{j}']).items()} for j,((R,_),c,p) in enumerate(zip(OVERLAPS,CLASSES,PAIRS))]
def main(name,cells_only=False):
    global TEMP
    TEMP,_,X=load(name); assert geometry_ok()
    good=[n for n in (36,48,64,100,108,144,196,300,324,400,576,900,1764) if fits(n)]; print('J2 =',J2,': the argument holds for the infinite lattice and the periodic cells with',good,'sites',flush=True)
    if cells_only: return
    bas=Basis(); say('basis, error',max(max(e) for *_,e in bas.blocks)); A0,err=exponent(bas,X,TEMP); say('operator K')
    w,V=shield(bas,A0); v=certify(bas,A0,err,TEMP,w,V); v=Fraction(math.floor(Fraction(v)*10**7),10**7); print('PROVED: energy per site >=',v,'=',float(v))
if __name__=='__main__': main(sys.argv[1],'--cells-only' in sys.argv)
