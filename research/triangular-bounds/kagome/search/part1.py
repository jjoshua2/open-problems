"""Rigorous lower bound on the ground-state energy per site of the spin-1/2 kagome Heisenberg antiferromagnet.
The marginals of the ground state on 16 neighbouring sites are consistent under all lattice symmetries, and the entropy of a spin at the rim of the
cluster given the other 15 cannot be negative.  A certificate for both (Gibbs variational principle and Lieb's concavity theorem) is evaluated with
every rounding error bounded.  The argument is in README.md."""
import os
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'): os.environ[v]='1'
import numpy as np, base64, json, lzma, math, sys, time
from fractions import Fraction
START=time.time()
def say(*a): print(f'[{time.time()-START:6.1f} s]',*a,file=sys.stderr,flush=True)
# ---------- geometry ----------
# The kagome lattice is the set of points (x, y) = x*a1 + y*a2 of a triangular lattice whose coordinates are not both even; neighbours differ by
# +-(1,0), +-(0,1), +-(1,-1).  C = SITES is the cluster: six pairs of mirror images, two sites on the mirror, the image of c, and c.  B is C without c.
NEIGHBOURS=((1,0),(0,1),(1,-1))
SITES=[(4,-3),(3,-1),(3,-3),(2,-1),(2,-3),(1,-1),(1,-3),(0,-1),(5,-4),(3,0),(5,-3),(4,-1),(1,-2),(3,-2),(3,-4),(1,0)]
PAIRS=(0,2,4,6,8,10,14); N=len(SITES)          # places of the mirror pairs, number of sites
mirror=lambda p:(p[0]+p[1]+2,-p[1]-4)
# Overlaps of C with its images: (sites R, lattice symmetry h).  Here h is a reflection that maps R to itself: 14 and 13 sites.
OVERLAPS=[([p for p in SITES if p not in ((3,0),(4,-1))],lambda p:(p[0],-2-p[0]-p[1])),([p for p in SITES if p not in ((1,-3),(0,-1),(1,-2))],lambda p:(4-p[0]-p[1],p[1]))]
def geometry_ok():
    """Exact checks: the mirror and the maps h are symmetries of the lattice (they keep neighbours and the empty points, both coordinates even); the mirror
    keeps C and acts on the order of SITES as stated; every R and h(R) lie in C; B shares no site with its image under the half turn about c."""
    steps=set(NEIGHBOURS)|{(-a,-b) for a,b in NEIGHBOURS}; C=set(SITES); (X,Y),B=SITES[-1],SITES[:-1]
    def symmetry(f):
        o=f((0,0)); d=lambda p:(f(p)[0]-o[0],f(p)[1]-o[1]); a,b=d((1,0)),d((0,1))
        return o[0]%2==0==o[1]%2 and {d(p) for p in steps}==steps and all(d((x,y))==(x*a[0]+y*b[0],x*a[1]+y*b[1]) for x,y in SITES)
    return (len(C)==N and PAIRS[-1]==N-2 and all(x%2 or y%2 for x,y in C) and symmetry(mirror) and all(mirror(SITES[j])==SITES[j+1] and mirror(SITES[j+1])==SITES[j] for j in PAIRS)
            and all(mirror(SITES[j])==SITES[j] for j in range(N) if j not in PAIRS and j-1 not in PAIRS) and all(symmetry(h) and len(set(R))==len(R) and {*R}<=C and set(map(h,R))==set(R) for R,h in OVERLAPS)
            and not {(2*X-x,2*Y-y) for x,y in B}&set(B))
def bonds():
    """The neighbour pairs of C with equal weights that add up to 2, the number of pairs per site, moved by the mirror into region 0: (site, site, weight)."""
    B=[(p,(p[0]+a,p[1]+b)) for p in SITES for a,b in NEIGHBOURS if (p[0]+a,p[1]+b) in SITES]; R=set(OVERLAPS[0][0]); w=Fraction(2,len(B))
    out=[b if set(b)<=R else tuple(map(mirror,b)) for b in B]; assert all(set(b)<=R for b in out); return [(p,q,w) for p,q in out]

# ---------- operators that commute with all rotations of the spins ----------
u=2.0**-53; f32=np.float32
def gam(n): return 1.01*n*u
def nf(X): return float(np.linalg.norm(X))*(1+1e-9)
class Paths:
    """Spin-coupling paths of N spins 1/2 (partial spins 0, S_1, S_12, ... , times two), listed per total spin S (times two) with equal last parts next to
    each other.  A rotation-invariant operator is one matrix per S.  Two steps act on the places j, j+1 of the spins, each by 2 x 2 blocks:
    the exchange of the two spins (Young's orthogonal form), and the rotation to a basis where that exchange is -1 (singlet) or +1 (triplet)."""
    def __init__(s,N):
        s.N=N; r={0:[(0,)]}
        for _ in range(N):
            q={}
            for S in sorted(r):
                for p in r[S]:
                    for d in (-1,1):
                        if S+d>=0: q.setdefault(S+d,[]).append(p+(S+d,))
            r=q
        s.p={S:sorted(v,key=lambda p:p[::-1]) for S,v in sorted(r.items())}; s.dim={S:len(v) for S,v in s.p.items()}; s.at={S:{p:i for i,p in enumerate(v)} for S,v in s.p.items()}; s.st={}; s.ct={}
    def step(s,j,S):
        """Rows mixed at place j: upper path, lower path, d = 2 S_j + 1, and the paths that the exchange only negates."""
        if (j,S) not in s.st:
            i=[];k=[];d=[];f=[]
            for a,p in enumerate(s.p[S]):
                if p[j]==p[j+2] and p[j+1]>p[j]:
                    if p[j]==0: f.append(a)
                    else: i.append(a); k.append(s.at[S][p[:j+1]+(p[j]-1,)+p[j+2:]]); d.append(p[j]+1)
            c=1/np.array(d,float)[:,None]; s.st[j,S]=(np.array(i,int),np.array(k,int),c,np.sqrt((1-c)*(1+c)),np.sqrt((1+c)/2),np.sqrt((1-c)/2),np.array(f,int))
        return s.st[j,S]
    def apply(s,w,S,V):
        """The steps w, one after the other, on the rows of V: j is the exchange, (j, 1) the rotation, (j, -1) its inverse.  Rounding: at most 8 len(w) u |V|_F."""
        V=np.array(V,order='C'); dt=V.dtype.type; q=[]
        for x in w:
            j,t=(x,0) if isinstance(x,int) else x; i,k,c,o,a,b,f=s.step(j,S); q.append((i,k,*((-c,o,o,c) if t==0 else (a,-b,b,a) if t==1 else (a,b,-b,a)),f if t==0 else ()))
        q=[(i,k,*(np.asarray(x,dt) for x in m),f) for i,k,*m,f in q]
        for a in range(0,V.shape[1],64):
            x=V[:,a:a+64].copy()
            for i,k,m0,m1,m2,m3,f in q:
                y=x[i]; z=x[k]; x[i]=m0*y+m1*z; x[k]=m2*y+m3*z
                if len(f): x[f]=-x[f]
            V[:,a:a+64]=x
        return V
    def both(s,w,S,A): return s.apply(w,S,s.apply(w,S,A).T)          # D A D^T for symmetric A, D the product of the steps
    def cut(s,n):          # the paths of S, sorted by the spin of the first n sites: S -> [(that spin, slice)]
        if n not in s.ct:
            dim=paths(n).dim; o={}
            for S,v in s.p.items():
                o[S]=[]; a=0
                while a<len(v): k=dim[v[a][n]]; o[S].append((v[a][n],slice(a,a+k))); a+=k
            s.ct[n]=o
        return s.ct[n]
    def sum(s,n,X,S,dt=float):          # the matrix of X (an operator on the first n spins) for total spin S
        M=np.zeros((s.dim[S],)*2,dt)
        for q,l in s.cut(n)[S]: M[l,l]=X[q]
        return M
CACHE={}
def paths(n):
    if n not in CACHE: CACHE[n]=Paths(n)
    return CACHE[n]
def word(order):
    """Exchanges of neighbours that bring a list into the given order (order[k] = old place of the k-th entry)."""
    cur=list(range(len(order))); w=[]
    for k,x in enumerate(order):
        i=cur.index(x)
        while i>k: cur[i-1],cur[i]=cur[i],cur[i-1]; w.append(i-1); i-=1
    return w
def moved(sites,f): return word([sites.index(f(p)) for p in sites])           # the permutation of the sites by the map f
def front(R): return word([SITES.index(p) for p in R]+[i for i,p in enumerate(SITES) if p not in R])   # brings these sites to the front
# Everything on C is kept in the basis where the mirror is diagonal: rotate the pairs, then split by the parity of the number of singlets (SECTORS).
# Operators on B are kept with the other pairs rotated, so that going from B to C takes only the rotation of the last pair.
TURN=[(j,1) for j in PAIRS]; LAST=(N-2,1); BACK=(N-2,-1)
def sectors(S):
    P=paths(N).p[S]; odd=np.array([sum(p[j]==p[j+2] and p[j+1]>p[j] for j in PAIRS)%2 for p in P]); return [k for k in (np.nonzero(odd==0)[0],np.nonzero(odd)[0]) if len(k)]
def lift(L,out,dt=float):
    """out[S] += the blocks of the operator L on B, averaged over the mirror.  Returns a bound on the rounding error per S."""
    C=paths(N); e={}
    for S in out:
        M=C.sum(N-1,L,S,dt); e[S]=17*u*nf(M); M=C.both([LAST],S,M)
        for x,k in zip(out[S],SECTORS[S]): x+=M[np.ix_(k,k)]
    return e
def trace_c(G):
    """tr_c of the operator with blocks G[S] (float32 or float64)."""
    C=paths(N); dt=next(iter(G.values()))[0].dtype; R={q:np.zeros((n,n),dt) for q,n in paths(N-1).dim.items()}
    for S,b in G.items():
        M=np.zeros((C.dim[S],)*2,dt)
        for x,k in zip(b,SECTORS[S]): M[np.ix_(k,k)]=x
        M=C.both([BACK],S,M)
        for q,l in C.cut(N-1)[S]: R[q]+=dt.type((S+1)/(q+1))*M[l,l]
    return {q:(x+x.T)/2 for q,x in R.items()}
