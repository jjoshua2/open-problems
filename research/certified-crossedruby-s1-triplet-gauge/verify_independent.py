# Crossed-ruby independent literal spin adjacency and elementary ring-center faces.
from itertools import product,combinations
from collections import Counter
from fractions import Fraction as F
D=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
for L in (4,6,8,10):
    roots=list(product(range(L),repeat=2));sites=[(p,j)for p in roots for j in range(6)];N=len(sites)
    def shift(p,d):return ((p[0]+d[0])%L,(p[1]+d[1])%L)
    # Physical neighbors: two ring bonds and four facing edge couplings.
    adj={}
    for p,j in sites:
        a={(p,(j-1)%6),(p,(j+1)%6)}
        for e in (j,(j-1)%6):
            q=shift(p,D[e])
            a.update({(q,(e+3)%6),(q,(e+4)%6)})
        assert len(a)==6;adj[p,j]=a
    assert all(p in adj[q]for p in sites for q in adj[p])
    E={frozenset((p,q))for p in sites for q in adj[p]};assert len(E)==3*N
    # Find literal K4 cliques rather than construct tetra from link prescription.
    tets={frozenset((p,)+t)for p in sites for t in combinations(adj[p],3)if all(y in adj[x]for x,y in combinations(t,2))}
    assert len(tets)==N//2
    assert Counter(frozenset(e)for t in tets for e in combinations(t,2))==Counter({e:1 for e in E})
    own={p:[t for t in tets if p in t]for p in sites};assert all(len(t)==2 for t in own.values())
    centers={t:{z for p in t for z in own[p]if z!=t}for t in tets};assert all(len(z)==4 for z in centers.values())
    # Every tetra corresponds to neighboring physical rings, and triangle is an
    # elementary triangular face of ring-center lattice. Construct these directly.
    links={frozenset(p for p,j in t):t for t in tets};assert len(links)==len(tets)
    faces={frozenset((p,shift(p,D[i]),shift(p,D[(i+1)%6])))for p in roots for i in range(6)}
    assert len(faces)==2*L**2==N//3
    motifs={frozenset(links[frozenset(e)]for e in combinations(face,2))for face in faces}
    triangles={frozenset((t,a,b))for t in tets for a,b in combinations(centers[t],2)if b in centers[a]}
    assert triangles==motifs
    count=Counter();role=Counter();weights=Counter();gauge=Counter()
    can=Counter({frozenset((i,(i+1)%3)):1242 for i in range(3)})
    for i in range(3):
        o=(3+2*i,4+2*i);can[frozenset(o)]=758
        for a,b in product((i,(i+1)%3),o):can[frozenset((a,b))]=1000
    for tri in motifs:
        a,b,c=sorted(tri,key=lambda x:sorted(x))
        core=[]
        for x,y in ((a,b),(b,c),(c,a)):
            p,=x&y;core.append(p)
        assert len(set(core))==3
        # tetra b shares core0 and1; c shares1,2; a shares2,0
        label={p:i for i,p in enumerate(core)}
        block=Counter()
        for i,t in enumerate((b,c,a)):
            count[t]+=1
            p,q=core[i],core[(i+1)%3]
            out=t-{p,q};assert len(out)==2 and not(set(label)&out)
            label.update({x:3+2*i+j for j,x in enumerate(sorted(out))})
            ce=frozenset((p,q));oe=frozenset(out)
            block[ce]=1242;block[oe]=758
            role[ce,'core']+=1;role[oe,'outer']+=1
            gauge[ce]+=24;gauge[oe]-=24 # lambda=-24 times (outer-core)
            for x,y in product((p,q),out):
                e=frozenset((x,y));block[e]=1000;role[e,'spoke']+=1
        assert len(label)==9 and len(block)==18 and set(block)<=E
        assert Counter({frozenset(label[p]for p in e):w for e,w in block.items()})==can
        weights.update(block)
    assert count==Counter({t:2 for t in tets})
    assert weights==Counter({e:2000 for e in E})
    # Exact same physical bond nonlinear gauge cancellation; core/outer roles
    # are inter-ring links, not original hexagon bonds.
    census=Counter()
    for e in E:
        x,y=tuple(e);same=x[0]==y[0]
        roles=tuple(role[e,k]for k in ('core','spoke','outer'))
        census[same,roles]+=1
        assert gauge[e]==0
    assert census=={(False,(1,0,1)):N,(False,(0,2,0)):N,(True,(0,2,0)):N}
    print('literal physical adjacency/face identity',L,N,len(motifs),'all local gauge coefficients zero and 2000H PASS')
# Spin1 two-spin projector exact via independent 9-dimensional pair dot and
# polynomial identities including trace/rank, then full reduced sectors.
import numpy as np
from scipy.linalg import cholesky
from math import isqrt,prod
from collections import defaultdict
from itertools import combinations_with_replacement
m=list(product((-1,0,1),repeat=2));index={x:i for i,x in enumerate(m)}
X=np.zeros((9,9),dtype=np.int64)
for i,(a,b)in enumerate(m):
    X[i,i]=a*b
    if a<1 and b>-1:
        j=index[a+1,b-1];X[j,i]=X[i,j]=1
I=np.eye(9,dtype=np.int64)
assert np.array_equal((X+2*I)@(X+I)@(X-I),np.zeros((9,9),dtype=np.int64))
P2=2*I-X@X-X # twice exact triplet projector
assert np.array_equal(P2@P2,2*P2) and np.trace(P2)==6 and np.array_equal(X@P2,-P2)
# in spinhalf two spin eigenvalues -3/4,+1/4 ⇒ triplet projector X+3/4 I, not independent nonlinear gauge.
print('direct normalized pair projector algebra, rank 3 PASS')
def basis(sp):return list(reversed([t for t in product(*(range(-a,a+1)for a in sp))if sum(t)==0]))
orbit=Counter(tuple(sorted(a))for a in product(range(3),repeat=3))
assert len(orbit)==10 and sum(orbit.values())==27
assert sum(orbit[a]*prod(2*x+1 for x in a)*3**3 for a in orbit)==3**9
assert sum(orbit[a]*len(basis([1]*3+list(a)))for a in orbit)==sum(sum(t)==0 for t in product((-1,0,1),repeat=9))
TARGET=F(-4043,2500);SHIFT=6000*TARGET
assert TARGET>F(-81,50) and 4*TARGET==F(-4043,625)
Q=1<<17;S=Q*Q
for abc in combinations_with_replacement(range(3),3):
    sp=[1]*3+list(abc);ms=basis(sp);idx={x:i for i,x in enumerate(ms)};n=len(ms)
    # Embed exact two-spin core X and P1 using pair matrix entries, independently
    # not square of full reduced matrices. P2 even when divided by2.
    G=np.zeros((n,n),dtype=np.int64)
    const=758*sum(a*(a+1)//2-2 for a in abc)-24*abc.count(1)
    for i,x in enumerate(ms):
        G[i,i]+=const
        for j in range(3):
            k=(j+1)%3
            p=index[x[j],x[k]]
            for z,(y,w) in enumerate(m):
                if X[z,p] or P2[z,p]:
                    t=list(x);t[j]=y;t[k]=w
                    assert sum(t)==0
                    r=idx[tuple(t)]
                    G[r,i]+=1242*int(X[z,p])+12*int(P2[z,p]) # -lambda Pcore=+24 Pcore
    assert np.array_equal(G,G.T)
    lo=S*G;hi=lo.copy()
    zz=F(S*SHIFT);sl=zz.numerator//zz.denominator;sh=-((-zz.numerator)//zz.denominator)
    lo.flat[::n+1]-=sh;hi.flat[::n+1]-=sl
    # Spoke ladder products, exact radical interval; raising once and reverse.
    for r,x in enumerate(ms):
        for a in range(3):
            for b in (a,(a+1)%3):
                j=3+a
                lo[r,r]+=1000*S*x[b]*x[j];hi[r,r]+=1000*S*x[b]*x[j]
                if x[b]==sp[b] or x[j]==-sp[j]:continue
                y=list(x);y[b]+=1;y[j]-=1;c=idx[tuple(y)]
                rad=(500*S)**2*(sp[b]-x[b])*(sp[b]+x[b]+1)*(sp[j]+x[j])*(sp[j]-x[j]+1)
                l=isqrt(rad);h=l+(l*l!=rad)
                lo[r,c]+=l;lo[c,r]+=l;hi[r,c]+=h;hi[c,r]+=h
    assert np.array_equal(lo,lo.T) and np.array_equal(hi,hi.T)
    A=(lo.astype(float)+hi.astype(float))/(2*S)
    e=float(np.linalg.eigvalsh(A)[0]);assert e>0
    A.flat[::n+1]-=min(75.,e*.4)
    V0=np.rint(cholesky(A,lower=True,check_finite=True)*Q)
    assert np.isfinite(V0).all()and np.abs(V0).max()<2**32
    V=V0.astype(np.int64);u=int(np.abs(V).max());assert n*u*u<2**63
    # Full direct arbitrary-python integer dot in all ten sectors, no BLAS proof arithmetic.
    G=V.astype(object)@V.T.astype(object)
    assert np.array_equal(G,G.T) and max(abs(int(x))for x in G.flat)<2**62
    minmargin=None
    for i in range(n):
        d=int(lo[i,i])-int(G[i,i]);r=sum(max(abs(int(lo[i,j])-int(G[i,j])),abs(int(hi[i,j])-int(G[i,j])))for j in range(n)if i!=j)
        margin=d-r;minmargin=margin if minmargin is None else min(minmargin,margin)
    assert minmargin>0,(abc,minmargin)
    print('independent full bigint Gram',abc,n,'margin',F(minmargin,S),float(F(minmargin,S)),flush=True)
print('all 10 exact sector alternate certificates PASS',TARGET,4*TARGET)
