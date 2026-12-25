# Independent checkerboard spin1 closed-loop nonlinear P1 gauge.
from itertools import product,combinations
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import isqrt,prod
import numpy as np
from scipy.sparse import coo_matrix
from scipy.linalg import cholesky
RING,SPOKE,OUTER,LAM=2762,2000,1238,-466
TARGET=F(-3279,2000);NORM=16000
assert TARGET>F(-3293,2000) and RING+OUTER==2*SPOKE and NORM==8*SPOKE
assert NORM*TARGET==-26232
# Literal checkerboard parity site adjacency; find crossed cliques, then closed loops.
for L in (6,8,10,12):
    pts=list(product(range(L),repeat=2));N=len(pts)
    move=lambda p,d:((p[0]+d[0])%L,(p[1]+d[1])%L)
    adj={p:{move(p,d)for d in ((1,0),(-1,0),(0,1),(0,-1),(1,(-1)**sum(p)),(-1,-(-1)**sum(p)))}for p in pts}
    assert all(len(z)==6 for z in adj.values())
    assert all(p in adj[q]for p in pts for q in adj[p])
    E={frozenset((p,q))for p in pts for q in adj[p]};assert len(E)==3*N
    tets={frozenset((p,)+t)for p in pts for t in combinations(adj[p],3)if all(b in adj[a]for a,b in combinations(t,2))}
    assert len(tets)==N//2
    own={p:[t for t in tets if p in t]for p in pts};assert all(len(z)==2 for z in own.values())
    assert Counter(frozenset(e)for t in tets for e in combinations(t,2))==Counter({e:1 for e in E})
    # Define all 4-cycles of tetra center graph, compare to uncrossed-square motifs.
    center={t:{u for p in t for u in own[p]if u!=t}for t in tets}
    assert all(len(z)==4 for z in center.values())
    cyc=set()
    for a in tets:
        for b,d in combinations(center[a],2):
            for c in (center[b]&center[d])-{a}:
                assert len({a,b,c,d})==4
                cyc.add(frozenset((a,b,c,d)))
    loops=set();roles=Counter();weights=Counter();gauge=Counter()
    canonical=Counter();cangauge={}
    for i in range(4):
        a,b=i,(i+1)%4;o=(4+2*i,5+2*i)
        ce=frozenset((a,b));oe=frozenset(o);canonical[ce]=RING;canonical[oe]=OUTER;cangauge[ce]=-LAM;cangauge[oe]=LAM
        for x,y in product((a,b),o):canonical[frozenset((x,y))]=SPOKE
    for p in pts:
        if sum(p)%2==0:continue
        core=[move(p,d)for d in ((0,0),(1,0),(1,1),(0,1))]
        label={p:i for i,p in enumerate(core)};G=Counter();g={};loop=set()
        for i in range(4):
            a,b=core[i],core[(i+1)%4];t,=set(own[a])&set(own[b]);loop.add(t)
            o=sorted(t-{a,b});assert len(o)==2 and not(set(label)&set(o));label.update({x:4+2*i+j for j,x in enumerate(o)})
            ce=frozenset((a,b));oe=frozenset(o)
            G[ce]=RING;G[oe]=OUTER;g[ce]=-LAM;g[oe]=LAM
            roles[ce,'ring']+=1;roles[oe,'outer']+=1
            for x,y in product((a,b),o):
                e=frozenset((x,y));G[e]=SPOKE;roles[e,'spoke']+=1
        assert len(label)==12 and len(G)==24 and set(G)<=E and len(loop)==4
        assert Counter({frozenset(label[x]for x in e):w for e,w in G.items()})==canonical
        assert {frozenset(label[x]for x in e):w for e,w in g.items()}==cangauge
        loops.add(frozenset(loop));weights.update(G);gauge.update(g)
    assert loops==cyc and len(loops)==N//2
    assert weights==Counter({e:8000 for e in E})
    for e in E:
        a,b=tuple(e);side=(a[0]==b[0] or a[1]==b[1])
        assert tuple(roles[e,k]for k in ('ring','spoke','outer'))==((1,2,1)if side else (0,4,0))
        assert gauge[e]==0
    print('literal checkerboard cliques loops operator cancellation PASS',L,N,len(loops))
# Independent normalized pair matrix/spin1 antisymmetric P1 identity.
m=list(product((-1,0,1),repeat=2));mi={x:i for i,x in enumerate(m)}
X=np.zeros((9,9),dtype=np.int64);swap=X.copy()
for i,(a,b) in enumerate(m):
    X[i,i]=a*b;swap[mi[b,a],i]=1
    if a<1 and b>-1:
        j=mi[a+1,b-1];X[i,j]=X[j,i]=1
I=np.eye(9,dtype=np.int64);P2=2*I-X@X-X
assert np.array_equal(P2,I-swap) and np.array_equal(P2@P2,2*P2) and np.trace(P2)==6 and np.array_equal(X@P2,-P2)
G=RING*X-(LAM//2)*P2
print('direct spin1 pair matrix projector vs swap exact PASS')
# D4 action on edge labels independently derive from ring vertex permutations.
def canonical(a):
    images=[]
    for e in (1,-1):
        for t in range(4):
            p=[(e*i+t)%4 for i in range(4)]
            edge=[next(j for j in range(4)if {p[i],p[(i+1)%4]}=={j,(j+1)%4})for i in range(4)]
            b=[0]*4
            for i,j in enumerate(edge):b[j]=a[i]
            images.append(tuple(b))
    return min(images)
orbits=Counter(canonical(a)for a in product(range(3),repeat=4));assert len(orbits)==21 and sum(orbits.values())==81
def basis(sp):return list(reversed([x for x in product(*(range(-a,a+1)for a in sp))if sum(x)==0]))
assert sum(orbits[a]*prod(2*x+1 for x in a)*3**4 for a in orbits)==3**12
hist=Counter({0:1})
for i in range(12):
    nxt=Counter()
    for k,v in hist.items():
        for j in (-1,0,1):nxt[k+j]+=v
    hist=nxt
assert sum(orbits[a]*len(basis([1]*4+list(a)))for a in orbits)==hist[0]
print('81 labels via 21 D4 reps, full physical/Mz0 dimensions',3**12,hist[0])
Q=1<<17; S=Q*Q;R=1<<14
def build(abc):
    sp=[1]*4+list(abc);ms=basis(sp);idx={x:i for i,x in enumerate(ms)};n=len(ms)
    data=defaultdict(lambda:[0,0]);const=OUTER*sum(a*(a+1)//2-2 for a in abc)+LAM*abc.count(1)-NORM*TARGET
    def add(r,c,l,h):
        data[r,c][0]+=l;data[r,c][1]+=h
    for i,x in enumerate(ms):
        diag=S*const;assert diag.denominator==1
        add(i,i,int(diag),int(diag))
        # embed the previously independently derived 9x9 core pair matrix.
        for a in range(4):
            b=(a+1)%4;p=mi[x[a],x[b]]
            for h,(v,w) in enumerate(m):
                e=int(G[h,p])
                if e:
                    y=list(x);y[a]=v;y[b]=w;j=idx[tuple(y)]
                    add(j,i,e*S,e*S)
            j=4+a
            for v in (a,b):
                d=S*SPOKE*x[v]*x[j];add(i,i,d,d)
                # raising-only with Hermitian reverse, spin ladder factorized.
                if x[v]==sp[v] or x[j]==-sp[j]:continue
                y=list(x);y[v]+=1;y[j]-=1;r=idx[tuple(y)]
                rad=(S*SPOKE//2)**2*(sp[v]-x[v])*(sp[v]+x[v]+1)*(sp[j]+x[j])*(sp[j]-x[j]+1)
                l=isqrt(rad);h=l+(l*l!=rad);add(i,r,l,h);add(r,i,l,h)
    assert all(data.get((j,i))==v for (i,j),v in data.items())
    r,c,lo,hi=map(np.asarray,zip(*[(i,j,l,h)for (i,j),(l,h)in data.items()]))
    return n,r,c,lo,hi
def dot(A,B):
    C=A@B.T;assert np.isfinite(C).all()and np.array_equal(C,np.rint(C));return C.astype(np.int64)
def cert(abc):
    n,r,c,lo,hi=build(abc);A=coo_matrix(((lo.astype(float)+hi.astype(float))/(2*S),(r,c)),shape=(n,n)).toarray(order='F')
    # different fixed untrusted slack, no numerical eigen solver or tolerance.
    A.flat[::n+1]-=3
    X=cholesky(A,lower=True,check_finite=True,overwrite_a=True);del A
    np.multiply(X,Q,out=X);np.rint(X,out=X)
    assert np.isfinite(X).all()and np.abs(X).max()<2**31
    maxabs=int(np.abs(X).max());assert n*maxabs*maxabs<2**63
    maxnorm=0
    for st in range(0,n,96):
        Z=X[st:st+96].astype(np.int64);maxnorm=max(maxnorm,int((Z*Z).sum(axis=1,dtype=np.int64).max()))
    assert maxnorm<2**53
    B=np.floor(X/R);X-=R*B;A=X
    assert A.min(initial=0)>=0 and A.max(initial=0)<R and np.array_equal(A,np.rint(A))
    l=int(np.abs(A).max());h=int(np.abs(B).max());assert n*max(l,h)**2<2**53 and n*(l+R*h)**2<2**63
    maxentry=max(int(np.abs(lo).max()),int(np.abs(hi).max()));assert maxnorm+maxentry<2**62
    best=2**63-1;spots=0
    for st in range(0,n,96):
        en=min(st+96,n)
        P=dot(A[st:en],A)+R*(dot(A[st:en],B)+dot(B[st:en],A))+R*R*dot(B[st:en],B)
        # exact Python integer independent product spot across all sector blocks.
        for i in sorted({0,n//3,n//2,n-1}&set(range(st,en))):
            a=[int(x)+R*int(y)for x,y in zip(A[i],B[i])]
            for j in sorted({0,i,n//5,n//2,n-1}):
                b=[int(x)+R*int(y)for x,y in zip(A[j],B[j])]
                assert int(P[i-st,j])==sum(x*y for x,y in zip(a,b));spots+=1
        # additionally entire Gram via arbitrary ints for small critical sector where cheap.
        if abc==(1,2,1,2) and n<2000:
            Xint=(A[st:en]+R*B[st:en]).astype(np.int64)
            assert np.array_equal(P,Xint.astype(object)@(A+R*B).astype(np.int64).T.astype(object))
        take=(r>=st)&(r<en);rr=r[take]-st;cc=c[take];d=r[take]==c[take];p=P[rr,cc].copy()
        ld=np.empty(en-st,dtype=np.int64);ld[rr[d]]=lo[take][d]-p[d]
        assert d.sum()==en-st and set(rr[d])==set(range(en-st))
        np.abs(P,out=P);P[rr[~d],cc[~d]]=np.maximum(np.abs(lo[take][~d]-p[~d]),np.abs(hi[take][~d]-p[~d]))
        P[np.arange(en-st),np.arange(st,en)]=0
        assert n*int(P.max(initial=0))+int(np.abs(ld).max())<2**63
        margin=int((ld-P.sum(axis=1,dtype=np.int64)).min());best=min(best,margin)
    assert best>0,(abc,best)
    print('independent closed loop exact sector',abc,n,'margin',F(best,S),'bigint spots',spots,flush=True)
for abc in sorted(orbits):cert(abc)
print('ALL21 exact D4 representatives PASS',TARGET,4*TARGET)
