# Transfer doubled tetra variance witnesses to square checkerboard and crossed-ruby S=1.
# All connected supports through 4, actual cycle types, exact new triangle cuts,
# imported independently audited local checkerboard ring functional, entropy.
from itertools import product,permutations,combinations
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import factorial,isqrt,ceil,floor
import numpy as np
from scipy.linalg import cholesky
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
D=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
def move(p,d,L):return ((p[0]+d[0])%L,(p[1]+d[1])%L)
def adjacency(kind,L):
    roots=list(product(range(L),repeat=2));adj={}
    if kind=='CB':
        for p in roots:
            a=(-1)**sum(p)
            adj[p]={move(p,d,L)for d in ((1,0),(-1,0),(0,1),(0,-1),(1,a),(-1,-a))}
    else:
        for p in roots:
            for j in range(6):
                q={(p,(j-1)%6),(p,(j+1)%6)}
                for k in (j,(j-1)%6):
                    r=move(p,D[k],L);q.update({(r,(k+3)%6),(r,(k+4)%6)})
                adj[p,j]=q
    assert all(len(x)==6 for x in adj.values())and all(p in adj[q]for p in adj for q in adj[p])
    return adj
def tetra(adj):
    tets={frozenset((p,)+a)for p in adj for a in combinations(adj[p],3)if all(y in adj[x]for x,y in combinations(a,2))}
    E={frozenset((p,q))for p in adj for q in adj[p]}
    assert len(tets)*2==len(adj)and len(E)==3*len(adj)
    assert Counter(frozenset(e)for t in tets for e in combinations(t,2))==Counter({e:1 for e in E})
    own={p:[t for t in tets if p in t]for p in adj};assert all(len(z)==2 for z in own.values())
    return tets,own,E
def canon(inc,n):
    return min(tuple(sorted(tuple(sorted(p[i]for i in x))for x in inc))for p in permutations(range(n)))
shapes={
'one':[[0],[0]],'pair':[[0],[0,1],[1]],'path3':[[0],[0,1],[1,2],[2]],'star3':[[0],[1],[2],[0,1,2]],
'path4':[[0],[0,1],[1,2],[2,3],[3]],'fork4':[[0],[1],[0,1,2],[2,3],[3]],'star4':[[0],[1],[2],[3],[0,1,2,3]],
'cycle3':[[0,1],[1,2],[2,0]],'cycle4':[[0,1],[1,2],[2,3],[3,0]],'cycle3tail':[[0,1],[1,2],[2,0,3],[3]]}
lookup={canon(t,max(sum(t,[]))+1):label for label,t in shapes.items()};assert len(lookup)==len(shapes)
expected={'CB':{1:{'one'},2:{'pair'},3:{'path3','star3'},4:{'path4','fork4','star4','cycle4'}},
          'RU':{1:{'one'},2:{'pair'},3:{'path3','star3','cycle3'},4:{'path4','fork4','star4','cycle3tail'}}}
for kind,L in [('CB',6),('CB',8),('RU',4),('RU',6)]:
    adj=adjacency(kind,L);tets,own,E=tetra(adj);N=len(adj)
    cen={t:{u for p in t for u in own[p]if u!=t}for t in tets};assert all(len(z)==4 for z in cen.values())
    # Check simple triangle/cycle4 types of center graph explicitly.
    tri={frozenset((a,b,c))for a in tets for b,c in combinations(cen[a],2)if c in cen[b]}
    cyc4={frozenset((a,b,c,d))for a in tets for b,d in combinations(cen[a],2)for c in (cen[b]&cen[d])-{a}}
    if kind=='CB':assert not tri and len(cyc4)==N//2
    else:assert len(tri)==N//3 and not cyc4
    sets={frozenset((x,))for x in adj}
    for n in range(1,5):
        cnt=Counter()
        for block in sets:
            vertices=sorted(block);ix={p:i for i,p in enumerate(vertices)}
            ts=set(t for p in block for t in own[p])
            incidence=[[ix[p]for p in t&block]for t in ts]
            assert Counter(i for v in incidence for i in v)=={i:2 for i in range(n)}
            key=canon(incidence,n);assert key in lookup
            cnt[lookup[key]]+=1
        assert set(cnt)==expected[kind][n]
        print('all literal connected blocks',kind,L,n,dict(sorted(cnt.items())),flush=True)
        if n<4:sets={s|{y}for s in sets for x in s for y in adj[x]-s}
# Independently reproduce prior local ring identity via exact coefficient matrices.
# m_edge sums across cycle4, T=sum m, A=m0-m2, B=m1-m3.
def outer(x):return [[a*b for b in x]for a in x]
P=[[0]*4 for _ in range(4)]
for i in range(4):
    x=[int(j in (i,(i+1)%4))for j in range(4)];a=outer(x)
    P=[[u+v for u,v in zip(r,s)]for r,s in zip(P,a)]
B=sum((np.array(outer(x),dtype=np.int64)for x in ([1,1,1,1],[1,0,-1,0],[0,1,0,-1])),np.zeros((4,4),dtype=np.int64))
assert np.array_equal(P,B)
# Prior local field proof h>=-6.002; Vcycle=16+2h, valid arbitrary density.
h=F(-3001,500);cycleV=16+2*h
assert cycleV==F(999,250)and F(-2)+cycleV/8==F(-3001,2000)
print('local field proof transfer: cycle4 variance',cycleV,'class floor',F(-3001,2000))
# Exact doubled operator for both new kagome-center cycle types; and checkerboard
# cycle4 numeric-only relaxation screen, which fails target (retain nonwin).
Q=1<<22;SPSD=Q*Q
for label,cut in [('cycle3',F(4518,1000)),('cycle3tail',F(528,100)),('cycle4',None)]:
    inc=shapes[label];n=max(sum(inc,[]))+1;links=Counter()
    for t in inc:
        for i,j in combinations(t+[n+i for i in t],2):links[tuple(sorted((i,j)))]+= -1 if (i<n)!=(j<n)else 1
    ms=[x for x in product((-1,0,1),repeat=2*n)if sum(x)==0];ix={x:i for i,x in enumerate(ms)};N=len(ms)
    r=[];c=[];v=[]
    for i,x in enumerate(ms):
        r.append(i);c.append(i);v.append(4*n+sum(w*x[a]*x[b]for(a,b),w in links.items()))
        for(a,b),w in links.items():
            if w and x[a]<1 and x[b]>-1:
                y=list(x);y[a]+=1;y[b]-=1;j=ix[tuple(y)]
                r.extend((i,j));c.extend((j,i));v.extend((w,w))
    H=coo_matrix((v,(r,c)),shape=(N,N)).tocsc();assert (H-H.T).nnz==0
    e=float(eigsh(H,k=1,which='SA',return_eigenvectors=False,tol=1e-10,v0=np.ones(N))[0])
    if cut is None:
        print('cycle4 two-copy numeric nonwin',e,-2+e/(2*n));assert -2+e/(2*n)<-1.525839301;continue
    assert e>float(cut)
    A=H.toarray().astype(float);A.flat[::N+1]-=float(cut)+min(.5,(e-float(cut))/2)
    X0=np.rint(cholesky(A,lower=True,check_finite=True,overwrite_a=True)*Q)
    assert np.isfinite(X0).all()and np.abs(X0).max()<2**31
    V=X0.astype(np.int64);m=int(np.abs(V).max());assert N*m*m<2**63
    norms=int((V*V).sum(axis=1,dtype=np.int64).max());assert norms<2**53
    G=X0@X0.T;assert np.array_equal(G,np.rint(G))and np.array_equal(G,G.T);G=G.astype(np.int64)
    lo=H.toarray().astype(np.int64)*SPSD;hi=lo.copy();sc=cut*SPSD
    lo.flat[::N+1]-=ceil(sc);hi.flat[::N+1]-=floor(sc)
    assert norms+max(int(np.abs(lo).max()),int(np.abs(hi).max()))<2**62
    if N<=141:assert np.array_equal(G,V.astype(object)@V.T.astype(object))
    else:
        for i,j in product((0,N//3,N//2,N-1),repeat=2):assert int(G[i,j])==sum(int(a)*int(b)for a,b in zip(V[i],V[j]))
    d=np.diag(lo-G).copy();R=np.maximum(np.abs(lo-G),np.abs(hi-G));R.flat[::N+1]=0
    assert N*int(R.max())+int(np.abs(d).max())<2**63
    margin=int((d-R.sum(axis=1,dtype=np.int64)).min());assert margin>0
    print('new exact cyclic doubled cut',label,N,cut,'numeric proposal',e,'margin',F(margin,SPSD))
# Tree cuts already independently audited, canonical incidence exact above.
base={1:F(-1),2:F(-123,100),3:F(-1247,1000),4:F(-1305,1000)}
CB={**base,4:F(-3001,2000)};RU={**base,4:F(-134,100)}
assert F(-2)+F(528,100)/8==RU[4] and F(-2)+F(4518,1000)/6==RU[3]
UC=F(-1525839301,1000000000);UR=F(-11641813,7812500)
assert all(v>UC for v in CB.values()) and all(v>UR for v in RU.values())
# Exact checkerboard conditional reference: select maximal top-right root of each
# nonwrap crossed square. Average translated+90 degree rotations about crossed-square center.
for L in (6,8,10):
    adj=adjacency('CB',L);tets,own,E=tetra(adj);N=len(adj)
    good=[]
    for a,b in product(range(L-1),repeat=2):
        if (a+b)%2:continue
        q=(a+1,b+1);B={(a,b),(a+1,b),(a,b+1)}
        assert frozenset(B|{q})in tets and all((x[1],x[0])<(q[1],q[0])for x in B)
        good.append((q,B))
    assert len({q for q,B in good})==len(good)==((L-1)**2+1)//2
    translations=[p for p in adj if sum(p)%2==0]
    def rot(p,r):
        x,y=p
        for _ in range(r):x,y=1-y,x
        return x%L,y%L
    C=Counter();P=Counter();G=Counter();orders=4*len(translations)
    for r in range(4):
        for d in translations:
            def T(x):return move(rot(x,r),d,L)
            assert {frozenset(T(x)for x in e)for e in E}==E
            for q,B in good:
                q=T(q);B={T(x)for x in B}
                G[q]+=1
                for x in B:C[frozenset((q,x))]+=1
                for x,y in combinations(B,2):P[frozenset((x,y))]+=1
    # Uniform edge statistics despite side/diagonal distinction.
    assert set(C)==set(P)==E
    fL=F(2*len(good),N)
    assert set(C.values())==set(P.values())=={orders*fL/2}
    assert set(G.values())=={orders*fL/2}
    print('checkerboard exact translated/rotated conditional root/leaf weights',L,len(good),fL)
S=10**30
def root(x):
    x=F(x); l=isqrt(x.numerator*S*S//x.denominator)
    return F(l,S), F(l+1,S)
def exp_point(x):
    x=F(x); assert x>=0
    k=0
    while x>F(1,2):x/=2;k+=1
    a=term=F(1)
    for j in range(1,48):term*=x/j;a+=term
    tail=term*x/48/(1-x/49)
    l=floor(a*S);u=ceil((a+tail)*S)
    for _ in range(k):l=l*l//S;u=ceil(F(u*u,S))
    return F(l,S),F(u,S)
def cosh_point(x):
    l,u=exp_point(x);return (l+1/u)/2,(u+1/l)/2
def cosh_root(b,s):
    a,c=root(s)
    return cosh_point(b*a)[0], cosh_point(b*c)[1]
def log_unit(x):
    assert 1<=x<=2
    z=(x-1)/(x+1);m=48
    a=2*sum(z**(2*j+1)/(2*j+1) for j in range(m))
    return a,a+2*z**(2*m+1)/((2*m+1)*(1-z*z))
def log_point(x):
    k=0
    while x>2:x/=2;k+=1
    while x<1:x*=2;k-=1
    a,b=log_unit(x);c,d=log_unit(F(2))
    return (a+k*c,b+k*d) if k>=0 else (a+k*d,b+k*c)
def logs(x,y):
    return log_point(x)[0],log_point(y)[1]

# directed root-one spin1 star, 3 earlier clique leaves.
ln3l,ln3u=log_point(F(3))
for n,b,k,t in [
(2,F(506,1000),F(88448,1000000),F(313,1000)),
(3,F(519,1000),F(93019,1000000),F(297,1000)),
(4,F(768,1000),F(200210,1000000),F(307,10000))]:
    for j in range(1,4):
        p=exp_point(b*(j+1));q=exp_point(b);r=exp_point(b*j)
        z=((2*j-1)*p[1]+(2*j+1)*q[1]+F(2*j+3)/r[0])/(2*j+1)
        assert log_point(z)[1]-ln3l<k*j*(j+1)
    A=ln3u+3*k;c=b/2+k;L=CB[n]
    margin=L-UC-t*(A+c*L)
    assert t*c<1 and margin>0
    print('CB conditional exact',n,t,'margin',F(floor(margin*10**12),10**12))
    if n==4:assert t<F(31548606,10**9)
# Exact dimension-only and unconditioned tetra Gibbs+Shearer common to both geometries.
# No complementary rank assumption for non-bipartite kagome tetra-center graph.
count=Counter(sum(x)for x in product((-1,0,1),repeat=4));mult={j:count[j]-count[j+1]for j in range(5)}
assert mult=={0:3,1:6,2:6,3:3,4:1}
def tetra_A(b):
    z=F(0)
    for j,m in mult.items():
        h=-b*F(j*(j+1)-8,2)
        u=exp_point(h)[1]if h>=0 else 1/exp_point(-h)[0]
        z+=(2*j+1)*m*u
    return log_point(z)[1]/4
for n,b,t in [(2,F(601,1000),F(270,1000)),(3,F(620,1000),F(254,1000)),(4,F(739,1000),F(162,1000))]:
    A=tetra_A(b);c=b/2;L=RU[n];margin=L-UR-t*(A+c*L)
    assert t*c<1 and margin>0
    print('RU unconditioned exact',n,t,'margin',F(floor(margin*10**12),10**12))
for model,U,Ls in [('CB',UC,CB),('RU',UR,RU)]:
    for n in (2,3,4):
        dim=(Ls[n]-U)/ln3u;print('dimension fallback',model,n,F(floor(dim*10**6),10**6))
print('all transfer geometry/cyclic cuts/thermal exact PASS')
