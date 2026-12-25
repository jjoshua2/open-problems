# Independent spin1 pyrochlore physical-coordinate graph and split-integer Gram proof.
from itertools import product,combinations,combinations_with_replacement
from collections import Counter
from fractions import Fraction as F
from math import isqrt
import numpy as np
from scipy.linalg import cholesky
from scipy.sparse.linalg import eigsh
from scipy.sparse import csr_matrix
LIM=F(-413,250); Q=1<<21;S=Q*Q
# Conventional cubic cell, side 4 in integer coordinates. fcc primitive
# sublattice from even coordinate halves with even parity; four pyrochlore basis offsets.
offsets=((0,0,0),(0,1,1),(1,0,1),(1,1,0))
def graph(L):
    M=4*L
    pts={tuple((2*x+j)%M for x,j in zip(v,b))for v in product(range(2*L),repeat=3)if sum(v)%2==0 for b in offsets}
    assert len(pts)==16*L**3
    shifts=[d for d in product((-1,0,1),repeat=3)if sum(x*x for x in d)==2]
    def add(p,d):return tuple((x+y)%M for x,y in zip(p,d))
    adj={p:{add(p,d)for d in shifts}&pts for p in pts}
    assert all(len(x)==6 for x in adj.values())
    E={frozenset((p,q))for p in pts for q in adj[p]}
    assert len(E)==3*len(pts)
    tets={frozenset((p,)+t)for p in pts for t in combinations(adj[p],3)if all(y in adj[x]for x,y in combinations(t,2))}
    assert len(tets)*2==len(pts)
    owners={p:[t for t in tets if p in t]for p in pts};assert all(len(z)==2 for z in owners.values())
    assert Counter(frozenset(e)for t in tets for e in combinations(t,2))==Counter({e:1 for e in E})
    hs={p:Counter({frozenset(e):(4 if p in e else 2)for t in owners[p]for e in combinations(t,2)})for p in pts}
    total=Counter();groups=0
    for t in tets:
        for u in combinations(t,3):
            group=sum((hs[p]for p in u),Counter())
            # Physical outer triple of each center (not graph quotient).
            outer=[next(z for z in owners[p]if z!=t)-{p}for p in u]
            assert all(len(z)==3 and not(z&t)for z in outer)
            assert all(not(a&b)for a,b in combinations(outer,2))
            expected=Counter({frozenset(e):6+2*sum(p in u for p in e)for e in combinations(t,2)})
            for p,o in zip(u,outer):
                expected.update({frozenset((p,x)):4 for x in o})
                expected.update({frozenset(e):2 for e in combinations(o,2)})
            assert group==expected and len(set().union(t,*outer))==13
            total.update(group);groups+=1
    assert groups==2*len(pts) and total==Counter({e:72 for e in E})
    print('independent coordinate graph L',L,'N',len(pts),'groups',groups,'PASS')
for L in (2,3,4):graph(L)
# All physical sector dimensions, including magnetization zero and multiplicity.
M=Counter(sum(x)for x in product((-1,0,1),repeat=3))
mult={a:M[a]-M[a+1]for a in range(4)}
assert mult=={0:1,1:3,2:2,3:1}
orbits=Counter(tuple(sorted(x))for x in product(range(4),repeat=3))
assert len(orbits)==20
def bases(sp):return list(reversed([x for x in product(*(range(-a,a+1)for a in sp))if sum(x)==0]))
from math import prod
assert sum(orbits[a]*prod(mult[x]*(2*x+1)for x in a)*3**4 for a in orbits)==3**13
hist=Counter(sum(x)for x in product((-1,0,1),repeat=13))
assert sum(orbits[a]*prod(mult[x] for x in a)*len(bases([1]*4+list(a)))for a in orbits)==hist[0]
print('full 13 spin Hilbert and magnetization dimensions PASS',3**13,hist[0])
def ceilF(x):return -((-x.numerator)//x.denominator)
def floorF(x):return x.numerator//x.denominator
def build(abc):
    sp=[1,1,1,1]+list(abc);ms=bases(sp);idx={x:i for i,x in enumerate(ms)};n=len(ms)
    # Same physical geometry, independently list central bonds split selected/unselected.
    links=[(0,1,10),(0,2,10),(1,2,10),(0,3,8),(1,3,8),(2,3,8),(0,4,4),(1,5,4),(2,6,4)]
    lo=np.zeros((n,n),dtype=np.int64);hi=lo.copy()
    const=sum(a*(a+1)-6 for a in abc)-36*LIM
    for r,x in enumerate(ms):
        diag=S*(const+sum(w*x[i]*x[j]for i,j,w in links))
        lo[r,r]=floorF(diag);hi[r,r]=ceilF(diag)
        # only S_i+ S_j- transitions; reverse set by Hermitian symmetry
        for i,j,w in links:
            if x[i]==sp[i] or x[j]==-sp[j]:continue
            y=list(x);y[i]+=1;y[j]-=1;c=idx[tuple(y)]
            a=(sp[i]-x[i])*(sp[i]+x[i]+1)
            b=(sp[j]+x[j])*(sp[j]-x[j]+1)
            rad=(S*w//2)**2*a*b
            z=isqrt(rad);u=z+(z*z!=rad)
            assert lo[c,r]==hi[c,r]==lo[r,c]==hi[r,c]==0
            lo[c,r]=lo[r,c]=z;hi[c,r]=hi[r,c]=u
    assert np.array_equal(lo,lo.T)and np.array_equal(hi,hi.T)
    return lo,hi
def gram_split(V):
    # Alternative exact-integer arithmetic: split signed limbs, then bounded
    # exact integer binary64 on much smaller entries; compare critical with
    # arbitrary Python integer product (no BLAS reliance).
    n=len(V);R=1<<14
    hi=V//R;lo=V-hi*R
    # Max abs on each limb and Cauchy-independent bound every product/partial.
    l=int(np.abs(lo).max());h=int(np.abs(hi).max())
    assert n*max(l,h)**2<2**53
    def dot(A,B):
        X=A.astype(float)@B.astype(float).T
        assert np.isfinite(X).all()and np.array_equal(X,np.rint(X))
        return X.astype(np.int64)
    aa=dot(lo,lo);bb=dot(hi,lo);cc=dot(hi,hi)
    assert n*(l+R*h)**2<2**63
    G=aa+R*(bb+bb.T)+R*R*cc
    return G
for abc in combinations_with_replacement(range(4),3):
    lo,hi=build(abc);n=len(lo)
    A=(lo.astype(float)+hi.astype(float))/(2*S)
    eig=float(eigsh(csr_matrix(A),k=1,which='SA',return_eigenvectors=False,tol=1e-9,v0=np.ones(n))[0])
    # Alternative untrusted factor offset, scale, ordering.
    A.flat[::n+1]-=min(.75,eig/3)
    V0=np.rint(cholesky(A,lower=True,check_finite=True,overwrite_a=True)*Q)
    assert np.isfinite(V0).all()and np.max(np.abs(V0))<2**31
    V=V0.astype(np.int64);del V0,A
    G=gram_split(V)
    if abc==(1,1,1):
        # Arbitrary-precision direct object dot, no floating arithmetic in proof.
        direct=V.astype(object)@V.T.astype(object)
        assert np.array_equal(G,direct)
        print('critical 393 matrix alternate arbitrary-int Gram PASS')
    # Guard signed subtraction and sum. Use off-diag interval absolute maximum.
    bound=int(np.abs(G).max())+max(int(np.abs(lo).max()),int(np.abs(hi).max()))
    assert bound<2**62 and n*bound<2**63
    D=np.diag(lo-G).copy()
    R=np.maximum(np.abs(lo-G),np.abs(hi-G));R.flat[::n+1]=0
    assert int(R.max(initial=0))*n+int(np.abs(D).max())<2**63
    margin=int(np.min(D-R.sum(axis=1,dtype=np.int64)))
    assert margin>0,(abc,margin)
    print('independent scale and split Gram',abc,n,'exact margin',F(margin,S),float(F(margin,S)),flush=True)
print('all20 independent exact lower PSD PASS',LIM)
