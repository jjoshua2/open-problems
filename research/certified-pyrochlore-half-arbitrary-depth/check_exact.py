from itertools import product,permutations,combinations
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import factorial,isqrt,ceil,floor
import numpy as np
from scipy.linalg import cholesky
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
D=((0,0,0),(1,0,0),(0,1,0),(0,0,1))
def add(a,b,L):return tuple((x+y)%L for x,y in zip(a,b))
def sub(a,b,L):return tuple((x-y)%L for x,y in zip(a,b))
def edgeends(e,L):
    a,i=e;return (0,a),(1,add(a,D[i],L))
def incfn(t,L):
    side,a=t
    return {(a,i) if side==0 else (sub(a,D[i],L),i) for i in range(4)}

def canon(inc,n):
    deg=[sum(len(x)-1 for x in inc if i in x)for i in range(n)]
    groups=[[i for i,d in enumerate(deg)if d==v]for v in sorted(set(deg))]
    out=[]
    for seq in product(*(permutations(g)for g in groups)):
        order=sum((list(x)for x in seq),[]);p={i:j for j,i in enumerate(order)}
        out.append(tuple(sorted(tuple(sorted(p[i]for i in x))for x in inc)))
    return min(out)
# Diamond lattice girth certificate: A→B direction d_i. A four-cycle would
# duplicate a nonzero ordered direction difference; all 12 are distinct.
assert len({tuple(x-y for x,y in zip(a,b))for a in D for b in D if a!=b})==12
for L in (4,6,8):
    vertices=list(product(range(L),repeat=3));edges={(a,i)for a in vertices for i in range(4)}
    tets=[incfn((s,a),L)for s in (0,1)for a in vertices]
    assert all(len(t)==4 for t in tets)
    assert Counter(p for t in tets for p in t)=={p:2 for p in edges}
    pairs=Counter(frozenset((a,b))for t in tets for a,b in combinations(t,2))
    assert len(pairs)==3*len(edges) and set(pairs.values())=={1}
    print('literal diamond incidence',L,len(edges),len(tets),len(pairs))
# Enumerate all abstract edge trees max degree4, plus the only possible connected
# cyclic graphs through7: C6 or C6 with one pendant (simple bipartite girth≥6).
trees={((0,),(0,))}
abstract={}
for n in range(1,8):
    if n>1:
        new=set()
        for t in trees:
            for i,v in enumerate(t):
                if len(v)<4:
                    u=list(t);u[i]=v+(n-1,);u.append((n-1,));new.add(canon(u,n))
        trees=new
    cur=set(trees)
    if n>=6:
        h=[(i,(i+1)%6)for i in range(6)]
        if n==7:h[0]=h[0]+(6,);h.append((6,))
        cur.add(canon(h,n))
    assert len(cur)==[1,1,2,3,5,10,19][n-1]
    print('complete abstract incidence census',n,len(cur))
    abstract.update({k:[list(x)for x in k]for k in sorted(cur)})
shapes=abstract
for label,inc in shapes.items():
    n=max(sum(inc,[]))+1;links=Counter()
    for t in inc:
        for i,j in combinations(t+[n+i for i in t],2):links[tuple(sorted((i,j)))]+= -1 if (i<n)!=(j<n)else 1
    ms=[x for x in product((-1,1),repeat=2*n)if sum(x)==0];ix={x:i for i,x in enumerate(ms)};N=len(ms)
    r=[];c=[];v=[]
    for i,x in enumerate(ms):
        r.append(i);c.append(i);v.append(6*n+sum(w*x[a]*x[b]for(a,b),w in links.items()))
        for(a,b),w in links.items():
            if w and x[a]<1 and x[b]>-1:
                y=list(x);y[a]+=2;y[b]-=2;j=ix[tuple(y)]
                r.extend((i,j));c.extend((j,i));v.extend((2*w,2*w))
    H=coo_matrix((v,(r,c)),shape=(N,N)).tocsc();assert (H-H.T).nnz==0

    assert Counter(i for t in inc for i in t)=={i:2 for i in range(n)}
    a=H.toarray() if n<=6 else None;scale=4
    if len(inc)==n and n==6:
        assert n==6 and all(len(t)==2 for t in inc)
        e=float(np.linalg.eigvalsh(a)[0])/4
        assert -.75+e/(2*n)<-.4886423
        print('hex uncorrected numeric nonwin',e)
        def swap(i,j):
            assert i<j
            return np.array([ix[x[:i]+(x[j],)+x[i+1:j]+(x[i],)+x[j+1:]]for x in ms])
        def Heis4(i,j):
            p=swap(i,j);X=2*np.eye(N,dtype=int)[p]-np.eye(N,dtype=int);return X
        C=np.zeros((N,N),dtype=int)
        for i,j in sorted(tuple(sorted(t))for t in inc):
            s=swap(i,j);t=swap(n+i,n+j);X=Heis4(i,n+i)
            comm=X[s,:]-X[:,s]
            V=-(comm[t,:]-comm[:,t]);assert np.array_equal(V,V.T)
            C+=V
    
        a=5*a-C;scale=20
    Lclass={1:F(-1,4),2:F(-412,1000),3:F(-412,1000),4:F(-436,1000),5:F(-436,1000),6:F(-473,1000),7:F(-473,1000)}[n]
    cut=2*n*(Lclass+F(3,4));target=scale*cut
    if n==1:
        assert np.array_equal((a-4*np.eye(N,dtype=int))@(a-12*np.eye(N,dtype=int)),np.zeros((N,N),dtype=int)) # analytic pair eigen
        assert target==4;continue
    if n==7:
        representatives=[min(i,ix[x[n:]+x[:n]])for i,x in enumerate(ms)]
        keys=sorted(set(representatives));ki={r:i for i,r in enumerate(keys)}
        M=coo_matrix((np.ones(N,dtype=np.int64),(np.arange(N),[ki[r]for r in representatives])),shape=(N,len(keys))).tocsc()
        dmetric=np.asarray(M.sum(axis=0)).ravel();assert set(dmetric)<={1,2} and dmetric.sum()==N
        a=(M.T@H@M).toarray();assert np.array_equal(a,a.T)
        N=len(keys);e=float(np.linalg.eigvalsh(a/(np.sqrt(dmetric[:,None]*dmetric[None,:])))[0]);assert e>float(target)
        # Congruent unnormalized positive matrix A-target*diag(norm²).
    else:
        dmetric=np.ones(N,dtype=np.int64)
        e=float(np.linalg.eigvalsh(a)[0]);assert e>float(target)
    Q=1<<22;SS=Q*Q
    B=a.astype(float);B.flat[::N+1]-=(float(target)+min(.5,(e-float(target))/2))*dmetric
    X=np.rint(cholesky(B,lower=True)*Q);assert np.isfinite(X).all() and np.abs(X).max()<2**31
    V=X.astype(np.int64);m=int(np.abs(V).max());assert N*m*m<2**63
    norms=int((V*V).sum(axis=1,dtype=np.int64).max());assert norms<2**53
    G=X@X.T;assert np.array_equal(G,np.rint(G)) and np.array_equal(G,G.T);G=G.astype(np.int64)
    lo=a.astype(np.int64)*SS;hi=lo.copy();sc=target*SS
    lo.flat[::N+1]-=np.array([ceil(sc*int(d)) for d in dmetric],dtype=np.int64);hi.flat[::N+1]-=np.array([floor(sc*int(d))for d in dmetric],dtype=np.int64)
    assert norms+max(int(np.abs(lo).max()),int(np.abs(hi).max()))<2**62
    if N<=252:assert np.array_equal(G,V.astype(object)@V.T.astype(object))
    else:
        for i,j in product((0,N//3,N//2,N-1),repeat=2):assert int(G[i,j])==sum(int(a)*int(b)for a,b in zip(V[i],V[j]))
    d=np.diag(lo-G).copy();R=np.maximum(np.abs(lo-G),np.abs(hi-G));R.flat[::N+1]=0
    assert N*int(R.max())+int(np.abs(d).max())<2**63
    margin=int((d-R.sum(axis=1,dtype=np.int64)).min());assert margin>0
    print('exact cut',label,N,cut,'proposal',e/scale,'margin',F(margin,SS*scale),flush=True)
# General ordering: f(a)=a_x+2a_y+4a_z, physical edge midpoint proxy
# at (A,a) increasing direction rank0..3, at B,b decreasing if no coordinate seam.
f=lambda a:a[0]+2*a[1]+4*a[2]
for L in (4,6,8):
    sites=list(product(range(L),repeat=3));N=4*L**3;edges={(a,i)for a in sites for i in range(4)}
    key=lambda e:(2*f(e[0])+f(D[e[1]]),e)
    earlier=lambda e,t:{x for x in incfn(t,L)if key(x)<key(e)}
    counts=Counter();pair_weight=Counter()
    for e in edges:
        a,i=e;ta,tb=edgeends(e,L);B=tb[1]
        assert len(earlier(e,ta))==i
        if min(B)>0:assert len(earlier(e,tb))==3-i
        if i>=2:t=ta;r=i
        elif min(B)>0:t=tb;r=3-i
        else:continue
        past=earlier(e,t);assert len(past)==r and e not in past
        counts[r]+=1
        for y in past:pair_weight[frozenset((e,y))]+=F(97,200)
        for y,z in combinations(past,2):pair_weight[frozenset((y,z))]+=2*F(81294,10**6)
    assert counts=={2:L**3+(L-1)**3,3:L**3+(L-1)**3}
    bonds={frozenset(pair)for a in sites for side in (0,1)for pair in combinations(incfn((side,a),L),2)}
    assert len(bonds)==3*N and set(pair_weight)<=bonds
    assert sum(pair_weight.values(),F(0))==counts[2]*(2*F(97,200)+2*F(81294,10**6))+counts[3]*(3*F(97,200)+6*F(81294,10**6))
    assert sum(pair_weight.values(),F(0))/len(bonds)==F(sum(counts.values()),N)*(F(5,2)*F(97,200)+4*F(81294,10**6))/3
    # Edge transitivity independent actual automorphism maps under direction permutations.
    # M determined by M e_i = d_{pi(i)}-d_{pi(0)}; B offset d_pi0.
    all_tets={(s,a)for a in sites for s in (0,1)}
    for pi in permutations(range(4)):
        cols=[tuple(x-y for x,y in zip(D[pi[j]],D[pi[0]]))for j in (1,2,3)]
        def M(a):return tuple(sum(a[i]*cols[i][j]for i in range(3))%L for j in range(3))
        assert len({M(a)for a in sites})==len(sites)
        def emap(e):a,i=e;return (M(a),pi[i])
        # representative tetra check, translations carry all others.
        for t in ((0,(0,0,0)),(1,(0,0,0))):
            s,a=t;tp=(s,M(a)if s==0 else add(M(a),D[pi[0]],L))
            assert {emap(e)for e in incfn(t,L)}==incfn(tp,L)
    def invert(e):a,i=e;return (tuple((-x-y)%L for x,y in zip(a,D[i])),i)
    for t in ((0,(0,0,0)),(1,(0,0,0))):
        s,a=t;tp=(1-s,tuple((-x)%L for x in a))
        assert {invert(e)for e in incfn(t,L)}==incfn(tp,L)
    print('finite entropy seam exact',L,counts,'f',F(sum(counts.values()),N),'S4 direction permutations/inversion PASS')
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


ln2l,ln2u=log_point(F(2));U=F(-4886423,10000000)
count=Counter(sum(x)for x in product((-1,1),repeat=4));mult={j:count[2*j]-count[2*j+2]for j in range(3)}
assert mult=={0:2,1:3,2:1}
def tetra_A(x):
    z=F(0)
    for j,m in mult.items():
        h=-x*F(j*(j+1)-3,2)
        u=exp_point(h)[1]if h>=0 else 1/exp_point(-h)[0]
        l=exp_point(h)[0]if h>=0 else 1/exp_point(-h)[1]
        if j==0:lo=hi=F(0)
        lo+=(2*j+1)*m*l;hi+=(2*j+1)*m*u
    a,b=logs(lo,hi);return a/4,b/4
for n,L,b,k,t,x in [(3,F(-412,1000),F(875,1000),F(108196,10**6),F(142,1000),F(1121,1000)),
(5,F(-436,1000),F(941,1000),F(126016,10**6),F(102,1000),F(124,100)),
(7,F(-473,1000),F(1049,1000),F(158290,10**6),F(328,10000),F(1444,1000))]:
    # r=2,3 leaf irreps 0,1 or .5,1.5; root spin half.
    for j in (F(1,2),F(1),F(3,2)):
        p=exp_point(b*(j+1)/2);q=exp_point(b*j/2)
        z=(2*j*p[1]+(2*j+2)/q[0])/(2*j+1)
        assert log_point(z)[1]-ln2l<k*j*(j+1)
    A=ln2u+F(15,8)*k;c=(F(5,2)*b+4*k)/3;cap=A+c*L
    margin=L-U-t*cap;assert t*c<1 and cap>0 and margin>0
    print('conditional entropy depth',n+1,'T',t,'margin',F(floor(margin*10**12),10**12),'dim-only',F(floor((L-U)/ln2u*10**6),10**6))
    # global convex minorant prior whole tetra Shearer family at this same corner
    h=F(1,10000);a,b0=tetra_A(x);l,u=tetra_A(x-h);v,w=tetra_A(x+h)
    low=(a-u)/h+L/2;high=(w-a)/h+L/2;assert low<=high
    minimum=a+L*x/2+min(F(0),-high*x,low*(2/t-x))
    req=(L-U)/t
    assert minimum>req and ln2l>req
    print('tetra family global nonwin margin',F(floor((minimum-req)*10**9),10**9))
print('all exact PASS')
