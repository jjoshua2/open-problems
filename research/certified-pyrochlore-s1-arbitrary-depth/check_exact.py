# Pyrochlore S=1 arbitrary <=4-producible exact variance-energy witness
# and finite-temperature conditional entropy. Normal Python (assertions enabled).
from itertools import product,combinations,permutations
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import isqrt,floor,ceil,factorial,comb
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.linalg import cholesky
# Literal diamond edge-center description.
D=((0,0,0),(1,0,0),(0,1,0),(0,0,1))
def add(a,b,L):return tuple((x+y)%L for x,y in zip(a,b))
def sub(a,b,L):return tuple((x-y)%L for x,y in zip(a,b))
def edgeends(e,L):
    a,i=e;return (0,a),(1,add(a,D[i],L))
def inc(t,L):
    side,a=t
    return {(a,i) if side==0 else (sub(a,D[i],L),i) for i in range(4)}
expected={1:{(1,1)},2:{(1,1,2)},3:{(1,1,2,2),(1,1,1,3)},4:{(1,1,2,2,2),(1,1,1,2,3),(1,1,1,1,4)}}
# No diamond 4-cycle: all ordered nonzero direction differences distinct.
assert len({tuple(x-y for x,y in zip(a,b))for a in D for b in D if a!=b})==12
L=6
for i in range(4):
    sets={frozenset((((0,0,0),i),))}
    for n in range(1,5):
        degs=set()
        for es in sets:
            ds=Counter(t for e in es for t in edgeends(e,L))
            assert len(ds)==n+1
            degs.add(tuple(sorted(ds.values())))
        assert degs==expected[n]
        print('connected diamond rooted sets',i,n,len(sets),'tree degrees',sorted(degs))
        sets={es|{e}for es in sets for v in es for t in edgeends(v,L)for e in inc(t,L)-es}
# Seven incidence trees, tetra intersections via edges incident to tree vertices.
shapes=[
('singleton',[[0],[0]],F(2)),
('pair',[[0],[0,1],[1]],F(308,100)),
('path3',[[0],[0,1],[1,2],[2]],F(4518,1000)),
('star3',[[0],[1],[2],[0,1,2]],F(4518,1000)),
('path4',[[0],[0,1],[1,2],[2,3],[3]],F(556,100)),
('fork4',[[0],[1],[0,1,2],[2,3],[3]],F(556,100)),
('star4',[[0],[1],[2],[3],[0,1,2,3]],F(556,100))]
Q=1<<22;SPSD=Q*Q
per_class={1:F(-1),2:F(-123,100),3:F(-1247,1000),4:F(-1305,1000)}
for label,incidence,cut in shapes:
    n=max(sum(incidence,[]))+1
    assert Counter(i for a in incidence for i in a)=={i:2 for i in range(n)}
    assert tuple(sorted(map(len,incidence)))in expected[n]
    # A = 1/2 sum_t (sum_{i in t} Si - S'_i)^2.
    # 2 per physical spin per t = 4n constant, exchange ±1 per pair/copy.
    links=Counter()
    for t in incidence:
        v=t+[n+i for i in t]
        for i,j in combinations(v,2):links[tuple(sorted((i,j)))]+=(-1 if (i<n)!=(j<n) else 1)
    ms=[x for x in product((-1,0,1),repeat=2*n)if sum(x)==0];ix={x:i for i,x in enumerate(ms)};N=len(ms)
    r=[];c=[];v=[]
    for i,x in enumerate(ms):
        r.append(i);c.append(i);v.append(4*n+sum(w*x[a]*x[b]for (a,b),w in links.items()))
        for (a,b),w in links.items():
            if w and x[a]<1 and x[b]>-1:
                y=list(x);y[a]+=1;y[b]-=1;j=ix[tuple(y)]
                r.extend((i,j));c.extend((j,i));v.extend((w,w))
    H=coo_matrix((v,(r,c)),shape=(N,N)).tocsc();assert (H-H.T).nnz==0
    assert F(-2)+cut/(2*n)==per_class[n]
    if n==1:
        # Exact 2-copy spin1 pair: 4-2 X >=2 since X <=1; check eigen polynomial.
        X=(4*np.eye(N,dtype=int)-H.toarray())//2
        I=np.eye(N,dtype=int)
        assert np.array_equal((X+2*I)@(X+I)@(X-I),np.zeros((N,N),dtype=int))
        print(label,'analytic exact variance cutoff',cut);continue
    e=float(eigsh(H,k=1,which='SA',return_eigenvectors=False,tol=1e-10)[0]);assert e>float(cut)
    A=H.toarray().astype(float);A.flat[::N+1]-=float(cut)+min(.5,(e-float(cut))/2)
    X0=np.rint(cholesky(A,lower=True,check_finite=True,overwrite_a=True)*Q);del A
    assert np.isfinite(X0).all()and np.abs(X0).max()<2**31
    V=X0.astype(np.int64);m=int(np.abs(V).max());assert N*m*m<2**63
    norms=int((V*V).sum(axis=1,dtype=np.int64).max());assert norms<2**53
    G=X0@X0.T;assert np.array_equal(G,np.rint(G))and np.array_equal(G,G.T)
    G=G.astype(np.int64)
    # Integer radical-free H, rational diagonal target outward.
    lo=H.toarray().astype(np.int64)*SPSD;hi=lo.copy()
    sc=cut*SPSD;lo.flat[::N+1]-=ceil(sc);hi.flat[::N+1]-=floor(sc)
    assert norms+max(int(np.abs(lo).max()),int(np.abs(hi).max()))<2**62
    # independent exact Python-integer Gram checks; whole small matrices.
    if N<=141:assert np.array_equal(G,V.astype(object)@V.T.astype(object))
    else:
        for i,j in product((0,N//3,N//2,N-1),repeat=2):
            assert int(G[i,j])==sum(int(a)*int(b)for a,b in zip(V[i],V[j]))
    d=np.diag(lo-G).copy();R=np.maximum(np.abs(lo-G),np.abs(hi-G));R.flat[::N+1]=0
    assert N*int(R.max())+int(np.abs(d).max())<2**63
    margin=int((d-R.sum(axis=1,dtype=np.int64)).min());assert margin>0
    print('exact doubled cut',label,N,cut,'numeric proposal',e,'residual',F(margin,SPSD),flush=True)
# General ordering: f(a)=a_x+2a_y+4a_z, physical edge midpoint proxy
# at (A,a) increasing direction rank0..3, at B,b decreasing if no coordinate seam.
f=lambda a:a[0]+2*a[1]+4*a[2]
for L in (4,6,8):
    sites=list(product(range(L),repeat=3));N=4*L**3;edges={(a,i)for a in sites for i in range(4)}
    key=lambda e:(2*f(e[0])+f(D[e[1]]),e)
    earlier=lambda e,t:{x for x in inc(t,L)if key(x)<key(e)}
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
    bonds={frozenset(pair)for a in sites for side in (0,1)for pair in combinations(inc((side,a),L),2)}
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
            assert {emap(e)for e in inc(t,L)}==inc(tp,L)
    def invert(e):a,i=e;return (tuple((-x-y)%L for x,y in zip(a,D[i])),i)
    for t in ((0,(0,0,0)),(1,(0,0,0))):
        s,a=t;tp=(1-s,tuple((-x)%L for x in a))
        assert {invert(e)for e in inc(t,L)}==inc(tp,L)
    print('finite entropy seam exact',L,counts,'f',F(sum(counts.values()),N),'S4 direction permutations/inversion PASS')
# Directed rational transcendental functions (same exact Taylor/atanh machinery
# as previously independently audited conditional entropy).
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

b=F(97,200);kappa=F(81294,10**6)
ln3l,ln3u=log_point(F(3))
# Partial trace over root spin1, outer total j=0..3.
for j in range(1,4):
    p=exp_point(b*(j+1));q=exp_point(b);r=exp_point(b*j)
    zl=F((2*j-1)*p[0]+(2*j+1)*q[0]+F(2*j+3)/r[1],2*j+1)
    zu=F((2*j-1)*p[1]+(2*j+1)*q[1]+F(2*j+3)/r[0],2*j+1)
    assert log_point(zu)[1]-ln3l<kappa*j*(j+1)
A=ln3u+5*kappa;c=(F(5,2)*b+4*kappa)/3
U=F(-1462595215,1000000000)
# Strong conservative exact sufficient finite-temperature TDL corners.
for n,t in [(2,F(265,1000)),(3,F(248,1000)),(4,F(188,1000))]:
    L=per_class[n];assert 1-t*c>0
    cap=A+c*L;assert cap>0
    margin=L-U-t*cap;assert margin>0
    print('conditional entropy exact corner depth>=',n+1,'T',t,'margin lower',F(floor(margin*10**12),10**12),'class floor',L,'cap upper',F(ceil(cap*10**12),10**12))
# Comparison against standard dimension cap and full tetra unconditioned Shearer.
# Four spin1 total J multiplicities from exact magnetization census.
count=Counter(sum(x)for x in product((-1,0,1),repeat=4));mult={j:count[j]-count[j+1]for j in range(5)}
assert mult=={0:3,1:6,2:6,3:3,4:1}
def tetra_A(x):
    zl=zu=F(0)
    for j,mul in mult.items():
        h=-x*F(j*(j+1)-8,2)
        if h>=0:l,u=exp_point(h)
        else:u,l=exp_point(-h);l,u=1/l,1/u
        zl+=(2*j+1)*mul*l;zu+=(2*j+1)*mul*u
    a,b=logs(zl,zu);return a/4,b/4
for n,t,x in [(2,F(265,1000),F(601,1000)),(3,F(248,1000),F(6201,10000)),(4,F(188,1000),F(6909,10000))]:
    L=per_class[n];req=(L-U)/t
    # convex A(b)+L*b/2, global minorant over b >=0 and 1-t*b/2>0
    h=F(1,10000);a,b0=tetra_A(x);l,u=tetra_A(x-h);v,w=tetra_A(x+h)
    low=(a-u)/h+L/2;high=(w-a)/h+L/2;assert low<=high
    minimum=a+L*x/2+min(F(0),-high*x,low*(2/t-x))
    assert minimum>req and ln3l>req
    print('global unconditioned tetra comparator nonwin',n,'at',t,'margin',F(floor((minimum-req)*10**9),10**9))
print('all exact variance, geometry and conditional entropy PASS')

# Failed cheap Robertson relaxation on path4: admissible scalar test v=[7/5,2,2,7/5].
vv=F(7,5);coarse=2*vv+2*(2/vv-1)
assert F(-2)+coarse/8<F(-1462595215,1000000000)
print('cheap moment relaxation nonwin trial',coarse,F(-2)+coarse/8)
