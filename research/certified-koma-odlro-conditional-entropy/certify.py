from fractions import Fraction as F
from math import factorial, isqrt, floor, ceil
from itertools import product, combinations
from collections import Counter
# All arithmetic directed rationals; normal Python, do not use -O.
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
# All active-leaf spin blocks: explicit pair exchange in even subspace.
# Check partial-trace row powers against angular-momentum eigenvalue multisets
# (the operator is f(J^2,J_z), so the analytic formula holds at every order).
def mm(A,B):
    return [[sum(a*b for a,b in zip(row,col)) for col in zip(*B)] for row in A]
def ident(n):return [[int(i==j) for j in range(n)]for i in range(n)]
def trace(A):return sum(A[i][i]for i in range(len(A)))
for m in range(4):
    n=2**(m+1);r=2**m
    H=[[0]*n for _ in range(n)]
    for x in range(n):
        for j in range(m):
            if (x&1)!=((x>>(j+1))&1):H[x^(1|(1<<(j+1)))][x]+=1
    H2=mm(H,H);P=ident(n)
    for k in range(1,9):
        P=mm(P,H2)
        B=[[P[2*i][2*j]+P[2*i+1][2*j+1]for j in range(r)]for i in range(r)]
        # Independently expected spectra from spin j and magnetic weights
        ev=[]
        from math import comb
        for l in range(m//2+1):
            j2=m-2*l;mult=comb(m,l)-(comb(m,l-1)if l else 0)
            for z in range(j2+1):
                ev.extend([((z+1)*(j2-z))**k+(z*(j2-z+1))**k]*mult)
        assert len(ev)==r
        U=ident(r)
        for p in range(1,r+1):
            U=mm(U,B);assert trace(U)==sum(x**p for x in ev)
        assert max(ev)==([0,1,2*2**k,4**k+3**k][m])
print('exact local hard-core exchange traces PASS, m=0..3, k=1..8')
# Full Fock local site basis |0>,|up>,|down>,|up down>. Pair
# flip acts only on even states. Validate block counts independent of any
# tensor choice by enumerating all parity strings and odd-spin spectators.
for d in range(1,4):
    parity=Counter(tuple(int(x in (0,3))for x in a) for a in product(range(4),repeat=d+1))
    assert len(parity)==2**(d+1) and set(parity.values())=={2**(d+1)}
    assert sum(parity.values())==4**(d+1)
# Exact finite graph: translate ordering origins, and average axis choices.
# For a fixed origin rooted stars with d earlier leaves occupy (L-1)^d L^(3-d).
# Oriented full stars at each site after averaging origins have identical frequency.
for L in (4,6,8):
    sites=list(product(range(L),repeat=3));N=L**3
    for d in (1,2,3):
        for axes in combinations(range(3),d):
            counts=Counter();edges=Counter()
            for x in sites:
                if all(x[j]>0 for j in axes):
                    counts[x]+=1
                    for j in axes:
                        y=list(x);y[j]-=1;y=tuple(y)
                        edges[(x,y)]+=1
            assert len(counts)==(L-1)**d*L**(3-d)
            assert sum(edges.values())==d*len(counts)
print('finite cubic rooted-star incidence PASS')
def fs(b):
    c1=cosh_root(b,1);c2=cosh_root(b,2);c3=cosh_root(b,3);c4=cosh_root(b,4)
    return [(F(2),F(2)),(1+c1[0],1+c1[1]),(2*c2[0],2*c2[1]),(c3[0]+c4[0],c3[1]+c4[1])]
def cond_A(d,b,q):
    lq,uq=log_point(q);rows=[]
    for m,(f,g)in enumerate(fs(b)[:d+1]):
        l,u=logs(2+q*f,2+q*g)
        rows.append((l-F(m,d)*uq,u-F(m,d)*lq))
    return max(x[0]for x in rows),max(x[1]for x in rows)
I=F(691,1000);D=F(108,1000);K=F(817,1000);B=F(121,240)
assert K*K>F(2,3)
def endpoint(t,k,A,c):
    assert 1-t*c/3>0 and c*B<A
    E=(B-K*k-t*A/3)/(1-t*c/3)
    assert E>I*I/8
    m=E-I*root(k+E/2)[1]-D*t
    return m/2
# Exact prior and prospective comparisons, not claims about true Tc.
for d,t,k,b,q in [
(1,F(38,100),F(1,40),F(166,100),F(152,100)),
(1,F(29,100),F(1,20),F(166,100),F(152,100)),
(2,F(392,1000),F(1,40),F(96,100),F(167,100)),
(2,F(298,1000),F(1,20),F(97,100),F(169,100)),
(3,F(42,100),F(1,40),F(79,100),F(185,100)),
(3,F(32,100),F(1,20),F(83,100),F(198,100))]:
    A=F(ceil(cond_A(d,b,q)[1]*10**12),10**12)
    p=endpoint(t,k,A,d*b)
    assert p>0
    p=F(floor(p*10**12),10**12);assert p>0
    print('conditional',d+1,'sites t,k,b,q',t,k,b,q,'A upper',A,'pair RDM/N >',p,float(p))
C={0:11624,1:1144,2:1716,3:832,4:676,5:48,6:264,8:48,9:24,10:4,12:4}
assert sum(C.values())==4**7
def star_A(b):
    z=w=F(C[0])
    for j,m in C.items():
        if j:
            l,u=cosh_root(b,j);z+=m*l;w+=m*u
    l,u=logs(z,w);return l/7,u/7
def pair_A(b):
    # Optimal q minimizes max(log(2+2q), log(2/q+1+cosh b)).
    c,d=cosh_root(b,1)
    ql=(c-1+root((c-1)**2+16)[0])/4
    qu=(d-1+root((d-1)**2+16)[1])/4
    return logs(2+2*ql,2+2*qu)
def global_nonwin(A,s,t,k,e0,x):
    # A convex; star log trace Gibbs and pair inf_q of convex
    # logsumexp in (b,log q) (partial minimization preserves convexity).
    # Derivative bracket from neighboring secants.
    h=F(1,100000);a,b=A(x);l,u=A(x-h);v,w=A(x+h)
    slo=(a-u)/h-s*e0;shi=(w-a)/h-s*e0
    assert slo<=shi
    xmax=3/(t*s)
    assert 0<x-h<x+h<xmax
    fmin=a-s*e0*x+min(F(0),-shi*x,slo*(xmax-x))
    required=3*(B-K*k-e0)/t
    # If target expression e<=e0, then IR lower expression is nonpositive.
    assert e0-I*root(k+e0/2)[0]-D*t<0
    assert fmin>required
    return F(floor((fmin-required)*10**9),10**9)
for t,k,e0,x,y in [
(F(392,1000),F(1,40),F(3522,10000),F(2427,1000),F(1663,1000)),
(F(298,1000),F(1,20),F(3655,10000),F(2571,1000),F(1698,1000)),
(F(42,100),F(1,40),F(3571,10000),F(2479,1000),F(1676,1000)),
(F(32,100),F(1,20),F(3692,10000),F(2613,1000),F(1708,1000))]:
    print('global same-constants seven-star nonwin at t,k',t,k,global_nonwin(star_A,F(6,7),t,k,e0,x))
    print('global same-constants two-site nonwin at t,k',t,k,global_nonwin(pair_A,F(1),t,k,e0,y))
for t,k,e0,x in [
(F(385,1000),F(1,40),F(35098475,100000000),F(1660011,1000000)),
(F(2935,10000),F(1,20),F(36482255,100000000),F(1696287,1000000))]:
    print('global optimized two-site nonwin at seven-star screen t,k',t,k,global_nonwin(pair_A,F(1),t,k,e0,x))
# Exact stronger seven-site calibration at nearly its numerical screen.
for t,k,b in [(F(385,1000),F(1,40),F(237,100)),(F(2935,10000),F(1,20),F(2286,1000))]:
    A=F(ceil(star_A(b)[1]*10**12),10**12)
    p=endpoint(t,k,A,F(6,7)*b)
    assert p>0
    print('seven-star exact calibration t,k',t,k,'pair RDM/N >',F(floor(p*10**12),10**12))
