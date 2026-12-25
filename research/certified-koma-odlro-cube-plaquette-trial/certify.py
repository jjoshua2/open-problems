from fractions import Fraction as F
from math import factorial, isqrt, floor, ceil
from itertools import product, permutations, combinations
# Fixed integer witnesses from numerical proposal, never use the optimizer in proof.
Q={"1":[4743416,5244044,5244044,4743416],"2":[1952383,2470882,2470882,2545052,2470882,2545052,2968600,2470882,2470882,2968600,2545052,2470882,2545052,2470882,2470882,1952383],"3":[253262,388786,388786,483755,388786,483755,564648,565240,388786,564648,483755,565240,483755,565240,565240,534819,388786,483755,564648,565240,564648,565240,774796,614989,585256,685423,685423,641879,685423,641879,754355,565240,388786,564648,483755,565240,585256,685423,685423,641879,564648,774796,565240,614989,685423,754355,641879,565240,483755,565240,565240,534819,685423,641879,754355,565240,685423,754355,641879,565240,779721,685423,685423,483755,388786,564648,585256,685423,483755,565240,685423,641879,564648,774796,685423,754355,565240,614989,641879,565240,483755,565240,685423,641879,565240,534819,754355,565240,685423,754355,779721,685423,641879,565240,685423,483755,564648,774796,685423,754355,685423,754355,779721,685423,774796,1004552,754355,774796,754355,774796,685423,564648,565240,614989,641879,565240,641879,565240,685423,483755,754355,774796,685423,564648,685423,564648,585256,388786,388786,585256,564648,685423,564648,685423,774796,754355,483755,685423,565240,641879,565240,641879,614989,565240,564648,685423,774796,754355,774796,754355,1004552,774796,685423,779721,754355,685423,754355,685423,774796,564648,483755,685423,565240,641879,685423,779721,754355,685423,565240,754355,534819,565240,641879,685423,565240,483755,565240,641879,614989,565240,754355,685423,774796,564648,641879,685423,565240,483755,685423,585256,564648,388786,483755,685423,685423,779721,565240,641879,754355,685423,565240,754355,641879,685423,534819,565240,565240,483755,565240,641879,754355,685423,614989,565240,774796,564648,641879,685423,685423,585256,565240,483755,564648,388786,565240,754355,641879,685423,641879,685423,685423,585256,614989,774796,565240,564648,565240,564648,483755,388786,534819,565240,565240,483755,565240,483755,564648,388786,565240,564648,483755,388786,483755,388786,388786,253262]}
def act(x,ops):
    s=1
    for mode,create in ops: # ordered right-to-left operator application
        bit=(x>>mode)&1
        if bit==create:return None
        if (x&((1<<mode)-1)).bit_count()%2:s=-s
        x^=1<<mode
    return x,s
def encode(x,n):return sum(3<<(2*i) for i in range(n)if (x>>i)&1)
def physical_coeff(q,x,n):
    # Local gauge |pair> -> (-1)^sublattice |pair> gives staggered pair order.
    return (-1)**sum(i.bit_count() for i in range(n) if (x>>i)&1)*q[x]
def permute(x,p):
    return sum(1<<p[i] for i in range(len(p))if(x>>i)&1)
Us={}
for dim in (1,2,3):
    q=Q[str(dim)];n=2**dim;N=2**n;assert len(q)==N and min(q)>0
    edges=[(i,i^(1<<j))for i in range(n)for j in range(dim)if i<(i^(1<<j))]
    assert len(edges)==n*dim//2
    # Exact cube point group and global particle-hole ensure uniform X and real Y=0.
    for perm in permutations(range(dim)):
        for v in range(n):
            p=[v^sum(((i>>j)&1)<<perm[j]for j in range(dim))for i in range(n)]
            assert all(q[x]==q[permute(x,p)]for x in range(N))
    assert all(q[x]==q[x^(N-1)]for x in range(N))
    norm=sum(x*x for x in q)
    m=[F(sum(q[x]*q[x^(1<<i)]for x in range(N)),norm)for i in range(n)]
    assert len(set(m))==1 and 0<m[0]<1
    pair=F(-sum(q[x]*q[x^(1<<i)^(1<<j)]for i,j in edges for x in range(N)if ((x>>i)^(x>>j))&1),norm)
    # Independently direct CAR (up/down interleaved; exact physical coefficients).
    coeff={encode(x,n):physical_coeff(q,x,n)for x in range(N)}
    pnum=0
    localP=[0]*n
    for x,a in coeff.items():
        for i,j in edges:
            for p,r in ((i,j),(j,i)):
                y=act(x,[(2*r,False),(2*r+1,False),(2*p+1,True),(2*p,True)])
                if y:pnum+=a*y[1]*coeff.get(y[0],0)
                for sp in (0,1):
                    y=act(x,[(2*r+sp,False),(2*p+sp,True)])
                    if y:assert y[0] not in coeff # single hopping leaves even local sector
        for i in range(n):
            y=act(x,[(2*i,False),(2*i+1,False)])
            if y:localP[i]+=a*y[1]*coeff[y[0]]
    assert F(pnum,norm)==pair
    assert [F(x,norm)for x in localP]==[(-1)**i.bit_count()*m[0]/2 for i in range(n)]
    e=pair/n-(3-F(dim,2))*m[0]**2/2
    # Verify actual periodic pair lattice tiling L even, all internal+external bonds.
    # dim active axes block side2, unused axes block side1. All sites included,
    # sign of exterior staggered mean matches nearest-neighbor pair gauge.
    for L in (4,6,8):
        sites=list(product(range(L),repeat=3));internal=external=0;ext=F(0)
        def block(x):return tuple(x[j]//2 if j<dim else x[j]for j in range(3))
        def li(x):return sum((x[j]%2)<<j for j in range(dim))
        for x in sites:
            for j in range(3):
                y=list(x);y[j]=(y[j]+1)%L;y=tuple(y)
                assert (sum(x)+sum(y))%2==1
                if block(x)==block(y):
                    internal+=1;assert j<dim and (li(x)^li(y))==(1<<j)
                else:
                    external+=1
                    # physical local parity gauge is global staggered; mean P=±m/2.
                    ext+=2*(-1)**(sum(x)+sum(y))*(m[0]/2)**2
        assert internal==len(sites)*dim//2
        assert external==3*len(sites)-internal
        assert ext/len(sites)==-(3-F(dim,2))*m[0]**2/2
    upper=F(ceil(e*10**9),10**9);Us[dim]=upper
    print('exact tile',n,'norm',norm,'m',m[0],'internal',pair,'energy',e,'upper',upper,float(upper))
assert Us[1]>=-F(121,80) # rounded dimer nonwin
assert Us[2]<-F(121,80) and Us[3]<Us[2]
print('direct CAR all internal and finite cubic tiling L4/6/8 PASS')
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

def fs(b):
    c1=cosh_root(b,1);c2=cosh_root(b,2);c3=cosh_root(b,3);c4=cosh_root(b,4)
    return [(F(2),F(2)),(1+c1[0],1+c1[1]),(2*c2[0],2*c2[1]),(c3[0]+c4[0],c3[1]+c4[1])]
def cond_A(d,b,q):
    lq,uq=log_point(q);rows=[]
    for m,(f,g)in enumerate(fs(b)[:d+1]):
        l,u=logs(2+q*f,2+q*g)
        rows.append((l-F(m,d)*uq,u-F(m,d)*lq))
    return max(x[0]for x in rows),max(x[1]for x in rows)

I=F(691,1000);D=F(108,1000);K=F(817,1000);assert K*K>F(2,3)
for dim,t,k,b,q in [(2,F(43,100),F(1,40),F(79,100),F(185,100)),
(2,F(33,100),F(1,20),F(83,100),F(198,100)),
(3,F(44,100),F(1,40),F(8,10),F(188,100)),
(3,F(34,100),F(1,20),F(83,100),F(198,100))]:
    B=-Us[dim]/3
    A=F(ceil(cond_A(3,b,q)[1]*10**12),10**12)
    assert 1-t*b>0 and 3*b*B<A
    E=(B-K*k-t*A/3)/(1-t*b);assert E>I*I/8
    lower=(E-I*root(k+E/2)[1]-D*t)/2
    lower=F(floor(lower*10**12),10**12);assert lower>0
    print('new corner tile',2**dim,'t,k,b,q',t,k,b,q,'A',A,'RDM >',lower,float(lower))
# Prove global nonwin old dimer+all four-site b,q references at new corners.
# Inf over q of just m=0,3 residual branches is a convex lower envelope for A.
def old_Aminor(b):
    f,g=fs(b)[3]
    ql=(f-2+root((f-2)**2+16)[0])/4
    qu=(g-2+root((g-2)**2+16)[1])/4
    return logs(2+2*ql,2+2*qu)
B=F(121,240)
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

for t,k,e0,x in [
(F(43,100),F(1,40),F(3588734,10000000),F(7972,10000)),
(F(33,100),F(1,20),F(3709547,10000000),F(8166,10000)),
(F(44,100),F(1,40),F(36062,100000),F(8,10)),
(F(34,100),F(1,20),F(3726309,10000000),F(8193,10000))]:
    print('global old dimer conditional four-site nonwin t,k',t,k,global_nonwin(old_Aminor,F(3),t,k,e0,x))
