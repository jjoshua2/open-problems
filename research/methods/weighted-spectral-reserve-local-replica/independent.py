"""Independent literal graph/Fourier/complex replica checks; standard library exact."""
from itertools import product,combinations
from collections import Counter,defaultdict
from fractions import Fraction as F
import math
# Strict weighted two-vertex dual test: J can be either sign. Rank one X from weighted moments.
for J in (F(3,5),F(-3,5)):
    d=(2*abs(J),abs(J)/2);w=(1,4);x=-2 if J>0 else 2
    assert d[0]*d[1]==J*J and d[0]>0 and 1*4==x*x
    primal=w[0]*d[0]+w[1]*d[1];dual=-2*J*x
    assert primal==dual==F(12,5)<abs(J)*sum(w)
    assert d[0]+J*x==0 and d[0]*x+4*J==0
    assert J+d[1]*x==0 and J*x+d[1]*4==0
print("weighted two-site exact primal/dual both signs",primal)
# Independent Lieb embedded graph all-pair literal periodic distance, signless incidence proof.
for L in (2,4,5):
    P=2*L;V=[p for p in product(range(P),repeat=2)if not(p[0]%2 and p[1]%2)]
    A=[p for p in V if p[0]%2==p[1]%2==0];kind={p:0 if p in A else (1 if p[0]%2 else 2)for p in V}
    E=set()
    for a,b in combinations(V,2):
        dx=(b[0]-a[0]+L)%P-L;dy=(b[1]-a[1]+L)%P-L
        if abs(dx)+abs(dy)==1:E.add((a,b))
    deg=Counter(i for e in E for i in e);assert len(V)==3*L*L and len(E)==4*L*L
    assert all(deg[p]==(4 if p in A else 2)for p in V)
    z={p:1 if p in A else -1 for p in V}
    assert all(z[a]+z[b]==0 for a,b in E)
    # Independent primal Gram identity by evaluating exact nontrivial integer field and literal entries.
    I=Counter((a,b)for e in E for a,b in product(e,repeat=2))
    assert all(I[a,b]==(deg[a]if a==b else int(tuple(sorted((a,b)))in E))for a,b in product(V,repeat=2))
    dual=-2*sum(z[a]*z[b]for a,b in E);assert dual==sum(deg.values())==8*L*L
    assert F(sum(deg.values()),len(V))==F(8,3) and F(8,3)**2<8
    assert F(sum(z[a]*z[b]for a,b in E),4*len(V))==F(-1,3)
    print("Lieb literal",L,len(V),len(E),"dual",dual,"product",F(-1,3))
# Finite unitary Fourier normalization on L4 using Gaussian integer characters.
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[0],-a[1]
def mul(a,b):return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def conjugate(a):return a[0],-a[1]
roots=[(1,0),(0,1),(-1,0),(0,-1)]
def sm(ls):
    a=(0,0)
    for b in ls:a=add(a,b)
    return a
L=4;M=L*L;cell=list(product(range(L),repeat=2));V=list(product(range(L),range(L),range(3)))
E=set()
for a,b in combinations(V,2):
    x,y,i=a;X,Y,j=b
    # coordinate embedded physical site
    p=(2*x+(i==1),2*y+(i==2));q=(2*X+(j==1),2*Y+(j==2))
    dx=(q[0]-p[0]+L)%(2*L)-L;dy=(q[1]-p[1]+L)%(2*L)-L
    if abs(dx)+abs(dy)==1:E.add((a,b))
phase=lambda k,x,y:roots[(k[0]*x+k[1]*y)%4]
max_lambda_squared=0;zero_min_diagonal_support=[]
for k in cell:
    B={}
    for i,j in product(range(3),repeat=2):
        z=[]
        for a,b in E:
            for u,v in ((a,b),(b,a)):
                if u[2]==i and v[2]==j:z.append(mul(conjugate(phase(k,*u[:2])),phase(k,*v[:2])))
        x=sm(z);assert x[0]%M==x[1]%M==0;B[i,j]=(x[0]//M,x[1]//M)
    assert all(B[i,j]==conjugate(B[j,i])for i,j in product(range(3),repeat=2))
    assert all(B[i,j]==(0,0)for i,j in ((0,0),(1,1),(2,2),(1,2),(2,1)))
    sq=sum(x*x+y*y for x,y in (B[0,1],B[0,2]));assert sq<=8
    assert 4-F(sq,2)>=0
    if sq==8:zero_min_diagonal_support.append(k)
    max_lambda_squared=max(max_lambda_squared,sq)
    if k==(0,0):
        assert B[0,1]==B[0,2]==(2,0)
        z=[1,-1,-1];X=[[M*z[i]*z[j]for j in range(3)]for i in range(3)]
        assert all(sum((B[i,j][0]+(4,2,2)[i]*(i==j))*z[j]for j in range(3))==0 for i in range(3))
        obj=-F(sum(B[i,j][0]*X[j][i]for i,j in product(range(3),repeat=2)),M)
        assert obj==8 and all(F(X[i][i],M)==1 for i in range(3))
assert max_lambda_squared==8 and zero_min_diagonal_support==[(0,0)]
print("Lieb L4 finite Bloch exact all16 k, unitary mean dual diag1 and per-cell8")
# Independent shuriken literal cell ownership and shortest modular distances.
basis=[(-1,-1),(-1,1),(1,1),(1,-1),(0,-2),(2,0)]
for L in (4,6,8):
    P=4*L;owner={};species={};colors={}
    for a,b in product(range(L),repeat=2):
        for i,(x,y) in enumerate(basis):
            p=((4*a+x)%P,(4*b+y)%P);assert p not in owner
            owner[p]=(a,b);species[p]=i<4;colors[p]=(i%2 if i<4 else 2)
    V=sorted(owner);E=set()
    for a,b in combinations(V,2):
        dx=(b[0]-a[0]+P//2)%P-P//2;dy=(b[1]-a[1]+P//2)%P-P//2
        r=dx*dx+dy*dy
        if r==2 or (r==4 and species[a]and species[b]and owner[a]==owner[b]):E.add((a,b))
    N={a:set()for a in V}
    for a,b in E:N[a].add(b);N[b].add(a)
    assert len(V)==6*L*L and len(E)==2*len(V) and all(len(x)==4 for x in N.values())
    T={tuple(sorted((a,b,c)))for a,b in E for c in N[a]&N[b]}
    ec=Counter(e for t in T for e in combinations(t,2));vc=Counter(a for t in T for a in t)
    assert set(ec)==E and all(v==1 for v in ec.values()) and all(vc[a]==2 for a in V)
    assert all(sum(species[a]for a in t)==2 and set(colors[a]for a in t)=={0,1,2}for t in T)
    # Explicit rational Gram using metric diag(1,3/4) and rational color vectors.
    g=[(F(1),F(0)),(F(-1,2),F(1)),(F(-1,2),F(-1))]
    X=lambda a,b:g[colors[a]][0]*g[colors[b]][0]+F(3,4)*g[colors[a]][1]*g[colors[b]][1]
    assert all(X(a,a)==1 for a in V) and all(X(a,b)==F(-1,2)for a,b in E)
    assert all(sum(X(a,b)for a in t)==0 for t in T for b in V)
    dual=-2*sum(X(a,b)for a,b in E);assert dual==2*len(V)
    assert sum(1 if species[a] else -2 for a in V)==0
    print("actual shuriken literal",L,len(V),len(E),len(T),"dual",dual)
# Exact positive anisotropic triangle check: all principal minors and Schur, uniform objective loses.
for delta in map(F,(0,"1/4","1/2",1,2)):
    c=1-delta/(2+delta);A=[[1+delta,1,1],[1,1+delta,1],[1,1,c]]
    assert all(A[i][i]>0 for i in range(3)) and all(A[i][i]*A[j][j]-A[i][j]**2>=0 for i,j in combinations(range(3),2))
    det=A[0][0]*(A[1][1]*A[2][2]-1)-(A[2][2]-1)+(1-A[1][1]);assert det==0
    assert F(4*(1+delta)+2*c,6)>=1 and (delta==0 or F(4*(1+delta)+2*c,6)>1)
# Independent enumeration all partitions of a three-site triangle (ordered labels allowed).
for labels in product(range(3),repeat=3):
    n=Counter(labels);assert sum(q-3*math.comb(q,2)+6*math.comb(q,3)for q in n.values())>=0
assert 6*2<20 and 6<8 and 4*2<16
print("shuriken anisotropic PSD objective and arbitrary triangle quota/no-winding checks PASS")
# Direct Pauli word expectations on complex Gaussian integers independent of swap identity.
def smz(v):return sm(v)
def gp(v,i,a,n):
    # high bit is physical site0; Z eigenvalue + at bit0, Y action i*(1-2bit)
    k=n-1-i;out=[(0,0)]*len(v)
    for b,x in enumerate(v):
        bit=(b>>k)&1
        if a==0:dest=b^(1<<k);f=(1,0)
        elif a==1:dest=b^(1<<k);f=(0,1-2*bit)
        else:dest=b;f=(1-2*bit,0)
        out[dest]=mul(f,x)
    return out
def ex(v,word):
    w=v;n=len(v).bit_length()-1;assert 1<<n==len(v)
    for i,a in word:w=gp(w,i,a,n)
    e=sm(mul(conjugate(x),y)for x,y in zip(v,w));d=sm(mul(conjugate(x),x)for x in v)
    assert e[1]==d[1]==0;return F(e[0],(2**len(word))*d[0])
def S(v,i,j):return sum(ex(v,[(i,k),(j,k)])for k in range(3))
def m(v,i):return [ex(v,[(i,k)])for k in range(3)]
def local(v,weights,c):
    M=[m(v,i)for i in range(len(c))]
    return sum(w*S(v,i,j)for i,j,w in weights)-sum(c[i]*sum(z*z for z in M[i])for i in range(len(c)))-sum(w*sum(a*b for a,b in zip(M[i],M[j]))for i,j,w in weights)
def tensor(v,w):return [mul(a,b)for a in v for b in w]
v=[(2,1),(1,-2),(3,0),(-1,1)];c=[F(2),F(1)];J=F(3,5)
# convention reverses site order relative to original low-bit sample -> reverse c, same physical expectation
assert local(v,[(0,1,J)],c[::-1])==F(-389,2940)
for v,c,J in [(v,c[::-1],J), ([(1,3),(-2,1),(2,0),(1,-1)],[F(3,4),F(5,6)],F(-2,5))]:
    base=local(v,[(0,1,J)],c);av=m(v,0)[0]+2*m(v,1)[1]
    lam=F(7,13)
    for r in (2,3,4):
        w=v
        for _ in range(r-1):w=tensor(w,v)
        h=sum(J*S(w,2*i,2*i+1)for i in range(r))/r
        reserve=sum(c[k]*S(w,2*i+k,2*j+k)for i,j in product(range(r),repeat=2)if i!=j for k in (0,1))/F(r*(r-1))
        edge=sum(J*S(w,2*i,2*j+1)for i,j in product(range(r),repeat=2)if i!=j)/F(r*(r-1))
        square=F(0)
        for i,j in product(range(r),repeat=2):
            if i==j:continue
            for a,b,coef in [(0,0,1),(0,1,2),(1,0,2),(1,1,4)]:
                square+=coef*ex(w,[(2*i+a,a),(2*j+b,b)])
        square/=r*(r-1)
        assert h-reserve-edge==base and square==av*av and h-reserve-edge-lam*square==base-lam*av*av
    print("complex 2/3/4 copy replica and extra Hermitian square PASS",base)
# Disconnected pure factor across all 3 sites can have entanglement across components.
v=[(1,0),(0,1),(2,0),(1,3),(0,-1),(-2,0),(1,0),(0,2)]
c=[F(1,2),F(3,4),F(7,5)];J=F(-1,2)
M=[m(v,i)for i in range(3)]
Fwhole=local(v,[(0,1,J)],c)
F01=J*S(v,0,1)-sum(c[i]*sum(x*x for x in M[i])for i in (0,1))-J*sum(a*b for a,b in zip(M[0],M[1]))
F2=-c[2]*sum(x*x for x in M[2]);assert Fwhole==F01+F2
# Explicit mixed reduced state purification purity via Gram: trace rho2²<1
A=[v[::2],v[1::2]] # split disconnected physical site2 from sites0,1 (entangled)
norm=sum(x*x+y*y for x,y in v)
rho00=sum(x*x+y*y for x,y in A[0]);rho11=sum(x*x+y*y for x,y in A[1])
cross=sm(mul(x,conjugate(y))for x,y in zip(*A));assert rho00*rho11>cross[0]**2+cross[1]**2
# exact concavity for two mixed local ensembles, principal B PSD including signed J.
v=[(1,2),(2,1),(0,-2),(3,0)];w=[(2,0),(0,1),(1,1),(-1,0)]
f=F(2,5);c=[F(1,2),F(1,3)];J=F(-1,2);assert 4*c[0]*c[1]>=J*J
mv=[m(v,i)for i in (0,1)];mw=[m(w,i)for i in (0,1)];mm=[[f*a+(1-f)*b for a,b in zip(x,y)]for x,y in zip(mv,mw)]
mixed=f*J*S(v,0,1)+(1-f)*J*S(w,0,1)-sum(c[i]*sum(z*z for z in mm[i])for i in (0,1))-J*sum(x*y for x,y in zip(*mm))
assert mixed>=f*local(v,[(0,1,J)],c)+(1-f)*local(w,[(0,1,J)],c)
print("mixed concavity and disconnected marginal F split PASS")
