from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter
from math import lcm,isqrt
import sympy as sy,json
U=F('-.4886423');t=F(8,5);L=F('-3.218345');mcap=F('.943833');tp=F(13,2);Lp=F('-7.381460')
# Explicit physical cubic FCC primitive basis, integer scaled.
from itertools import product,combinations
from collections import Counter
E=((0,0,0),(-1,0,0),(0,-1,0),(0,0,-1))
a=((0,2,2),(2,0,2),(2,2,0))
def add(x,y): return tuple(u+v for u,v in zip(x,y))
def neg(x):return tuple(-u for u in x)
def pos(r):return tuple(sum(r[i]*a[i][j]for i in range(3))for j in range(3))
def mul(k,x):return tuple(k*u for u in x)
delta=[add(pos(d),(1,1,1))for d in E]
assert set(delta)=={(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)}
# Doubled midpoints of A(r)→B(r+E[i]) physical diamond edge.
def mid(r,i):return add(mul(2,pos(r)),delta[i])
# Infinite geometry exact nearest neighbors: displacement length²8 requires each
# component of 2pos(q) within ±4, hence q_j+q_k bounded1, |q_i|≤1.5.
b0=(0,0,0);cnt=Counter()
for i in range(4):
 for j in range(4):
  for q in product(range(-2,3),repeat=3):
   if q==b0 and i==j:continue
   s=add(mid(q,j),neg(mid(b0,i)))
   nn=sum(x*x for x in s)==8
   touch=(q==b0 or add(q,E[j])==E[i])
   assert nn==touch
   if nn:cnt[i]+=1
assert set(cnt.values())=={6}
# Distinct edge labels/site, physical line graph tetra around A/B.
for size in (3,4,5,6,8):
  C=list(product(range(size),repeat=3));sites=set((r,i)for r in C for i in range(4));N=len(sites)
  mod=lambda r:tuple(x%size for x in r)
  A=[frozenset((r,i)for i in range(4))for r in C]
  B=[frozenset((mod(add(r,neg(d))),i)for i,d in enumerate(E))for r in C]
  assert len(A)==len(B)==N//4
  for T in(A,B):assert Counter(s for p in T for s in p)==Counter({s:1 for s in sites})
  edges=Counter(tuple(sorted(p))for T in (A,B)for t in T for p in combinations(t,2))
  assert len(edges)==3*N and set(edges.values())=={1}
  # reverse lookup each site has exactly one tile of each orientation.
  lookup={s:p for p in A for s in p};lookupB={s:p for p in B for s in p}
  pairs=[]
  for X,Y,fwd in ((A,B,lookup),(B,A,lookupB)):
   count=Counter()
   for p in Y:
    near={fwd[s]for s in p}
    assert len(near)==4 and all(len(p&q)==1 for q in near)and len(set().union(*near))==16 and p<=set().union(*near)
    count.update(near)
    if fwd is lookup:pairs.extend((q,p)for q in near)
   assert len(count)==len(X)and set(count.values())=={4}
  assert len(pairs)==N and len(set(pairs))==N
  ec=Counter(tuple(sorted(e))for p,q in pairs for T in(p,q)for e in combinations(T,2));co=Counter(i for p,q in pairs for i in p|q)
  assert set(ec)==set(edges)and set(ec.values())=={4}and set(co.values())=={7}
print('FCC nearest-neighbor/disjoint diamond A/B patch geometry literal exact')
# Exact rational fraction-free SPD.
def ld(A):
 n=A.rows;assert A==A.T
 D=lcm(*(int(x.q)for x in A))
 x=[[int(y*D)for y in row]for row in A.tolist()]
 prev=1;mins=[]
 for k in range(n):
  p=x[k][k];assert p>0,(n,k,p);mins.append(p)
  for i in range(k+1,n):
   for j in range(i,n):
    z=x[i][j]*p-x[i][k]*x[k][j];assert z%prev==0;x[i][j]=x[j][i]=z//prev
  prev=p
 return min(x.bit_length()for x in mins)
def rat(x):return sy.Rational(x.numerator,x.denominator)
def spinmat(states):
 at={s:i for i,s in enumerate(states)};n=len(states);I=sy.eye(n)
 def ss4(i,j):
  H=sy.zeros(n)
  for s,k in at.items():
   H[k,k]-=1;b=s^((1<<i)|(1<<j))if((s>>i)^(s>>j))&1 else s;H[at[b],k]+=2
  return H
 return I,ss4
def tetra(I,ss4,S):
 H=sum((ss4(i,j)for i,j in combinations(S,2)),sy.zeros(I.rows))/4
 P=(4*H+2*I)*(4*H-6*I)/48
 assert P==P.T and P*P==P and H*P==-3*P/2
 return H,P
# Literal one-site erasure identity in rank2 physical tetra: P |a><b|_i P = δ_ab P/2.
I,ss4=spinmat(list(range(16)));H,P=tetra(I,ss4,range(4));assert P.trace()==2
for i in range(4):
 for a,b in product(range(2),repeat=2):
  X=sy.zeros(16)
  for s in range(16):
   if (s>>i)&1==b:
    q=(s&~(1<<i))|(a<<i);X[q,s]=1
  assert P*X*P==(P/2 if a==b else sy.zeros(16))
# Complete spectrum confirms H≥−I/2−P.
z=sy.Symbol('x');assert sy.Poly(H.charpoly(z).as_expr(),z)==sy.Poly((z+sy.Rational(3,2))**2*(z+sy.Rational(1,2))**9*(z-sy.Rational(3,2))**5,z)
# Encoded qubits: good subspace with label multiplicity2 and bad4; sector-dependent labels harmless.
for m in range(5):
 states=[s for s in range(256)if s.bit_count()==m];I,ss4=spinmat(states);n=len(states)
 R=I/4-sum((ss4(i,i+4)for i in range(4)),sy.zeros(n))/16
 H,P=tetra(I,ss4,range(4))
 M=R-P;K=H-I/2-(1+rat(t))*R+rat(t)*P
 x=ld(rat(mcap)*I-M);y=ld(K-rat(L)*I);print('encoded PSD',m,n,x,y)
# Rigorous ordinary pair Jensen comparator using actual adjacent tetra pair, same H sum 4 and no commuting assumption.
for m in range(4):
 states=[s for s in range(128)if s.bit_count()==m];I,ss4=spinmat(states)
 H1,P1=tetra(I,ss4,(0,1,2,3));H2,P2=tetra(I,ss4,(0,4,5,6))
 D=(P1-P2)*(P1-P2)
 print('pair PSD',m,len(states),ld(H1+H2-rat(tp)*D-rat(Lp)*I))
b=(4*U-L)/(2*t);G=mcap*mcap/4;B=(4*U-Lp)/(4*tp)
assert 0<b*b<B<G<F(1,4)
def sqrtup(x):
 D=10**18;v=F(isqrt(x.numerator*D*D//x.denominator),D)
 return v if v*v==x else v+F(1,D)
def up(x,D=10**12):return F(-(-x.numerator*D//x.denominator),D)
rows=[]
for T in map(F,['.001','.005','.01','.02','.03','.04','.05','.06','.07','.08','.09','.1','.12','.13','.14','.15','.2']):
 e=F(7,10)*T;a=b+2*e/t;c=2*e*G/t
 x=(a*b+sqrtup((a*b)**2+4*a*c))/2
 old=min(G,B+e/tp)
 rows.append([str(T),str(up(min(x,old))),str(up(old)),x<old])
assert sum(row[3]for row in rows)==10
print('ground',str(b*b),'geometry',str(G),'pair',str(B))
print('ROWS',json.dumps(rows))
