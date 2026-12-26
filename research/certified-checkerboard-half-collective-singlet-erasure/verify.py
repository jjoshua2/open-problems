from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter
from math import lcm,isqrt
import sympy as sy,json
U=F('-.510783873');t=F(23,20);L=F('-2.874898');mcap=F('.943833');tp=F(13,2);Lp=F('-7.381460')
# Actual crossed squares x+y even, both orientation tilings by x parity; each crossed square all 6 K4 bonds.
for n in (4,6,8,12,16):
 sites=set(product(range(n),repeat=2));A=[];B=[]
 for x,y in sites:
  if (x+y)%2:continue
  P=frozenset(((x+i)%n,(y+j)%n)for i,j in product(range(2),repeat=2))
  (A if x%2==0 else B).append(P)
 for Q in(A,B):assert len(Q)==n*n//4 and Counter(i for v in Q for i in v)==Counter({i:1 for i in sites})
 E=Counter(tuple(sorted(p))for v in A+B for p in combinations(v,2));assert len(E)==3*n*n and set(E.values())=={1}
 axial={tuple(sorted((i,j)))for i in sites for j in (((i[0]+1)%n,i[1]),(i[0],(i[1]+1)%n))}
 diag={tuple(sorted((((x+i)%n,(y+j)%n),((x+1-i)%n,(y+1-j)%n))))for x,y in sites if (x+y)%2==0 for i,j in ((0,0),(0,1))}
 assert set(E)==axial|diag and not(axial&diag)
 pairs=[]
 for X,Y in ((A,B),(B,A)):
  counts=Counter()
  for p in Y:
   near=[q for q in X if p&q];assert len(near)==4 and all(len(p&q)==1 for q in near)and len(set().union(*near))==16 and p<=set().union(*near)
   counts.update(near)
   if X is A:pairs.extend((q,p)for q in near)
  assert set(counts.values())=={4}and len(counts)==len(X)
 assert len(pairs)==n*n and len(set(pairs))==n*n
 co=Counter(i for p,q in pairs for i in p|q);ec=Counter(tuple(sorted(e))for p,q in pairs for T in (p,q)for e in combinations(T,2))
 assert set(co.values())=={7}and set(ec.values())=={4}and set(ec)==set(E)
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
