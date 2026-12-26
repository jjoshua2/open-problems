from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter
from math import lcm,isqrt
import sympy as sy,json
U=F('-.432631487');t=F(29,10);L=F('-4.350229');mcap=F('.973624')
# Exact occupied-square covers, two disjoint orientation tilings, B centered patch four A tiles.
for n in (4,6,8,12,16):
 sites=set(product(range(n),repeat=2));A=[];B=[]
 for x,y in sites:
  if (x+y)%2:continue
  p=lambda i,j:((x+i)%n,(y+j)%n)
  d,o=(frozenset((p(0,0),p(1,1))),frozenset((p(1,0),p(0,1))))if x%2==0 else(frozenset((p(1,0),p(0,1))),frozenset((p(0,0),p(1,1))))
  (A if x%2==0 else B).append((d|o,d,o))
 for Q in (A,B):
  assert len(Q)==n*n//4 and Counter(i for v,d,o in Q for i in v)==Counter({i:1 for i in sites})
 expected=set((tuple(sorted((i,j))),'side')for i in sites for j in (((i[0]+1)%n,i[1]),(i[0],(i[1]+1)%n)))
 expected|={(tuple(sorted(((x,y),((x+(-1)**y)%n,(y+(-1)**x)%n)))),'dimer')for x,y in sites}
 edges=Counter((tuple(sorted((i,j))),'side')for v,d,o in A+B for i in d for j in o);edges.update((tuple(sorted(d)),'dimer')for v,d,o in A+B)
 assert set(edges)==expected and set(edges.values())=={1}and len(edges)==5*n*n//2
 for X,Y in ((A,B),(B,A)):
  counts=Counter()
  for p in Y:
   near=[q for q in X if p[0]&q[0]]
   assert len(near)==4 and all(len(p[0]&q[0])==1 for q in near)
   assert len(set().union(*(q[0]for q in near)))==16 and p[0]<=set().union(*(q[0]for q in near))
   counts.update(near)
  assert set(counts.values())=={4}and len(counts)==len(X)
# Integer fraction-free SPD test; positivity of all leading principal minors.
def ld(A):
 n=A.rows;assert A==A.T
 D=lcm(*(int(x.q)for x in A))
 x=[[int(y*D)for y in row]for row in A.tolist()]
 prev=1;mins=[]
 for k in range(n):
  p=x[k][k];assert p>0,(n,k,p)
  mins.append(p)
  for i in range(k+1,n):
   for j in range(i,n):
    z=x[i][j]*p-x[i][k]*x[k][j]
    assert z%prev==0
    x[i][j]=x[j][i]=z//prev
  prev=p
 return min(x.bit_length()for x in mins)
def rat(x):return sy.Rational(x.numerator,x.denominator)
# 8 encoded spins: central physical four, four ancilla qubits; triplet pairing ground projector on d vs o, Bell ancilla choice singlet.
for m in range(5):
 states=[s for s in range(256)if s.bit_count()==m];at={s:i for i,s in enumerate(states)};n=len(states);I=sy.eye(n)
 def ss4(i,j):
  H=sy.zeros(n)
  for s,k in at.items():
   H[k,k]-=1
   b=s^((1<<i)|(1<<j))if((s>>i)^(s>>j))&1 else s
   H[at[b],k]+=2
  return H
 R=I/4-sum((ss4(i,i+4)for i in range(4)),sy.zeros(n))/16
 d=(0,1);o=(2,3);H=ss4(*d)/4+sum((ss4(i,j)for i in d for j in o),sy.zeros(n))/5
 C=3*I+sum((ss4(i,j)for i,j in combinations(range(4),2)),sy.zeros(n))/2
 P=(C-2*I)*(C-6*I)/12*(ss4(*d)+3*I)/4*(ss4(*o)+3*I)/4
 assert P==P.T and P*P==P and H*P==sy.Rational(-27,20)*P
 M=R-P;K=H-3*I/4-(sy.Rational(3,5)+rat(t))*R+rat(t)*P
 x=ld(rat(mcap)*I-M);y=ld(K-rat(L)*I)
 print('PSD',m,n,x,y)
b=(4*U-L)/(2*t);G=mcap*mcap/4
assert b>0 and b*b<G<F(1,4)
def sqrtup(x):
 D=10**18;v=F(isqrt(x.numerator*D*D//x.denominator),D)
 return v if v*v==x else v+F(1,D)
def up(x,D=10**12):return F(-(-x.numerator*D//x.denominator),D)
rows=[]
for T in map(F,['.001','.005','.01','.02','.03','.04','.05','.06','.07','.08','.1','.15']):
 e=F(7,10)*T;a=b+2*e/t;c=2*e*G/t
 x=(a*b+sqrtup((a*b)**2+4*a*c))/2
 rows.append([str(T),str(up(min(x,G))),x<G])
assert sum(row[2]for row in rows)==9
print('ground',str(b*b),'geometry',str(G))
print('ROWS',json.dumps(rows))
