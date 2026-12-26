from fractions import Fraction as F
from itertools import combinations,product
from collections import Counter,defaultdict
from math import isqrt
import json
U=F('-.432631487');t=F(29,10);L=F('-4.350229');mcap=F('.973624')
# Independent orientation cover from literal dimer graph, reverse site incidence.
for Lside in [4,6,8,10,12,16]:
 sites=list(product(range(Lside),repeat=2));dims={frozenset((s,((s[0]+(-1)**s[1])%Lside,(s[1]+(-1)**s[0])%Lside))) for s in sites}
 sides={frozenset((s,((s[0]+dx)%Lside,(s[1]+dy)%Lside))) for s in sites for dx,dy in [(1,0),(0,1)]}
 T={};at=defaultdict(list)
 for x,y in sites:
  P=frozenset(((x+dx)%Lside,(y+dy)%Lside)for dx,dy in product([0,1],repeat=2))
  d=[e for e in dims if e<=P]
  if not d:continue
  assert len(d)==1
  k=(x,y);T[k]=(P,d[0],{frozenset((i,j)) for i in d[0] for j in P-d[0]}|{d[0]})
  for v in P:at[v].append(k)
 for v,Ls in at.items():assert len(Ls)==2 and Ls[0][0]%2!=Ls[1][0]%2
 for parity in (0,1):
  own=[k for k in T if k[0]%2==parity]
  assert len(own)==Lside*Lside//4 and Counter(v for k in own for v in T[k][0])==Counter({v:1 for v in sites})
  opp=Counter()
  for s in own:
   near={p for v in T[s][0] for p in at[v] if p!=s}
   assert len(near)==4 and all(len(T[p][0]&T[s][0])==1 for p in near) and len(set().union(*(T[p][0] for p in near)))==16
   opp.update(near)
  assert set(opp.values())=={4}
 B=Counter(e for p,d,es in T.values() for e in es)
 assert set(B)==dims|sides and set(B.values())=={1} and len(B)==5*Lside*Lside//2
 # Direct count of nested support pairs for each bond; upper ≤4*12
 maxc=max(sum(len({p2 for s in (T[p][0]|set(ab)) for p2 in at[s]}) for p in {p for s in ab for p in at[s]}) for ab in B)
 assert maxc<=48
 print('geometry',Lside,'literal max nested supports',maxc)
# rank-one central diagonal triplet-pair singlet and exact single-spin Schmidt Gram.
def coeff(s):
 a=((s>>0)&1)+((s>>1)&1);b=((s>>2)&1)+((s>>3)&1)
 return (2 if a in (0,2) else -1) if a+b==2 else 0
assert sum(coeff(s)**2 for s in range(16))==12
for i in range(4):
 oth=[k for k in range(4) if k!=i]
 vec=[[coeff((a<<i)|sum(((r>>j)&1)<<k for j,k in enumerate(oth))) for r in range(8)] for a in range(2)]
 assert [[sum(x*y for x,y in zip(v,w)) for w in vec] for v in vec]==[[6,0],[0,6]]
# S+ kills the vector, ensuring scalar singlet along with S_z=0.
assert all(sum(coeff(s^(1<<i)) for i in range(4) if (s>>i)&1)==0 for s in range(16) if s.bit_count()==3)
# full 8-spin independent exact rational direct S_z and ladder matrices with literal projector.
def ld(M):
 # Exact rational symmetric Schur pivots, not integer Bareiss.
 n=len(M);v=[r[:] for r in M];piv=[]
 for k in range(n):
  p=v[k][k];assert p>0;piv.append(p)
  for i in range(k+1,n):
   q=v[i][k]/p
   if q:
    for j in range(i,n):
     v[i][j]-=q*v[k][j];v[j][i]=v[i][j]
 return min(piv)
def add(*pairs):
 n=len(pairs[0][0]);return [[sum(c*M[i][j] for M,c in pairs) for j in range(n)]for i in range(n)]
for k in range(5):
 states=[s for s in range(256) if s.bit_count()==k];n=len(states);idx={s:i for i,s in enumerate(states)}
 I=[[F(int(i==j)) for j in range(n)]for i in range(n)]
 def bond(i,j):
  V=[[F(0)for _ in states]for s in states]
  for a,s in enumerate(states):
   x=(s>>i)&1;y=(s>>j)&1;V[a][a]=F(1,4) if x==y else -F(1,4)
   if x!=y:V[idx[s^(1<<i)^(1<<j)]][a]=F(1,2)
  return V
 P=[[F(coeff(s&15)*coeff(q&15),12) if s>>4==q>>4 else F(0)for q in states]for s in states]
 H=add((bond(0,1),1),*[(bond(i,j),F(4,5)) for i in [0,1] for j in [2,3]])
 # rank-one projector supports s low count2, two triplets selection exact.
 for a in range(n):
  for b in range(n):
   assert sum(H[a][c]*P[c][b] for c in range(n))==-F(27,20)*P[a][b]
 R=add((I,F(1,4)),*[(bond(i,i+4),-F(1,4)) for i in range(4)])
 M=add((R,1),(P,-1))
 K=add((H,1),(I,-F(3,4)),(R,-(F(3,5)+t)),(P,t))
 lm=ld(add((I,mcap),(M,-1)));lk=ld(add((K,1),(I,-L)))
 print('alternate fraction Schur SPD',k,n,'min pivots positive',flush=True)
# exact moment bound and alternate integer sqrt.
b=(4*U-L)/(2*t);G=mcap*mcap/4
assert b>0 and b*b==F(510021111820609,2500000000000000) and G==F(14811620209,62500000000)
# ln2 from exact atanh and tail confirms .7
a=F(1,3);ln=sum(2*a**(2*j+1)/(2*j+1) for j in range(20))+2*a**41/(41*(1-a*a));assert ln<F(7,10)
def roof(x):d=10**40;return F(isqrt(x*d*d//1)+1,d)
rows=[]
for T in map(F,['.001','.005','.01','.02','.03','.04','.05','.06','.07','.08','.1','.15']):
 eps=F(7,10)*T;A=b+2*eps/t;root=(b*A+roof((b*A)**2+4*A*2*eps*G/t))/2
 cap=min(G,root);out=F(-((-cap*10**12)//1),10**12);rows.append([str(T),str(out),root<G])
print('GROUND',str(b*b),'GEOMETRY',str(G))
print('ROWS '+json.dumps(rows))
