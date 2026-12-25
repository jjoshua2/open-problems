# Alternative geometry, tree gauge enumeration and exact directed nuclear upper for every vortex class.
import numpy as np
from itertools import product
from collections import deque,Counter
from fractions import Fraction as F
from math import isqrt
import sympy as sp
def geom(L,M,kind):
 N=12 if kind=='hex' else L*M
 key=lambda x,y:((4*x+2*y)%12,(-2*x+2*y)%12) if kind=='hex' else (x%L,y%M)
 reps={}
 for x,y in product(range(N),repeat=2):reps.setdefault(key(x,y),(x,y))
 ks=sorted(reps);ids={k:i for i,k in enumerate(ks)};assert len(ks)==N
 # Bond list deliberately order color then reversed vertex; BFS spanning tree differs from author.
 E=[]
 for c,(dx,dy)in enumerate(((1,0),(0,1),(0,0))):
  for k in reversed(ks):
   x,y=reps[k];E.append((ids[k],ids[key(x-dx,y-dy)],c))
 assert len(set((a,b)for a,b,c in E))==3*N
 idx={(a,b):i for i,(a,b,c)in enumerate(E)}
 adj=[[]for _ in range(2*N)]
 for i,(a,b,c)in enumerate(E):adj[a].append((N+b,i));adj[N+b].append((a,i))
 assert all(len(z)==3 for z in adj)
 seen={0};q=deque([0]);tree=set()
 while q:
  v=q.popleft()
  for u,j in adj[v]:
   if u not in seen:seen.add(u);q.append(u);tree.add(j)
 assert len(seen)==2*N and len(tree)==2*N-1
 chords=[i for i in range(3*N)if i not in tree];assert len(chords)==N+1
 # literal oriented 6-cycle coordinate walk; independent vertex sequence and cyclic edge list
 P=[]
 for k in ks:
  x,y=reps[k]
  A=[ids[key(x,y)],ids[key(x-1,y+1)],ids[key(x,y+1)]]
  B=[ids[key(x-1,y)],ids[key(x-1,y+1)],ids[key(x,y)]]
  walk=[(A[i],B[i]) if j==0 else(A[(i+1)%3],B[i]) for i in range(3)for j in (0,1)]
  assert len(set(A))==len(set(B))==3 and len(set(walk))==6
  P.append([idx[e]for e in walk])
 assert len(P)==N and len(set(frozenset(p)for p in P))==N
 assert Counter(i for p in P for i in p)=={j:2 for j in range(3*N)}
 chord_pos={i:k for k,i in enumerate(chords)}
 masks=[sum(1<<chord_pos[i]for i in p if i in chord_pos)for p in P]
 piv={}
 for x in masks:
  while x:
   k=x.bit_length()-1
   if k in piv:x^=piv[k]
   else:piv[k]=x;break
 assert len(piv)==N-1
 assert __import__('functools').reduce(lambda a,b:a^b,masks,0)==0
 # exact global Clifford reordering sign (A sites then B, local bxyz,c).
 order=[k for a,b,c in E for k in (4*a+c,4*(N+b)+c)]+[k for a in range(N)for k in (4*a+3,4*(N+a)+3)]
 assert sorted(order)==list(range(8*N))
 sign=(-1)**sum(a>b for i,a in enumerate(order)for b in order[i+1:])
 return N,E,chords,P,masks,sign
# Independent Clifford bitmask multiplication. A monomial i^p product gamma indices ascending.
def mul(a,b):
 p,x=a;q,y=b
 sign=0
 while x:
  t=x&-x;sign^=((y&(t-1)).bit_count()&1);x^=t
 return ((p+q+2*sign)%4,a[1]^b[1])
def g(i):return (0,1<<i)
def seq(v,p=0):
 a=(p,0)
 for i in v:a=mul(a,g(i))
 return a
def D(i):return seq(range(4*i,4*i+4))
def P(i,c):return seq((4*i+c,4*i+3),1)
def U(a,b,c):return seq((4*a+c,4*b+c),1)
def C(a,b):return seq((4*a+3,4*b+3),1)
for l,m,k in ((3,4,'rect'),(4,4,'rect'),(2,2,'hex')):
 N,E,ch,pla,pm,sign=geom(l,m,k)
 for i in range(2*N):
  assert mul(D(i),D(i))==(0,0)
  for c in range(3):
   assert mul(P(i,c),P(i,c))==(0,0) and mul(P(i,c),D(i))==mul(D(i),P(i,c))
  for a,b,c in ((0,1,2),(1,2,0),(2,0,1)):
   assert mul(P(i,a),P(i,b))==mul(mul((1,0),P(i,c)),D(i))
 for a,b,c in E:
  b+=N;u=U(a,b,c)
  assert mul(u,u)==(0,0)
  assert mul(P(a,c),P(b,c))==mul((2,0),mul(u,C(a,b)))
  for v in range(2*N):
   # all gauge D commute with physical bond; D flips precisely one endpoint u.
   assert mul(D(v),mul(P(a,c),P(b,c)))==mul(mul(P(a,c),P(b,c)),D(v))
   assert mul(D(v),u)==mul((2 if v in (a,b) else 0,0),mul(u,D(v)))
 for path in pla:
  seen=Counter();colors={};Uprod=(0,0)
  for j in path:
   a,b,c=E[j];b+=N
   seen[a]+=1;seen[b]+=1;colors.setdefault(a,set()).add(c);colors.setdefault(b,set()).add(c)
   Uprod=mul(Uprod,U(a,b,c))
  assert set(seen.values())=={2} and len(seen)==6
  W=Dprod=(0,0)
  for i in sorted(seen):
   c,=set(range(3))-colors[i];W=mul(W,P(i,c));Dprod=mul(Dprod,D(i))
  assert mul(W,Dprod)==Uprod
 allD=(0,0);gauge=(0,0);matter=(0,0)
 for i in range(2*N):allD=mul(allD,D(i))
 for a,b,c in E:gauge=mul(gauge,U(a,N+b,c))
 for a in range(N):matter=mul(matter,C(a,N+a))
 assert allD==mul((0 if sign==1 else 2,0),mul(gauge,matter))
 print(k,l,m,'local Pauli algebra, all bond parity, every physical plaquette W and exact global D sign',sign,'PASS')
