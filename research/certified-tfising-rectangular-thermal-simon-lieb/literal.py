# Independent exact short-degree trace via noncommuting X^x Z^z Pauli strings, no orbit representation.
from fractions import Fraction as F
from collections import defaultdict
from itertools import product,combinations
import json
a=json.load(open('rows.json'));S=a['scale'];B=a['Bint'];h=F(a['H']);n=12;P=list(product(range(3),range(4)));d=1<<n
edges=[(i,j)for i,j in combinations(range(n),2)if sum(abs(P[i][k]-P[j][k])for k in (0,1))==1]
deg=[4-sum(i in e for e in edges)for i in range(n)]
A={(0,(1<<i)|(1<<j)):h.denominator for i,j in edges};A.update({(1<<i,0):h.numerator for i in range(n)})
W={(0,1<<i):c for i,c in enumerate(deg)if c};roots=[P.index((1,j))for j in [1,2]]
def mult(A,B):
 C=defaultdict(int)
 for (x,z),a in A.items():
  for (u,v),b in B.items():C[x^u,z^v]+=(-1 if (z&u).bit_count()%2 else 1)*a*b
 return {k:v for k,v in C.items()if v}
U={(0,0):1};V={}
for k in range(7):
 if k:
  C=mult(A,V)
  for s,b in mult(W,U).items():C[s]=C.get(s,0)+b
  V=C;U=mult(A,U)
 zq=F(U.get((0,0),0),B**k)
 dq=(F(sum(V.get((0,1<<i),0)for i in roots),2*k*B**(k-1)*sum(deg))if k else F(0))
 zh=F(a['partition_trace'][k],d*S);dh=F(a['cross_trace'][k],d*S)
 assert abs(zq-zh)<=F(k,S)
 assert abs(dq-dh)<=F(3*k+1,4*S)
 print('exact Pauli prefix',k,'words',len(U),len(V),'interval PASS')
