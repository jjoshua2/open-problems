from fractions import Fraction as F
from collections import defaultdict
from itertools import product,combinations
from pathlib import Path
import json
for fn in sorted(Path('.').glob('rows_*.json')):
 a=json.load(open(fn));S=a['scale'];B=a['Bint'];h=F(a['h']);eps=F(a['eps']);n=12;P=list(product(range(3),range(4)));d=1<<n
 edges=[(i,j)for i,j in combinations(range(n),2)if sum(abs(P[i][k]-P[j][k])for k in (0,1))==1];deg=[4-sum(i in e for e in edges)for i in range(n)]
 # Literal full-state independent Collatz check: reconstruct each orbit using transformed occupied coordinate set.
 w=json.load(open('witness_'+str(h).replace('/','_')+'.json'));pp=w['p']
 canon=[]
 for b in range(d):
  images=[]
  for rx,ry in product([0,1],repeat=2):
   t=sum(1<<P.index((2-x if rx else x,3-y if ry else y))for i,(x,y)in enumerate(P)if (b>>i)&1)
   images.extend([t,t^(d-1)])
  canon.append(min(images))
 vv=dict(zip(sorted(set(canon)),pp));assert len(vv)==len(pp)and min(pp)>0
 full=[vv[x]for x in canon]
 maxr=F(0)
 for b in range(d):
  diag=h.denominator*(17+sum(1 if ((b>>i)&1)==((b>>j)&1)else -1 for i,j in edges))
  y=diag*full[b]+h.numerator*sum(full[b^(1<<i)]for i in range(n))
  maxr=max(maxr,F(y,full[b]))
 assert maxr==F(w['collatz_upper']) and maxr<=B
 print(h,'literal all4096 Collatz rows PASS')
 A={(0,(1<<i)|(1<<j)):h.denominator for i,j in edges};A.update({(1<<i,0):h.numerator for i in range(n)});A[0,0]=17*h.denominator
 W={(0,1<<i):c for i,c in enumerate(deg)if c};roots=[P.index((1,j))for j in [1,2]]
 def mult(A,B):
  C=defaultdict(int)
  for (x,z),v in A.items():
   for (u,w),b in B.items():C[x^u,z^w]+=(-1 if (z&u).bit_count()%2 else 1)*v*b
  return {k:v for k,v in C.items()if v}
 U={(0,0):1};V={}
 for k in range(7):
  if k:
   C=mult(A,V)
   for s,b in mult(W,U).items():C[s]=C.get(s,0)+b
   V=C;U=mult(A,U)
  zq=F(U.get((0,0),0),B**k);dq=F(sum(V.get((0,1<<i),0)for i in roots),2*k*B**(k-1)*sum(deg))if k else F(0)
  zh=F(a['partition_trace'][k],d*S);dh=F(a['cross_trace'][k],d*S)
  assert abs(zq-zh)<=k*eps and abs(dq-dh)<=F(3*k+1,2)*eps
 print(h,'full uncompressed exact Pauli prefix 0..6 PASS')
