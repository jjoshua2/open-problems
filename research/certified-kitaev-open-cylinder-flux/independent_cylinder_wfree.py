# Alternative geometry, tree gauge enumeration and exact directed nuclear upper for every vortex class.
import numpy as np
from itertools import product
from collections import deque,Counter
from fractions import Fraction as F
from math import isqrt
import sympy as sp
from math import comb
def opengeom(L,M,cyl):
 cells=list(product(range(L),range(M)));N=len(cells);idx={p:i for i,p in enumerate(cells)}
 def key(x,y):return (x,y%M) if cyl else (x,y)
 E=[]
 for c,(dx,dy)in enumerate(((1,0),(0,1),(0,0))):
  for x,y in reversed(cells):
   z=key(x-dx,y-dy)
   if z in idx:E.append((idx[x,y],idx[z],c))
 assert len({(a,b)for a,b,c in E})==len(E)
 adj=[[]for _ in range(2*N)]
 for i,(a,b,c)in enumerate(E):adj[a].append((N+b,i));adj[N+b].append((a,i))
 seen={0};q=deque([0]);tree=set()
 while q:
  i=q.popleft()
  for j,k in adj[i]:
   if j not in seen:seen.add(j);q.append(j);tree.add(k)
 assert len(seen)==2*N and len(tree)==2*N-1
 ch=[i for i in range(len(E))if i not in tree];pos={k:i for i,k in enumerate(ch)}
 ei={(a,b):j for j,(a,b,c)in enumerate(E)};faces=[]
 for x,y in cells:
  AA=[key(x,y),key(x-1,y+1),key(x,y+1)]
  BB=[key(x-1,y),key(x-1,y+1),key(x,y)]
  if not all(z in idx for z in AA+BB):continue
  A=[idx[z]for z in AA];B=[idx[z]for z in BB]
  edges=[ei[A[i],B[i]]for i in range(3)]+[ei[A[(i+1)%3],B[i]]for i in range(3)]
  assert len(set(edges))==6
  faces.append(edges)
 fp=[sum(1<<pos[j]for j in face if j in pos)for face in faces]
 piv={}
 for x in fp:
  while x:
   k=x.bit_length()-1
   if k in piv:x^=piv[k]
   else:piv[k]=x;break
 assert len(piv)==len(faces) and len(ch)==len(faces)+int(cyl)
 assert 3*2*N-2*len(E)>0 and (3*2*N-2*len(E))%2==0
 return N,E,ch,faces,fp,adj
N,E,ch,faces,fp,adj=opengeom(6,6,True)
assert len(ch)==31 and len(faces)==30
for seam in(1,-1):
 B=np.zeros((N,N),dtype=np.int64);cells=list(product(range(6),repeat=2));idx={p:i for i,p in enumerate(cells)}
 for a,b,c in E:B[a,b]=seam if c==1 and cells[a][1]==0 else 1
 assert all(np.prod([B[E[j][0],E[j][1]]for j in p])==1 for p in faces)
 for x in range(6):
  assert np.prod([B[idx[x,y],idx[x,y]]*B[idx[x,(y+1)%6],idx[x,y]]for y in range(6)])==seam
 M=sp.Matrix(B.tolist());roots=(M*M.T).charpoly().as_poly().intervals(eps=sp.Rational(1,10**24))
 assert sum(k for _,k in roots)==N
 Q=1<<47
 def rt(x,ceil):
  x=F(x);i=isqrt(x.numerator*Q*Q//x.denominator);return F(i+(ceil and F(i*i,Q*Q)<x),Q)
 lo=sum(m*rt(max(a,0),False)for(a,b),m in roots);hi=sum(m*rt(max(b,0),True)for(a,b),m in roots)
 print('conditional W-free oriented winding',seam,'raw E',str(-hi),str(-lo),float(-hi),float(-lo),flush=True)
