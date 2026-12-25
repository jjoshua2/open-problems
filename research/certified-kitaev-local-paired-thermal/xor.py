from collections import Counter
import numpy as np
from fractions import Fraction as F
from itertools import product
from collections import defaultdict,deque
def dual_ranks(L,M,cyl=False):
 X=list(product(range(L),range(M)));ix={x:i for i,x in enumerate(X)}
 E={(i,ix[a,b]) for i,(x,y) in enumerate(X) for a,b in [(x,y),(x-1,y),(x,y-1)] if (a,b) in ix}
 assert not cyl
 faces=[]
 for x,y in X:
  ac=[(x,y),(x-1,y+1),(x,y+1)];bc=[(x-1,y),(x-1,y+1),(x,y)]
  if all(c in ix for c in ac+bc):
   A=[ix[c]for c in ac];B=[ix[c]for c in bc]
   faces.append(frozenset((A[t],B[t]) for t in range(3))|frozenset((A[(t+1)%3],B[t]) for t in range(3)))
 N=len(faces);I=defaultdict(list)
 for f,S in enumerate(faces):
  assert len(S)==6 and S<=E
  for e in S:I[e].append(f)
 adj=[[]for _ in range(N+1)]
 for e,F0 in I.items():
  assert len(F0) in (1,2)
  a,b=F0 if len(F0)==2 else (F0[0],N);adj[a].append((b,e));adj[b].append((a,e))
 dist={N:0};q=deque([N])
 while q:
  a=q.popleft()
  for b,e in adj[a]:
   if b not in dist:dist[b]=dist[a]+1;q.append(b)
 def paths(f):
  if f==N:yield ()
  else:
   for b,e in adj[f]:
    if dist[b]==dist[f]-1:
     for P in paths(b):yield (e,)+P
 def cover(P):
  A=sorted(set(i for i,j in P));best=None
  for k in range(1<<len(A)):
   AA={a for i,a in enumerate(A) if k>>i&1};BB={j for i,j in P if i not in AA}
   cand=(len(AA)+len(BB),sorted(AA),sorted(BB))
   if best is None or cand<best:best=cand
  return best
 out=[]
 for f in range(N):
  r,A,B,P=min((r,A,B,P) for P in paths(f) for r,A,B in [cover(P)])
  assert all(i in A or j in B for i,j in P)
  assert [len(set(P)&S)%2 for S in faces]==[int(i==f) for i in range(N)]
  out.append((r,P,A,B))
 return out

def face_sets(L):
 X=list(product(range(L),range(L)));ix={x:i for i,x in enumerate(X)};faces=[]
 for x,y in X:
  ac=[(x,y),(x-1,y+1),(x,y+1)];bc=[(x-1,y),(x-1,y+1),(x,y)]
  if all(c in ix for c in ac+bc):
   A=[ix[c]for c in ac];B=[ix[c]for c in bc]
   faces.append(set((A[t],B[t])for t in range(3))|set((A[(t+1)%3],B[t])for t in range(3)))
 return faces

def source_gauge_check(L,R):
 X=list(product(range(L),range(L)));n=len(X);ix={x:i for i,x in enumerate(X)}
 E=[(i,ix[a,b]) for i,(x,y) in enumerate(X) for a,b in ((x,y),(x-1,y),(x,y-1)) if (a,b) in ix]
 par=list(range(2*n));adj=[[]for _ in par];extra=[];sign={}
 def root(i):
  while par[i]!=i:i=par[i]
  return i
 for i,j in E:
  a,b=root(i),root(n+j)
  if a!=b:par[a]=b;adj[i].append((n+j,(i,j)));adj[n+j].append((i,(i,j)));sign[i,j]=0
  else:sign[i,j]=1<<len(extra);extra.append((i,j))
 FS=face_sets(L);masks=[]
 for S in FS:
  m=0
  for e in S:m^=sign[e]
  masks.append(m)
 basis={}
 for m in masks:
  while m:
   j=m.bit_length()-1
   if j in basis:m^=basis[j]
   else:basis[j]=m;break
 assert len(basis)==len(extra)==len(FS)
 def changed(P):
  P=set(P);s={0:0};q=deque([0])
  while q:
   a=q.popleft()
   for b,e in adj[a]:
    if b not in s:s[b]=s[a]^int(e in P);q.append(b)
  assert len(s)==2*n
  mask=0
  for k,(i,j) in enumerate(extra):
   if int((i,j)in P)^s[i]^s[n+j]:mask|=1<<k
  return sum(((m&mask).bit_count()%2)<<i for i,m in enumerate(masks))
 for i,(r,P,A,B) in enumerate(R):
  assert changed(P)==1<<i
 pairs=0
 for i,S in enumerate(FS):
  for j in range(i):
   C=S&FS[j]
   if C:
    assert len(C)==1 and changed(C)==(1<<i)^(1<<j)
    pairs+=1
 return len(FS),pairs
for L in [5,7,11]:
 R=dual_ranks(L,L);print('SOURCE_XOR',L,source_gauge_check(L,R),Counter(x[0]for x in R),flush=True)
