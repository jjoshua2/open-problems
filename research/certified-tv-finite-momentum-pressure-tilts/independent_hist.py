"""Independent exact histogram generators using literal open config counts and two-path split for actual ring32."""
from collections import Counter
from itertools import product
from math import comb
from pathlib import Path
import json
N=16;coords=list(product(range(4),repeat=2));idx={p:i for i,p in enumerate(coords)}
edges=[(i,idx[q])for i,(x,y) in enumerate(coords)for q in ((x+1,y),(x,y+1))if q in idx]
assert len(edges)==24
Q=Counter();S=Counter();B=Counter();Corner=Counter();Edge=Counter()
for p in range(1<<16):
 bits=[(p>>i)&1 for i in range(16)];n=sum(bits);e=sum(bits[i]*bits[j]for i,j in edges)
 q=sum(bits[i]for i,(x,y)in enumerate(coords)if (x+y)%2==0);s=sum(bits[i]for i,(x,y)in enumerate(coords)if x%2==0)
 Q[q,n-q,e]+=1;S[s,n-s,e]+=1;B[n,e]+=1;Corner[n,e]+=bits[idx[0,0]];Edge[n,e]+=bits[idx[0,1]]
assert all(sum(h.values())==2**16 for h in (Q,S,B))
assert len(Q)==387 and len(S)==441
# Combine four open tiles by global exact rank, retain actual r,e.
def rank4(H):
 R=Counter({(0,0,0):1})
 for j in range(4):
  X=Counter()
  for (a,b,e),v in R.items():
   for (c,d,f),w in H.items():
    n=a+b+c+d
    if n<=32<=n+(3-j)*16:X[a+c,b+d,e+f]+=v*w
  R=X
 ans=Counter()
 for (a,b,e),v in R.items():assert a+b==32;ans[a,e]+=v
 assert sum(ans.values())==comb(64,32)
 return ans
Q4=rank4(Q);S4=rank4(S)
# Ring32 from two length16 half-paths, count endpoints and two seam bonds exactly.
P=Counter()
for p in range(1<<16):
 v=[p>>i&1 for i in range(16)];r=sum(v[::2]);s=sum(v[1::2]);e=sum(a*b for a,b in zip(v,v[1:]))
 P[v[0],v[-1],r,s,e]+=1
Pby= {}
for (a,b,r,s,e),v in P.items():Pby.setdefault(r+s,[]).append(((a,b,r,s,e),v))
R=Counter()
for n,L in Pby.items():
 for (a,b,r,s,e),v in L:
  for (c,d,t,u,f),w in Pby.get(16-n,[]):
   R[r+t,e+f+b*c+d*a]+=v*w
assert sum(R.values())==comb(32,16)
assert all(sum(v for (r,e),v in R.items()if r==k)==comb(16,k)**2 for k in range(17))
# Canonical atom tile denominator: full rank count and marked distinct-tile endpoint pair seam.
def convolve(A,B):
 ans=Counter()
 for (n,e),v in A.items():
  for (m,f),w in B.items():
   if n+m<=32:ans[n+m,e+f]+=v*w
 return ans
BB=convolve(B,B)
BZ=convolve(BB,BB);CC=convolve(convolve(Corner,Corner),BB);EE=convolve(convolve(Edge,Edge),BB)
Z={e:v for (n,e),v in BZ.items()if n==32};A={e:16*(CC[n,e]+EE[n,e])for n,e in BZ if n==32}
assert sum(Z.values())==comb(64,32)
assert sum(A.values())==32*comb(62,30)
# Literal periodic seam topology counts independently via full edges not sharing same tile.
E64=[((x,y),((x+dx)%8,(y+dy)%8)) for x,y in product(range(8),repeat=2)for dx,dy in ((1,0),(0,1))]
Sseam=[(a,b)for a,b in E64 if (a[0]//4,a[1]//4)!=(b[0]//4,b[1]//4)]
def cls(a):return int(a[0]%4 in (0,3))+int(a[1]%4 in (0,3))
assert len(Sseam)==32 and Counter((cls(a),cls(b))for a,b in Sseam)=={(1,1):16,(2,2):16}
print('open square hist Q,S',len(Q),len(S),'global',len(Q4),len(S4),'ring32 two-half-paths',len(R),'atomic denominator',len(Z),'all rank totals exact')
for n,h in [('Q4',Q4),('S4',S4),('R32',R),('Z_atom',Z),('A_seam',A)]:
 Path(n+'.json').write_text(json.dumps([[*(k if isinstance(k,tuple) else (k,)),v]for k,v in sorted(h.items())],separators=(',',':')))
