from itertools import product,combinations
from collections import defaultdict,Counter,deque
from fractions import Fraction as F
from math import isqrt
import numpy as np
X=list(product(range(5),repeat=2));idx={v:i for i,v in enumerate(X)};n=25
E=set()
for i,(x,y) in enumerate(X):
 for j,(a,b) in enumerate(X):
  if (x-a,y-b) in [(0,0),(1,0),(0,1)]:E.add((i,j))
assert len(E)==65
# independent BFS spanning tree on actual bipartite graph
adj=defaultdict(list)
for i,j in E:adj[i].append(n+j);adj[n+j].append(i)
seen={0};queue=deque([0]);tree=set()
while queue:
 a=queue.popleft()
 for b in sorted(adj[a],reverse=True):
  if b in seen:continue
  seen.add(b);queue.append(b);tree.add((a,b-n)if a<n else (b,a-n))
assert len(seen)==50 and len(tree)==49
chords=sorted(E-tree);assert len(chords)==16
# independent 6-cycles directly from A-neighbor triples in coordinate motif
faces=[];coord=[]
for x,y in product(range(1,5),range(4)):
 A=[(x,y),(x-1,y+1),(x,y+1)]
 B=[(x-1,y),(x-1,y+1),(x,y)]
 P={(idx[A[t]],idx[B[t]])for t in range(3)}|{(idx[A[(t+1)%3]],idx[B[t]])for t in range(3)}
 assert len(P)==6 and P<=E
 for a in A:assert sum(i==idx[a] for i,j in P)==2
 for b in B:assert sum(j==idx[b] for i,j in P)==2
 faces.append(P);coord.append((x,y))
rows=[sum(1<<i for i,c in enumerate(chords)if c in P)for P in faces]
labels=[sum(((m&r).bit_count()%2)<<i for i,r in enumerate(rows))for m in range(1<<16)]
assert len(set(labels))==65536
pair=list(combinations(range(16),2))
assert sum(bool(faces[i]&faces[j])for i,j in pair)==33
assert all(sum(m>>i&1 for m in labels)==32768 for i in range(16))
assert all(sum((m>>i&1)*(m>>j&1)for m in labels)==16384 for i,j in pair)
# 20 dangling b Majoranas, physical common parity factor2^(10-1), dimension identity.
dangling=3*50-2*len(E);assert dangling==20 and 16+25+dangling//2-1==50
print("alternate BFS tree 49, chords16, all face-bit labels bijective, all event census, 33 adjacency, dangling dimension50")
Q=1<<28;assert n*3*Q**2+Q**2+n*Q<2**63
rng=np.random.default_rng(12052)
masks=[0,65535]+list(map(int,rng.choice(65536,62,replace=False)))
maxeps=F(0)
for m in masks:
 B=np.zeros((n,n),dtype=np.int64)
 for i,j in E:B[i,j]=1
 for k,(i,j) in enumerate(chords):B[i,j]=1-2*((m>>k)&1)
 Uf,Sf,Vf=np.linalg.svd(B.astype(float));u=np.rint(Uf*Q).astype(np.int64);v=np.rint(Vf*Q).astype(np.int64);q=np.rint(Sf*Q).astype(np.int64)
 assert np.max(abs(u))<=Q and np.max(abs(v))<=Q and np.min(q)>=0 and np.max(q)<=3*Q
 # full Python integer residual versus separate balanced-limb decomposition of BOTH factors at base 2^14.
 a=u.astype(object)*q[None,:];w=v.astype(object)
 R=B.astype(object)*Q**3-a@w;rr=(np.abs(R)+Q**2-1)//Q**2
 # independent two-limb direct product formula
 b=1<<14;a0=a%b;a1=a//b;v0=w%b;v1=w//b
 assert np.array_equal(a@w,a0@v0+b*(a1@v0+a0@v1)+b*b*(a1@v1))
 A=u*q[None,:];ah=A//Q;al=A%Q;lv=al@v;hh=B*Q**2-ah@v+(-lv)//Q;ll=(-lv)%Q
 r=np.where(hh>=0,(hh+Q-1)//Q+((hh%Q==0)&(ll>0)),(-hh+Q-1)//Q)
 assert np.array_equal(R,hh.astype(object)*Q+ll)and np.array_equal(rr,r)
 Gu=u.astype(object).T@u.astype(object)-Q**2*np.eye(n,dtype=object);Gv=v.astype(object)@v.astype(object).T-Q**2*np.eye(n,dtype=object)
 du=max(sum(abs(int(x))for x in row)for row in Gu);dv=max(sum(abs(int(x))for x in row)for row in Gv)
 assert du<Q**2//2 and dv<Q**2//2;assert n**3*int(r.max())**2<2**62
 t=n*sum(int(x)**2 for x in rr.ravel());rho=isqrt(t)+(isqrt(t)**2<t)
 a=F(du,Q**2);b=F(dv,Q**2);eps=F(rho,Q)+(a+b+a*b)*F(sum(map(int,q)),Q)
 maxeps=max(maxeps,eps)
print("64 independent BFS-gauge full Python-int residual/Gram and base2^14 limb controls PASS; max eps",float(maxeps))
# scalar exhaustive boundary rounding negative hh and low parts, no floating.
for Q0 in [2,3,4,7,16]:
 for h in range(-5*Q0,5*Q0+1):
  for l in range(Q0):
   r=(h+Q0-1)//Q0+(h%Q0==0 and l>0)if h>=0 else(-h+Q0-1)//Q0
   assert r==(abs(h*Q0+l)+Q0*Q0-1)//(Q0*Q0)
print("signed quotient/ceil boundaries exact scalar PASS")
