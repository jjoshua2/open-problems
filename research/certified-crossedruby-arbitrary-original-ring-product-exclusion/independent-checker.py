import numpy as np,sys,hashlib,itertools
from pathlib import Path
from math import lcm
from fractions import Fraction as F
from collections import Counter
P=Path(sys.argv[1]);raw=(P/'chol_half.npz').read_bytes();B=np.load(P/'chol_half.npz',allow_pickle=False)['B'];assert B.shape==(924,924)and B.dtype==np.int32
# Independent 2-copy spin operator K. Physical ring edges exchange +1; two-copy edge sum coupling -1 includes overlaps same labels twice.
E=Counter()
for copy in (0,1):
 for j in range(6):E[tuple(sorted((6*copy+j,6*copy+(j+1)%6)))]+=1
for a in range(6):
 for b in range(6):
  # S_a copy A dot S_b copy B appears exactly once for each ring edge containing both labels a,b.
  c=sum(a in (k,(k+1)%6) and b in (k,(k+1)%6)for k in range(6))
  if c:E[a,6+b]-=c
assert sum(c for (a,b),c in E.items()if b-a==6)==-12
assert sum(c for (a,b),c in E.items()if a<6<=b)==-24
states=[sum(1<<i for i in a)for a in itertools.combinations(range(12),6)];states.sort();idx={x:i for i,x in enumerate(states)}
M=np.zeros((924,924),np.int64)
# independent physical Pauli 4K matrix from local z product and exchange flip, exact.
for i,x in enumerate(states):
 for (a,b),c in E.items():
  M[i,i]+=c*(1 if ((x>>a)^(x>>b))&1==0 else -1)
  if ((x>>a)^(x>>b))&1:M[idx[x^(1<<a)^(1<<b)],i]+=2*c
assert np.array_equal(M,M.T)
# Independent exact positive shift by direct row diagonal dominance, not spectral norm residual.
D=2**20;floor=F('-0.4912');B=B.astype(np.int64);scale=lcm(D**2,(48*floor).denominator)
maxB=int(abs(B).max());assert len(B)*maxB**2<2**63
BB=B@B.T;R=M.astype(object)*scale-BB.astype(object)*(scale//D**2)
shift=int(48*floor*scale)
margin=min(int(R[i,i])-shift-sum(abs(int(R[i,j]))for j in range(len(R))if j!=i)for i in range(len(R)))
assert margin>0
strong=F(margin,48*scale)+floor
print('independent exact shifted PSD via diagonal dominance PASS','witness SHA',hashlib.sha256(raw).hexdigest(),'margin scaled',margin,'floor',floor,'stronger raw floor',strong,'vs actual upper gap',floor-F('-.493540241'))
# Hex ring edge allocation, each edge participates exactly once in a facing K2,2 link, every spin degree6.
Dxy=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
for L in(6,8,10):
 allocated=Counter();physical=set()
 def v(x,y,i):return x%L,y%L,i%6
 for x,y in itertools.product(range(L),repeat=2):
  for i in range(6):physical.add(tuple(sorted((v(x,y,i),v(x,y,i+1)))))
  for i,(dx,dy) in enumerate(Dxy[:3]):
   allocated[x,y,i]+=1;allocated[(x+dx)%L,(y+dy)%L,(i+3)%6]+=1
   for a,b in itertools.product((i,i+1),(i+3,i+4)):
    edge=tuple(sorted((v(x,y,a),v(x+dx,y+dy,b))));assert edge not in physical;physical.add(edge)
 assert len(allocated)==6*L*L and set(allocated.values())=={1} and len(physical)==18*L*L
 deg=Counter(x for e in physical for x in e);assert len(deg)==6*L*L and set(deg.values())=={6}
 print('ring edge matching geometry PASS',L,'six unique facing pairs/ring')
