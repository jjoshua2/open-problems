from pathlib import Path
exec(Path("motifs_v2.py").read_text())

from itertools import product,combinations
from collections import Counter
from fractions import Fraction as F
# Independent checkerboard geometry: generate 16 affine matrices directly as signed-coordinate permutations with checkboard crossed-square parity.
V,p,res,G=checkerboard();aut,refs=gauges(V,p,res,G);assert len(aut)==8 and len(refs)==28
P=set(V);assert len(P)==12
for L in (3,4):
 n=2*L;sites=list(product(range(n),repeat=2));ix={q:i for i,q in enumerate(sites)}
 NN=set();DI=set()
 def idx(x,y):return ix[x%n,y%n]
 for x,y in sites:
  a=idx(x,y)
  for dx,dy in ((1,0),(0,1)):NN.add(tuple(sorted((a,idx(x+dx,y+dy)))))
  if (x+y)%2==0:DI.add(tuple(sorted((a,idx(x+1,y+1)))));DI.add(tuple(sorted((idx(x+1,y),idx(x,y+1)))))
 assert len(NN)==2*n*n and len(DI)==n*n and not NN&DI
 G0=[]
 for swap in (0,1):
  for sx,sy in product((-1,1),repeat=2):
   for tx,ty in product(range(n),repeat=2):
    # correct signed-affine shift parity given lower-left of image unit square
    if (tx+ty-(sx<0)-(sy<0))%2:continue
    g=tuple(idx(sx*q[swap]+tx,sy*q[1-swap]+ty)for q in sites);G0.append(g)
 assert len(set(G0))==16*L*L
 for g in G0:
  assert {tuple(sorted((g[i],g[j])))for i,j in NN}==NN
  assert {tuple(sorted((g[i],g[j])))for i,j in DI}==DI
 assert len(set(idx(*v)for v in V))==len(V)
 seed=[idx(*v)for v in V]
 for a,b in refs:
  H=[]
  for o in (a,b):
   M=Counter(tuple(sorted(tuple(sorted((g[seed[i]],g[seed[j]])))for i,j in m))for m in o for g in G0)
   H.append({k:F(v,len(o)*len(G0))for k,v in M.items()})
  assert H[0]==H[1]
 print("independent checkerboard",n,"literal shell maps",len(G0),"28 exact individual cancellations")
# Show actual v1 domain caveat and v2 fail-closed. 
for m in [((0,1),(1,2)),((1,0),),((0,0),)]:
 try:canonical(m,V,p,G)
 except AssertionError:pass
 else:raise AssertionError("noncanonical/overlap escaped")
print("v2 domain controls PASS")
