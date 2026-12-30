from itertools import combinations
from math import prod
from fractions import Fraction as F
import json
N=8
coords=[(r,c) for r in range(N) for c in range(N)]
idx=lambda r,c:r*N+c
terms=[set() for _ in range(15)]
def add(k,*sites):
    s=tuple(sorted(sites)); assert len(set(s))==len(s)
    assert s not in terms[k],(k,s)
    terms[k].add(s)
# Enumerate pairs by geometric offsets rather than all-pair predicates.
dirs={0:[(0,1),(1,0)],1:[(1,1),(1,-1)],2:[(0,2),(2,0)],4:[(1,2),(1,-2),(2,1),(2,-1)],9:[(2,2),(2,-2)],10:[(0,3)],11:[(1,3),(1,-3)],12:[(2,3),(2,-3)],13:[(0,4)],14:[(1,4),(1,-4)]}
def inside(r,c):return 0<=r<N and 0<=c<N
def adjacent(r,c): return [idx(r+dr,c+dc) for dr,dc in dirs[0]+[(-1,0),(0,-1)] if inside(r+dr,c+dc)]
for k,offsets in dirs.items():
 for r,c in coords:
  for dr,dc in offsets:
   if inside(r+dr,c+dc):add(k,idx(r,c),idx(r+dr,c+dc))
for r,c in coords:
 i=idx(r,c);ns=adjacent(r,c)
 if inside(r+1,c+1):add(3,i,idx(r+1,c),idx(r,c+1),idx(r+1,c+1))
 if len(ns)==4:add(5,*ns)
 for p in combinations(ns,3):add(6,i,*p)
# Four-site path in a minimal 2x3 bounding rectangle: one bend=L, two bends=S.
for h,w in [(2,3),(3,2)]:
 for r in range(N-h+1):
  for c in range(N-w+1):
   rect=[idx(r+a,c+b) for a in range(h) for b in range(w)]
   for e in combinations(rect,4):
    cr=[coords[i] for i in e]
    if max(x[0] for x in cr)-min(x[0] for x in cr)!=h-1 or max(x[1] for x in cr)-min(x[1] for x in cr)!=w-1:continue
    graph={i:[j for j in e if j in adjacent(*coords[i])] for i in e}
    if sorted(map(len,graph.values())) != [1,1,2,2]:continue
    bend=0
    for i,nn in graph.items():
     if len(nn)==2:
      a,b=map(coords.__getitem__,nn)
      bend+=int(a[0]!=b[0] and a[1]!=b[1])
    assert bend in (1,2)
    add(6+bend,*e)
ratios=[(2593,2187),(4207,4078),(2591,2544),(4101,4105),(2941,2911),(1,1),(3917,3923),(1603,1604),(1356,1357),(401,399),(4067,4050),(4099,4084),(1851,1847),(4999,4993),(784,783)]
counts=list(map(len,terms))
assert counts==[112,98,96,49,168,36,168,336,168,72,40,70,60,32,56],counts
masks=[[sum(1<<i for i in sites) for sites in group] for group in terms]
def full_q(bits):
 odd_counts=[sum((m&bits).bit_count()%2 for m in group) for group in masks]
 return F(prod(b**n for (a,b),n in zip(ratios,odd_counts)),prod(a**n for (a,b),n in zip(ratios,odd_counts)))
patterns=[("all-plus",0),("checkerboard",sum(1<<idx(r,c) for r,c in coords if (r+c)%2)),("vertical-wall",sum(1<<idx(r,c) for r,c in coords if c>3)),("horizontal-wall",sum(1<<idx(r,c) for r,c in coords if r>3))]
result=[]
enc=lambda x:[str(x.numerator),str(x.denominator)]
L=F(-2026799488,10000000)
for name,bits in patterns:
 q=full_q(bits);assert q>0
 rr=[full_q(bits^(1<<i))/q for i in range(64)]
 diag=-sum(1-2*((m&bits).bit_count()%2) for m in masks[0])
 energy=F(diag)-3*sum(rr,F(0))
 d=energy*10**12
 result.append(dict(name=name,diagonal=diag,ratios=list(map(enc,rr)),energy=enc(energy),ticks12=[str(d.numerator//d.denominator),str(-(-d.numerator//d.denominator))],materialObstruction=energy<L+F(1,100),anyImprovementObstruction=energy<L))
print(json.dumps(dict(counts=counts,bonds=len(terms[0]),motifs=sum(counts),rows=result),indent=2))
