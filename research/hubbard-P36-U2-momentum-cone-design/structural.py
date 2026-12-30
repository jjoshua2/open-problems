"""Structural census only; no wavefunction/profile/optimization or numerical energy candidate."""
from collections import defaultdict,Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb
L=6
z=[2,1,-1,-2,-1,1]
pts=[(x,y) for x in range(6) for y in range(6)]
def lt(a,b,t):
 # exact a+b*sqrt(3)<t
 r=t-a
 if b==0:return r>0
 if b>0:return r>0 and F(3*b*b)<r*r
 return r>=0 or F(3*b*b)>r*r
for geom in ['P','PA']:
 es=Counter((-x-y,0) for x in z for y in z) if geom=='P' else Counter((-x,y) for x in z for y in [-1,0,1,1,0,-1])
 dp={(0,0,0):1}
 h={0:1}
 for (a,b),m in es.items():
  nd=defaultdict(int);nh=defaultdict(int)
  for (n,x,y),c in dp.items():
   for k in range(min(m,18-n)+1):nd[n+k,x+a*k,y+b*k]+=c*comb(m,k)
  for n,c in h.items():
   for k in range(min(m,18-n)+1):nh[n+k]+=c
  dp,h=nd,nh
 one={(a,b):v for (n,a,b),v in dp.items() if n==18}
 assert sum(one.values())==comb(36,18)
 print(geom,'D',sum(one.values()),'D2',sum(one.values())**2,'single levels',len(one),'histograms',h[18])
 thresholds=[F('-41.6'),F('-41.457'),F('-41.8')] if geom=='P' else [F('-43.6'),F('-43.499'),F('-46.0')]
 for t in thresholds:
  n1=sum(v for (a,b),v in one.items() if lt(2*a,2*b,t))
  n2=sum(v*w for (a,b),v in one.items() for (c,d),w in one.items() if lt(a+c,b+d,t))
  print('fixed structural comparison t',t,'single K < t/2',n1,'pair K < t',n2)
 # exact separate shell histogram count independent of candidate
 print('orbital levels/mult',sorted(es.items()))
e=[-z[x]-z[y] for x,y in pts]
pair=defaultdict(list)
for a,b in combinations(range(36),2):
 m=tuple((pts[a][i]+pts[b][i])%6 for i in range(2));pair[m].append((a,b))
M=Counter()
for pairs in pair.values():
 for a,b in pairs:
  for c,d in pairs:
   if len({a,b,c,d})<4:continue
   x,y=sorted([e[a],e[b]]);u,v=sorted([e[c],e[d]])
   if x==y or u==v:continue # c(E+Δ) cancellation exact
   M[x,y,u,v]+=1
print('P nonzero motifs',len(M),'orbital pair-of-pairs',sum(M.values()),'difference families',len({(u-x,v-y,v-x,u-y) for x,y,u,v in M}))
# Export actual finite combinatorial upper envelope coefficients, not candidate.
import json
json.dump([[*k,v] for k,v in sorted(M.items())],open('P36-motifs.json','w'))
# Exact candidate-free LP size census using grouped absolute signatures.
from math import prod
mult=Counter(e)
levels=sorted(mult)
def signature(x,y,u,v):
 c=Counter([u-x,v-y]);c.subtract([v-x,u-y])
 t=tuple(sorted((a,b) for a,b in c.items() if b))
 if t[0][1]<0:t=tuple((a,-b) for a,b in t)
 return t
motifs=[(x,y,u,v,n,signature(x,y,u,v)) for (x,y,u,v),n in M.items()]
sigs=set(m[-1] for m in motifs)
print('canonical abs signatures',len(sigs))
# count all potentially active grouped inequality terms via actual shell-count constraints;
# no c profile or numerical candidate anywhere.
def hists(i,rem):
 if i==len(levels):
  if rem==0:yield ()
  return
 for n in range(min(mult[levels[i]],rem)+1):
  for h in hists(i+1,rem-n):yield (n,)+h
nrows=nnz=active_max=0;absvars=set()
for h in hists(0,18):
 nrows+=1
 occ=dict(zip(levels,h));vac={e:mult[e]-occ[e] for e in levels}
 E=sum(e*n for e,n in occ.items())
 active=set();deltas={0}
 for q in levels:
  if occ[q]:
   for p in levels:
    if vac[p]:deltas.add(p-q)
 for x,y,u,v,n,sig in motifs:
  # x!=y, u!=v by motif definition; enough occupation/vacancies.
  if occ[x] and occ[y] and vac[u] and vac[v]:
   active.add(sig)
 absvars.update((E,s) for s in active)
 nnz+=len(active)+len(deltas)
 active_max=max(active_max,len(active)+len(deltas))
print('LP structure rows',nrows,'row nonzeros (before final coefficient cancellations)',nnz,'max row',active_max,'aux variables',len(absvars),'two inequality nonzeros',2*sum(len(s)+1 for _,s in absvars))
# Size of tighter exact local-envelope enumeration (still no c profile).
local_assign=sum(2**sum(mult[e] for e in set(t)) for t in M)
direct_checks=sum(v*2**sum(mult[e] for e in set(t)) for t,v in M.items())
# Each actual motif tuple fixes two occupied and two unoccupied distinct orbitals.
# Enumerate compatible free-bit masks directly: 1/16 of direct checks.
assert direct_checks%16==0
print('exact local-envelope assignments',local_assign,'direct tuple checks',direct_checks,'subset-increment updates',direct_checks//16)
