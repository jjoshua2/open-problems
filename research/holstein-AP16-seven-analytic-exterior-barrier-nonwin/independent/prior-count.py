from fractions import Fraction as F
from pathlib import Path
from bisect import bisect_right
from itertools import combinations,product
from math import isqrt,lcm,floor
from hashlib import sha256
import json,time,resource
p=Path('/tmp/ap16_weighted_seven_pair')
a=json.loads((p/'preflight.json').read_text())
assert a['status']=='all-P-censuses-passed' and a['Pcap']==1500000 and a['Qcap']==4000000
assert F(a['lambda'])==F(-334,1000)
W=list(map(F,a['W']));T=list(map(F,a['T']))
W6=list(map(F,[12,17,21,21,17,12]));T6=list(map(F,[10,23,34,23,10]))
assert W==[(x+y)/200 for x,y in zip(W6+[0],[0]+W6)] and T==[(x+y)/200 for x,y in zip(T6+[0],[0]+T6)]
assert sum(W)==sum(T)==1
g=F(a['g']);c=F(a['c']);assert g==c==F(3,2);R=a['R'];assert R==70
D=10**10
def root_upper(n):
 r=isqrt(n*D*D);assert r*r<=n*D*D<(r+1)**2
 return F(r+1,D)
def costs(w,occ):
 if not occ:return [w*r for r in range(R+1)]
 z=[]
 for r in range(R+1):
  plus=c if r+1<=c*c else root_upper(r+1)
  minus=F(r,c) if r<=c*c else root_upper(r)
  z.append(w*(r+g*g-g*(plus+minus)))
 return z
cost={(j,b):costs(w,b) for j,w in enumerate(W) for b in [0,1]}
scale=lcm(*(x.denominator for v in cost.values() for x in v))
def relative(j,b):
 v=cost[j,b];m=min(v)
 return m,[int((x-m)*scale) for x in v]
def sums(parts,B):
 # exact meet-in-middle half Cartesian sum preserving multiplicity, pruning only by nonnegative partial sums
 vals=[0]
 for z in parts:
  z=[x for x in z if x<=B]
  vals=[a+b for a in vals for b in z if a+b<=B]
 return vals
t=time.monotonic()
for sec in a['sectors']:
 n=sec['n'];theta=F(sec['theta']);assert theta==(F(3,10) if n<3 else F(-3,20))
 masks=[sum(1<<j for j in p)for p in combinations(range(7),n)]
 phi={int(k):v for k,v in sec['phi'].items()};assert set(phi)==set(masks) and min(phi.values())>0
 tau={}
 for e in masks:
  h=F(0)
  for j,tj in enumerate(T):
   pair=(e>>j)&3
   if pair in [1,2]:
    i=j if pair==1 else j+1;k=j+1 if pair==1 else j
    # adjacent open hopping CAR sign +1
    u=e^(1<<i);sg=(-1)**((e&((1<<i)-1)).bit_count()+(u&((1<<k)-1)).bit_count());assert sg==1
    h-=tj*F(phi[u|(1<<k)],phi[e])
  tau[e]=h
 assert tau=={int(k):F(v)for k,v in sec['tau'].items()}
 guards=0
 for e in masks:
  mins=[min(cost[j,(e>>j)&1]) for j in range(7)]
  for j,w in enumerate(W):
   low=w*(F(R+1,2)-g*g-F(1,2)) if e>>j&1 else w*(R+1)
   assert low>mins[j] and low+sum(mins)-mins[j]+tau[e]>theta
   guards+=1
 assert guards==sec['tailGuards']
 total=0
 for r in sec['perElectronCounts']:
  e=r['mask'];rel=[relative(j,(e>>j)&1) for j in range(7)];base=sum(m for m,_ in rel)
  B=floor((theta-tau[e]-base)*scale)
  # unlike author's sorted per-mode DP, enumerate two exact half-sum multisets and count pairs by bisection.
  L=sums([v for _,v in rel[:3]],B);Rr=sorted(sums([v for _,v in rel[3:]],B))
  remain=a['Pcap']-total+1;count=0
  for x in L:
   count+=bisect_right(Rr,B-x)
   if count>=remain:count=remain;break
  assert count==r['countOrLower'] and (count>=remain)==r['saturated']
  total+=count
  if total>a['Pcap']:break
 assert total==sec['PcountOrLower']
 assert (total<=a['Pcap'])==sec['complete']
 print('n',n,'P exact' if sec['complete'] else 'P proven lower bound',total,'tail guards',guards,'electron masks counted',len(sec['perElectronCounts']),flush=True)
assert [r['PcountOrLower']for r in a['sectors']]==[41944,1331013,1244326]
print('all fixed P censuses pass; no target lambda test; wall',time.monotonic()-t,'maxrss KiB',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
