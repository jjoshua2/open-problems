from itertools import product
from collections import Counter
import json
def group(S):
 S=sorted(S);idx={p:i for i,p in enumerate(S)}
 funcs=[]
 for sw,sx,sy in product((0,1),(-1,1),(-1,1)):
  funcs.append(lambda x,y,sw=sw,sx=sx,sy=sy:(sx*(y if sw else x),sy*(x if sw else y)))
 P=[tuple(idx[f(*p)]for p in S)for f in funcs];assert len(set(P))==8
 assert all(tuple(a[b[i]]for i in range(len(S)))in P for a,b in product(P,repeat=2))
 return S,P
def cycles(p):
 s=set();l=[]
 for i in range(len(p)):
  if i in s:continue
  k=i;z=0
  while k not in s:s.add(k);k=p[k];z+=1
  assert k==i;l.append(z)
 return sorted(l)
def bitperm(w,p):
 return sum(((w>>i)&1)<<j for i,j in enumerate(p))
def prep(S):
 S,P=group(S);n=len(S);idx={p:i for i,p in enumerate(S)}
 E={(min(i,idx[v]),max(i,idx[v]))for i,(x,y)in enumerate(S)for v in [(x+1,y),(x,y+1)]if v in idx}
 d=[4-sum(i in e for e in E)for i in range(n)]
 assert all({tuple(sorted((p[a],p[b])))for a,b in E}==E and all(d[i]==d[p[i]]for i in range(n))for p in P)
 center=idx[0,0];assert all(p[center]==center for p in P)
 cc=Counter(tuple(cycles(p))for p in P)
 parity=[]
 for want in (0,1):
  count=0
  for cyc,m in cc.items():
   allfix=2**len(cyc);signed=0 if any(x%2 for x in cyc)else allfix
   count+=m*(allfix+(-1)**want*signed)//2
  assert count%8==0;parity.append(count//8)
 # small sampled exact matrix reciprocity and center flip invariant, including orbit stabilizers.
 import random
 rng=random.Random(337)
 for w in [0,(1<<n)-1,1<<center]+[rng.randrange(1<<n)for _ in range(64)]:
  O={bitperm(w,p)for p in P};r=min(O);m=len(O)
  assert {bitperm(r,p)^ (1<<center)for p in P}=={bitperm(r^(1<<center),p)for p in P}
  def trans(r):
   return Counter(min(bitperm(r^(1<<a)^(1<<b),p)for p in P)for a,b in E)
  t=trans(r)
  for a,k in t.items():
   m2=len({bitperm(a,p)for p in P})
   assert m*k==m2*trans(a)[r]
 # χ weight equals number cut edges per boundary orbit; center/weighted source invariance.
 print(json.dumps(dict(n=n,edges=len(E),dtotal=sum(d),degree_hist=dict(Counter(d)),center=center,cycles=[(list(c),m)for c,m in cc.items()],parity_orbits=parity,odd_even_flip='center equivariant, equal orbit sizes',d4_reciprocity='exact sampled pass')),flush=True)
for S in [[(x,y)for x,y in product(range(-2,3),repeat=2)if not(abs(x)==abs(y)==2)],list(product(range(-2,3),repeat=2))]:
 prep(S)
