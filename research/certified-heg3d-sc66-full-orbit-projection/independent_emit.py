from itertools import permutations,product
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
from hashlib import sha256
from math import isqrt
import json
P=Path('qmbl_sc_cid66_114/n66_c14_12k')
K=sorted((p for p in product(range(-3,4),repeat=3)if sum(x*x for x in p)<=14),key=lambda p:(sum(x*x for x in p),*p));assert len(K)==251
I={p:i for i,p in enumerate(K)}
G=[]
for perm in permutations(range(3)):
 for signs in product((-1,1),repeat=3):
  m=[I[tuple(s*p[j]for s,j in zip(signs,perm))]for p in K]
  for flip in (0,1):G.append((tuple(m+ [i+len(K)for i in m])if not flip else tuple([i+len(K)for i in m]+m),(-1)**flip))
assert len(G)==96 and len(set(G))==96
D=[tuple(map(int,l.split()))for l in (P/'det_basis.txt').read_text().splitlines()];q=list(map(int,(P/'coefficients1.txt').read_text().splitlines()));assert len(D)==len(q)==12001
assert all(len(d)==66 and sum(i<251 for i in d)==33 and len(set(d))==66 and tuple(sorted(d))==d and all(sum(K[i%251][j]for i in d)==0 for j in range(3))for d in D)
old=dict(zip(D,q));seen=set();orbit=[];full={};trunc={}
def signmap(d,m,char):
 seen=0;par=0;out=[]
 for i in d:
  j=m[i];par^=(seen>>j).bit_count()&1;seen|=1<<j;out.append(j)
 return tuple(sorted(out)),char*((-1)**par)
for d in D:
 if d in seen:continue
 O={}
 for m,char in G:
  f,s=signmap(d,m,char)
  O.setdefault(f,set()).add(s)
 seen.update(O)
 if any(len(a)>1 for a in O.values()):
  assert all(len(a)==2 for a in O.values());v=0
 else:
  v=F(sum(next(iter(a))*old.get(f,0)for f,a in O.items()),len(O))
 # round exact representative coefficient, then reconstruct signed images.
 a=round(v);b=round(F(sum(next(iter(z))*old.get(f,0)for f,z in O.items()),sum(f in old for f in O))) if all(len(z)==1 for z in O.values())else 0
 for f,z in O.items():
  s=next(iter(z))if len(z)==1 else 0
  full[f]=a*s
  if f in old:trunc[f]=a*s
 orbit.append((len(O),sum(f in old for f in O),v,a,b))
assert len(seen)==len(full)
import sys
out=full if sys.argv[1]=='full' else trunc
for d,v in sorted(out.items()):print(' '.join(map(str,d)) if sys.argv[2]=='d' else v)
