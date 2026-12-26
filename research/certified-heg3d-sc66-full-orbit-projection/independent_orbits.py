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
print('orbits',len(orbit),'size-counts',Counter(i[0]for i in orbit),'missing',len(full)-len(old),'zero stabilizer',sum(v==0 for _,_,v,_,_ in orbit),'new nonzero',sum(d not in old and v!=0 for d,v in full.items()))
print('oldnorm',sum(v*v for v in q),'projected rounded fullnorm',sum(v*v for v in full.values()),'truncnorm',sum(v*v for v in trunc.values()))
print('round avg differs from support-normalized avg',sum(x[3]!=x[4]for x in orbit),'closure',len(full))
print('old SHA',sha256((P/'det_basis.txt').read_bytes()).hexdigest(),sha256((P/'coefficients1.txt').read_bytes()).hexdigest())
def sha(a):
 return sha256(''.join(' '.join(map(str,d))+' '+str(v)+'\n'for d,v in sorted(a.items())).encode()).hexdigest()
print('canonical combined',sha(full),sha(trunc))

# Independent generator consistency and exact reference character for all96.
for m,c in G:
 assert signmap(D[0],m,c)==(D[0],1)
gens=[]
for perm,sgn,sw in [((1,0,2),(1,1,1),0),((0,2,1),(1,1,1),0),((0,1,2),(-1,1,1),0),((0,1,2),(1,-1,1),0),((0,1,2),(1,1,-1),0),((0,1,2),(1,1,1),1)]:
 z=[I[tuple(s*p[j]for s,j in zip(sgn,perm))]for p in K]
 m=tuple(z+[i+251 for i in z])if not sw else tuple([i+251 for i in z]+z)
 gens.append((m,(-1)**sw))
 for d,v in full.items():
  f,s=signmap(d,m,(-1)**sw);assert full[f]==s*v
m,c=gens[0];mm=miss=0
for d,v in old.items():
 f,s=signmap(d,m,c);miss+=f not in old;mm+=old.get(f,0)!=s*v
assert (miss,mm)==(12,11698)
assert sorted((i,j)for i,j,*_ in orbit if i!=j)==[(24,6),(48,12),(48,24),(48,24),(48,30),(96,60)]
print('PASS all six full-support generator characters and missing orbit census',miss,mm)
