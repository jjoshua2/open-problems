from itertools import product,permutations
from collections import Counter
from pathlib import Path
import json,math
N=114;K=251;C=14
k=sorted([(x,y,z)for x,y,z in product(range(-3,4),repeat=3)if x*x+y*y+z*z<=C],key=lambda q:(sum(t*t for t in q),*q))
idx={q:i for i,q in enumerate(k)};G=[]
for perm in permutations(range(3)):
 for signs in product((-1,1),repeat=3):
  p=[idx[tuple(s*q[j]for s,j in zip(signs,perm))]for q in k]
  for swap in (0,1):G.append([p[i%K]+K*((i//K)^swap)for i in range(2*K)])
def act(o,p):
 a=[p[i]for i in o];return tuple(sorted(a)),(-1)**sum(x>y for i,x in enumerate(a)for y in a[i+1:])
P=Path('qmbl_sc_cid66_114/n114_c14_12k');old=[tuple(map(int,x.split()))for x in (P/'det_basis.txt').read_text().splitlines()];oldset=set(old)
ref=old[0];ch=[]
for p in G:
 a,z=act(ref,p);assert a==ref;ch.append(z)
seen=set();orbs=[];invalid=[]
for o in old:
 if o in seen:continue
 orb={}
 for p,c in zip(G,ch):
  a,z=act(o,p);orb.setdefault(a,set()).add(z*c)
 seen|=orb.keys()
 if any(len(v)!=1 for v in orb.values()):
  invalid.append(list(orb));continue
 orbs.append(dict(rep=o,entries=[(a,next(iter(z)))for a,z in orb.items()],orbit=len(orb),old=len(set(orb)&oldset),rank=sum(i%K>=N//2 for i in o)))
print('orbits',len(orbs),'invalid',len(invalid),'all',len(seen),'added',len(seen-oldset),'invalid old count',sum(len(set(x)&oldset)for x in invalid),flush=True)
print('missing valid',[(x['orbit'],x['old'],x['rank'])for x in orbs if x['orbit']!=x['old']],flush=True)
for tag in ['1','05']:
 c=list(map(int,(P/f'coefficients{tag}.txt').read_text().split()));D=dict(zip(old,c));A=[];B={}
 for o in orbs:
  # Sum over group with stabilizer multiplicity ensures exact integer projected vector.
  a=sum(s*D.get(x,0)for x,s in o['entries'])*(96//o['orbit']);A.append(a)
  assert 96%o['orbit']==0
  for x,s in o['entries']:B[x]=a*s
 oldnorm=sum(x*x for x in c);newnorm=sum(x*x for x in B.values())
 delta=sum((B.get(x,0)-96*a)**2 for x,a in D.items())+sum(v*v for x,v in B.items()if x not in D)
 print(tag,'newnorm',newnorm,'oldnorm',oldnorm,'projection difference relative',math.sqrt(delta/(96*96*oldnorm)),'missing coefficient max',max((abs(v)for x,v in B.items()if x not in D),default=0),flush=True)
print('done')
