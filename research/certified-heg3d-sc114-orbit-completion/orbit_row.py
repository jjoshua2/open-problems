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
 a=[p[i]for i in o];mask=0;par=0
 for x in a:
  assert not (mask>>x)&1
  par^=(mask>>(x+1)).bit_count()&1;mask|=1<<x
 return tuple(sorted(a)),(-1)**par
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
assert len(orbs)==170 and not invalid and len(seen)==12109 and len(seen-oldset)==108
assert sorted((o['orbit'],o['old'])for o in orbs if o['orbit']!=o['old'])==[(96,42),(96,42)]
from fractions import Fraction as F
import os,sys,subprocess,hashlib,time
tag=sys.argv[1];method='independent_sc';state='base'
assert tag in ('1','05')and method in ('cert_sc','independent_sc')and state in ('base','truncated')
assert hashlib.sha256((P/'det_basis.txt').read_bytes()).hexdigest()=='3fe16ab27d9674a8175118550485a4b2a2cf59d8f71aaefa43eabf0fe47fa35c'
cf=P/f'coefficients{tag}.txt'
assert hashlib.sha256(cf.read_bytes()).hexdigest()=={'1':'a2b86ee5840a257569d251fb9166c4a44ca49b3ac5e9409fbbacec561a6b01fd','05':'cddbba61cc883a7aa6341205aa5e9ab88daed4aa867619908b5bb17a0cce5a99'}[tag]
c=list(map(int,cf.read_text().split()));D=dict(zip(old,c));B={}
for orb in orbs:
 a=round(F(sum(s*D.get(x,0)for x,s in orb['entries']),orb['orbit']))
 for x,s in orb['entries']:B[x]=a*s
assert set(B)==seen
if state=='truncated':B={x:B[x]for x in old}
# Verify generator mismatch on original exact coefficients before projection.
pp=[idx[(k[i%K][1],k[i%K][0],k[i%K][2])]+K*(i//K)for i in range(2*K)];ch0=act(ref,pp)[1];missing=mismatch=0
for a,z in D.items():
 b,s=act(a,pp);missing+=b not in D;mismatch+=D.get(b,0)!=z*s*ch0
print('original asymmetry x/y swap',missing,mismatch,flush=True)
if state!='truncated':
 # Every complete orbit satisfies character consistency; check all closure by generators independent of representative signs.
 for perm in [(1,0,2),(0,2,1)]:
  p0=[idx[tuple(x[j]for j in perm)]for x in k];p=[p0[i%K]+K*(i//K)for i in range(2*K)]
  c0=act(ref,p)[1]
  for a,z in B.items():
   b,s=act(a,p);assert B[b]==z*s*c0
 for axis in range(3):
  p0=[idx[tuple(-x[j]if j==axis else x[j]for j in range(3))]for x in k];p=[p0[i%K]+K*(i//K)for i in range(2*K)]
  c0=act(ref,p)[1]
  for a,z in B.items():
   b,s=act(a,p);assert B[b]==z*s*c0
 p=[i%K+K*(1-i//K)for i in range(2*K)];c0=act(ref,p)[1]
 for a,z in B.items():
  b,s=act(a,p);assert B[b]==z*s*c0
assert len(B)=={'base':12109,'truncated':12001}[state]
basis=old+sorted(set(B)-oldset);assert len(basis)==len(B)
assert all(abs(a)<=10**12 for a in B.values())
# New exact ORBIT-REPRESENTATIVE ROW method for complete character-invariant vector.
assert state=='base'
from itertools import combinations
from collections import Counter
from time import monotonic
t=monotonic();K=251
bs=[(sum(1<<i for i in o),z,o)for o,z in B.items()]
def bit(o):return sum(1<<i for i in o)
def occ(d):
 while d:
  x=d&-d;yield x.bit_length()-1;d-=x
def parity(d,i):return -1 if (d&((1<<i)-1)).bit_count()&1 else 1
def diff(a,b):return sum((u-v)**2 for u,v in zip(k[a%K],k[b%K]))
def shell_terms(d,e):
 if (d^e).bit_count()!=4:return
 i,j=occ(d&~e);a,b=occ(e&~d)
 if i//K+j//K!=a//K+b//K:return
 if any(k[i%K][l]+k[j%K][l]!=k[a%K][l]+k[b%K][l]for l in range(3)):return
 p=diff(a,i)if a//K==i//K and b//K==j//K else 0
 r=diff(a,j)if a//K==j//K and b//K==i//K else 0
 if p==r:return
 s=1;z=d
 for m in (i,j,b,a):s*=parity(z,m);z^=1<<m
 assert z==e
 return p,r,s
Z=T=0;V=Counter();directed=0;rep_pairs=0
for o in orbs:
 r=tuple(o['rep']);d=bit(r);z=B[r];M=o['orbit']
 # Exact |z| constant within orbit; kinetic norm invariant.
 assert all(B[a]==z*s for a,s in o['entries'])
 Z+=M*z*z;T+=M*z*z*sum(sum(v*v for v in k[i%K])for i in r)
 for i,j in combinations(r,2):
  if i//K==j//K:V[diff(i,j)]-=M*z*z
 for e,w,_ in bs:
  rep_pairs+=1
  term=shell_terms(d,e)
  if term:
   p,q,s=term;v=M*z*w*s
   if p:V[p]+=v
   if q:V[q]-=v
   directed+=M
assert Z==sum(z*z for z in B.values())
assert T==sum(z*z*sum(sum(v*v for v in k[i%K])for i in r)for r,z in B.items())
print('ORBIT REPRESENTATIVES',len(orbs),'support',len(B),'tested ordered row pairs',rep_pairs,'weighted nonzero ordered transitions',directed,'elapsed',monotonic()-t,flush=True)
print(len(B),Z,T)
for m,v in sorted(V.items()):
 if v:print(m,v)
