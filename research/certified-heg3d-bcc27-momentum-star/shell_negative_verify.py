from itertools import product,combinations
from fractions import Fraction as F
from collections import Counter
from math import lcm
k=sorted((sum(x*x for x in p),p)for p in product(range(-3,4),repeat=3)if sum(p)%2==0 and sum(x*x for x in p)<=6)
L=[p for s,p in k if s<6];S=[p for s,p in k if s==6]
assert len(L)==19 and len(S)==24
d=lambda p,q:sum((x-y)**2 for x,y in zip(p,q))
D=lcm(*(d(p,q)for p,q in combinations(S,2)))
W=[[0 if i==j else D//d(S[i],S[j])for j in range(24)]for i in range(24)]
assert all(F(W[i][j],D)==F(1,d(S[i],S[j]))for i,j in combinations(range(24),2))
# constant lower-core exchange and core-valence interaction by cubic invariance.
core=sum(F(1,d(p,q))for p,q in combinations(L,2));cv=[sum(F(1,d(p,q))for p in L)for q in S];assert len(set(cv))==1
const=core+8*cv[0]
lex=tuple(range(8));lexS=sum(W[i][j]for i,j in combinations(lex,2))
N=N0=0;best=best0=-1;B=[];B0=[];P0=[]
def rec(start,O,weight,P):
 global N,N0,best,best0,B,B0
 if len(O)==8:
  N+=1
  if weight>best:best=weight;B=[]
  if weight==best:B.append(O)
  if P==(0,0,0):
   N0+=1;P0.append(O)
   if weight>best0:best0=weight;B0=[]
   if weight==best0:B0.append(O)
  return
 for i in range(start,24-(8-len(O))+1):
  rec(i+1,O+(i,),weight+sum(W[i][j]for j in O),tuple(x+y for x,y in zip(P,S[i])))
rec(0,(),0,(0,0,0))
assert N==735471
print('all subsets',N,'P0',N0,'den',D,'lex V',-(const+F(lexS,D)),'best V',-(const+F(best,D)),'P0 V',-(const+F(best0,D)),'max ties',len(B),len(B0),flush=True)
print('best relative',F(lexS-best,D),F(lexS-best0,D),'selected best',B[0],B0[0],flush=True)
print('P0 top shape examples',B0[:6],flush=True)
from functools import cache
from collections import defaultdict
from itertools import permutations
import json
from pathlib import Path
from math import prod
# Core always occupied; occupation bit ordering full physical norm-first, core modes0..18 and shell19..42.
allk=L+S;idx={p:i for i,p in enumerate(allk)};corebit=(1<<19)-1
def bit(O):return corebit|sum(1<<(19+i)for i in O)
P={bit(O)for O in P0}
G=[]
for perm in permutations(range(3)):
 ps=(-1)**sum(a>b for i,a in enumerate(perm)for b in perm[i+1:])
 for signs in product((-1,1),repeat=3):
  p=[idx[tuple(s*q[j]for s,j in zip(signs,perm))]for q in allk]
  G.append((p,(ps<0,prod(signs)<0)))
assert len({tuple(g)for g,c in G})==48
def pcs(d):
 while d:
  b=d&-d;yield b.bit_length()-1;d-=b
def act(d,g):
 n=0;s=1
 for i in pcs(d):
  a=g[i];s*=(-1)**((n>>(a+1)).bit_count());n|=1<<a
 return n,s
def orbit(d,ch):
 o={}
 for g,c in G:
  e,s=act(d,g);z=s*(-1)**sum(a*b for a,b in zip(ch,c))
  if e in o and o[e]!=z:return None
  o[e]=z
 return o
# exact relative valence-only matrix (core-core + core-valence constant).
def shellocc(d):return tuple(i-19 for i in pcs(d&~corebit))
def diag(d):return -sum(W[i][j]for i,j in combinations(shellocc(d),2))
def parity(d,i):return (-1)**((d&((1<<i)-1)).bit_count())
groups=defaultdict(list)
for i,j in combinations(range(19,43),2):
 groups[tuple(x+y for x,y in zip(allk[i],allk[j]))].append((i,j))
def row(d):
 vv={d:diag(d)}
 for i,j in combinations(pcs(d&~corebit),2):
  for a,b in groups[tuple(x+y for x,y in zip(allk[i],allk[j]))]:
   if d&(1<<a|1<<b):continue
   e=d^(1<<i)^(1<<j)^(1<<a)^(1<<b)
   assert e in P
   s=1;n=d
   for q in (i,j,b,a):s*=parity(n,q);n^=1<<q
   assert n==e
   v=s*(W[i-19][a-19]-W[i-19][b-19])
   if v:vv[e]=v
 return vv
V={d:row(d)for d in P}
assert all(V[e].get(d)==v for d,R in V.items()for e,v in R.items())
print('P0 rows',len(V),'nonzero',sum(map(len,V.values())),flush=True)
data=json.loads(Path('p0_controls.json').read_text())
for r in data:
 ch=tuple(r['ch']);seen=set();Os=[]
 for d in sorted(P):
  if d in seen:continue
  O=orbit(d,ch)
  if O is None:seen.update(act(d,g)[0]for g,c in G);continue
  assert set(O)<=P and not seen&set(O);seen.update(O);Os.append((d,O))
 assert seen==P and [str(d)for d,O in Os]==r['reps']
 q=r['q'];B={d:q[i]*z for i,(_,O)in enumerate(Os)for d,z in O.items()}
 assert len(B)==r['support']
 Z=sum(z*z for z in B.values());V0=sum(z*B.get(e,0)*v for d,z in B.items()for e,v in V[d].items())
 W0=sum(len(O)*B[d]*sum(B.get(e,0)*v for e,v in V[d].items())for d,O in Os)
 assert W0==V0 and str(Z)==r['Z']and str(V0)==r['Vval']
 vv=F(V0,Z*D)-const;assert str(vv)==r['V'] and vv>-(const+F(best,D))
 print('exact P0 nonwin character',ch,'orbits',len(Os),'relative best',float(vv+const+F(best,D)))
# Verify the eight nonzero momentum controls exactly; frozen momentum lists are complete within 8-of-24.
mo=json.loads(Path('momentum_controls.json').read_text());targets={tuple(r['P']):set()for r in mo}
for O in combinations(range(24),8):
 p=tuple(sum(S[i][j]for i in O)for j in range(3))
 if p in targets:targets[p].add(bit(O))
for r in mo:
 P=targets[tuple(r['P'])];assert [str(d)for d in sorted(P)]==r['ds']
 V={d:row(d)for d in P};B=dict(zip(sorted(P),r['q']))
 Z=sum(z*z for z in B.values());num=sum(z*B[e]*v for d,z in B.items()for e,v in V[d].items());val=F(num,D*Z)-const
 assert str(Z)==r['Z'] and str(num)==r['Vval']and str(val)==r['V']and val>-(const+F(best,D))
 print('exact momentum control',r['P'],'dim',len(P),'nonwin')
