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
import numpy as np
from scipy.linalg import eigh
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
out=[]
for ch in product((0,1),repeat=2):
 seen=set();Os=[]
 for d in sorted(P):
  if d in seen:continue
  O=orbit(d,ch)
  if O is None:
   seen.update(act(d,g)[0]for g,c in G);continue
  assert set(O)<=P and not seen&set(O);seen.update(O);Os.append((d,O))
 assert seen==P
 J={e:(i,z)for i,(d,O)in enumerate(Os)for e,z in O.items()}
 H=[[0]*len(Os)for _ in Os]
 for i,(d,O)in enumerate(Os):
  for e,v in V[d].items():
   if e in J:
    j,z=J[e];H[i][j]+=len(O)*v*z
 assert all(H[i][j]==H[j][i]for i in range(len(Os))for j in range(len(Os)))
 nn=[len(O)for d,O in Os]
 if not nn:continue
 A=np.asarray(H,dtype=float)/np.sqrt(np.outer(nn,nn));e,u=eigh(A,subset_by_index=(0,0));q=np.rint(u[:,0]/np.sqrt(nn)*1e9).astype(np.int64).tolist()
 if next(z for z in q if z)<0:q=[-z for z in q]
 Z=sum(z*z*n for z,n in zip(q,nn));F0=sum(q[i]*q[j]*H[i][j]for i in range(len(q))for j in range(len(q)))
 B={d:q[i]*z for i,(r,O)in enumerate(Os)for d,z in O.items()};assert Z==sum(z*z for z in B.values())
 F1=sum(z*B.get(e,0)*v for d,z in B.items()for e,v in V[d].items());assert F0==F1
 vv=F(F0,Z*D)-const
 print(ch,'orbits',len(Os),'support',len(B),'relative best HF',float(vv+(const+F(best,D))),'V',float(vv),flush=True)
 out.append(dict(ch=ch,reps=[str(d)for d,O in Os],q=q,Z=str(Z),Vval=str(F0),V=str(vv),support=len(B)))
import json
print('ROWS',json.dumps(out,separators=(',',':')))
