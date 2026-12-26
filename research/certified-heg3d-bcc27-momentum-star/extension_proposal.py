from itertools import product,combinations,permutations
from fractions import Fraction as F
from collections import defaultdict,Counter
from functools import cache
from math import pi
from pathlib import Path
import json
import numpy as np
C=12
k=sorted((x,y,z)for x,y,z in product(range(-3,4),repeat=3)if (x+y+z)%2==0 and x*x+y*y+z*z<=C)
K=len(k);idx={p:i for i,p in enumerate(k)}
low=[i for i,p in enumerate(k)if sum(x*x for x in p)<6];shell=[i for i,p in enumerate(k)if sum(x*x for x in p)==6]
assert len(low)==19 and len(shell)==24
# Exact best diagonal from full 735471 enumeration, canonical shell index order lex coordinates.
ref=tuple(sorted(low+[shell[i]for i in (0,1,2,4,5,6,7,8)]));assert len(ref)==27
def bit(s):return sum(1<<i for i in s)
def pcs(s):
 while s:
  b=s&-s;yield b.bit_length()-1;s-=b
def parity(s,i):return (-1)**((s&((1<<i)-1)).bit_count())
def T(d):return sum(sum(x*x for x in k[i])for i in pcs(d))
def P(d):return tuple(sum(k[i][j]for i in pcs(d))for j in range(3))
@cache
def diff(i,j):return sum((x-y)**2 for x,y in zip(k[i],k[j]))
ref=bit(ref);assert T(ref)==96 and P(ref)==(-11,-6,-3)
@cache
def v(d,e):
 if d==e:return tuple((m,-q)for m,q in Counter(diff(i,j)for i,j in combinations(pcs(d),2)).items())
 if (d^e).bit_count()!=4:return ()
 i,j=pcs(d&~e);a,b=pcs(e&~d)
 if any(k[i][c]+k[j][c]!=k[a][c]+k[b][c]for c in range(3)):return ()
 s=1;n=d
 for q in (i,j,b,a):s*=parity(n,q);n^=1<<q
 assert n==e
 return ((diff(i,a),s),(diff(i,b),-s))
@cache
def val(d,e):return sum((F(z,m)for m,z in v(d,e)),F(0))
assert val(ref,ref)==F(-3251,40)
def key(i,j):return tuple(x+y for x,y in zip(k[i],k[j]))
groups=defaultdict(list)
for i,j in combinations(range(K),2):groups[key(i,j)].append((i,j))
cand=set()
for i,j in combinations(pcs(ref),2):
 for a,b in groups[key(i,j)]:
  if ref&(1<<a|1<<b):continue
  d=ref^(1<<i)^(1<<j)^(1<<a)^(1<<b);cand.add(d)
assert all(T(d)>96 and P(d)==P(ref) for d in cand)
ranked=sorted(((val(ref,d)**2/(T(d)-96),d)for d in cand if val(ref,d)),key=lambda t:(-t[0],t[1]))
G=[]
for p in permutations(range(3)):
 for t in product((-1,1),repeat=3):G.append([idx[tuple(s*q[j]for s,j in zip(t,p))]for q in k])
def act(d,g):
 n=0;s=1
 for i in pcs(d):
  j=g[i];s*=(-1)**((n>>(j+1)).bit_count());n|=1<<j
 return n,s
assert len({P(act(ref,g)[0])for g in G})==48
def contraction(D,q):
 Z=sum(z*z for z in q);TT=sum(z*z*T(d)for d,z in zip(D,q));V=Counter()
 for d,z in zip(D,q):
  for e,w in zip(D,q):
   for m,a in v(d,e):V[m]+=z*w*a
 return Z,TT,{str(m):str(z)for m,z in sorted(V.items())if z}
def verify_star(D,q):
 B={}
 for g in G:
  for d,z in zip(D,q):
   e,p=act(d,g);assert e not in B;B[e]=p*z
 assert len(B)==48*len(D)
 for g in G:
  for d,z in B.items():
   e,p=act(d,g);assert B[e]==p*z
 # Representative one momentum slice; group orbits one per original determinant; cross-P V zero by conservation.
 Z,Tn,V=contraction(D,q);assert sum(x*x for x in B.values())==48*Z and sum(x*x*T(d)for d,x in B.items())==48*Tn
 # Evaluate one row vs full star with exact momentum shortcut; each distinct P separated.
 VV=Counter()
 for d,z in zip(D,q):
  for e,w in B.items():
   if P(d)!=P(e):continue
   for m,a in v(d,e):VV[m]+=48*z*w*a
 assert {str(m):str(z//48)for m,z in sorted(VV.items())if z}==V and all(z%48==0 for z in VV.values())
 return len(B)
print('K',K,'candidates',len(cand),'nonzero',len(ranked),'top',[(str(s),T(d))for s,d in ranked[:4]],flush=True)
rows=[]
for count in (32,64):
 D=[ref]+[d for _,d in ranked[:count]];assert len(D)==count+1
 V=np.asarray([[float(val(d,e))for e in D]for d in D])
 for rs in (10,30):
  L=(72*pi)**(1/3)*rs;A=V*2/(pi*L)+np.diag([2*pi*pi*T(d)/L**2 for d in D])
  w,u=np.linalg.eigh(A);q=np.rint(u[:,0]*1e9).astype(np.int64).tolist()
  if q[0]<0:q=[-z for z in q]
  Z,TT,VS=contraction(D,q);n=verify_star(D,q)
  vv=sum(F(int(z),Z*int(m))for m,z in VS.items())
  diffE=((2*pi*pi*(TT/Z-96)/L**2)+(2*(float(vv)-float(F(-3251,40)))/(pi*L)))/27
  print(count,rs,'selected',len(D),'star',n,'relative best diag',diffE,flush=True)
  rows.append(dict(count=count,rs=rs,D=list(map(str,D)),q=q,Z=str(Z),T=str(TT),V=VS,star=n))
print('ROWS',json.dumps(rows,separators=(',',':')))
