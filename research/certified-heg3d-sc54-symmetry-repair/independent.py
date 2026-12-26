from pathlib import Path
import sys,json
P0=Path(sys.argv[1]if len(sys.argv)>1 else ".")
globals().update(json.loads((P0/"independent_inputs.json").read_text()))

from itertools import product,combinations
from collections import Counter,deque
from bisect import bisect_left
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from hashlib import sha256
import numpy as np,gzip,json,sys,time
N=54;D=3;K=251;C=14
P=Path("qmbl_sc_cid38_54/package/n54_c14_12k")
pts=sorted((v for v in product(range(-isqrt(C),isqrt(C)+1),repeat=3)if sum(x*x for x in v)<=C),key=lambda v:(sum(x*x for x in v),v));assert len(pts)==K
orbitals=[(s,p)for s in (0,1)for p in pts];idx={v:i for i,v in enumerate(orbitals)}
def get(f,h):
 a=gzip.decompress((P/f).read_bytes());assert sha256(a).hexdigest()==h;return a.decode()
old=[tuple(map(int,l.split()))for l in get("det_basis.txt.gz","4db1d76ad183fc16bb4f8495fd12b8a98e70da3812c3d3955380220bd9883e94").splitlines()]
assert len(set(old))==len(old)==12001;oset=set(old)
ref=tuple(range(27))+tuple(range(K,K+27));assert old[0]==ref
oldmaps={}
for t,h in [("1","b704d1ca6030bcbe562cbcd4cbfbb0b8c0ad1ff45ea516332b15f71123a73ed1"),("05","bee5b291ff8f33029c0bec3dfe050b49509aa8f2515d958adefe42ee17116a92")]:
 c=list(map(int,get("coefficients"+t+".txt.gz",h).split()));assert len(c)==len(old);oldmaps[t]=dict(zip(old,c))
def mapv(g,s,p):
 if g==0:return s,(-p[0],p[1],p[2])
 if g==3:return 1-s,p
 v=list(p);v[g-1],v[g]=v[g],v[g-1];return s,tuple(v)
gens=[tuple(idx[mapv(g,s,p)]for s,p in orbitals)for g in range(4)]
def wedge(S,g):
 d=[];sg=1
 for i in S:
  v=g[i];j=bisect_left(d,v);assert j==len(d)or d[j]!=v
  if (len(d)-j)%2:sg=-sg
  d.insert(j,v)
 return tuple(d),sg
chars=[]
for g in gens:
 d,s=wedge(ref,g);assert d==ref;chars.append(s)
def orbit(S):
 M={S:1};Q=deque([S])
 while Q:
  S=Q.popleft()
  for g,ch in zip(gens,chars):
   x,sg=wedge(S,g);a=sg*ch*M[S]
   if x in M:assert M[x]==a
   else:M[x]=a;Q.append(x)
 return M
seen=set();orbs=[];incomp=[]
for S in old:
 if S in seen:continue
 O=orbit(S);assert not set(O)&seen;seen.update(O)
 m=len(set(O)&oset)
 if m!=len(O):incomp.append((len(O),m,len(set(S)-set(ref))))
 orbs.append(O)
assert len(orbs)==192 and len(seen)==12123 and len(seen-oset)==122
assert sorted(incomp)==[(24,12,2),(48,10,2),(48,24,2),(96,48,2)]
print("independent group closure",len(orbs),len(seen),sorted(incomp),flush=True)
# Rep and amplitudes supplied from exact author frozen input via parsing constants only.
newO=[];allnew=set()
for S in REPS:
 O=orbit(tuple(S));assert len(O)==96 and not set(O)&seen and not set(O)&allnew;allnew.update(O);newO.append(O)
assert len(allnew)==768
# Verify exact same eight support groups as earlier best.
assert [tuple(x)for x in REPS]==[tuple(PREVREPS[i-1])for i in PREVSET["ix"]]
def tie_even(n,d):
 q,r=divmod(n,d)
 return q if 2*r<d or(2*r==d and q%2==0)else q+1
states={}
for t,oldmap in oldmaps.items():
 B={}
 for O in orbs:
  numerator=sum(ph*oldmap.get(x,0)for x,ph in O.items())
  coef=tie_even(numerator,len(O));assert coef==round(F(numerator,len(O)))
  B.update({x:coef*ph for x,ph in O.items()})
 states[t+"base"]=B.copy()
 states[t+"truncated"]={x:B[x]for x in old}
 states[t+"original"]=oldmap
 for O,w in zip(newO,AMPS[t]):B.update({x:w*ph for x,ph in O.items()})
 states[t+"projected"]=B
 for name,count in [("base",12123),("truncated",12001),("projected",12891)]:
  S=states[t+name];assert len(S)==count
  # Match literal complete author vector, not only aggregates.
  ns={"__name__":"author"}
  sys.argv=["driver",t,"independent_sc",name]
  exec(AUTHOR_PREFIX,ns);assert S==ns["B"]
  if name!="truncated":
   for x,w in S.items():
    for g,ch in zip(gens,chars):
     y,sg=wedge(x,g);assert y in S and S[y]==w*sg*ch
 # reconstruct previous orbit-first best original old vector + same support, not symmetry-restored
 P0=oldmap.copy()
 for O,w in zip(newO,PREVAMPS[t]):P0.update({x:w*ph for x,ph in O.items()})
 states[t+"priorbest"]=P0
print("all six exact vectors match frozen author; character every generator on full base/projected",flush=True)
# Independent full shell contraction across union of all 10 states. Pair screening vectorized bitcount, values exact arbitrary Python ints.
All=sorted(seen|allnew);assert len(All)==12891
for S in All:
 assert len(S)==54 and S==tuple(sorted(set(S))) and all(0<=i<2*K for i in S)
 assert sum(orbitals[i][0]for i in S)==27 and not any(sum(orbitals[i][1][j]for i in S)for j in range(3))
names=list(states)
W=[tuple(states[k].get(S,0)for k in names)for S in All]
Bmask=np.array([[((sum(1<<i for i in S))>>(64*k))&((1<<64)-1)for k in range(8)]for S in All],dtype=np.uint64)
qn=[[sum((a-b)**2 for a,b in zip(orbitals[i][1],orbitals[j][1]))for j in range(2*K)]for i in range(2*K)]
kn=[sum(x*x for x in p)for s,p in orbitals];spin=[s for s,p in orbitals]
Z=[0]*len(names);T=Z.copy();V=[Counter()for k in names]
# exact per-determinant shell histogram, use all diagonal terms independently.
for S,ww in zip(All,W):
 ksum=sum(kn[i]for i in S)
 ex=Counter(qn[i][j]for i,j in combinations(S,2)if spin[i]==spin[j])
 for k,w in enumerate(ww):
  if not w:continue
  a=w*w;Z[k]+=a;T[k]+=a*ksum
  for m,c in ex.items():V[k][m]-=a*c
print("full diagonal done",flush=True)
# All old-old and all added contractions evaluated by same independent double-transfer wedge.
count=0;ts=time.monotonic()
for j in range(len(All)):
 if not j:continue
 xor=Bmask[:j]^Bmask[j]
 candidates=np.flatnonzero(np.sum(np.bitwise_count(xor),axis=1)==4)
 if len(candidates)==0:continue
 e=All[j];ee=set(e);ww=W[j]
 for it in candidates:
  i=int(it);d=All[i];dd=set(d);p,q=sorted(dd-ee);a,b=sorted(ee-dd)
  if any(orbitals[p][1][k]+orbitals[q][1][k]!=orbitals[a][1][k]+orbitals[b][1][k]for k in range(3)):continue
  m=qn[a][p]if spin[a]==spin[p]and spin[b]==spin[q]else 0
  r=qn[a][q]if spin[a]==spin[q]and spin[b]==spin[p]else 0
  if m==r:continue
  y=list(d);sg=1
  for x in (p,q):
   u=bisect_left(y,x);assert y[u]==x;sg*=(-1)**u;y.pop(u)
  for x in (b,a):
   u=bisect_left(y,x);sg*=(-1)**u;y.insert(u,x)
  assert tuple(y)==e
  count+=1
  for k,(v,w)in enumerate(zip(W[i],ww)):
   coef=2*v*w*sg
   if m:V[k][m]+=coef
   if r:V[k][r]-=coef
print("full pair independent exact transitions",count,"seconds",time.monotonic()-ts,flush=True)
# directed interval, alternate Machin + exact cube root as prior independent checker.
def atan(x,n):
 p=sum((-1)**j*x**(2*j+1)/(2*j+1)for j in range(n));return p,p+x**(2*n+1)/(2*n+1)
l,h=atan(F(1,5),48);a,b=atan(F(1,239),24);pi=(16*l-4*b,16*h-4*a)
def cb(x):
 S=10**42;l=0;h=S
 while F(h,S)**3<=x:h*=2
 while h-l>1:
  m=(h+l)//2
  if F(m,S)**3<=x:l=m
  else:h=m
 return F(l,S),F(h,S)
def quotient(a,b):
 z=[x/y for x in a for y in b];return min(z),max(z)
def interval(key,z,t,v):
 rs=F(1,2)if key.startswith("05")else F(1)
 L=(rs*cb(4*pi[0]*N/3)[0],rs*cb(4*pi[1]*N/3)[1])
 k=(2*pi[0]**2*F(t,z)/L[1]**2,2*pi[1]**2*F(t,z)/L[0]**2)
 w=sum(F(x,z*m)for m,x in v.items()if x)
 iv=quotient((w,w),(pi[0]*L[0],pi[1]*L[1]));se=quotient((F("-2.837297480"),F("-2.837297479")),(2*L[0],2*L[1]))
 return tuple((k[i]+iv[i])/N+se[i]for i in (0,1))
R={}
for j,key in enumerate(names):
 z,t=Z[j],T[j];v={str(m):str(x)for m,x in V[j].items()if x};R[key]=interval(key,z,t,V[j])
 E=EXPECTED[key];assert z==int(E["Z"])and t==int(E["T"])and v==E["V"]
 lo,hi=R[key];assert F(E["lower"])<=lo<=hi<=F(E["upper"])
 print(key,"full Z/T/V PASS",float(lo),float(hi),flush=True)
for t in ("1","05"):
 assert R[t+"truncated"][0]>R[t+"original"][1] and R[t+"base"][1]<R[t+"original"][0] and R[t+"projected"][1]<R[t+"priorbest"][0]
 print(t,"base gain",float(R[t+"original"][0]-R[t+"base"][1]),"truncated loss",float(R[t+"truncated"][0]-R[t+"original"][1]),"repair combined gain",float(R[t+"priorbest"][0]-R[t+"projected"][1]),flush=True)
