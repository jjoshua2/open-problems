from itertools import product,combinations
from collections import Counter,defaultdict,deque
from fractions import Fraction as F
from math import lcm
import json,hashlib,time
# Independently use weighted primitive-integer shells, order by kinetic then coordinate.
ks=sorted((p for p in product(range(-3,4),repeat=3) if 4*p[0]**2+4*p[1]**2+9*p[2]**2<=13),key=lambda p:(4*p[0]**2+4*p[1]**2+9*p[2]**2,p))
Q=lambda k:4*k[0]**2+4*k[1]**2+9*k[2]**2
K=len(ks);assert K==19
assert Counter(Q(p)for p in ks)=={0:1,4:4,8:4,9:2,13:8}
# all lower occupied and choose7 of8 final shell per species; any omission of lower costs >0
# first next shell is16, any |coordinate|>=4 beyond13
shell=[i for i,k in enumerate(ks)if Q(k)==13];c0=tuple(i for i in range(K)if i not in shell)
basis=[];coords={}
for a,b in product(shell,repeat=2):
  d=tuple(sorted(c0+tuple(i for i in shell if i!=a)))+tuple(K+i for i in sorted(c0+tuple(i for i in shell if i!=b)))
  assert len(d)==36 and sum(Q(ks[i%K])for i in d)==314
  basis.append(d);coords[d]=(a,b)
B=set(basis);assert len(B)==64
index={k:i for i,k in enumerate(ks)};orb={i:ks[i%K]for i in range(2*K)}
mom=lambda d:tuple(sum(orb[i][j] for i in d)for j in range(3))
blocks=defaultdict(list)
for d in basis:blocks[mom(d)].append(d)
assert Counter(map(len,blocks.values()))=={8:1,4:6,2:12,1:8}
# Literal unsymmetrized second-quantization sum, no pairwise XOR/direct-exchange shortcut.
# Ordered i,j occupied, transfer q=a-i nonzero and b=j-q. A^a A^b C_j C_i.
# 1/2 Coulomb factor handled after both ordered terms.
def act(o,i,dag):
 import bisect
 j=bisect.bisect_left(o,i);on=j<len(o) and o[j]==i
 if on==dag:return None
 w=o[:j]+((i,)+o[j:]if dag else o[j+1:])
 return w,(-1)**j
mat={}
for d in basis:
 terms=defaultdict(Counter)
 for i,j in product(d,repeat=2):
  if i==j:continue
  d1,s1=act(d,i,False);d2,s2=act(d1,j,False)
  for a in range(K*(i//K),K*(1+i//K)):
   q=tuple(x-y for x,y in zip(orb[a],orb[i]));m=Q(q)
   if not m:continue
   kb=tuple(x-y for x,y in zip(orb[j],q));ix=index.get(kb)
   if ix is None:continue
   b=ix+K*(j//K)
   rr=act(d2,b,True)
   if rr is None:continue
   d3,s3=rr;rr=act(d3,a,True)
   if rr is None:continue
   e,s4=rr
   if e not in B:continue
   assert mom(e)==mom(d)
   terms[e][m]+=s1*s2*s3*s4
 for e,v in terms.items():
  assert all(c%2==0 for c in v.values())
  mat[e,d]={m:c//2 for m,c in v.items()if c}
def V(a,b):return sum(F(c,m)for m,c in mat.get((a,b),{}).items())
assert all(mat.get((a,b),{})==mat.get((b,a),{})for a,b in product(B,repeat=2))
D0=V(basis[0],basis[0]);assert D0==F(-843416993,31724550) and all(V(d,d)==D0 for d in B)
print("full literal shell matrix",len(mat),"diag",D0,"blocks",Counter(map(len,blocks.values())))
# Signed point group generated independently (x/y swap, x-reflect, z-reflect, species swap).
def gen(f,swap=0):return tuple(index[f(orb[i])]+K*((i//K)^swap) for i in range(2*K))
gs=[gen(lambda q:(q[1],q[0],q[2])),gen(lambda q:(-q[0],q[1],q[2])),gen(lambda q:(q[0],q[1],-q[2])),gen(lambda q:q,1)]
def action(d,g):
 x=[g[i]for i in d];e=tuple(sorted(x));ix={i:j for j,i in enumerate(e)}
 p=[ix[i]for i in x];seen=set();nc=0
 for i in range(len(p)):
  if i in seen:continue
  nc+=1
  while i not in seen:seen.add(i);i=p[i]
 return e,(-1)**(len(p)-nc)
def group(ch):
 start=tuple(range(2*K));G={start:1};queue=deque([start])
 while queue:
  g=queue.popleft()
  for h,b in zip(gs,ch):
   j=tuple(h[i]for i in g);s=G[g]*(-1)**b
   if j in G:assert G[j]==s
   else:G[j]=s;queue.append(j)
 assert len(G)==32
 return G
P0=blocks[(0,0,0)];ref=P0[0];chars={};miss=0
for ch in product((0,1),repeat=4):
 G=group(ch);c={};ok=True
 for g,s in G.items():
  d,p=action(ref,g);z=s*p
  if d in c and c[d]!=z:ok=False;break
  c[d]=z
 if not ok:miss+=1;continue
 assert set(c)==set(P0) and sum(v*v for v in c.values())==8
 def guard(c):
  if set(c)!=set(P0):return False
  for d,z in c.items():
   for g,s in G.items():
    e,p=action(d,g)
    if c[e]!=z*s*p:return False
  return True
 assert guard(c)
 bad=c.copy();bad[ref]+=1;assert not guard(bad);del bad[ref];assert not guard(bad)
 assert not guard({ref:c[ref]})
 # independent row witness count all shell contributions, multiply8 once.
 full=Counter();row=Counter()
 for a,b in product(P0,repeat=2):
  for m,v in mat.get((a,b),{}).items():full[m]+=c[a]*c[b]*v
 for b in P0:
  for m,v in mat.get((ref,b),{}).items():row[m]+=c[ref]*c[b]*v
 assert all(full[m]==8*row[m]for m in set(full)|set(row))
 val=sum(F(v,8*m)for m,v in full.items());chars[ch]=(val,c)
 print("character",ch,"shift",val-D0)
assert miss==12 and len(chars)==4
best=min(chars,key=lambda c:chars[c][0]);lam,cv=chars[best];assert best==(1,0,1,1) and lam==F(-755035241,28199600)
assert all(sum(V(a,b)*cv[b]for b in P0)==lam*cv[a]for a in P0)
# All principal minors via independent integer Bareiss, common denominator positive.
def det(A):
 if len(A)==1:return A[0][0]
 A=[r[:]for r in A];sg=1;prev=1
 for i in range(len(A)-1):
  j=next((j for j in range(i,len(A))if A[j][i]),None)
  if j is None:return 0
  if j!=i:A[i],A[j]=A[j],A[i];sg=-sg
  piv=A[i][i]
  for j in range(i+1,len(A)):
   for k in range(i+1,len(A)):
    x=A[j][k]*piv-A[j][i]*A[i][k]
    assert x%prev==0;A[j][k]=x//prev
   A[j][i]=0
  prev=piv
 return sg*A[-1][-1]
total=zero=0
for P,D in blocks.items():
 M=[[V(a,b)-(lam if a==b else 0)for b in D]for a in D]
 L=lcm(*(v.denominator for r in M for v in r));A=[[int(v*L)for v in r]for r in M]
 for n in range(1,len(D)+1):
  for ij in combinations(range(len(D)),n):
   r=det([[A[i][j]for j in ij]for i in ij]);total+=1
   assert r>=0
   if not r:zero+=1;assert P==(0,0,0) and n==8
assert total==389 and zero==1
p=[[V(a,b)-(D0 if a==b else 0)for b in P0]for a in P0]
ev=[F(8339,20592),F(4531,20592),F(-3829,20592),F(-3893,20592),F(-101,1872),F(-101,1872),F(-133,1872),F(-133,1872)]
T=[[F(int(i==j))for j in range(8)]for i in range(8)]
for n in range(1,9):
 T=[[sum(T[i][k]*p[k][j]for k in range(8))for j in range(8)]for i in range(8)]
 assert sum(T[i][i]for i in range(8))==sum(v**n for v in ev)
print("PASS all389 exact nonnegative minors, only full P0 zero; 8 trace moments, saturating vector",lam,"all12 incompatible +12 deliberate bad character controls")
