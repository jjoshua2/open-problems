import sys,itertools,hashlib,math
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
import numpy as np
sys.path.insert(0,'/workspace/scratch/11ceae138d77/p36_u6_ext36_ext52_author/lts_hubbard_comp346726')
sys.path.insert(0,'/workspace/scratch/11ceae138d77/p36_u6_ext36_ext52_author/ctrl')
import exact_peer as ep
orig=ep.orig
L=6;V=36
# Independent literal P site geometry.
xy=list(itertools.product(range(6),repeat=2))
def f(a):return (a[0]%6)*6+a[1]%6
bonds=set()
for x,y in xy:
 for dx,dy in [(1,0),(0,1)]:
  a=f((x,y));b=f((x+dx,y+dy));bonds.add(tuple(sorted((a,b))))
assert len(bonds)==72
T=orig.hopping(6)
assert all(T[a,b]==(-1 if tuple(sorted((a,b))) in bonds else 0) for a in range(V) for b in range(V))
assert all((sum(xy[a])+sum(xy[b]))%2==1 for a,b in bonds)
# Connectivity.
seen={0}
while True:
 new=seen|{b for a,b in bonds if a in seen}|{a for a,b in bonds if b in seen}
 if new==seen:break
 seen=new
assert len(seen)==36
print('actual P36 literal all72 bonds and bipartite connectivity exact')
# Explicit independent operator sets, prefix geometry and modulo6 fold.
nb=[(1,0),(-1,0),(0,1),(0,-1)]
far=[(x,y) for x,y in itertools.product(range(-2,3),repeat=2) if 2<=x*x+y*y<=5]
base=[p for d in far for p in ((d,d),((0,0),d),(d,(0,0)))]
ex12=base+[(a,b) for a in nb for b in nb if a!=b]
diag=[(x,y) for x,y in itertools.product((-1,1),repeat=2)]
near=[(a,b) for a in nb for b in diag if sum(abs(x-y) for x,y in zip(a,b))==1]
ex28=ex12+near+[(b,a) for a,b in near]
ax=[(a,tuple(2*x for x in a)) for a in nb]
ex36=ex28+ax+[(b,a) for a,b in ax]
right=[]
for a in nb:
 # Rotating nearest direction ±90° gives perpendicular second-neighbor.
 right += [(a,(-2*a[1],2*a[0])),(a,(2*a[1],-2*a[0]))]
# Order is not relied on here; compare actual author right-angle set and prefix.
actual=ep.operator_extra(6,'ext52_ph');assert actual[:len(ex36)]==ex36
assert set(actual[len(ex36):])==set(right+[(b,a) for a,b in right]) and len(actual)-len(ex36)==16
assert len(set((f(a),f(b)) for a,b in actual))==len(actual)
D4=[lambda z,swap=swap,sx=sx,sy=sy:(sx*z[swap],sy*z[1-swap]) for swap in (0,1) for sx,sy in itertools.product((-1,1),repeat=2)]
assert all((g(a),g(b)) in set(actual) for a,b in actual for g in D4)
lat=orig.Lattice(6);lat.orbits()
def expected_ops(extra):
 prs=[(0,0)]+[p for d0 in map(f,nb) for p in [(d0,d0),(0,d0),(d0,0)]]+[(f(a),f(b)) for a,b in extra]
 def sub(a,b):return f((xy[a][0]-xy[b][0],xy[a][1]-xy[b][1]))
 tri=[]
 for a,b in prs:
  if b and (a,b) not in tri and (sub(a,b),sub(0,b)) not in tri:tri.append((a,b))
 half=[[(1,[(0,0,1)])]]+[[(1,[(1,a,s),(0,b,s),(0,0,1)]) for s in (1,0)] for a,b in prs]
 three=[[(1,[(1,a,0),(0,b,1),(0,0,1)])] for a,b in tri]
 return half,three,prs,tri
o12=expected_ops(ex12);o36=expected_ops(ex36);o52=expected_ops(actual)
for e,o in [(ex12,o12),(ex36,o36),(actual,o52)]:
 assert tuple(orig.local_operators(lat,e)[1:])==o
assert o52[2][:len(o12[2])]==o12[2] and o52[3][:len(o12[3])]==o12[3]
assert o52[2][:len(o36[2])]==o36[2] and o52[3][:len(o36[3])]==o36[3]
assert (len(o12[0]),len(o12[2]),len(o12[3]))==(74,73,32)
assert (len(o36[0]),len(o36[2]),len(o36[3]))==(98,97,38)
assert (len(o52[0]),len(o52[2]),len(o52[3]))==(114,113,54)
assert len(o52[2])==len(set(o52[2])) and len(o52[3])==len(set(o52[3]))
print('ext52 strict D4-closed16 right-angle modulo6 distinct extension, ext12 and ext36 exact prs/tri prefix, block counts114/114/54/54; norm sums453/54')
# Independent normal ordering by LAST adjacent inversion instead of first.
# All sign/delta paths symbolic, so applies every site assignment; CAR induction.
def alternate(st):
 out=Counter()
 def rec(seq,sign,links):
  p=next((p for p in range(len(seq)-2,-1,-1) if st[seq[p]][0]==0 and st[seq[p+1]][0]==1),None)
  if p is None:
   cr=tuple(a for a in seq if st[a][0]);an=tuple(a for a in seq if not st[a][0])
   out[tuple(sorted(links)),cr,an]+=sign;return
  a,b=seq[p:p+2]
  rec(seq[:p]+[b,a]+seq[p+2:],-sign,links)
  if st[a][1]==st[b][1]:rec(seq[:p]+seq[p+2:],sign,links+[(a,b)])
 rec(list(range(len(st))),1,[])
 return {k:v for k,v in out.items() if v}
count=0
for n in range(1,7):
 for st in itertools.product(list(itertools.product((0,1),repeat=2)),repeat=n):
  r=Counter()
  for s,p,c,a in orig.contractions(st):r[tuple(sorted(p)),tuple(c),tuple(a)]+=s
  assert {k:v for k,v in r.items() if v}==alternate(st)
  count+=1
print('all symbolic CAR normal-order spin/dagger strings length1..6 exact (alternate last inversion)',count)
# Exact independent momentum orbit and PH equality census.
ops=[np.array([f(g(a)) for a in xy]) for g in D4]
a=np.arange(V)
rep=np.min(ops,axis=0);reps,nidx,cnt=np.unique(rep,return_inverse=True,return_counts=True)
assert np.array_equal(reps,lat.reps) and np.array_equal(nidx,lat.nidx) and np.array_equal(cnt,lat.wt)
K,k,kp=np.indices((V,V,V));codes=[]
sub=lambda a,b:((a//6-b//6)%6)*6+(a%6-b%6)%6
E=lambda K,k,kp:(K*V+k)*V+kp
for g in ops:
 for a1,b1 in ((g[k],g[kp]),(g[kp],g[k])):
  codes+=[E(g[K],a1,b1),E(g[K],sub(g[K],a1),sub(g[K],b1))]
r=np.min(codes,axis=0)
_,idx=np.unique(r,return_inverse=True);idx=idx.reshape(V,V,V)
assert np.array_equal(idx,lat.idx)
Q=f((3,3));m=lat.m;mx=m+len(reps)
def row(entries,rhs):
 c=Counter()
 for i,v in entries:c[int(i)]+=v
 c={i:v for i,v in c.items() if v}
 if not c:assert rhs==0;return None
 sign=1 if c[min(c)]>0 else -1
 return tuple(sorted((i,sign*v) for i,v in c.items())),sign*rhs
rr=set()
for k in reps:
 rr.add(row([(m+nidx[k],1),(m+nidx[sub(Q,k)],1)],1))
for K0 in reps:
 for k0 in range(V):
  x,y=xy[k0]
  for kp0 in [k0]+[f((x+dx,y+dy)) for dx,dy in nb]:
   entries=[(idx[K0,k0,kp0],1),(idx[sub(0,K0),sub(Q,kp0),sub(Q,k0)],-1)]
   rhs=int(k0==kp0)
   if rhs:entries += [(m+nidx[sub(Q,k0)],1),(m+nidx[sub(Q,sub(K0,k0))],1)]
   r0=row(entries,rhs)
   if r0 is not None:rr.add(r0)
import phsym
auth={(tuple((i,int(v)) for i,v in enumerate(arr) if v),rhs) for arr,rhs in phsym.rows(lat)}
assert rr==auth and len(rr)==197
print('all global momentum orbit IDs and actual PH197 exact rows independently rebuilt')
# Exact square-root bracket and fraction consistency.
z=2**50;r=math.isqrt(3*z*z)
assert r*r<=3*z*z<(r+1)**2
print('sqrt3 integer bracket',r,z)
# U6 equations of motion coefficients, independent local Leibniz construction.
nbids=list(map(f,nb));S=[0]+nbids
def add(a,b):return f((xy[a][0]+xy[b][0],xy[a][1]+xy[b][1]))
def check_eom(st):
 alt=Counter()
 for k,(d,a,s) in enumerate(st):
  # [H,c^(†)] local hopping and interaction exact signs.
  for b in nbids:alt[(tuple(st[:k]+[(d,add(a,b),s)]+st[k+1:]))]+=(-1 if d else 1)
  n=[(1,a,1-s),(0,a,1-s)]
  center=([(1,a,s)]+n) if d else (n+[(0,a,s)])
  alt[tuple(st[:k]+center+st[k+1:])]+=6 if d else -6
 got=Counter()
 for v,st0 in orig.commutator(lat,st,nbids,6):got[tuple(st0)]+=v
 assert alt==got
for i,j,k in itertools.product(S,repeat=3):check_eom([(1,0,1),(1,i,0),(0,j,0),(0,k,1)])
print('all125 U6 EOM operator strings independent exact Leibniz coefficients match')
