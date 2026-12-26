from pathlib import Path
ns={"__name__":"author"}
exec(Path("verify.py").read_text(),ns)
AUTHOR_REFS=ns["refs"]
AUTHOR_C={g:ns["coeff"](g,v)for g,(v,fl)in ns["VEC"].items()}

from fractions import Fraction as F
from itertools import combinations,product,permutations
from collections import defaultdict,Counter
from math import lcm,comb
import hashlib,numpy as np
# Independent local ring induced graph (source embedding); construct exterior NN by actual lattice adjacency formula.
ring=[(0,0,0),(0,0,1),(1,0,0),(1,-1,1),(1,-1,0),(0,-1,1)]
def nbr(p):
 x,y,s=p
 return [(x+dx,y+dy,1-s)for dx,dy in ([(0,0),(-1,0),(0,-1)]if s==0 else[(0,0),(1,0),(0,1)])]
P=sorted(set(ring)|{p for u in ring for p in nbr(u)})
assert len(P)==12
V=[(3*x+s,3*y+s)for x,y,s in P]
I={p:i for i,p in enumerate(P)}
cycle=[I[p]for p in ring];tips=[]
for p in ring:
 t=[q for q in nbr(p)if q not in ring];assert len(t)==1;tips.append(I[t[0]])
assert len(set(tips+cycle))==12
local=[]
for shift in range(6):
 for dr in [-1,1]:
  m={}
  for i in range(6):
   j=(shift+dr*i)%6;m[cycle[i]]=cycle[j];m[tips[i]]=tips[j]
  local.append(tuple(m[i]for i in range(12)))
assert len(set(local))==12
# All integral isometries by images of unit basis: norm and norm sum fix Gram.
Q=lambda v:v[0]*v[0]+v[1]*v[1]+v[0]*v[1]
U=[v for v in product(range(-1,2),repeat=2)if Q(v)==1]
def M(u,v,p):return (u[0]*p[0]+v[0]*p[1],u[1]*p[0]+v[1]*p[1])
group=[]
for u,v in product(U,repeat=2):
 if Q(tuple(a+b for a,b in zip(u,v)))!=3:continue
 assert abs(u[0]*v[1]-u[1]*v[0])==1
 for t in [(0,0),(1,1)]:
  p=M(u,v,(1,1));q=tuple((a+b)%3 for a,b in zip(p,t))
  if {q,t}=={(0,0),(1,1)}:group.append((u,v,t))
assert len(group)==12
def transform(g,p):
 u,v,t=g;return tuple(a+b for a,b in zip(M(u,v,p),t))
def can(m):
 ans=[]
 for g in group:
  a=[tuple(sorted(transform(g,V[i])for i in pair))for pair in m];pivot=min(x for pair in a for x in pair);tx,ty=(pivot[0]//3)*3,(pivot[1]//3)*3
  ans.append(tuple(sorted(tuple((x-tx,y-ty)for x,y in q)for q in a)))
 return min(ans)
def localorbit(m):return tuple(sorted({tuple(sorted(tuple(sorted((g[i],g[j])))for i,j in m))for g in local}))
pairs=list(combinations(range(12),2))
def refs_build(Ms):
 rem=set(Ms);families=defaultdict(list)
 while rem:
  seed=min(rem);orb=localorbit(seed);assert set(orb)<=rem and len({can(m)for m in orb})==1
  rem-=set(orb);families[can(seed)].append(orb)
 return [(o[0],b)for o in families.values()for b in o[1:]]
refs=refs_build([(x,)for x in pairs])+refs_build([tuple(sorted((e,f)))for e,f in combinations(pairs,2)if not set(e)&set(f)])
assert len(refs)==13 and sum(len(a[0])==2 for a,b in refs)==10
# Actual local orbit representatives independent written graph, same deterministic ordering.
assert [(tuple(a),tuple(b))for a,b in refs]==[(tuple(a),tuple(b))for a,b in AUTHOR_REFS]
def q(C):return Q(tuple(a-b for a,b in zip(*C)))
def coeff(g,v):
 C=defaultdict(F)
 for sh,weight in ((3,F(1,8)),(9,g/6)):
  ee=[p for p in pairs if Q(tuple(a-b for a,b in zip(V[p[0]],V[p[1]])))==sh]
  assert len(ee)==(12 if sh==3 else 18)
  for e in ee:C[(e,)]+=weight
 for c,(a,b)in zip(v,refs):
  assert all(can(m)==can(a[0])for m in a+b)
  for m in a:C[m]-=F(c,10**6*len(a))
  for m in b:C[m]+=F(c,10**6*len(b))
 return {m:w for m,w in C.items()if w}
# Independent torus: orbital permutation closure and literal all13 gauge zeros separately.
def finite(L):
 n=2*L*L;sites=[(3*x+s,3*y+s)for x,y,s in product(range(L),range(L),range(2))];idx={p:i for i,p in enumerate(sites)}
 mats=[]
 for g in group:
  for x,y in product(range(L),repeat=2):
   im=tuple(idx[((a+3*x)%(3*L),(b+3*y)%(3*L))]for a,b in [transform(g,p)for p in sites]);assert len(set(im))==n
   mats.append(im)
 assert len(set(mats))==12*L*L
 # independently assess covariance with all actual lattice NN and NNN using index displacement. 
 def point(x,y,s):return idx[((3*x+s)%(3*L),(3*y+s)%(3*L))]
 E1={tuple(sorted((point(x,y,0),point(x+dx,y+dy,1))))for x,y in product(range(L),repeat=2)for dx,dy in[(0,0),(-1,0),(0,-1)]}
 E2={tuple(sorted((point(x,y,s),point(x+dx,y+dy,s))))for x,y,s in product(range(L),range(L),range(2))for dx,dy in[(1,0),(0,1),(1,-1)]}
 assert len(E1)==3*L*L and len(E2)==6*L*L and not E1&E2
 # complete orbit of one bond each, every map preserves both complete bond sets (explicit uniform).
 for g in mats:
  assert {tuple(sorted((g[i],g[j])))for i,j in E1}==E1
  assert {tuple(sorted((g[i],g[j])))for i,j in E2}==E2
 # group closure via composition with one-step translation generators and all dozen linear-affine maps at origin
 mset=set(mats)
 for g in mats:
  for j in [0,1,L]+list(range(0,len(mats),L*L)):
   h=mats[j];assert tuple(g[i]for i in h)in mset
 seed=[point(x,y,s)for x,y,s in P]
 assert len(set(seed))==12
 folded=[]
 for m in refs:
  accum=[]
  for orbit in m:
   c=Counter()
   for g in mats:
    for motif in orbit:
     e=tuple(sorted(tuple(sorted((g[seed[i]],g[seed[j]])))for i,j in motif))
     assert len(set(i for pair in e for i in pair))==2*len(e)
     c[e]+=1
   accum.append((c,len(orbit)))
  (a,al),(b,bl)=accum
  assert {k:v*bl for k,v in a.items()}=={k:v*al for k,v in b.items()}
  folded.append(len(a))
 # full base separately, counts each NN=|G|*(1/8)*12/|E1|, etc.
 for sh,base,E in [(3,F(1,8),E1),(9,F(1,6),E2)]:
  localpairs=[p for p in pairs if Q(tuple(a-b for a,b in zip(V[p[0]],V[p[1]])))==sh]
  acc=Counter(tuple(sorted((g[seed[i]],g[seed[j]])))for g in mats for i,j in localpairs)
  assert set(acc)==E and all(F(v)*base==F(len(mats),n)for v in acc.values())
 print("independent torus",L,"group",len(mats),"base bonds",len(E1),len(E2),"individual gauge support",folded)
for L in [7,8]:finite(L)
# Reconstruct entire 924-spin balanced magnetic sector using reverse basis, 4 S.S=2 swap - I, disjoint word expansion.
def verify(g,vec,floor,expected):
 C=coeff(g,vec);assert C==AUTHOR_C[g];assert len(C)==237
 D=lcm(floor.denominator,*[(w/4**len(m)).denominator for m,w in C.items()]);assert D==192000000
 ss=list(reversed([sum(1<<i for i in c)for c in combinations(range(12),6)]));ix={b:i for i,b in enumerate(ss)}
 n=len(ss);assert n==924
 A=np.zeros((n,n),dtype=np.int64)
 for m,w in C.items():
  x=w*D/4**len(m);assert x.denominator==1
  # expand disjoint factors in signed subsets of swap actions, not source diagonal/exchange branch
  for bits in product([0,1],repeat=len(m)):
   c=int(x)*2**sum(bits)*(-1)**(len(m)-sum(bits))
   for j,s in enumerate(ss):
    y=s
    for flag,(a,b) in zip(bits,m):
     if flag and ((y>>a)^(y>>b))&1:y^=(1<<a)|(1<<b)
    A[ix[y],j]+=c
 A[np.diag_indices(n)]-=int(floor*D)
 assert np.array_equal(A,A.T)
 assert hashlib.sha256(A[::-1,::-1].astype("<i8").tobytes()).hexdigest()==expected
 # independent alternative integer Gram proposal and exact complete residual; float proposes only.
 R=1<<15;shift=D//180000
 L=np.rint(np.linalg.cholesky(A.astype(float)-shift*np.eye(n))*R);assert np.isfinite(L).all()and np.abs(L).max()<2**30
 L=L.astype(np.int64);nr=[sum(int(x)**2 for x in row)for row in L]
 mx=int(np.abs(A).max())*R**2
 assert max(nr)<2**61 and mx<2**61
 E=A*R**2-L@L.T;assert np.array_equal(E,E.T)
 # independent Python-int exact absolute row sums (no signed-int accumulation overflow).
 margin=min(int(E[i,i])-sum(abs(int(E[i,j]))for j in range(n)if j!=i)for i in range(n))
 assert margin>0
 print("independent exact PSD",g,floor,"matrix hash",expected,"row square",max(nr),"R",R,"shift",shift,"margin",margin)
verify(F(1,4),[164309,54750,477017,135632,663369,147741,417869,548085,215879,-388827,12640,196240,414417],F("-0.45594"),"005132ba22db8c120afc7902736b6e6fd71fca637c1ddf51114269eb390869df")
verify(F(3,10),[192310,122999,490835,231631,571729,397579,67047,-236667,-89313,-283260,28391,155335,-113655],F("-0.44636"),"ff701004879872069814dbebad62b639b93cba90f5ce2bd037b18681ce856065")
