from collections import Counter
from itertools import product,combinations
import numpy as np
import json
z,triples,lam=read_seed()
sparse,coords,offsets,labels=make_map(triples)
assert len(labels)==42828
# Exact finite geometry for each source form; no small-torus inference.
Ls=[24,48,72,96]
def mod(p,L):return tuple(x%L for x in p)
def shiftp(p,d):return tuple(a+b for a,b in zip(p,d))
# All ordinary/reflection word support, both source and targets, already in 22x22 patch.
for g,source,targets,signs in pencils():
 assert len(source)==len(signs[0])
 for a in g:
  P=[divmod(i,22)for i in a[1:]]
  assert all(0<=x<=21 and 0<=y<=21 for x,y in P) and len(P)==len(set(P))
 # reflected forms sign verified previously; new finite geometry exact.
 for L in Ls:
  if g:
   assert len({mod(divmod(i,22),L)for a in g for i in a[1:]})==len({i for a in g for i in a[1:]})
# Stationarity: translated triple interior and all incident bonds within patch.
for a in triples:
 x0,y0=map(min,zip(*a));P=[(x-x0+1,y-y0+1)for x,y in a]
 assert len(set(P))==3 and all(1<=x<=20 and 1<=y<=20 for x,y in P)
 B={tuple(sorted((p,shiftp(p,d))))for p in P for d in [(1,0),(-1,0),(0,1),(0,-1)]}
 U=set(p for e in B for p in e)
 assert all(0<=x<=21 and 0<=y<=21 for x,y in U)
 for L in Ls:
  Q={mod(p,L)for p in P}
  T={tuple(sorted((p,mod(shiftp(p,d),L))))for p in Q for d in [(1,0),(-1,0),(0,1),(0,-1)]}
  assert {tuple(sorted(mod(p,L)for p in e))for e in B}==T
# For every local operator pair, enumerate all shifts at which its inner double
# commutator support meets translated outer support. Finite torus has exactly
# the same residues, no collision across different infinite shifts.
maxspan=0;kernel_pairs=0;maxshift=0
for names,momenta in ENERGY:
 ops=[o for name in names.split("+")for o in operators(name)]
 for b,Ob in enumerate(ops):
  K=hamiltonian_near(support(Ob));Cb=pcomm(K,Ob);B=support(Cb);Ksites=support(K)|support(Ob)
  for a,Oa in enumerate(ops):
   A=support(Oa)
   shifts={(u[0]-v[0],u[1]-v[1])for u in B for v in A}
   if not shifts:continue
   kernel_pairs+=1
   for L in Ls:
    ds={mod(d,L)for d in shifts}
    assert len(ds)==len(shifts)
    assert ds=={mod((u[0]-v[0],u[1]-v[1]),L)for u in B for v in A}
    for d in shifts:
     P=B|{shiftp(p,d)for p in A}|Ksites
     assert len(P)==len({mod(p,L)for p in P})
     span=max(max(p[i]for p in P)-min(p[i]for p in P)for i in range(2))
     assert span<L-1;maxspan=max(maxspan,span)
     maxshift=max(maxshift,*map(abs,d))
 # exact waves: independent finite residue correlation counts; each n divides L.
 for q0,q1,n in momenta:
  ws=waves(n)
  for L in Ls:
   assert L%n==0
   C=Counter((q0*x+q1*y)%n for x,y in product(range(L),repeat=2));assert len(C)==n and set(C.values())=={L*L//n}
   for wa,wb in product(ws,repeat=2):
    for h in range(n):
     a=sum(C[j]*wa[(j+h)%n]*wb[j]for j in range(n))
     b=(L*L//n)*sum(wa[(j+h)%n]*wb[j]for j in range(n))
     assert a==b
print("FINITE GEOMETRY PASS",len(triples),"stationary triples",kernel_pairs,"wave operator pairs",maxspan,"max support span",maxshift,"max shift",flush=True)
# Every residual matching key is packed into up to 3 pairs, stride44 and 10-bit fields.
def decode(k):
 u=[]
 while k:u.append(k&1023);k>>=10
 u.append(0);u.reverse()
 assert len(u)%2==0 and 2<=len(u)<=6 and len(set(u))==len(u)
 P=[]
 for p in u:
  x,y=divmod(p,44)
  if y>21:x+=1;y-=44
  assert -21<=y<=21
  P.append((x,y))
 return tuple(P)
words=[decode(int(k))for k in labels[2:]]
assert all(max(x for x,y in P)-min(x for x,y in P)<=21 and max(y for x,y in P)-min(y for x,y in P)<=21 for P in words)
shapes=Counter(tuple(sorted(P))for P in words)
print("MATCHINGS",len(words),"distinct supports",len(shapes),flush=True)
# Exact torus point-set intersections. A translation d with overlap exactly one
# permits independent proper axis rotations along the path to anticommute
# each adjacent pair. Nonadjacent disjointness ensures only path edges.
# Test maximum *even* path length 2,4,6,8,10,12,14,16, up to explicit cap16.
# Also record no-wrap lifted same pattern: modulo overlaps exactly match infinite
# supports along the selected path; never infer from length alone.
def bestpath(P,L):
 P=set(P);Q={mod(p,L)for p in P};C=Counter(mod((a[0]-b[0],a[1]-b[1]),L)for a in Q for b in Q)
 cand=[d for d,n in C.items()if n==1 and d!=(0,0)]
 best=0
 for d in cand:
  # choose centered lift; L even antipodal direction either valid lift.
  dd=tuple(x if x<=L//2 else x-L for x in d)
  # actual adjacent overlap must also be exactly one BEFORE reduction, so the
  # finite chain's overlaps agree with lifted lattice geometry.
  R={shiftp(p,dd)for p in P}
  if len(P&R)!=1:continue
  m=2
  for t in range(2,16):
   e=(d[0]*t%L,d[1]*t%L)
   if C.get(e,0)!=0:break
   dd2=(dd[0]*t,dd[1]*t)
   if P&{shiftp(p,dd2)for p in P}:break
   m=t+1
  best=max(best,m//2*2)
  if best==16:break
 return best
for L in Ls:
 hist=Counter();miss=[]
 for P,m in shapes.items():
  n=bestpath(P,L);hist[n]+=m
  if not n:miss.append(P)
 print("PATH HIST",L,sorted(hist.items()),"miss",len(miss),miss[:3],flush=True)
 # If no uniform anticommuting path, find direct finite-torus two-word
 # anticommuting pair via axis rotation (without requiring lifted no-wrap)
 # for all missing labels. This is separate exact torus quotient proof.
 if miss:
  missset=set(miss);failed=[]
  for P in words:
   if tuple(sorted(P))not in missset:continue
   Q={mod(p,L):i//2 for i,p in enumerate(P)}
   ok=False
   for a in Q:
    for b in Q:
     d=mod((a[0]-b[0],a[1]-b[1]),L)
     overlaps=[(Q[p],v)for q,v in Q.items()if (p:=mod(shiftp(q,d),L)) in Q]
     for perm in __import__('itertools').permutations(range(3)):
      if sum(x!=perm[y]for x,y in overlaps)%2:ok=True;break
     if ok:break
    if ok:break
   if not ok:failed.append(P)
  print("FINITE PAIR FALLBACK",L,"unresolved",len(failed),failed[:4],flush=True)
