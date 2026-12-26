import json,sys,numpy as np
from itertools import product,combinations
from fractions import Fraction as F
from collections import Counter
from math import comb
from scipy.sparse import coo_matrix
P,B,E=(json.load(open(x))for x in sys.argv[1:4])
# P certified cases, B literal common gauges from byte-identical prior generator, E expected transfer.
base=B['base'];common=B['common']
assert len(common)==25
shapes=[(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)]
def key(t,at):
 c,op,i,j,ss=t
 return (op,tuple(sorted([at[i],at[j]])),tuple(sorted(at[k]for k in ss)))
def map_terms(terms,at):
 out=Counter()
 for t in terms:
  if all(k in at for k in [t[2],t[3],*t[4]]):out[key(t,at)]+=t[0]
 return {k:v for k,v in out.items()if v}
def perm_shape(a,b,flipx,flipy,trans=False):
 out={}
 for i,j in product(range(a),range(b)):
  u,v=(a-1-i if flipx else i,b-1-j if flipy else j)
  if trans:u,v=v,u
  out[3*i+j]=3*u+v
 return out
def rectper(a,b):
 return [perm_shape(a,b,x,y,z)for x,y,z in product([0,1],[0,1],range(2 if a==b else 1))]
for n,t in [('base',base)]+common:
 for p in rectper(3,3):
  assert map_terms(t,p)==map_terms(t,{i:i for i in range(9)})
def extra(c):return [(n,{tuple(map(int,k.strip('()').split(','))):v for k,v in T.items()})for n,T in c['extra']]
for C in P:
 for n,Z in extra(C):
  assert set(Z)==set(shapes)
  for (a,b),t in Z.items():
   at={3*i+j:3*i+j for i,j in product(range(a),range(b))}
   assert all(len(set(x[4]))==len(x[4]) and x[2] in at and x[3] in at and all(k in at for k in x[4])for x in t)
   for p in rectper(a,b):assert map_terms(t,p)==map_terms(t,at)
def clipped(L,M):
 # enumerate all center sites in physical rectangle padded one layer; same placements as top-left −2...L−1
 for x,y in product(range(-1,L+1),range(-1,M+1)):
  old={3*(i+1)+j+1:(x+i,y+j)for i,j in product([-1,0,1],repeat=2)if 0<=x+i<L and 0<=y+j<M}
  rows=sorted({p[0]for p in old.values()});cols=sorted({p[1]for p in old.values()})
  if len(rows)<=len(cols):
   a,b=len(rows),len(cols);new={3*i+j:(r,c)for i,r in enumerate(rows)for j,c in enumerate(cols)}
  else:
   a,b=len(cols),len(rows);new={3*i+j:(r,c)for i,c in enumerate(cols)for j,r in enumerate(rows)}
  assert set(old.values())==set(new.values());yield old,new,(a,b)
def geom(C,L,M):
 bc=Counter();hc=Counter();cc=Counter();g=[Counter()for _ in common];ex=extra(C);f=[Counter()for _ in ex]
 for old,new,shape in clipped(L,M):
  bc.update(map_terms(base,old));hc.update(old.values());cc[shape]+=1
  for z,(n,t)in zip(g,common):z.update(map_terms(t,old))
  for z,(n,t)in zip(f,ex):z.update(map_terms(t[shape],new))
 sites=list(product(range(L),range(M)));bonds=[(x,y)for x,y in combinations(sites,2)if sum(abs(a-b)for a,b in zip(x,y))==1]
 assert len(bonds)==2*L*M-L-M and bc==Counter({(op,e,()):6 for e in bonds for op in ['K','X']}) and hc==Counter({p:9 for p in sites})
 assert all(not any(z.values())for z in g)
 return not any(any(z.values())for z in f),cc

from sympy import Matrix
for idx,C in enumerate(P):
 L,M=C['Lx'],C['Ly'];allv=list(product(range(L),range(M)));alle=[(i,j)for i,j in combinations(allv,2)if sum(abs(a-b)for a,b in zip(i,j))==1]
 for op in ['H','K']:
  cols=[]
  for a,b in shapes:
   act=tuple(3*i+j for i,j in product(range(a),range(b)))
   remaining={(i,i)for i in act}if op=='H'else {(i,j)for i,j in combinations(act,2)if sum(abs(x-y)for x,y in zip(divmod(i,3),divmod(j,3)))==1}
   while remaining:
    seed=min(remaining);orb={tuple(sorted((p[seed[0]],p[seed[1]])))for p in rectper(a,b)};assert orb<=remaining;remaining-=orb
    cols.append(((a,b),orb))
  mat=[]
  for shape,orb in cols:
   counts=Counter()
   for old,new,z in clipped(L,M):
    if z!=shape:continue
    for i,j in orb:counts[tuple(sorted((new[i],new[j])))]+=1
   targets=[(p,p)for p in allv]if op=='H'else alle
   mat.append([counts[p]for p in targets])
  rank=Matrix(mat).rank()
  assert len(cols)==(10 if op=='H'else 8)
  assert rank==([5,6,3]if op=='H'else [6,6,4])[idx]
  # Validate represented directions, exact independence and dimension for each scalar operator.
  for o in (['H']if op=='H'else ['K','X','HH']):
   vectors=[]
   for n,T in extra(C):
    if not n.startswith('clip'+o) or (o=='H' and n.startswith('clipHH')):continue
    vals=[]
    for shape,orb in cols:
     z=Counter()
     for g,op0,i,j,k in T[shape]:assert op0==o and not k;z[tuple(sorted((i,j)))]+=g
     v={z[e]for e in orb};assert len(v)==1;vals.append(v.pop())
    vectors.append(vals)
   assert len(vectors)==len(cols)-rank and Matrix(vectors).rank()==len(vectors)
   assert Matrix(mat).T*Matrix(vectors).T==Matrix.zeros(len(mat[0]),len(vectors))
  print('rank and kernel span',idx,op,len(cols),rank,flush=True)
