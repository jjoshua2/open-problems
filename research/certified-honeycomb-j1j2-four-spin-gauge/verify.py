from itertools import combinations,product
from collections import defaultdict
import numpy as np
# literal integer triangular coordinates X=3x+s,Y=3y+s.
ring=[(0,0,0),(0,0,1),(1,0,0),(1,-1,1),(1,-1,0),(0,-1,1)]
def nn(a,b):
 x,y,s=a;i,j,t=b
 if s==t:return False
 if s:a,b=b,a;x,y,s=a;i,j,t=b
 return (i-x,j-y)in[(0,0),(-1,0),(0,-1)]
P=sorted(set(ring)|{b for a in ring for b in product(range(-2,3),range(-2,3),range(2))if nn(a,b)})
V=[(3*x+s,3*y+s)for x,y,s in P]
def norm(a,b):
 x,y=a[0]-b[0],a[1]-b[1];return x*x+y*y+x*y
def rotate(v):x,y=v;return -y,x+y
def dtrans(v,r,f):
 if f:v=v[::-1]
 for _ in range(r):v=rotate(v)
 return v
Rs=[]
for r,f in product(range(6),range(2)):
 for t in [(0,0),(1,1)]:
  a=dtrans((1,1),r,f);b=tuple((a[i]+t[i])%3 for i in range(2))
  if {t,b}=={(0,0),(1,1)}:Rs.append((r,f,t))
assert len(Rs)==12
def canon(m):
 # m consists of disjoint unordered pairs of site indices
 ans=[]
 for r,f,t in Rs:
  vv={i:tuple(a+b for a,b in zip(dtrans(V[i],r,f),t))for pair in m for i in pair}
  a=min(vv.values());a=(a[0]//3*3,a[1]//3*3)
  ans.append(tuple(sorted(tuple(sorted(tuple(x-y for x,y in zip(vv[i],a))for i in pair))for pair in m)))
 return min(ans)
autos=[]
for r,f,t in Rs:
 W=[tuple(a+b for a,b in zip(dtrans(v,r,f),t))for v in V]
 for u in V:
  delta=tuple(a-b for a,b in zip(u,W[0]))
  if any(a%3 for a in delta):continue
  w=[tuple(a+b for a,b in zip(v,delta))for v in W]
  if set(w)==set(V):autos.append(tuple(V.index(x)for x in w))
assert len(set(autos))==12
pairs=list(combinations(range(12),2))
def orbit(m):return {tuple(sorted(tuple(sorted((p[i],p[j])))for i,j in m))for p in autos}

from fractions import Fraction as F
from math import lcm,comb
from collections import defaultdict
import time,json
def grouping(M):
 orbits=[]
 while M:
  m=min(M);o=orbit(m);assert o<=M and len({canon(x)for x in o})==1;M-=o;orbits.append(sorted(o))
 G=defaultdict(list)
 for o in orbits:G[canon(o[0])].append(o)
 return G
E=set((e,)for e in pairs)
M={tuple(sorted((e,f)))for e,f in combinations(pairs,2)if not set(e)&set(f)}
refs=[]
for family in (grouping(E),grouping(M)):
 for k,oo in family.items():
  for o in oo[1:]:
   assert canon(o[0])==canon(oo[0][0]);refs.append((oo[0],o))
assert len(refs)==13 and sum(len(q[0][0])==2 for q in refs)==10
VEC={F(1,4):([164309,54750,477017,135632,663369,147741,417869,548085,215879,-388827,12640,196240,414417],F('-0.45594')),F(3,10):([192310,122999,490835,231631,571729,397579,67047,-236667,-89313,-283260,28391,155335,-113655],F('-0.44636'))}
def coeff(g,v):
 C=defaultdict(F)
 for q,total in [(3,F(3,2)),(9,3*g)]:
  es=[e for e in pairs if norm(V[e[0]],V[e[1]])==q]
  assert len(es)==(12 if q==3 else 18)
  for e in es:C[(e,)]+=total/len(es)
 for k,(a,b)in zip(v,refs):
  assert all(canon(m)==canon(a[0])for m in (*a,*b))
  for m in a:C[m]-=F(k,10**6*len(a))
  for m in b:C[m]+=F(k,10**6*len(b))
 # Every global motif orbit's total coefficient exactly equal to original Hamiltonian.
 check=defaultdict(F)
 for m,x in C.items():check[canon(m)]+=x
 keys=[canon((next(e for e in pairs if norm(V[e[0]],V[e[1]])==q),))for q in (3,9)]
 assert check[keys[0]]==F(3,2)and check[keys[1]]==3*g
 assert all(z==0 for k,z in check.items()if k not in keys)
 return {m:w for m,w in C.items()if w}
def finite(C,g,L):
 # Exact entire affine group sum, with finite torus wrap.
 den=lcm(*(w.denominator for w in C.values()))
 accum=defaultdict(int)
 for r,f,t in Rs:
  W=[tuple(a+b for a,b in zip(dtrans(v,r,f),t))for v in V]
  for x,y in product(range(L),repeat=2):
   im=[((a+3*x)%(3*L),(b+3*y)%(3*L))for a,b in W]
   assert len(set(im))==12
   for m,w in C.items():
    p=tuple(sorted(tuple(sorted((im[i],im[j])))for i,j in m));accum[p]+=int(w*den)
 n=2*L*L;actual={}
 def site(x,y,s):return ((3*x+s)%(3*L),(3*y+s)%(3*L))
 for x,y in product(range(L),repeat=2):
  for dx,dy in [(0,0),(-1,0),(0,-1)]:actual[(tuple(sorted((site(x,y,0),site(x+dx,y+dy,1)))),)]=F(12*L*L*den,n)
  for su in (0,1):
   for dx,dy in [(1,0),(0,1),(1,-1)]:actual[(tuple(sorted((site(x,y,su),site(x+dx,y+dy,su)))),)]=F(12*L*L*den,n)*g
 assert len(actual)==9*L*L and {k:w for k,w in accum.items()if w}==actual
 print('literal finite cover',L,len(actual),'PASS',flush=True)
def certify(C,floor):
 ss=[sum(1<<i for i in z)for z in combinations(range(12),6)];ix={e:j for j,e in enumerate(ss)};assert len(ss)==comb(12,6)==924
 D=lcm(floor.denominator,*( (w/4**len(m)).denominator for m,w in C.items()))
 assert D>0
 # 4 S_i·S_j has diagonal ±1 and spin-exchange amplitude2; disjoint factor products exact.
 def action(e,m):
  terms={e:1}
  for i,j in m:
   new=defaultdict(int)
   for b,k in terms.items():
    d=((b>>i)^(b>>j))&1;new[b]+=k*(1-2*d)
    if d:new[b^(1<<i)^(1<<j)]+=2*k
   terms=new
  return terms
 assert sum(abs(int(w*D/4**len(m)))*3**len(m)for m,w in C.items())+abs(int(floor*D))<2**40
 A=np.zeros((len(ss),len(ss)),dtype=np.int64)
 for m,w in C.items():
  k=w*D/4**len(m);assert k.denominator==1;k=int(k)
  for j,e in enumerate(ss):
   for b,a in action(e,m).items():A[ix[b],j]+=a*k
 A[np.diag_indices(len(ss))]-=int(floor*D)
 assert np.array_equal(A,A.T)
 # exact integer Gram + Gershgorin; floating Cholesky only proposes a factor, no floating assumption.
 R=1<<14;reserve=max(1,D//200000)
 assert int(np.abs(A).max())*R*R<2**61
 C0=np.linalg.cholesky(A.astype(float)-reserve*np.eye(len(ss)))
 L=np.rint(C0*R);assert np.isfinite(L).all() and float(np.abs(L).max())<2**30
 L=L.astype(np.int64)
 nr=[sum(int(a)**2 for a in row)for row in L];assert max(nr)<2**61
 # By integer Cauchy, every absolute dot sum (and every partial sum) <= max nr <2^61.
 E=A*R*R-L@L.T
 assert np.array_equal(E,E.T)and int(np.abs(E).max())*len(ss)<2**62
 diag=E.diagonal();margin=diag-(np.abs(E).sum(axis=1)-np.abs(diag))
 print('margin',int(margin.min()),'D',D, 'reserve',reserve,flush=True)
 assert int(margin.min())>=0
 import hashlib
 print('exact full Mz0 dimension',len(ss),'D',D,'R',R,'reserve',reserve,'maxnorm',max(nr),'minGersh',int(margin.min()),'Hsha',hashlib.sha256(A.astype('<i8').tobytes()).hexdigest(), 'floor',str(floor),flush=True)
 return int(margin.min())
def main():
 t0=time.monotonic()
 for g,(v,floor)in VEC.items():
  C=coeff(g,v)
  for L in (7,8):finite(C,g,L)
  certify(C,floor)
  print('PASS',str(g),str(floor),'raw',str(4*floor),'coeff terms',len(C),flush=True)
 print('time',time.monotonic()-t0)
if __name__=='__main__':main()
