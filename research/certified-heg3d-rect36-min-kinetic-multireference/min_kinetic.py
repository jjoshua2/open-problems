from itertools import product,combinations
from fractions import Fraction as F
from collections import Counter
from functools import cache
# rect 3:3:2 physical reciprocal (2mx,2my,3mz), cutoff13.
k=sorted((2*x,2*y,3*z) for x,y,z in product(range(-2,3),repeat=3)if 4*x*x+4*y*y+9*z*z<=13)
K=len(k);assert K==19
idx={p:i for i,p in enumerate(k)};shell=[i for i,p in enumerate(k)if sum(x*x for x in p)==13];assert len(shell)==8
p0=shell[0];m0=idx[tuple(-x for x in k[p0])]
ref=tuple(i for i in range(K)if i!=p0)+tuple(K+i for i in range(K)if i!=m0)
def pars(v):return (-1)**sum(a>b for i,a in enumerate(v)for b in v[i+1:])
def bit(v):return sum(1<<i for i in v)
def op(s,i):
 return (-1)**((s&((1<<i)-1)).bit_count()),s^(1<<i)
def shellv(a,b):
 return sum((x-y)**2 for x,y in zip(k[a%K],k[b%K]))
@cache
def v(d,e):
 if d==e:
  return Counter({m:-sum(1 for a,b in combinations(d,2)if a//K==b//K and shellv(a,b)==m)for m in range(1,53)})
 d,e=bit(d),bit(e)
 if (d^e).bit_count()!=4:return Counter()
 i,j=[a for a in range(2*K)if (d&~e)>>a&1];a,b=[a for a in range(2*K)if (e&~d)>>a&1]
 assert i//K+j//K==a//K+b//K and all(k[i%K][l]+k[j%K][l]==k[a%K][l]+k[b%K][l]for l in range(3))
 s=1
 for l in (i,j,b,a):
  t,d=op(d,l);s*=t
 assert d==e
 r=Counter()
 if i//K==a//K and j//K==b//K:r[shellv(i,a)]+=s
 if j//K==a//K and i//K==b//K:r[shellv(j,a)]-=s
 return r
G=[]
for flip in (0,1):
 for signs in product((-1,1),repeat=3):
  for sw in (0,1):
   p=[idx[(signs[0]*q[flip],signs[1]*q[1-flip],signs[2]*q[2])]for q in k]
   G.append(([p[i%K]+K*((i//K)^sw)for i in range(2*K)],(flip,signs[0]*signs[1]<0,signs[2]<0,sw)))
D0=F(sum(F(x,m)for m,x in v(ref,ref).items()if x))
for ch in product((0,1),repeat=4):
 B={};good=True
 for g,c in G:
  u=[g[i]for i in ref];d=tuple(sorted(u));sg=pars(u)*(-1)**sum(a*b for a,b in zip(ch,c))
  if d in B and B[d]!=sg:good=False;break
  B[d]=sg
 if not good:continue
 Z=sum(a*a for a in B.values());assert Z==8
 def check(B):
  assert len(B)==8
  for g,c in G:
   chi=(-1)**sum(a*b for a,b in zip(ch,c))
   for d,z in B.items():
    u=[g[i]for i in d];e=tuple(sorted(u));assert e in B and B[e]==chi*pars(u)*z
 check(B)
 for bad in ({ref:B[ref]},dict(B)):
  if len(bad)==8:bad[next(iter(bad))]+=1
  try:check(bad)
  except AssertionError:pass
  else:raise AssertionError('incomplete/perturbed passed')
 r=next(iter(B));row={m:sum(B[r]*B[e]*v(r,e)[m]for e in B)for m in range(1,53)}
 full={m:sum(B[d]*B[e]*v(d,e)[m]for d in B for e in B)for m in range(1,53)}
 assert full=={m:Z*u for m,u in row.items()}
 V=sum(F(x,m*Z)for m,x in full.items())
 print(ch,'support',Z,'relative_V',V-D0,'numeric',float(V-D0))
# Complete minimum-kinetic sector: all64 missing-pair states, partition into exact total momentum.
from collections import defaultdict
from math import factorial,isqrt
basis=defaultdict(list)
for p,q in product(shell,repeat=2):
 P=tuple(-a-b for a,b in zip(k[p],k[q]))
 basis[P].append(tuple(i for i in range(K)if i!=p)+tuple(K+i for i in range(K)if i!=q))
assert Counter(map(len,basis.values()))=={2:12,1:8,4:6,8:1}
A0=D0-F(3893,20592)
def det(A):
 A=[r[:]for r in A];z=F(1)
 for i in range(len(A)):
  at=next((j for j in range(i,len(A))if A[j][i]),None)
  if at is None:return F(0)
  if i!=at:A[i],A[at]=A[at],A[i];z=-z
  d=A[i][i];z*=d
  for j in range(i+1,len(A)):
   u=A[j][i]/d
   for k in range(i+1,len(A)):A[j][k]-=u*A[i][k]
 return z
ct=zero=0
for P,D in basis.items():
 M=[[sum(F(x,m)for m,x in v(a,b).items()if x) for b in D]for a in D]
 assert all(M[i][j]==M[j][i]for i in range(len(D))for j in range(len(D)))
 assert all(M[i][i]==D0 for i in range(len(D)))
 B=[[x-(A0 if i==j else 0)for j,x in enumerate(row)]for i,row in enumerate(M)]
 for n in range(1,len(D)+1):
  for sel in combinations(range(len(D)),n):
   d=det([[B[i][j]for j in sel]for i in sel]);assert d>=0
   if not d:assert P==(0,0,0) and n==8;zero+=1
   ct+=1
 if P==(0,0,0):
  eigenvalues=[F(8339,20592),F(4531,20592),F(-3829,20592),F(-3893,20592),F(-101,1872),F(-101,1872),F(-133,1872),F(-133,1872)]
  C=[[x-(D0 if i==j else 0)for j,x in enumerate(row)]for i,row in enumerate(M)]
  T=[[F(int(i==j))for j in range(8)]for i in range(8)]
  for m in range(1,9):
   T=[[sum(T[i][k]*C[k][j]for k in range(8))for j in range(8)]for i in range(8)]
   assert sum(T[i][i]for i in range(8))==sum(x**m for x in eigenvalues)
assert zero==1
print('all64 fixed-sector lowest kinetic determinants and all27 momentum blocks exact minimum',A0,'principal minors',ct,'zeros',zero)
assert sum(sum(x*x for x in k[i%K])for i in ref)==314
