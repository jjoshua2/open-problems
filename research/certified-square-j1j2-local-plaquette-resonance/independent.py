from fractions import Fraction as F
from itertools import combinations,product
from math import lcm
from collections import Counter
import numpy as np,json
from flint import fmpz_mat
# Alternative local projectors from explicit signed dimer vectors.
def dimer(pairs):
 a=np.zeros(16,dtype=np.int64)
 for bits in product([0,1],repeat=2):
  s=0;val=1
  for (i,j),r in zip(pairs,bits):
   s|=1<<(i if r else j);val*=1 if r else -1
  a[s]=val
 return a
D=dimer([(0,3),(1,2)]);H=dimer([(0,1),(2,3)]);V=dimer([(0,2),(1,3)])
def rotate(v,p):
 out=np.zeros(16,dtype=np.int64)
 for k in range(16):
  j=sum(((k>>i)&1)<<p[i]for i in range(4));out[j]=v[k]
 return out
assert np.array_equal(rotate(D,[1,3,0,2]),-D)
T=next(v for v in [H+V,H-V] if np.array_equal(rotate(v,[1,3,0,2]),v))
assert int(D@D)==4 and int(T@T)==12 and int(D@T)==0
P={"diag":3*np.outer(D,D),"triplet":np.outer(T,T)}
# reconstruct total spin via raising and Sz; these span kernel exactly.
R=np.zeros((16,16),dtype=np.int64)
for s in range(16):
 for i in range(4):
  if not(s>>i&1):R[s^(1<<i),s]=1
m=np.array([s.bit_count()-2 for s in range(16)]);Q=2*(R.T@R+np.diag(m*(m+1)));I=np.eye(16,dtype=np.int64)
assert np.array_equal(4*(P['diag']+P['triplet']),(Q-4*I)@(Q-12*I))
assert np.array_equal(6*(np.outer(H,H)+np.outer(V,V)),3*P['triplet']+P['diag'])
for x in [D,T]:
 assert np.array_equal(Q@x,np.zeros(16,dtype=np.int64))
 for perm in [[1,3,0,2],[1,0,3,2]]:
  y=rotate(x,perm);assert np.array_equal(x,y) or np.array_equal(x,-y)
print("local rank1 singlet C4 parity/matching identity PASS")
# Reverse highest-weight M=+1/2, not original M=-1/2; y-major coordinates.
s=[u for u in range(511,-1,-1) if u.bit_count()==5];n=len(s);idx={u:i for i,u in enumerate(s)};assert n==126
def site(x,y):return y*3+x
edges=[[],[],[],[]]
for x,y in product(range(3),repeat=2):
 for dx,dy in [(1,0),(0,1),(1,1),(1,-1)]:
  u,v=x+dx,y+dy
  if not(0<=u<3 and 0<=v<3):continue
  j=0 if (dx*dy==0 and ((x==u and x in (0,2))or(y==v and y in (0,2))))else 1 if dx*dy==0 else 2 if (1,1)in [(x,y),(u,v)]else 3
  edges[j].append(((x,y),(u,v)))
assert list(map(len,edges))==[8,4,4,4]
M=[]
for ee in edges:
 K=-len(ee)*np.eye(n,dtype=np.int64)
 for a,b in ee:
  i,j=site(*a),site(*b)
  for row,u in enumerate(s):
   v=u if ((u>>i)&1)==((u>>j)&1)else u^(1<<i)^(1<<j)
   K[row,idx[v]]+=2
 M.append(K)
plaquettes=[[(x,y),(x+1,y),(x,y+1),(x+1,y+1)]for x,y in product(range(2),repeat=2)]
ops={}
for name,p in P.items():
 O=np.zeros((n,n),dtype=np.int64)
 for pp in plaquettes:
  ll=[site(*a)for a in pp];mask=sum(1<<i for i in ll)
  for i,u in enumerate(s):
   ulocal=sum(((u>>a)&1)<<k for k,a in enumerate(ll));rest=u&~mask
   for v in range(16):
    if p[ulocal,v]:
     vv=rest|sum(((v>>k)&1)<<a for k,a in enumerate(ll))
     O[i,idx[vv]]+=p[ulocal,v]
 ops[name]=O
# independent cover via all pairwise min torus distances and patch translation.
def cover(w,J):
 C=Counter();P=Counter()
 for x,y in product(range(8),repeat=2):
  f=lambda p:((p[0]+x)%8,(p[1]+y)%8)
  for k,E in enumerate(edges):
   for a,b in E:C[tuple(sorted([f(a),f(b)]))]+=w[k]
  for pp in plaquettes:P[frozenset(f(a)for a in pp)]+=1
 assert len(P)==64 and all(v==4 for v in P.values())
 expected={}
 for a,b in combinations(list(product(range(8),repeat=2)),2):
  dx=min((a[0]-b[0])%8,(b[0]-a[0])%8);dy=min((a[1]-b[1])%8,(b[1]-a[1])%8)
  if dx+dy==1:expected[(a,b)]=F(4)
  elif dx==dy==1:expected[(a,b)]=4*J
 assert C==expected
def check(w,name,s,c):
 d=lcm(*[x.denominator for x in [*[a/4 for a in w],s/12,c]])
 A=sum(int(d*a/4)*K.astype(object)for a,K in zip(w,M))+int(d*s/12)*ops[name].astype(object)-int(d*c)*np.eye(n,dtype=object)
 assert np.array_equal(A,A.T)
 # exact symmetric reversed-order Bareiss; separate FLINT determinant check.
 a=A.tolist();p=1
 for j in range(n):
  q=a[j][j];assert q>0
  for i in range(j+1,n):
   for k in range(i,n):
    x,r=divmod(q*a[i][k]-a[i][j]*a[j][k],p);assert not r
    a[i][k]=a[k][i]=x
  p=q
 M0=fmpz_mat(n,n,[int(x)for x in A.flat]);assert int(M0.det())==p
 return len(str(p))
for k,g in [('diag',F('0.500001')),('triplet',F('0.664755'))]:
 print('geometric alternate',k,check([F(0)]*4,k,-F(1),-4*g),flush=True)
new={F(r['instance'].split('_')[-1]):r for r in json.load(open('upper_dependency.json'))['rows']if r['material_gain']}
old={F(r['instance'].split('_')[-1]):min(F(r['U']),F(r['prior_U']))for r in json.load(open('previous_upper_dependency.json'))['rows']}
rows=json.load(open('rows.json'))
for r,z in zip(json.load(open('witness.json')),rows):
 j=F(r['J']);w=list(map(F,r['weights']));lam=F(r['lam']);c=F(r['c']);sign=r['sign'];k=r['kind']
 cover(w,j);assert check(w,k,sign*lam,c)>0
 u=F(new[j]['U']);v=(c/4-u)/lam if sign==1 else (u-c/4)/lam
 oldv=(c/4-old[j])/lam if sign==1 else (old[j]-c/4)/lam
 assert v==F(z['value']) and oldv==F(z['prior_U_value'])
 assert (v>oldv>0)if sign==1 else(v<oldv<F('0.500001'))
 if sign==1:
  p0=F(new[j]['plaquette_singlet_lower']);assert v/2+p0/4==F(z['NN_pair_matching_avg_lower'])
 print('alternate',j,k,str(v),str(oldv),'PASS',flush=True)
