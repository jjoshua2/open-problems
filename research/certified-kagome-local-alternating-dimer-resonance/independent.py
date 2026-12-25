from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter
from math import lcm
import numpy as np,json
from flint import fmpz_mat
# Independently index honeycomb edges by A cell and direction d; identify line-graph triangles.
dirs=((0,0),(-1,0),(0,-1))
def endpoint(e):
 x,y,d=e;dx,dy=dirs[d];return ((x,y,0),(x+dx,y+dy,1))
def edge_between(u,v):
 if u[2]:u,v=v,u
 assert u[2]==0 and v[2]==1;return (u[0],u[1],dirs.index((v[0]-u[0],v[1]-u[1])))
R=[(0,0,0),(-1,0,1),(-1,0,0),(-1,-1,1),(0,-1,0),(0,-1,1)]
ring=[edge_between(R[i],R[(i+1)%6])for i in range(6)];outside=[]
for v in R:
 x,y,t=v;incident=[(x,y,d)for d in range(3)]if t==0 else [(x-dx,y-dy,d)for d,(dx,dy)in enumerate(dirs)]
 q=set(incident)-set(ring);assert len(q)==1;outside.append(q.pop())
sites=ring+outside;assert len(set(sites))==12
E1=[];E2=[];C=[Counter(),Counter()]
for i,j in combinations(range(12),2):
 f=set(endpoint(sites[i]))&set(endpoint(sites[j]))
 if not f:continue
 assert len(f)==1;t=next(iter(f))[2];a,b=sorted([sites[i][2],sites[j][2]])
 z=0 if j<6 else 1
 (E1 if z==0 else E2).append((i,j));C[z][(t,a,b)]+=1
expected={(t,i,j)for t in [0,1]for i,j in combinations(range(3),2)}
assert set(C[0])==set(C[1])==expected and set(C[0].values())=={1}and set(C[1].values())=={2}
assert len(E1)==6 and len(E2)==12
# literal representative infinite translation incidence, additionally rectangular compatible tori.
for L,M in [(4,5),(5,7),(8,12)]:
 f=lambda e:(e[0]%L,e[1]%M,e[2])
 allE=set()
 for x,y in product(range(L),range(M)):
  for Q in [[(x,y,d)for d in range(3)],[(x-dx,y-dy,d)for d,(dx,dy)in enumerate(dirs)]]:
   allE.update(tuple(sorted((f(u),f(v))))for u,v in combinations(Q,2))
 assert len(allE)==6*L*M
 for ee,k in [(E1,1),(E2,2)]:
  C=Counter()
  for x,y in product(range(L),range(M)):
   g=lambda e:f((e[0]+x,e[1]+y,e[2]))
   for i,j in ee:C[tuple(sorted((g(sites[i]),g(sites[j]))))]+=1
  assert set(C)==allE and set(C.values())=={k}
# triangle center overlap independently in infinite edge IDs
H=[{(x+u,y+v,d)for x,y,d in ring}for u,v in [(0,0),(-1,0),(-1,1)]]
assert all(len(x&y)==1 for x,y in combinations(H,2))
assert len(set(H[0])&set(H[1])&set(H[2]))==0
# Alternate explicit dimer expansions via tensor product signs; Q from total S+.
def dimer(k):
 a=np.zeros(64,dtype=np.int64);pp=[((i+k)%6,(i+k+1)%6)for i in [0,2,4]]
 for bits in product([0,1],repeat=3):
  s=0;v=1
  for (i,j),r in zip(pp,bits):s|=1<<(i if r else j);v*=1 if r else -1
  a[s]=v
 return a
v,w=dimer(0),dimer(1);assert v@w==-2 and v@v==w@w==8
R=np.zeros((64,64),dtype=np.int64)
for s in range(64):
 for i in range(6):
  if not(s>>i&1):R[s^(1<<i),s]=1
m=np.array([s.bit_count()-3 for s in range(64)]);Q=2*(R.T@R+np.diag(m*(m+1)))
p,q=v+w,v-w;assert p@q==0 and p@p==12 and q@q==20
assert not np.any(Q@p)and not np.any(Q@q)
def rotation(x):
 y=np.zeros(64,dtype=np.int64)
 for s in range(64):y[((s<<1)&63)|(s>>5)]=x[s]
 return y
assert np.array_equal(rotation(p),p)and np.array_equal(rotation(q),-q)
P={'even':(np.outer(p,p),12),'odd':(np.outer(q,q),20),'span':(5*np.outer(p,p)+3*np.outer(q,q),60)}
# Strong local shared-spin compression by conditional amplitude Gram of code basis.
for i in range(6):
 A=np.array([[p[s]for s in range(64)if (s>>i&1)==a]for a in [0,1]])
 B=np.array([[q[s]for s in range(64)if (s>>i&1)==a]for a in [0,1]])
 assert np.array_equal(A@A.T,6*np.eye(2,dtype=np.int64)) and np.array_equal(B@B.T,10*np.eye(2,dtype=np.int64)) and not np.any(A@B.T)
 # normalized restrictions all four u vectors orthogonal -> shared-site exact matrix units identity
assert np.array_equal(2*(np.outer(v,v)+np.outer(w,w)),np.outer(p,p)+np.outer(q,q))
print("Independent orbit-cover exact and code Gram compression PASS",flush=True)
# 12 spin reverse ordering, rotate physical ring and permute outer sites, all fixed Mz0 states.
perm=[2,5,1,4,0,3,11,8,6,10,7,9]
W=[u for u in range(4095,-1,-1)if u.bit_count()==6];n=len(W);ix={u:i for i,u in enumerate(W)};assert n==924
def ex(E):
 M=-len(E)*np.eye(n,dtype=np.int64)
 for i,j in E:
  a,b=perm[i],perm[j]
  for row,u in enumerate(W):
   vv=u if ((u>>a)&1)==((u>>b)&1)else u^(1<<a)^(1<<b)
   M[row,ix[vv]]+=2
 return M
A,B=ex(E1),ex(E2)
def lift(P):
 M=np.zeros((n,n),dtype=np.int64);loc=perm[:6];mask=sum(1<<i for i in loc)
 for row,u in enumerate(W):
  r=sum(((u>>i)&1)<<k for k,i in enumerate(loc));base=u&~mask
  for j in np.flatnonzero(P[r]):
   vv=base|sum(((int(j)>>k)&1)<<i for k,i in enumerate(loc))
   M[row,ix[vv]]=P[r,j]
 return M
def fm(X):return fmpz_mat(n,n,[int(v)for v in X.flat])
U=-F(4339677,10**7);old=json.load(open('rows.json'))
for r,z in zip(json.load(open('witness.json')),old):
 a,b,la,c=map(F,[r['a'],r['b'],r['lam'],r['c']]);k=r['kind'];p,d=P[k]
 assert a+2*b==1 and a>=0 and b>=0 and la>0
 den=lcm(*(x.denominator for x in [a/4,b/4,la/d,c]))
 X=int(den*a/4)*A.astype(object)+int(den*b/4)*B.astype(object)-int(den*la/d)*lift(p).astype(object)-int(den*c)*np.eye(n,dtype=object)
 assert np.array_equal(X,X.T)
 scale=2**34;Y=X.astype(float)/den;Y[np.diag_indices(n)]-=F(1,10**6).__float__()
 vv=np.linalg.cholesky(Y)*scale;assert np.isfinite(vv).all()and np.max(np.abs(vv))<2**62
 V=np.rint(vv).astype(np.int64);M=fm(V);Z=fm(X)*scale**2-den*(M*M.transpose())
 assert Z==Z.transpose();margin=min(int(Z[i,i])-sum(abs(int(Z[i,j])) for j in range(n)if i!=j)for i in range(n))
 assert margin>0 and (3*U-c)/la==F(z['upper'])
 print(k,"exact rank924 residual margin",str(F(margin,den*scale**2)),float(F(margin,den*scale**2)),flush=True)
p={z['kind']:F(z['upper'])for z in old};assert F(3,8)*p['span']+F(1,4)*p['odd']==F(old[-1]['avg_matching_upper']) and F(old[-1]['avg_matching_upper'])<F(5,12)
print("exact matching cap PASS")
