import json,hashlib
from fractions import Fraction as F
from collections import defaultdict,Counter
from itertools import product,combinations
from math import lcm
import numpy as np
from scipy.sparse import csr_matrix,coo_matrix
q=json.loads("{\"P\":[[[0,0],0],[[0,0],1],[[0,0],2],[[0,1],0],[[0,1],4],[[0,1],5],[[1,0],2],[[1,0],3],[[1,0],4]],\"C\":[{\"kind\":\"linear\",\"edges\":[[0,1]],\"w\":\"1/6\"},{\"kind\":\"linear\",\"edges\":[[0,7]],\"w\":\"1/6\"},{\"kind\":\"linear\",\"edges\":[[0,8]],\"w\":\"579167/3000000\"},{\"kind\":\"linear\",\"edges\":[[1,2]],\"w\":\"1/6\"},{\"kind\":\"linear\",\"edges\":[[1,4]],\"w\":\"1/6\"},{\"kind\":\"linear\",\"edges\":[[1,5]],\"w\":\"420833/3000000\"},{\"kind\":\"linear\",\"edges\":[[1,7]],\"w\":\"420833/3000000\"},{\"kind\":\"linear\",\"edges\":[[1,8]],\"w\":\"1/6\"},{\"kind\":\"linear\",\"edges\":[[2,4]],\"w\":\"579167/3000000\"},{\"kind\":\"linear\",\"edges\":[[2,5]],\"w\":\"1/6\"},{\"kind\":\"linear\",\"edges\":[[3,5]],\"w\":\"1/6\"},{\"kind\":\"linear\",\"edges\":[[3,6]],\"w\":\"579167/3000000\"},{\"kind\":\"linear\",\"edges\":[[3,7]],\"w\":\"1/6\"},{\"kind\":\"linear\",\"edges\":[[4,5]],\"w\":\"1/6\"},{\"kind\":\"linear\",\"edges\":[[5,6]],\"w\":\"1/6\"},{\"kind\":\"linear\",\"edges\":[[5,7]],\"w\":\"420833/3000000\"},{\"kind\":\"linear\",\"edges\":[[6,7]],\"w\":\"1/6\"},{\"kind\":\"linear\",\"edges\":[[7,8]],\"w\":\"1/6\"},{\"kind\":\"square\",\"edges\":[[0,8]],\"w\":\"13541/750000\"},{\"kind\":\"square\",\"edges\":[[1,5]],\"w\":\"-13541/750000\"},{\"kind\":\"square\",\"edges\":[[1,7]],\"w\":\"-13541/750000\"},{\"kind\":\"square\",\"edges\":[[2,4]],\"w\":\"13541/750000\"},{\"kind\":\"square\",\"edges\":[[3,6]],\"w\":\"13541/750000\"},{\"kind\":\"square\",\"edges\":[[5,7]],\"w\":\"-13541/750000\"},{\"kind\":\"sym\",\"edges\":[[0,1],[0,7]],\"w\":\"31393/1200000\"},{\"kind\":\"sym\",\"edges\":[[0,1],[0,8]],\"w\":\"123383/6000000\"},{\"kind\":\"sym\",\"edges\":[[0,1],[1,7]],\"w\":\"-123383/6000000\"},{\"kind\":\"sym\",\"edges\":[[0,1],[1,8]],\"w\":\"-31393/1200000\"},{\"kind\":\"sym\",\"edges\":[[0,7],[0,8]],\"w\":\"123143/6000000\"},{\"kind\":\"sym\",\"edges\":[[0,7],[1,7]],\"w\":\"-123143/6000000\"},{\"kind\":\"sym\",\"edges\":[[0,7],[7,8]],\"w\":\"-31393/1200000\"},{\"kind\":\"sym\",\"edges\":[[0,8],[1,8]],\"w\":\"123143/6000000\"},{\"kind\":\"sym\",\"edges\":[[0,8],[7,8]],\"w\":\"123383/6000000\"},{\"kind\":\"sym\",\"edges\":[[1,2],[1,4]],\"w\":\"-31393/1200000\"},{\"kind\":\"sym\",\"edges\":[[1,2],[1,5]],\"w\":\"-123383/6000000\"},{\"kind\":\"sym\",\"edges\":[[1,2],[2,4]],\"w\":\"123383/6000000\"},{\"kind\":\"sym\",\"edges\":[[1,2],[2,5]],\"w\":\"31393/1200000\"},{\"kind\":\"sym\",\"edges\":[[1,4],[1,5]],\"w\":\"-123143/6000000\"},{\"kind\":\"sym\",\"edges\":[[1,4],[2,4]],\"w\":\"123143/6000000\"},{\"kind\":\"sym\",\"edges\":[[1,4],[4,5]],\"w\":\"31393/1200000\"},{\"kind\":\"sym\",\"edges\":[[1,5],[2,5]],\"w\":\"-123143/6000000\"},{\"kind\":\"sym\",\"edges\":[[1,5],[4,5]],\"w\":\"-123383/6000000\"},{\"kind\":\"sym\",\"edges\":[[1,7],[1,8]],\"w\":\"-123143/6000000\"},{\"kind\":\"sym\",\"edges\":[[1,7],[7,8]],\"w\":\"-123383/6000000\"},{\"kind\":\"sym\",\"edges\":[[1,8],[7,8]],\"w\":\"31393/1200000\"},{\"kind\":\"sym\",\"edges\":[[2,4],[2,5]],\"w\":\"123143/6000000\"},{\"kind\":\"sym\",\"edges\":[[2,4],[4,5]],\"w\":\"123383/6000000\"},{\"kind\":\"sym\",\"edges\":[[2,5],[4,5]],\"w\":\"-31393/1200000\"},{\"kind\":\"sym\",\"edges\":[[3,5],[3,6]],\"w\":\"123383/6000000\"},{\"kind\":\"sym\",\"edges\":[[3,5],[3,7]],\"w\":\"31393/1200000\"},{\"kind\":\"sym\",\"edges\":[[3,5],[5,6]],\"w\":\"-31393/1200000\"},{\"kind\":\"sym\",\"edges\":[[3,5],[5,7]],\"w\":\"-123383/6000000\"},{\"kind\":\"sym\",\"edges\":[[3,6],[3,7]],\"w\":\"123143/6000000\"},{\"kind\":\"sym\",\"edges\":[[3,6],[5,6]],\"w\":\"123143/6000000\"},{\"kind\":\"sym\",\"edges\":[[3,6],[6,7]],\"w\":\"123383/6000000\"},{\"kind\":\"sym\",\"edges\":[[3,7],[5,7]],\"w\":\"-123143/6000000\"},{\"kind\":\"sym\",\"edges\":[[3,7],[6,7]],\"w\":\"-31393/1200000\"},{\"kind\":\"sym\",\"edges\":[[5,6],[5,7]],\"w\":\"-123143/6000000\"},{\"kind\":\"sym\",\"edges\":[[5,6],[6,7]],\"w\":\"31393/1200000\"},{\"kind\":\"sym\",\"edges\":[[5,7],[6,7]],\"w\":\"-123383/6000000\"}]}");P=[(tuple(a),i)for a,i in q["P"]];C={(r["kind"],tuple(tuple(e)for e in r["edges"])):F(r["w"])for r in q["C"]}
D=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
def rotate(v):x,y=v;return -y,x+y
def transform(v,n,reflection):
 if reflection:v=v[::-1]
 for _ in range(n):v=rotate(v)
 return v
def site(s,n,f):
 a,i=s;u,v=transform(D[i-1],n,f),transform(D[i],n,f)
 j=next(j for j in range(6)if {u,v}=={D[j-1],D[j]})
 return (transform(a,n,f),j)
def key(es,n,f,mod=None,shift=None):
 a={i:site(P[i],n,f)for e in es for i in e}
 if shift is None:shift=tuple(-x for x in min(v[0]for v in a.values()))
 def tr(s):return ((tuple((s[0][i]+shift[i])%mod if mod else s[0][i]+shift[i]for i in range(2))),s[1])
 return tuple(sorted(tuple(sorted(tr(a[i])for i in e))for e in es))
def orbit(es):return min(key(es,n,f)for n in range(6)for f in (False,True))
def bonds(L):
 V=set(product(range(L),repeat=2));E=Counter()
 for p in V:
  for j in range(6):E[tuple(sorted(((p,j),(p,(j+1)%6))))]+=1
  for j,d in enumerate(D[:3]):
   u=((p[0]+d[0])%L,(p[1]+d[1])%L)
   for k,m in product((j,(j+1)%6),((j+3)%6,(j+4)%6)):
    E[tuple(sorted(((p,k),(u,m))))]+=1
 assert len(E)==18*L*L and set(E.values())=={1};return E
def kind(e):
 a,i=P[e[0]];b,j=P[e[1]]
 if a==b:return 'ring'if (i-j)%6 in (1,5)else None
 z=tuple(y-x for x,y in zip(a,b))
 if z not in D:return None
 k=D.index(z)
 return 'inter'if i in(k,(k+1)%6)and j in((k+3)%6,(k+4)%6)else None
B={('linear',(e,)):F(1,6)for e in combinations(range(9),2)if kind(e)}
assert len(B)==18 and sum(kind(m[0])=='ring'for _,m in B)==6
for L in (5,7,9):
 E=bonds(L)
 # Independently verify group maps full actual graph onto itself.
 for n,f in product(range(6),(False,True)):
  im=set()
  for a,b in E:
   q1=site(a,n,f);q2=site(b,n,f)
   im.add(tuple(sorted(((tuple(x%L for x in q1[0]),q1[1]),(tuple(x%L for x in q2[0]),q2[1])))))
  assert im==set(E)
 CG=defaultdict(F)
 for (q,m),w in C.items():
  assert q!='sym' or len(set(m[0])&set(m[1]))==1
  for n,f,x,y in product(range(6),(False,True),range(L),range(L)):CG[q,key(m,n,f,L,(x,y))]+=w
 assert {k:v for k,v in CG.items()if v}=={('linear',(e,)):F(2)for e in E} # average 12L², H/(6L²)
 print('alternate physical ring graph cover',L,len(E),'PASS',flush=True)
CC=defaultdict(F)
for (q,m),w in C.items():CC[q,orbit(m)]+=w
for (q,m),w in B.items():CC[q,orbit(m)]-=w
assert not any(CC.values())
# Independent reverse basis via integer radix3. Explicit m and spin1 ladder moves.
Nsite=9;pow3=[3**i for i in reversed(range(Nsite))]
states=[x for x in reversed(range(3**Nsite))if sum((x//p)%3 for p in pow3)==9]
idx={x:i for i,x in enumerate(states)};N=len(states);assert N==3139
vals=np.array([[(x//p)%3-1 for p in pow3]for x in states],np.int64)
ops={}
for e in combinations(range(Nsite),2):
 i,j=e;rr=list(range(N));cc=list(range(N));vv=list(vals[:,i]*vals[:,j])
 for col,x in enumerate(states):
  a,b=vals[col,i],vals[col,j]
  if a<1 and b>-1:rr.append(idx[x+pow3[i]-pow3[j]]);cc.append(col);vv.append(1)
  if a>-1 and b<1:rr.append(idx[x-pow3[i]+pow3[j]]);cc.append(col);vv.append(1)
 X=coo_matrix((np.array(vv,np.int64),(rr,cc)),shape=(N,N)).tocsr();assert (X!=X.T).nnz==0;ops[e]=X
floor=F(-32251,20000);den=lcm(floor.denominator,*(F(w,2 if q=='sym'else 1).denominator for (q,m),w in C.items()));assert den==12000000
A=csr_matrix((N,N),dtype=np.int64)
bound=0
for (tag,m),w in C.items():
 if tag=='linear':T=ops[m[0]];k=int(w*den)
 elif tag=='square':T=ops[m[0]]@ops[m[0]];k=int(w*den)
 else:
  X,Y=map(ops.get,m);T=X@Y+Y@X;k=int(w*den/2)
  # Overlap noncommutativity actually nonzero, check at least one.
  assert (X@Y-Y@X).nnz>0
 bound+=abs(k)*int(abs(T).sum(axis=1).max());A+=k*T
assert bound+abs(int(floor*den))<2**60
A=A.toarray();A[np.diag_indices(N)]-=int(floor*den)
assert np.array_equal(A,A.T)
sha=hashlib.sha256(A[::-1,::-1].astype('<i8').tobytes()).hexdigest();assert sha=='9bd31d843396a7af02bcc66313579699ca7e460f3d23e8b5947e2c9d8c8b9559'
print('alternate exact sparse ordered operator matrix PASS',sha,bound,flush=True)
R=1<<15;assert int(np.abs(A).max())*R*R<2**61
L=np.rint(np.linalg.cholesky(A.astype(float)-240*np.eye(N))*R)
assert np.isfinite(L).all() and np.max(np.abs(L))<2**30
L=L.astype(np.int64);mx=max(sum(int(x)**2 for x in row)for row in L);assert mx<2**61
B=A*R*R-L@L.T
assert np.array_equal(B,B.T)and int(np.abs(B).max())*N<2**62
margin=int((2*np.diag(B)-np.abs(B).sum(axis=1)).min());assert margin>0
print('alternate exact reverse PSD PASS',margin,mx,flush=True)
