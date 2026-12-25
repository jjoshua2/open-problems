from itertools import product,combinations,permutations
from collections import Counter
from fractions import Fraction as F
from math import floor,ceil
import numpy as np
from scipy.sparse import coo_matrix,diags,kron,csr_matrix
from scipy.linalg import cholesky,eigh
# Direct infinite coordinate tetra owners; no finite torus enumeration and
# CB odd lower-left crossed parity (translation of author even graph).
D=((1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def square_tet(a):return frozenset(add(a,(i,j))for i,j in product((0,1),repeat=2))
def cb_owner(p):
 a,b=p
 return {square_tet((a-i,b-j))for i,j in product((0,1),repeat=2)if (a-i+b-j)%2}
def rt(p,j):
 q=add(p,D[j%6]);return frozenset(((p,j%6),(p,(j+1)%6),(q,(j+3)%6),(q,(j+4)%6)))
def ru_owner(e):
 p,j=e;return {rt(p,j),rt(p,(j-1)%6)}
def adjacent(owner,p):return set().union(*owner(p))-{p}
def canon(T,n):
 return min(tuple(sorted(tuple(sorted(p[i]for i in x))for x in T))for p in permutations(range(n)))

# Direct infinite rooted owner graphs, complete incidence keys. Degree groups
# accelerate canonical labeling; use a different physical representation.
def canon2(T,n):
 deg=[sum(len(x)-1 for x in T if i in x)for i in range(n)]
 groups=[[i for i,d in enumerate(deg)if d==v]for v in sorted(set(deg))]
 return min(tuple(sorted(tuple(sorted(p.index(i)for i in x))for x in T))for q in product(*(permutations(g)for g in groups))for p in [sum((list(z)for z in q),[])])
shapes={}
for name,owner,root in [('CB',cb_owner,(0,0)),('RU',ru_owner,((0,0),0))]:
 sets={frozenset((root,))}
 for n in range(1,6):
  keys=set()
  for S in sets:
   V=sorted(S);ix={x:i for i,x in enumerate(V)}
   T=set().union(*(owner(x)for x in S));inc=[[ix[x]for x in t&S]for t in T]
   assert Counter(i for t in inc for i in t)=={i:2 for i in range(n)}
   key=canon2(inc,n);keys.add(key)
   if key not in shapes:shapes[key]=(key,set())
   shapes[key][1].add(name)
  assert (len(sets),len(keys))==([1,6,33,176,930,4884][n-1],[1,1,2,4,6,14][n-1])if name=='CB'else (len(sets),len(keys))==([1,6,31,154,760,3752][n-1],[1,1,3,4,8,17][n-1])
  print('independent infinite motif census',name,n,len(sets),len(keys),flush=True)
  if n<5:sets={S|{y}for S in sets for x in S for y in adjacent(owner,x)-S}
assert len([T for T in shapes if max(map(max,T))+1==5])==9

# Independent Prufer enumeration of degree≤4 six-vertex diamond trees.
tree_keys=set()
for w in product(range(6),repeat=4):
 d=Counter(w);deg=[1+d[i] for i in range(6)]
 if max(deg)>4:continue
 e=[]
 for x in w:
  a=next(i for i in range(6) if deg[i]==1);e.append((a,x));deg[a]-=1;deg[x]-=1
 e.append(tuple(i for i in range(6) if deg[i]==1));inc=[[j for j,t in enumerate(e) if i in t] for i in range(6)]
 tree_keys.add(canon2(inc,5))
assert len(tree_keys)==5
assert tree_keys=={T for T in shapes if max(map(max,T))+1==5 and len(T)==6}
from scipy.sparse import eye
from scipy.sparse.linalg import eigsh
def getmat(T):
 n=max(map(max,T))+1;N2=2*n
 basis={q:[x for x in product((-1,0,1),repeat=N2) if sum(x)==q] for q in(-1,0,1)}
 B=basis[0];N=len(B);idx={q:{v:j for j,v in enumerate(basis[q])} for q in (-1,0,1)}
 A2=csr_matrix((N,N),dtype=np.int64)
 for t in T:
  J=list(t)+[i+n for i in t];sg=[1]*len(t)+[-1]*len(t)
  zz=np.array([sum(a*x[i]for i,a in zip(J,sg))**2 for x in B],dtype=np.int64)
  A2=A2+diags(zz,dtype=np.int64)
  for delta in (-1,1):
   r=[];c=[];v=[]
   for k,x in enumerate(B):
    for i,a in zip(J,sg):
     if -1<=x[i]+delta<=1:
      y=list(x);y[i]+=delta;r.append(idx[delta][tuple(y)]);c.append(k);v.append(a)
   G=coo_matrix((v,(r,c)),shape=(len(basis[delta]),N),dtype=np.int64).tocsr()
   A2+=G.T@G
 A2.eliminate_zeros();assert np.all(A2.data%2==0)
 A=A2.copy();A.data//=2
 # independent single-copy true spin-1 operators: L±=S±/sqrt2, integer.
 b1=list(product((-1,0,1),repeat=n));i1={x:j for j,x in enumerate(b1)};N1=len(b1)
 def op(i,q):
  if q==0:return diags([x[i] for x in b1],dtype=np.int64).tocsr()
  r=[];c=[]
  for j,x in enumerate(b1):
   if -1<=x[i]+q<=1:
    y=list(x);y[i]+=q;r.append(i1[tuple(y)]);c.append(j)
  return coo_matrix((np.ones(len(r),dtype=np.int64),(r,c)),shape=(N1,N1)).tocsr()
 Z=[op(i,0)for i in range(n)];P=[op(i,1)for i in range(n)];M=[q.T for q in P]
 def comm(e,q):
  i,j=e;X=Z[i]@Z[j]+P[i]@M[j]+M[i]@P[j]
  S=[M[i],Z[i],P[i]][q+1]
  C=X@S-S@X;C.eliminate_zeros();return C
 mask=[i1[x[:n]]*N1+i1[x[n:]] for x in B]
 def mode(edges,v):
  C=[sum(w*comm(e,q)for e,w in zip(edges,v)if w!=0)for q in(-1,0,1)]
  K=-(kron(C[1],C[1],format='csr')+kron(C[0],C[2],format='csr')+kron(C[2],C[0],format='csr'))
  K=K[mask,:][:,mask];K.eliminate_zeros();assert (K-K.T).nnz==0
  return K
 # build independently compressed swap invariant basis explicitly by lex tuples.
 reps=[x for x in B if x<=x[n:]+x[:n]]
 ii={x:j for j,x in enumerate(reps)}
 rows=[];cols=[]
 for j,x in enumerate(reps):
  rows.append(idx[0][x]);cols.append(j)
  y=x[n:]+x[:n]
  if y!=x:rows.append(idx[0][y]);cols.append(j)
 W=coo_matrix((np.ones(len(rows),dtype=np.int64),(rows,cols)),shape=(N,len(reps))).tocsr()
 d=np.asarray(W.sum(axis=0)).ravel()
 R=W.T@A@W
 def project(M):return (W.T@M@W).tocsr()
 E=sorted({tuple(sorted(e))for t in T for e in combinations(t,2)})
 return R.tocsr(),d,E,lambda es,v:project(mode(es,v)),N
def certify(A,d,target,scale,tag):
 N=len(d);Z=diags(1/np.sqrt(d));e=eigsh(Z@A@Z,k=1,which='SA',return_eigenvectors=False,tol=1e-9,v0=np.arange(N)%19+.33)[0]
 assert e>float(target)
 X=A.toarray().astype(np.float64,order='F');X.flat[::N+1]-=(float(target)+min(.125*scale,(e-float(target))/2))*d
 V=cholesky(X,lower=True,overwrite_a=True,check_finite=True);del X
 Q=1<<20;SS=Q*Q;V*=Q;np.rint(V,out=V);assert np.isfinite(V).all()
 m=int(np.abs(V).max());assert N*m*m<2**63
 norm=0
 for a in range(0,N,48):
  D=V[a:a+48].astype(np.int64);norm=max(norm,int((D*D).sum(axis=1).max()))
 assert norm<2**53
 lim=max(abs(int(v)) for v in A.data)*SS+norm+2*abs(ceil(target*SS));assert lim<2**62
 margin=10**100
 for a in range(0,N,48):
  hi=min(N,a+48);x=np.arange(hi-a);y=np.arange(a,hi)
  gf=V[a:hi]@V.T;assert np.array_equal(gf,np.rint(gf));g=gf.astype(np.int64)
  for i in (0,hi-a-1):
   for j in (0,N//3,N-1):assert g[i,j]==sum(int(u)*int(v)for u,v in zip(V[a+i],V[j]))
  R=A[a:hi].toarray().astype(np.int64)*SS-g
  diag=R[x,y]-np.array([ceil(target*SS*int(v))for v in d[a:hi]],dtype=np.int64);R[x,y]=0
  assert N*int(np.abs(R).max())+int(np.abs(diag).max())<2**63
  margin=min(margin,int((diag-np.abs(R).sum(axis=1)).min()))
 assert margin>0
 print('alternate exact',tag,N,'variance cut',target/scale,'margin',F(margin,SS*scale*2),flush=True)
def ray(A,d,scale,n,L):
 Z=diags(1/np.sqrt(d));e,v=eigsh(Z@A@Z,k=1,which='SA',tol=1e-9,v0=np.arange(len(d))%19+.33)
 q=np.rint(v[:,0]/np.sqrt(d)*(1<<18)).astype(np.int64)
 W=A.tocoo();num=sum(int(q[i])*int(q[j])*int(k)for i,j,k in zip(W.row,W.col,W.data))
 den=sum(int(x)**2*int(z)for x,z in zip(q,d));l=F(-2)+F(num,2*n*den*scale)
 assert l<L;print('alternate exact negative Rayleigh',l,flush=True)
for T,(_,kinds) in shapes.items():
 n=max(map(max,T))+1;deg=sorted(map(len,T))
 if n==4 and deg==[2]*4:
  A,d,E,mode,N=getmat(T);assert len(d)==563
  EE=[(0,1),(1,3),(3,2),(2,0)];assert set(E)=={tuple(sorted(e))for e in EE}
  K=mode(EE,[1,0,-1,0])+mode(EE,[0,1,0,-1])
  S=sum(mode([e],[1])for e in E)
  C=(9*A-2*K-36*diags(d,dtype=np.int64)).tocsr()
  e,v=eigh(C.toarray().astype(float),subset_by_index=(0,0));w=v[:,0];q=np.rint(w/min(abs(x)for x in w if abs(x)>1e-6)).astype(np.int64)
  assert np.any(q) and max(abs(int(x))for x in C.data)*max(abs(int(x))for x in q)*len(q)<2**63
  assert np.array_equal(C@q,np.zeros(len(q),dtype=np.int64))
  j=int(np.argmax(np.abs(q)));keep=[i for i in range(len(q))if i!=j]
  certify(C[keep,:][:,keep],d[keep],F(0),9,'ring singular kernel minor')
  assert max(abs(int(x))for x in q)==36 and sum(int(x)**2 for x in q)==17982
  certify((9*A-2*K).tocsr(),d,9*F(4999,1250),9,'ring cross strict')
  certify((5*A-2*S).tocsr(),d,5*F(492,125),5,'ring diag nonwin')
  for B,sc in [(A,1),(A-S,1),(5*A-mode(EE,[1]*4),5)]:ray(B,d,sc,n,F(-1525839301,10**9))
 if n!=5:continue
 A,d,E,mode,N=getmat(T);assert N==8953 and len(d)==4502
 L=F(-1305,1000)if T in tree_keys else F(-134,100)if 'RU'in kinds else F(-3,2);sc=1;B=A
 if (T in tree_keys and deg==[1,1,2,2,2,2]) or ('RU'in kinds and deg==[1,1,2,2,4]):
  ray(A,d,1,n,L);sc=5 if T in tree_keys else 10;B=sc*A-sum(mode([e],[1])for e in E)
 certify(B.tocsr(),d,2*n*(L+2)*sc,sc,(T,sorted(kinds)))
# Checkerboard tile exact infinite coordinate proof, all even tori. Distinct
# classes modulo 2: uncrossed square start parity even+odd; inside four-cycle.
for a,b in product((0,2,4),repeat=2):
 tile=square_tet((a,b))
 assert all(len(adjacent(cb_owner,p)&tile)==2 for p in tile)
# Our CB coordinate parity uses crossed odd lower-left; so tile even lower-left
# is uncrossed, translate author even/odd convention.

print('PASS independent spin1 current singular ring and all nine n5 exact PSD certificates')
