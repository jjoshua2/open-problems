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
 for n in range(1,7):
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
  if n<6:sets={S|{y}for S in sets for x in S for y in adjacent(owner,x)-S}
assert len(shapes)==40
# Independent 4A via signed collective Sz and ladder Gram.
for key,(T,kinds) in shapes.items():
 n=max(max(t)for t in T)+1;N2=2*n
 basis={q:[x for x in product((-1,1),repeat=N2)if sum(x)==q]for q in (-2,0,2)}
 B=basis[0];N=len(B);ix={x:i for i,x in enumerate(B)};idx={q:{v:j for j,v in enumerate(basis[q])}for q in (-2,2)}
 H=csr_matrix((N,N),dtype=np.int64)
 for t in T:
  J=list(t)+[i+n for i in t];sign=[1]*len(t)+[-1]*len(t)
  zz=np.array([sum(a*x[i]for i,a in zip(J,sign))**2 for x in B],dtype=np.int64)
  assert np.all(zz%2==0)
  H=H+diags(zz//2,dtype=np.int64)
  for delta in (-2,2):
   r=[];c=[];v=[]
   for k,x in enumerate(B):
    for i,a in zip(J,sign):
     if x[i]+delta in (-1,1):
      y=list(x);y[i]+=delta;r.append(idx[delta][tuple(y)]);c.append(k);v.append(a)
   G=coo_matrix((v,(r,c)),shape=(len(basis[delta]),N),dtype=np.int64).tocsr()
   H=H+G.T@G
 assert (H-H.T).nnz==0

 a=H.toarray();deg=sorted(map(len,T))
 pair=n==2;p3=n==3 and deg==[1,1,2,2];square=n==4 and deg==[2]*4;tritail=n==4 and deg==[1,2,2,3];hex6=n==6 and deg==[2]*6;bow=n==6 and deg==[2,2,2,2,4]
 if n==1:
  I=np.eye(N,dtype=np.int64);assert np.all((a-4*I)@(a-12*I)==0);continue
 terms={}
 if pair or p3 or square or tritail or hex6 or bow:
  N1=1<<n
  def bit(m,i):return (m>>(n-1-i))&1
  def swapmat(i,j):
   row=[m^(((1<<(n-1-i))|(1<<(n-1-j)))if bit(m,i)!=bit(m,j)else 0)for m in range(N1)]
   return coo_matrix((np.ones(N1,dtype=np.int64),(row,np.arange(N1))),shape=(N1,N1)).tocsr()
  def pauli(i,a):
   if a==2:return diags([2*bit(m,i)-1 for m in range(N1)],dtype=np.int64).tocsr()
   row=[m^(1<<(n-1-i))for m in range(N1)]
   v=np.ones(N1,dtype=np.complex128)if a==0 else np.array([1j*(2*bit(m,i)-1)for m in range(N1)])
   return coo_matrix((v,(row,np.arange(N1))),shape=(N1,N1)).tocsr()
  mask=[sum((x+1)//2*(1<<(N2-1-j))for j,x in enumerate(v))for v in B]
  for i,j in sorted({tuple(sorted((i,j)))for t in T for i,j in combinations(t,2)}):
   P=swapmat(i,j);full=csr_matrix((N1*N1,N1*N1),dtype=np.complex128)
   for alpha in range(3):
    X=pauli(i,alpha);Y=P@X-X@P;full-=kron(Y,Y,format='csr')
   C=full[mask,:][:,mask].toarray();assert np.all(C.imag==0)and np.array_equal(C.real,np.rint(C.real))
   C=C.real.astype(np.int64);assert np.array_equal(C,C.T);terms[i,j]=C
  C=sum(terms.values())
 else:C=np.zeros_like(a)
 scale=4;R=a
 if pair:R=2*a-C;scale=8
 if p3 or square:R=4*a-C;scale=16
 if tritail:R=20*a-3*C;scale=80
 if hex6:R=5*a-C;scale=20
 if bow:
  # identify physical edge orbits by incidence, independent labels.
  central=set(next(t for t in T if len(t)==4));peripheral=set(range(n))-central
  P=[e for e in terms if set(e)&peripheral];same=[]
  for p in peripheral:
   mates=sorted({j for e in P if p in e for j in e if j!=p});assert len(mates)==2;same.append(tuple(mates))
  cross=set(terms)-set(P)-set(same);assert (len(P),len(same),len(cross))==(4,2,4)
  R=500*a-136*sum(terms[e]for e in P)-49*sum(terms[e]for e in cross);scale=2000
 cuts=[]
 if 'CB'in kinds:cuts.append(F(-384,1000) if n<=3 else F(-504,1000))
 if 'RU'in kinds:cuts.append(F(-384,1000) if n<=3 else F(-446,1000)if n<=5 else F(-4905,10000))
 L=max(cuts)
 def certify(R,scale,L):
  target=scale*2*n*(L+F(3,4));e=eigh(R.astype(float),subset_by_index=(0,0),eigvals_only=True)[0];assert e>float(target)
  Q=1<<(18 if bow else 20 if tritail else 21);SS=Q*Q;X=R.astype(float);X.flat[::N+1]-=float(target)+min(.08*scale,(e-float(target))/2)
  V0=np.rint(cholesky(X,lower=True)*Q);V=V0.astype(np.int64);m=int(np.abs(V).max());assert N*m*m<2**63
  norm=int((V*V).sum(axis=1,dtype=np.int64).max());assert norm<2**53
  G=V0@V0.T;assert np.array_equal(G,np.rint(G));G=G.astype(np.int64)
  if N<=252 or bow or square:assert np.array_equal(G,V@V.T)
  else:
   for i,j in product((0,N//3,N//2,N-1),repeat=2):assert G[i,j]==sum(int(a)*int(b)for a,b in zip(V[i],V[j]))
  assert int(np.abs(R).max())*SS+abs(ceil(target*SS))+norm<2**62
  D=R*SS-G;D.flat[::N+1]-=ceil(target*SS);assert N*int(np.abs(D).max())<2**63
  d=np.diag(D).copy();D.flat[::N+1]=0
  margin=int((d-np.abs(D).sum(axis=1,dtype=np.int64)).min());assert margin>0
  print('independent exact motif',n,deg,sorted(kinds),L,F(margin,SS*scale),flush=True)
 certify(R,scale,L)
 if bow:certify(20*a-3*C,80,F(-985,2000))
 if square or bow:
  U=F(-510783873,10**9)if square else F(-493540241,10**9)
  for lab,R0 in [('raw',a),('lambda1',a-C)]:
   e,v=eigh(R0.astype(float),subset_by_index=(0,0));q=np.rint(v[:,0]*(1<<18)).astype(np.int64)
   norm=sum(int(x)**2 for x in q)
   num=sum(int(q[i])*int(R0[i,j])*int(q[j])for i,j in zip(*np.nonzero(R0)))
   floorR=F(-3,4)+F(num,8*n*norm)
   assert floorR<U
   print('independent exact negative Rayleigh',lab,n,deg,floorR,flush=True)
def expI(x):
 x=F(x)
 if x<0:
  l,u=expI(-x);return 1/u,1/l
 term=a=F(1)
 for j in range(1,101):term*=x/j;a+=term
 assert x<102
 return F(floor(a*10**24),10**24),F(ceil((a+term*x/101/(1-x/102))*10**24),10**24)
def lnI(x):
 x=F(x);k=0
 while x>2:x/=2;k+=1
 while x<1:x*=2;k-=1
 def unit(y):
  z=(y-1)/(y+1);r=2*sum(z**(2*j+1)/(2*j+1) for j in range(70))
  return r,r+2*z**141/(141*(1-z*z))
 a,b=unit(x);c,d=unit(F(2))
 return (a+k*c,b+k*d)if k>=0 else(a+k*d,b+k*c)


ln2lo,ln2hi=lnI(2);UC=F(-510783873,10**9);UR=F(-493540241,10**9)
for n,L,b,k,t in [(3,F(-384,1000),F(875,1000),F(108196,10**6),F(209,1000)),(6,F(-504,1000),F(1317,1000),F(255147,10**6),F(13,1000))]:
 for j in (F(1,2),F(3,2)):
  z=(2*j*expI(b*(j+1)/2)[1]+(2*j+2)*expI(-b*j/2)[1])/(2*j+1)
  assert lnI(z)[1]-ln2lo<k*j*(j+1)
 A=ln2hi+F(9,8)*k;c=b/2+k;assert 1-t*c>0 and A+c*L>0
 margin=L-UC-t*(A+c*L);assert margin>0
 print('independent CB T margin',n,t,F(floor(margin*10**12),10**12))
for n,L,b,t in [(3,F(-384,1000),F(995,1000),F(179,1000)),(5,F(-446,1000),F(1293,1000),F(824,10000)),(6,F(-4905,10000),F(155,100),F(55,10000))]:
 z=sum((2*j+1)*m*expI(-b*F(j*(j+1)-3,2))[1]for j,m in ((0,2),(1,3),(2,1)))
 A=lnI(z)[1]/4;c=b/2;assert 1-t*c>0 and A+c*L>0
 margin=L-UR-t*(A+c*L);assert margin>0
 print('independent RU T margin',n,t,F(floor(margin*10**12),10**12))
print('all independent current-covariance motif/thermal PASS')
