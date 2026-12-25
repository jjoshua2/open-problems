from itertools import product,combinations,permutations
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import floor,ceil
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.linalg import eigh,cholesky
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
shapesall={
'one':[[0],[0]],'pair':[[0],[0,1],[1]],'path3':[[0],[0,1],[1,2],[2]],'star3':[[0],[1],[2],[0,1,2]],
'path4':[[0],[0,1],[1,2],[2,3],[3]],'fork4':[[0],[1],[0,1,2],[2,3],[3]],'star4':[[0],[1],[2],[3],[0,1,2,3]],
'cycle3':[[0,1],[1,2],[2,0]],'cycle4':[[0,1],[1,2],[2,3],[3,0]],'cycle3tail':[[0,1],[1,2],[2,0,3],[3]]}
lookup={canon(t,max(sum(t,[]))+1):name for name,t in shapesall.items()}
expected={
 'CB':[{'one':1},{'pair':6},{'path3':27,'star3':6},{'cycle4':2,'fork4':72,'path4':100,'star4':2}],
 'RU':[{'one':1},{'pair':6},{'cycle3':1,'path3':24,'star3':6},{'cycle3tail':8,'fork4':56,'path4':88,'star4':2}]}
for name,owner,roots in [('CB',cb_owner,[(0,0),(1,0)]),('RU',ru_owner,[((0,0),i)for i in range(6)])]:
 for root in roots:
  sets={frozenset((root,))}
  for n in range(1,5):
   C=Counter()
   for S in sets:
    V=sorted(S);idx={x:i for i,x in enumerate(V)}
    for x in S:
     assert len(owner(x))==2 and len(adjacent(owner,x))==6
     for y in adjacent(owner,x):
      assert len(owner(x)&owner(y))==1
    T=set().union(*(owner(x)for x in S));inc=[[idx[x]for x in t&S]for t in T]
    assert Counter(i for v in inc for i in v)=={i:2 for i in range(n)}
    C[lookup[canon(inc,n)]]+=1
   assert C==expected[name][n-1],(name,root,n,C)
   sets={S|{y} for S in sets for x in S for y in adjacent(owner,x)-S}
 print('independent infinite-coordinate rooted incidence census',name,expected[name])
# exact local ring identity and transfer
E=np.zeros((4,4),dtype=int)
for i in range(4):
 v=np.array([int(j in (i,(i+1)%4))for j in range(4)]);E+=np.outer(v,v)
assert np.array_equal(E,sum(np.outer(v,v)for v in (np.ones(4,dtype=int),np.array([1,0,-1,0]),np.array([0,1,0,-1]))))
assert F(-2)+(16+2*F(-3001,500))/8==F(-3001,2000)
shapes=[(s,shapesall[s],cut)for s,cut in [('cycle3',F(2259,500)),('cycle3tail',F(132,25)),('cycle4',None)]]
# Independent doubled A construction via literal signed collective z/operator
# ladder Gram into Mz=+/-1 sectors; no exchange-link expansion.
for label,T,cut in shapes:
 n=max(sum(T,[]))+1;N2=2*n
 basis={q:[x for x in product((1,0,-1),repeat=N2) if sum(x)==q] for q in (-1,0,1)}
 B=basis[0];N=len(B);idx={q:{v:j for j,v in enumerate(basis[q])} for q in (-1,1)}
 twoA=coo_matrix((N,N),dtype=np.int64).tocsr()
 for t in T:
  J=t+[i+n for i in t];sign=[1]*len(t)+[-1]*len(t)
  zz=np.array([sum(a*x[i]for i,a in zip(J,sign))**2 for x in B],dtype=np.int64)
  twoA=twoA+diags(zz,dtype=np.int64)
  for delta in (-1,1):
   r=[];c=[];v=[]
   for k,x in enumerate(B):
    for i,a in zip(J,sign):
     if -1<=x[i]+delta<=1:
      y=list(x);y[i]+=delta;r.append(idx[delta][tuple(y)]);c.append(k);v.append(a)
   G=coo_matrix((v,(r,c)),shape=(len(basis[delta]),N),dtype=np.int64).tocsr()
   twoA=twoA+G.T@G
 H2=twoA.toarray()
 assert np.array_equal(H2,H2.T) and np.all(H2%2==0)
 H=H2//2
 if n==1:
  assert np.array_equal(H,np.array([[6,-2,0],[-2,4,-2],[0,-2,6]]))
  assert np.all(np.linalg.eigvalsh(H)>=2-1e-10)
  continue
 # Numeric proposal only; independent exact full integer Gram (no binary64 BLAS exactness reliance).
 e=eigh(H.astype(float),subset_by_index=[0,0],eigvals_only=True)[0]
 if cut is None:
  assert -2+e/(2*n)<-1.525839301;print('independent cycle4 numeric negative',e);continue
 assert e>float(cut);Q=1<<22;S=Q*Q
 A=H.astype(float);A.flat[::N+1]-=float(cut)+min(.25,(e-float(cut))/2)
 V=np.rint(cholesky(A,lower=True)*Q).astype(np.int64)
 m=int(np.abs(V).max());assert N*m*m<2**63
 norm=int((V*V).sum(axis=1,dtype=np.int64).max());assert norm<2**62
 G=V@V.T # literal int64, all signed partial sums bounded by row norm Cauchy
 assert np.array_equal(G,G.T) and int(np.diag(G).max())==norm
 R=H*S-G;R.flat[::N+1]-=ceil(cut*S)
 assert N*int(np.abs(R).max())<2**63
 diag=np.diag(R).copy();R.flat[::N+1]=0
 margin=int((diag-np.abs(R).sum(axis=1,dtype=np.int64)).min())
 assert margin>0
 print('independent ladder-Gram exact integer PSD',label,N,cut,F(margin,S),flush=True)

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

ln3lo,ln3hi=lnI(3);UC=F(-1525839301,10**9);UR=F(-11641813,7812500)
for n,L,b,k,t in [(2,F(-123,100),F(506,1000),F(88448,10**6),F(313,1000)),(3,F(-1247,1000),F(519,1000),F(93019,10**6),F(297,1000)),(4,F(-3001,2000),F(768,1000),F(200210,10**6),F(307,10000))]:
 for j in (1,2,3):
  z=sum(F(m,2*j+1)*expI(-b*E)[1] for E,m in ((-(j+1),2*j-1),(-1,2*j+1),(j,2*j+3)))
  assert lnI(z)[1]-ln3lo<k*j*(j+1)
 c=b/2+k;A=ln3hi+3*k;assert 1-t*c>0
 margin=L-UC-t*(A+c*L);assert margin>0
 print('independent CB entropy depth',n+1,'t',t,'margin>',F(floor(margin*10**12),10**12))
 if n==4:assert t<F(31548606,10**9)
for n,L,b,t in [(2,F(-123,100),F(601,1000),F(27,100)),(3,F(-1247,1000),F(620,1000),F(127,500)),(4,F(-134,100),F(739,1000),F(81,500))]:
 z=sum((2*j+1)*m*expI(-b*F(j*(j+1)-8,2))[1]for j,m in ((0,3),(1,6),(2,6),(3,3),(4,1)))
 A=lnI(z)[1]/4;c=b/2;assert 1-t*c>0
 margin=L-UR-t*(A+c*L);assert margin>0
 print('independent RU entropy depth',n+1,'t',t,'margin>',F(floor(margin*10**12),10**12))
print('all independent cyclic/local and thermal checks PASS')
