from itertools import product,combinations,permutations
from collections import Counter,defaultdict
from fractions import Fraction as F
from math import isqrt,ceil,floor
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.linalg import eigh,cholesky
# Literal infinite diamond edge graph, no finite wrap assumed.
D=((0,0,0),(1,0,0),(0,1,0),(0,0,1))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def ends(e):a,i=e;return (0,a),(1,add(a,D[i]))
def incident(v):
 s,a=v;return {(a,i) if s==0 else (sub(a,D[i]),i) for i in range(4)}
assert len({sub(a,b) for a in D for b in D if a!=b})==12
expdeg={1:{(1,1)},2:{(1,1,2)},3:{(1,1,1,3),(1,1,2,2)},4:{(1,1,1,1,4),(1,1,1,2,3),(1,1,2,2,2)}}
for i in range(4):
 states={frozenset((((0,0,0),i),))}
 for n in range(1,5):
  shapes=set()
  for es in states:
   ds=Counter(v for e in es for v in ends(e));assert len(ds)==n+1
   shapes.add(tuple(sorted(ds.values())))
  assert shapes==expdeg[n] and len(states)==[1,6,33,182][n-1]
  states={es|{f} for es in states for e in es for v in ends(e) for f in incident(v)-es}
print('independent infinite-coordinate 4-root tree census PASS')
shapes=[
('single',[[0],[0]],F(2)),
('pair',[[0],[0,1],[1]],F(77,25)),
('path3',[[0],[0,1],[1,2],[2]],F(2259,500)),
('star3',[[0],[1],[2],[0,1,2]],F(2259,500)),
('path4',[[0],[0,1],[1,2],[2,3],[3]],F(139,25)),
('fork4',[[0],[1],[0,1,2],[2,3],[3]],F(139,25)),
('star4',[[0],[1],[2],[3],[0,1,2,3]],F(139,25))]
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
# Exact independent entropy conditional bound using longer direct Taylor/atanh.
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
b=F(97,200);k=F(40647,500000);ln3lo,ln3hi=lnI(3)
for j in (1,2,3):
 z=sum(F(m,2*j+1)*expI(-b*E)[1] for E,m in ((-(j+1),2*j-1),(-1,2*j+1),(j,2*j+3)))
 assert lnI(z)[1]-ln3lo<k*j*(j+1)
c=(F(5,2)*b+4*k)/3;A=ln3hi+5*k;U=F(-292519043,200000000)
for n,L,t in [(2,F(-123,100),F(53,200)),(3,F(-1247,1000),F(31,125)),(4,F(-261,200),F(47,250))]:
 assert 1-t*c>0 and A+c*L>0
 margin=L-U-t*(A+c*L);assert margin>0
 print('independent exact entropy margin depth',n+1,'T',t,'margin>',F(floor(margin*10**12),10**12))
print('all independent exact ladder/entropy checks PASS')

# Independent conditional cover on odd primitive L=5 and exact permutation det.
Lbox=5
sites=list(product(range(Lbox),repeat=3))
mod=lambda a:tuple(x%Lbox for x in a)
edges={(a,i)for a in sites for i in range(4)}
def ev(e):return tuple((s,mod(a))for s,a in ends(e))
def iv(v):return {(mod(a),i)for a,i in incident(v)}
f=lambda a:a[0]+2*a[1]+4*a[2]
order=lambda e:(2*f(e[0])+f(D[e[1]]),e)
counts=Counter()
for e in edges:
 a,i=e;ta,tb=ev(e);bpos=tb[1]
 laterA=sum(order(x)<order(e)for x in iv(ta))
 assert laterA==i
 if i>=2:counts[i]+=1
 elif min(bpos)>0:
  r=sum(order(x)<order(e)for x in iv(tb));assert r==3-i;counts[r]+=1
assert counts=={2:Lbox**3+(Lbox-1)**3,3:Lbox**3+(Lbox-1)**3}
for pi in permutations(range(4)):
 cols=[sub(D[pi[j]],D[pi[0]]) for j in (1,2,3)]
 det=(cols[0][0]*(cols[1][1]*cols[2][2]-cols[1][2]*cols[2][1])
      -cols[1][0]*(cols[0][1]*cols[2][2]-cols[0][2]*cols[2][1])
      +cols[2][0]*(cols[0][1]*cols[1][2]-cols[0][2]*cols[1][1]))
 assert abs(det)==1
 M=lambda a:mod(tuple(sum(a[i]*cols[i][j] for i in range(3)) for j in range(3)))
 em=lambda e:(M(e[0]),pi[e[1]])
 assert len({em(e)for e in edges})==len(edges)
 for s,a in product((0,1),sites):
  v=(s,M(a) if s==0 else mod(add(M(a),D[pi[0]])))
  assert {em(e)for e in iv((s,a))}==iv(v)
print('independent odd-L cover and all 24 full automorphisms PASS')
# Independent whole-tetra comparator convex lower via exact intervals.
def tetra_ref(y):
 vals=[]
 for j,mul in ((0,3),(1,6),(2,6),(3,3),(4,1)):
  vals.append(((2*j+1)*mul,expI(-y*F(j*(j+1)-8,2))))
 lo=sum(m*a for m,(a,b) in vals);hi=sum(m*b for m,(a,b) in vals)
 return lnI(lo)[0]/4,lnI(hi)[1]/4
for L,t,y in [(F(-123,100),F(53,200),F(601,1000)),(F(-1247,1000),F(31,125),F(6201,10000)),(F(-261,200),F(47,250),F(6909,10000))]:
 req=(L-U)/t;h=F(1,10000)
 l0,u0=tetra_ref(y);lm,um=tetra_ref(y-h);lp,up=tetra_ref(y+h)
 left=(l0-um)/h+L/2;right=(up-l0)/h+L/2
 mn=l0+y*L/2+min(F(0),-right*y,left*(2/t-y))
 assert mn>req and ln3lo>req
 print('independent tetra-family exact nonwin margin>',F(floor((mn-req)*10**9),10**9))
