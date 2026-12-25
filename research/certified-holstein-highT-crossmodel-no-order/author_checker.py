from fractions import Fraction as F
from math import comb,factorial
from collections import Counter,defaultdict
from functools import lru_cache
import sympy as S
# Exact local spinful directed norm and spinless norm.
A=S.zeros(16)
for w in range(16):
 for i,j in [(0,2),(1,3)]:
  if w>>j&1 and not w>>i&1:
   v=w^(1<<j);sg=(-1)**((w&((1<<j)-1)).bit_count()+(v&((1<<i)-1)).bit_count());A[v^(1<<i),w]=sg
assert max((A.T*A).eigenvals())==2
a=F(1,200);b=1/(1-2*a);C=F(51,100)
@lru_cache(None)
def count(d,m):
 dirs=[tuple((1 if j==i else 0)*s for j in range(d))for i in range(d)for s in(-1,1)]
 z=(0,)*d;out=set();c=Counter()
 def go(p,k):
  if sum(abs(x)for x in p)>k:return
  if k==0:
   if p==z:out.add(tuple(sorted(c.items())))
   return
  for v in dirs:
   q=tuple(x+y for x,y in zip(p,v));e=(p,q);c[e]+=1;go(q,k-1);c[e]-=1
   if c[e]==0:del c[e]
 go(z,m)
 D=defaultdict(F)
 for seq in out:
  n=len({p for(p,q),v in seq});den=1;bal=Counter()
  for (p,q),v in seq:den*=factorial(v);bal[p]+=v;bal[q]-=v
  assert all(v==0 for v in bal.values()) and n<=m
  D[n]+=F(1,den)
 return len(out),dict(D)
@lru_cache(None)
def returns(k,d):
 if d==1:return comb(2*k,k)
 return sum(comb(2*k,2*j)*comb(2*j,j)*returns(k-j,d-1)for j in range(k+1))
def dimcap(d,T,r,maxm,refine=True):
 s=F(283,200)/T;x=b*r*s;z=2*d;assert z*x<1
 S=F(0)
 for m in range(2,maxm+1,2):
  k,D=count(d,m)
  S+=sum(c*s**m*b**n*r**(n-1)*(F(1,4)if m==2 and refine else 1)for n,c in D.items())
 M=sum(returns(k,d)*x**(2*k)for k in range(maxm//2+1,10))/r
 tail=(z*x)**20/(r*(1-(z*x)**2))
 return S+M+tail
def chaincap(T,r,spinful=True,refine=True):
 s=(F(283,200)if spinful else F(1))/T;x=b*r*s;assert 2*x<1
 # infinite proper interval sum with exact upper geometric remainder of I0-1
 Q=sum(s**(2*k)/factorial(k)**2 for k in range(1,30))+s**60/factorial(30)**2/(1-s*s/F(31**2))
 y=b*r*Q;assert y<1
 cap=b*((1-y)**(-2)-1)+(2*x)**20/(r*(1-(2*x)**2))
 if refine:cap-=F(3,4)*2*s*s*b*b*r # reduce m=2 exactly by factor1/4, all remaining coefficients positive
 return cap
rows=[]
for d,T,r,maxm in [(2,F(17,2),F(7,6),10),(3,F(12),F(10,9),8)]:
 for m in range(2,maxm+1,2):
  n,D=count(d,m);print('multisets',d,m,n,dict(sorted(D.items())))
 cap=dimcap(d,T,r,maxm);assert cap<1-1/r
 nr=dimcap(d,T,r,maxm,False)
 print('dimension',d,'T',T,'deletion',r,'cap',float(cap),'target',float(1-1/r),'unrefined',float(nr));rows.append((d,T,r,cap))
for spinful,T,r in [(True,F(9,2),F(5,4)),(False,F(13,4),F(5,4))]:
 cap=chaincap(T,r,spinful);assert cap<1-1/r
 nr=chaincap(T,r,spinful,False)
 print('chain spinful',spinful,'T',T,'deletion',r,'cap',float(cap),'target',float(1-1/r),'unrefined',float(nr));rows.append((1,T,r,cap))
# log modulus bound C=.51 holds all chosen r<=5/4, variance and Chernoff same.
assert all(r<=F(5,4) for d,T,r,cap in rows)
assert 2*F(1,4)+F(1,198)<C
assert 2*C/a**2==40800 and a*a/(8*C)==F(1,163200)
# Negative controls at fixed parameters (not global proof impossible).
assert chaincap(F(4),F(5,4),True)>1-F(4,5)
# cube T=11 fixed r=10/9 x<1? 6*1.111*1.01*1.415/11=.867 <1
assert dimcap(3,F(11),F(10,9),8)>1-F(9,10)
print('PASS all four thresholds; negative controls preserved')

# Symbolic two-site atomic endpoint identity including arbitrary onsite Hubbard correlations.
q1,q2,q3=S.symbols('q1 q2 q3',nonnegative=True);q0=1-q1-q2-q3
q=[q0,q1,q2,q3];AA=A*A.T
expr=sum(q[v&3]*q[(v>>2)&3]*AA[v,v]for v in range(16))
p=q1+q3;d=q2+q3
assert S.expand(expr-(p*(1-p)+d*(1-d)))==0
# Spinless directed hop norm 1 and atomic endpoint p(1-p).
B=S.zeros(4);B[1,2]=1
assert max((B.T*B).eigenvals())==1
assert S.expand(sum([1-p,p][v&1]*[1-p,p][(v>>1)&1]*(B*B.T)[v,v]for v in range(4))-p*(1-p))==0
# Onsite transverse spin 2S^x and Pauli z; not commuting with n_up but commute total n and doublon.
X=S.zeros(4);X[1,2]=X[2,1]=1
Y=S.zeros(4);Y[1,2]=-S.I;Y[2,1]=S.I
Z=S.diag(0,1,-1,0);N=S.diag(0,1,1,2);Dop=S.diag(0,0,0,1)
for O in [X,Y,Z]:
 assert O*O==S.diag(0,1,1,0) and O*N==N*O and O*Dop==Dop*O
assert X*S.diag(0,1,0,1)!=S.diag(0,1,0,1)*X
print('PASS independent atomic endpoint, spinless norm, and all 3 spin-component local charge identities')
