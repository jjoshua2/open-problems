from fractions import Fraction as F
from math import comb,factorial
from collections import Counter,defaultdict
from functools import lru_cache
dirs=((1,0),(-1,0),(0,1),(0,-1))
@lru_cache(None)
def count(m):
 out=set(); c=Counter()
 def go(p,k):
  if abs(p[0])+abs(p[1])>k:return
  if not k:
   if p==(0,0):out.add(tuple(sorted(c.items())))
   return
  for v in dirs:
   q=(p[0]+v[0],p[1]+v[1]);e=(p,q);c[e]+=1
   go(q,k-1);c[e]-=1
   if not c[e]:del c[e]
 go((0,0),m)
 D=defaultdict(F)
 for seq in out:
  n=len({p for (p,q),v in seq});den=1;bal=Counter()
  for (p,q),v in seq:den*=factorial(v);bal[p]+=v;bal[q]-=v
  assert all(v==0 for v in bal.values()) and n<=m
  D[n]+=F(1,den)
 return len(out),dict(D)
a=F(1,10000);b=1/(1-2*a)
L=200
def cap(T):
 s=F(283,200)/T;x=b*s;p=4*x;u=p*p
 assert p<1
 A=F(0)
 for m in range(2,11,2):
  k,D=count(m)
  A+=sum(c*s**m*b**n*(n-1)*(F(1,4) if m==2 else 1) for n,c in D.items())
 # Infinite-square exact closed walks at m=2k<L (no wind); for m>=L all real walks.
 A+=sum(comb(2*k,k)**2*x**(2*k)*(2*k-1) for k in range(6,L//2))
 A+=p**L*(F(L-1,1)/(1-u)+2*u/(1-u)**2)
 M1=2*u/(1-u)**2
 M2=4*u*(1+u)/(1-u)**3
 return A,M1,M2,p
for m in range(2,11,2):
 n,D=count(m);print('exact rooted m=',m,'multisets=',n)
A,M1,M2,p=cap(F(32,5))
assert A<F(981,1000)<1
B1=2*M1/(1-A)
B2=(6*M2+4*B1*M2+B1**2*M2+B1**2)/(1-A)
print('T=6.4 A=',float(A),'p=',float(p),'B1=',float(B1),'B2+1=',float(B2+1))
for T in (F(13,2),F(25,4),F(6)):
 aa,*_=cap(T);print('screen T=',T,'A=',float(aa))
assert cap(F(13,2))[0]<1
assert cap(F(25,4))[0]>1 and cap(F(6))[0]>1
# finite-size count-compatible proof uses a>0 and all T>=threshold monotonic positive sums.
print('all exact checks pass')
