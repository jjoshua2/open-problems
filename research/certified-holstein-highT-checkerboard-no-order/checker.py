from fractions import Fraction as F
from math import comb,factorial
from collections import Counter,defaultdict
import sympy as S
# Two-site direct CAR, A=c_0up^dag c_1up + c_0dn^dag c_1dn.
A=S.zeros(16)
for w in range(16):
 for i,j in [(0,2),(1,3)]:
  if w>>j&1 and not w>>i&1:
   v=w^(1<<j);sg=(-1)**((w&((1<<j)-1)).bit_count()+(v&((1<<i)-1)).bit_count())
   A[v^(1<<i),w]=sg
assert (2*S.eye(16)-A.T*A).is_positive_semidefinite
assert max((A.T*A).eigenvals())==2
# Exact rooted closed walk multiset census up to length10 on square, L>=20 so no winding.
def multis(m):
 out=set();c=Counter()
 def go(x,y,k):
  if abs(x)+abs(y)>k:return
  if k==0:
   if (x,y)==(0,0):out.add(tuple(sorted(c.items())))
   return
  for dx,dy in ((1,0),(-1,0),(0,1),(0,-1)):
   e=(x,y,x+dx,y+dy);c[e]+=1
   go(x+dx,y+dy,k-1)
   c[e]-=1
   if c[e]==0:del c[e]
 go(0,0,m)
 C=defaultdict(F)
 for edges in out:
  # Every occupied vertex in Eulerian multigraph has positive outdegree.
  n=len({(x,y)for (x,y,_,_),v in edges});den=1
  balance=Counter()
  for (x,y,a,b),v in edges:
   den*=factorial(v);balance[x,y]+=v;balance[a,b]-=v
  assert all(v==0 for v in balance.values()) and n<=m
  C[n]+=F(1,den)
 return len(out),dict(C)
D={}
expected={2:4,4:30,6:264,8:2513,10:25096}
for m in range(2,12,2):
 count,C=multis(m);assert count==expected[m];D[m]=C
 print('closed multiset',m,count,dict(sorted(C.items())))
# Conservative source disk a=.005, exp(a) <= 1/(1-a), atomic source factor b<=1/(1-2a).
a=F(1,200);b=1/(1-2*a);r=F(5,4);T=F(9);s=F(283,200)/T
assert F(283,200)**2>2
x=r*b*s;assert 4*x<1
short=sum(c*s**m*r**(n-1)*b**n for m,C in D.items()for n,c in C.items())
middle=sum(comb(2*k,k)**2*x**(2*k)for k in range(6,10))/r
tail=(4*x)**20/(r*(1-(4*x)**2))
cap=short+middle+tail
assert cap<1-1/r
print('T/t>=9 source a',a,'b',b,'deletion r',r,'weighted root short',float(short),'middle',float(middle),'tail',float(tail),'cap',cap,float(cap))
# Separate nonwins: same proof at T=8.5 fails; at T=9 without multiplicity refinement fails.
def cap_at(T,short_use=True):
 s=F(283,200)/T;x=r*b*s;assert 4*x<1
 short=sum(c*s**m*r**(n-1)*b**n for m,C in D.items()for n,c in C.items())if short_use else F(0)
 start=6 if short_use else 1
 return short+(sum(comb(2*k,k)**2*x**(2*k)for k in range(start,10))+(4*x)**20/(1-(4*x)**2))/r
assert cap_at(F(17,2))>1-1/r and cap_at(F(9),False)>1-1/r
# Log modulus per V: polymer ln(r) < r-1=.25 each twice, local atomic log <=1/198.
C=F(51,100);assert 2*(r-1)+F(1,198)<C
varcap=2*C/a**2;rate=a*a/(8*C)
assert varcap==40800
print('log modulus/V',C,'variance/V upper',varcap,'tail exponent per V per amplitude squared lower',rate)
# uniform µ bracket: 2 ln(1+e^-4)<.5 from e^4>8 (first 3 series terms=13)
assert 1+4+F(4**2,2)>8
# adjacent canonical ratios exponent bound sqrt8<3, ratio >=1/8 when p in [V/8,3V/4], V>=8.
assert 3**2>8

# Actual model constants, t=1, fixed T>=9; C_loc/T <= value at T=9.
for n,g in [(F(1,2),F(1)),(F(1),F(7,10))]:
 ep=g*g;u=-2*ep
 Ce=4+abs(u)/2+ep;Ch=4+abs(ep-u)+abs(u)/2
 # µ lies [-Ce-5T, Ch+5T]. Max |Ep+µ| <= 5T+max(Ce-Ep,Ch+Ep).
 C_over_T=5+(abs(u)+16+max(Ce-ep,Ch+ep))/9
 print('actual n,g',n,g,'Ce',Ce,'Ch',Ch,'C_loc/T<=',C_over_T)
assert F(9)<F(60)
