from fractions import Fraction as F
from math import isqrt,factorial
from collections import Counter
from itertools import product
def at(x,M):
 s=sum((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(M));r=(-1)**M*x**(2*M+1)/F(2*M+1)
 return min(s,s+r),max(s,s+r)
a,b=at(F(1,5),32);c,d=at(F(1,239),16)
pl=16*a-4*d;ph=16*b-4*c
def ss(x,D=10**20):
 k=isqrt((x*D*D).numerator//(x*D*D).denominator);return F(k,D),F(k+1,D)
def ceil(x,D=10**32):return F(-((-x*D).numerator//(-x*D).denominator),D)
def exp_upper_neg(x):
 n=0
 while x>F(1,8):x/=2;n+=1
 s=sum(x**i/factorial(i) for i in range(40))
 y=ceil(1/s)
 for j in range(n):y=ceil(y*y)
 return y
def erfc_r(z):
 if z<=4:
  # independent exact alternating erf partial (last negative).
  M=101;assert ph*z<M
  lo=sum((-1)**j*(ph if j%2 else pl)**j*z**j/(factorial(j)*(2*j+1))for j in range(M+1))
  return ceil(1/ss(z)[0]-2*lo)
 # repeated integration by parts upper at even truncation j6, terms use opposite π endpoints
 xlo=pl*z;xhi=ph*z
 term=F(1);poly=term
 for j in range(1,7):
  a=F(1)
  for z0 in range(1,j+1):a*=2*z0-1
  poly+=(-1)**j*a/(2*(xhi if j%2 else xlo))**j
 return ceil(exp_upper_neg(xlo)/xlo*poly)
for g in ['square','triangular']:
 def Q(i,j,rec):return F(i*i+j*j) if g=='square' else (F(4,3)*(i*i-i*j+j*j) if rec else F(i*i+i*j+j*j))
 real=Counter(Q(i,j,False)for i,j in product(range(-8,9),repeat=2)if i or j)
 recip=Counter(Q(i,j,True)for i,j in product(range(-8,9),repeat=2)if i or j)
 a0,a1=(F(1),F(1))if g=='square'else tuple(x/2 for x in ss(F(3)))
 assert sum((3*pl/4)**i/factorial(i)for i in range(32))>10
 q=F(1,10);r=q**19
 # exact tail both positive real/rec terms: each prefactor ≤2; 8n shell and n²≥81+19(n−9).
 tail=F(32)*q**81*(F(9)/(1-r)+r/(1-r)**2)
 E=-1-1/a1+sum(n*erfc_r(z)for z,n in real.items())/2+sum(n*erfc_r(z)for z,n in recip.items())/(2*a0)+tail
 rad=ss(pl)[1] if False else ss(ph/a0)[1] # density nearest lattice scaling a=√(π/area0)
 U=ceil(E/rad,10**12)
 ref=F('-1.100244420444')if g=='square'else F('-1.106102586708')
 assert U<=ref and U<0
 print(g,"independent tighter exact Madelung upper",U,float(U),"author",ref)
print("PASS independent directed Ewald coefficient/tail and upper comparisons")
