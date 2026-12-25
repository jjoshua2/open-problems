from math import comb
from fractions import Fraction as F
D=comb(64,32)
def log_interval(x,n=64):
 # reduce x in [1,2], combine with powers 2
 k=0
 while x>=2:x/=2;k+=1
 while x<1:x*=2;k-=1
 def atanhlog(y):
  t=(y-1)/(y+1)
  s=2*sum((t**(2*j+1)/F(2*j+1) for j in range(n)),F(0))
  tail=2*t**(2*n+1)/((2*n+1)*(1-t*t))
  return s,s+tail
 a,b=atanhlog(x);c,d=atanhlog(F(2))
 if k>=0:return a+k*c,b+k*d
 return a+k*d,b+k*c
L,U=log_interval(F(D))
print("dim",D,"ln D interval",float(L),float(U))
# stored narrow simple grid, actual strict upper
scale=10**9; upper=F((U.numerator*scale+U.denominator-1)//U.denominator,scale)
assert upper>=U
print("directed upper",upper)
