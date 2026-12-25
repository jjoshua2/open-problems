# Independent rational endpoints: different fixed point exp and log bounds.
from fractions import Fraction as F
from math import factorial,isqrt
from collections import Counter
S=10**22
def floor(x):return F(x.numerator*S//x.denominator,S)
def ceil(x):return -floor(-x)
def exp_interval(x):
 assert x>=0
 n=0
 while x>F(1,4):x/=2;n+=1
 y=sum(x**j/factorial(j)for j in range(25))
 lo=floor(y);hi=ceil(y+x**25/factorial(25)/(1-x/26))
 for k in range(n):lo=floor(lo*lo);hi=ceil(hi*hi)
 assert lo>0
 return lo,hi
def log_hi(x):
 k=0
 while x>2:x/=2;k+=1
 assert x>=1
 def unit(y):
  z=(y-1)/(y+1);return 2*sum(z**(2*j+1)/F(2*j+1)for j in range(40))+2*z**81/F(81)/(1-z*z)
 return unit(x)+k*unit(F(2))
def sqrt_hi(x):
 Q=10**13;return F(isqrt(x.numerator*Q*Q//x.denominator)+1,Q)
C={0:11624,2:1716,1:1144,3:832,4:676,6:264,5:48,8:48,9:24,10:4,12:4}
# Dominance of exact upper A and monotonic rectangle checked against stronger-than-author margins.
for t,k,b,A0,p0 in [(F(7,20),F(1,40),F(13,5),F(1814274531,10**9),F(782217479652509,111000000000000000)),(F(1,4),F(1,20),F(14,5),F(234850877,125000000),F(50122678108793,6000000000000000)),(F(2,5),F(0),F(53,20),F(1830140799,10**9),F(5761749374251279,366000000000000000)),(F(1,10),F(1,10),F(14,5),F(234850877,125000000),F(160832893948367,69000000000000000))]:
 Z=F(C[0])
 for x,m in C.items():
  if x:
   l,u=exp_interval(b*sqrt_hi(F(x)));Z+=m*(u+1/l)/2
 A=log_hi(Z)/7
 assert A<A0
 assert 2*b*F(121,240)/7<A0/3 and 1-2*b*t/7>0
 E=(F(121,240)-F(817,1000)*k-t*A0/3)/(1-2*b*t/7)
 assert E>F(691,1000)**2/8
 bound=(E-F(691,1000)*sqrt_hi(k+E/2)-F(108,1000)*t)/2
 assert bound>=p0
 print(t,k,'independent A upper check',float(A),'pair fraction lower',float(bound),'author exact',str(p0),flush=True)
