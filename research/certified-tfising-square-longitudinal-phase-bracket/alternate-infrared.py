from fractions import Fraction as F
from math import isqrt
# Independently prove simple rational pi lower via Machin first 8/4 alternating terms.
def atan(q,n):
 a=sum((F((-1)**k,(2*k+1)*q**(2*k+1))for k in range(n)),F(0))
 b=a+F((-1)**n,(2*n+1)*q**(2*n+1))
 return min(a,b),max(a,b)
a,b=atan(5,8);c,d=atan(239,4);piL=F(333,106);assert piL<16*a-4*d
N=2048;Q=10**9;P=10**11
s=[]
for i in range(N):
 x=piL*i/(2*N)
 # Degree 11, first omitted positive alternating term; true angle≤pi/2 and sin monotone.
 v=x-x**3/6+x**5/120-x**7/5040+x**9/362880-x**11/39916800
 z=v*Q;s.append(z.numerator//z.denominator)
assert s[0]==0 and all(x>0 for x in s[1:])
num=0
# exploit symmetry: full lower-corner grid except (0,0), upper rounded separately.
for i,x in enumerate(s):
 for j in range(i+1):
  if i==j==0:continue
  r=isqrt(x*x+s[j]*s[j]);assert r>0
  ub=(Q*P+2*r-1)//(2*r)
  num+=(1 if i==j else 2)*ub
U=F(1,N)+F(num,P*N*N)
print("independent I upper",str(U),float(U))
h=F(12,5);assert h*U*U<1
R=10**12;r=isqrt(h.numerator*R*R//h.denominator)
S=F(r+(F(r*r,R*R)<h),R);margin=1-S*U;assert margin>0
print("h<=2.4 rigorous positive Bragg lower",str(margin),float(margin))
# More precise author's immutable claimed I must itself pass.
A=F('2702505372550005813/4194304000000000000');assert h*A*A<1
print("author exact I bound",float(A),"critical lower",float(1/A**2))

h=F(481,200);assert h*U*U<1
r=isqrt(h.numerator*R*R//h.denominator);S=F(r+(F(r*r,R*R)<h),R)
print("h'=2.405 Bragg strict",str(1-S*U),float(1-S*U))
