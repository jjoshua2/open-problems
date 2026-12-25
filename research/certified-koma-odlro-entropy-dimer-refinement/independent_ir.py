# Independent direct IR rectangle bound: use cosine Taylor, different Q, exact integer ceil.
from fractions import Fraction as F
from math import factorial
import numpy as np
M=1024;Q=2**27;piL=F(3141592653,10**9)
def aint(x):
 s=sum(((-1)**j*x**(2*j+1)/F(2*j+1)for j in range(24)),F(0))
 return s,s+x**49/49
a,b=aint(F(1,5));c,d=aint(F(1,239));assert piL<16*a-4*d<16*b-4*c<F(22,7)
qs=[]
for j in range(M):
 x=piL*j/M
 y=sum((-1)**(r+1)*x**(2*r)/factorial(2*r)for r in range(1,11))
 assert y>=0
 qs.append((y*Q).numerator//(y*Q).denominator)
assert qs[0]==0 and min(qs[1:])>0 and max(qs)<2*Q
q=np.array(qs,np.int64);A=q[:,None]+q[None,:]
assert 9*Q**2+18*Q<2**63
N1=N2=0
for k in range(M):
 D=A+q[k]
 if k==0:D[0,0]=3*Q
 assert D.min()>0
 X=np.maximum(3*Q-D,0)
 u=-(-(X*X)//(3*D))
 v=-(-(Q*X)//(6*D))
 assert int(u.max())*M<2**63 and int(v.max())*M<2**63
 N1+=sum(map(int,u.sum(axis=1)));N2+=sum(map(int,v.sum(axis=1)))
# For unit cube coordinates E>=2|x|² from concavity of sine.
# Origin cell subset octant ball radius sqrt(3)/M; normalized integral1/E <= pi*sqrt(3)/(4M).
# sqrt(3)<7/4, pi<22/7 hence pi*sqrt(3)/4<11/8.
assert F(7,4)**2>3
I2=F(N1,Q*M**3)+F(33,8*M);D0=F(N2,Q*M**3)+F(11,16*M)
assert I2<F(691,1000)**2 and D0<F(108,1000)
print("INDEPENDENT IR upper",str(I2),float(I2),"delta/t",str(D0),float(D0))
