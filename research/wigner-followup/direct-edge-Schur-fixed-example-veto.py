from fractions import Fraction as F
s=F(3,10);P=F(1);x=F(3,4);beta=F(1,12)
C=1-10*s**3+15*s**4-6*s**5;S=C**4
u=120*C**2*s**2*(1-s)**2;v=C*u
FF=u*(1+beta*x*(4*S+2+2*C))
CC=x*(u*(1+beta*x*(4*S+2))+2*beta*x*C**3*v)+2*beta*C**3*x*v*x
G=F(3793930491661609351,500000000000000000)
ratio=(F(8*14,9*3))**2*G*FF*CC
assert FF*CC>F(16,9) and ratio>F(10000,49)
print('F,C exact',FF,CC,'FC',FF*CC)
print('ratio2 floor',ratio.numerator//ratio.denominator,'FC floor', (FF*CC).numerator//(FF*CC).denominator)
ratio0=(F(8*14,9*3))**2*G*x*u*u
assert ratio0>F(10000,49)
print('beta0 relaxed ratio floor',ratio0.numerator//ratio0.denominator,'base x u²',x*u*u)
