from fractions import Fraction as F
from math import floor,ceil
# Independent Bell block: Phi- energy -1, Psi- +1;
# symmetric block [-1,-4/3;-4/3,+1], eigen ±5/3,
# alignment projection rank1 on Phi+ gives weights (1±3/5)/2.
E=[F(-5,3),F(-1),F(1),F(5,3)]
A=[F(4,5),F(1),F(0),F(1,5)]
assert F(1)+F(4,3)**2==F(25,9)
assert A[0]==(1+F(3,5))/2 and A[3]==(1-F(3,5))/2
G=10**30
def expneg(x):
 assert x<=0;y=-x;k=0
 while y>F(1,3):y/=2;k+=1
 a=s=F(1)
 for j in range(1,60):a*=y/j;s+=a
 l=F(floor(s*G),G);u=F(ceil((s+a*y/60/(1-y/61))*G),G)
 for _ in range(k):l=F(floor(l*l*G),G);u=F(ceil(u*u*G),G)
 return 1/u,1/l
def mul_interval(a,b,c,d):
 X=[a*c,a*d,b*c,b*d];return min(X),max(X)
def mean(T,weights):
 Zlo=Zhi=Nlo=Nhi=F(0)
 for e,w in zip(E,weights):
  l,u=expneg(-(e-E[0])/T);Zlo+=w*l;Zhi+=w*u
  a,b=mul_interval(e,e,w*l,w*u);Nlo+=a;Nhi+=b
 lo,hi=mul_interval(Nlo,Nhi,1/Zhi,1/Zlo)
 return lo,hi,Zlo,Zhi
def at(T):
 a,b,za,ZA=mean(T,A);c,d,zb,ZB=mean(T,[1-x for x in A])
 return a,b,c,d,za/(za+ZB),ZA/(ZA+zb)
x=at(F(1,8));y=at(F(1,4));z=at(F(3,4));w=at(F(2));u=at(F(3,2))
assert x[0]>y[3]
assert w[1]<z[2]
assert u[4]>F(3,4)>w[5]
print('positive conditional-energy gap >',float(x[0]-y[3]))
print('negative conditional-energy gap >',float(z[2]-w[1]))
print('p(1.5) lower',float(u[4]),'p(2) upper',float(w[5]))
print('independent directed spectral monotonicity PASS')
