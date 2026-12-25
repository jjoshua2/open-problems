# Exact rational + integer c3 upper; no floating-point quadrature.
from fractions import Fraction as F
from math import factorial
import numpy as np
def atan_interval(x,n=20):
 s=sum(((-1)**k*x**(2*k+1)/(2*k+1) for k in range(n)),F(0))
 return s,s+x**(2*n+1)/(2*n+1)
a,b=atan_interval(F(1,5)); c,d=atan_interval(F(1,239))
plo,phi=16*a-4*d,16*b-4*c
p=F(3141592653,10**9)
assert p<plo<phi<F(22,7)
M=512; Q=2**30
q=[]
for j in range(M):
 x=p*j/(2*M)
 y=sum(((-1)**k*x**(2*k+1)/factorial(2*k+1) for k in range(6)),F(0))
 assert y>=0
 q.append(int(2*Q*y*y))
 assert q[-1]<2*Q
assert q[0]==0 and min(q[1:])>0
q=np.array(q,dtype=np.int64)
A=q[:,None]+q[None,:]; total=0
assert Q*Q+6*Q<2**63
for z in q:
 D=A+z
 if z==0: D[0,0]=Q
 assert D.min()>0
 V=(Q*Q+D-1)//D
 if z==0: V[0,0]=0
 assert M*int(V.max())<2**63
 total+=sum(map(int,V.sum(axis=1,dtype=np.int64)))
B=F(total,M**3*Q)+F(11,8*M)
assert B==F(74097860853054539,144115188075855872)
C=F(103,200); I=F(37,50)
assert B<C and 3*C-1<I*I
# Koma: E1 >= 1/2 - (ln4)*tau/3 - kappa/g.
# ln4 < 7/5: exp(.7)>2 by first four positive Taylor terms.
assert 1+F(7,10)+F(7,10)**2/2+F(7,10)**3/6>2
tau=F(1,10); k=F(1,40)
elo=F(1,2)-F(7,5)*tau/3-k
delta=C*tau/2
s=F(49,100)
assert s*s>k+elo/2
assert elo>I*I/8 # derivative of E-I sqrt(k+E/2) positive
lro=elo-delta-I*s
assert lro>F(39,1000)
assert lro/2>F(39,2000)
# Restricted even-sector Aizenman et al example
# sqrt(12) < 693/200; sqrt( (sqrt(12)/2)*C ) < 19/20
assert F(693,200)**2>12 and F(19,20)**2>F(693,400)*C
hcb=F(1,2)-F(19,40)-C*F(1,25)
assert hcb>F(4,1000)
print("c3 upper",B)
print("full Fock Koma m^2 >",lro,"pair RDM / N >",lro/2)
print("restricted pair model RDM / N >",hcb)
