from fractions import Fraction as F
from math import factorial, comb, isqrt, floor, ceil
from collections import Counter
import numpy as np
# Directed Riemann integration over lower corners; origin cell bounded by octant ball.
M=1024;Q=2**28;p=F(3141592653,10**9)
def atan_interval(x,n=20):
 s=sum(((-1)**k*x**(2*k+1)/(2*k+1) for k in range(n)),F(0))
 return s,s+x**(2*n+1)/(2*n+1)
a,b=atan_interval(F(1,5));c,d=atan_interval(F(1,239))
assert p<16*a-4*d<16*b-4*c<F(22,7)
q=[]
for j in range(M):
 x=p*j/(2*M);y=sum(((-1)**k*x**(2*k+1)/factorial(2*k+1)for k in range(6)),F(0))
 assert y>=0;q.append(int(2*Q*y*y))
assert min(q[1:])>0 and max(q)<2*Q
q=np.array(q,dtype=np.int64);A=q[:,None]+q[None,:]; I=G=C=0
assert 9*Q*Q+18*Q<2**63
for z in q:
 D=A+z
 if z==0:D[0,0]=3*Q
 assert D.min()>0
 R=np.maximum(3*Q-D,0)
 iv=(R*R+3*D-1)//(3*D)
 gv=(R*Q+6*D-1)//(6*D)
 cv=(Q*Q+D-1)//D
 if z==0:cv[0,0]=0
 for v in [iv,gv,cv]:assert M*int(v.max())<2**63
 I+=sum(map(int,iv.sum(axis=1)));G+=sum(map(int,gv.sum(axis=1)));C+=sum(map(int,cv.sum(axis=1)))
O=F(11,8*M)
i2=F(I,M**3*Q)+3*O; delta=F(G,M**3*Q)+O/2
assert i2==F(137427908184476513,288230376151711744)
assert delta==F(15476948139361563,144115188075855872)
i=F(691,1000);D=F(108,1000)
assert i2<i*i and delta<D
print("I3^2 upper",i2,"delta/t upper",delta)
# Star H=sum (Pcen^dagger Pj+h.c.) eigenvalues; C[s] total multiplicity ±sqrt(s)
C=Counter({0:2*4**6})
for m in range(7):
 w=comb(6,m)*2**(6-m)
 for r in range(m//2+1):
  j2=m-2*r;a=w*(comb(m,r)-(comb(m,r-1) if r else 0))
  C[0]+=2*a
  for k in range(j2):C[(k+1)*(j2-k)]+=2*a
assert sum(C.values())==4**7
assert C=={0:11624,2:1716,1:1144,3:832,4:676,6:264,5:48,8:48,9:24,10:4,12:4}
# Independent rational directed exp reference; evaluate cosh by (upper exp positive + upper reciprocal)/2
S0=10**25
def exp_fixed(x):
 assert x>=0;k=0
 while x>F(1,2):x/=2;k+=1
 a=F(1);term=F(1)
 for j in range(1,48):term*=x/j;a+=term
 tail=term*x/48/(1-x/49)
 l=floor(a*S0);u=ceil((a+tail)*S0)
 for _ in range(k):l=l*l//S0;u=ceil(F(u*u,S0))
 return F(l,S0),F(u,S0)
def root_hi(x):
 x=F(x);R=10**12
 # sqrt rational exact enclosure
 return F(isqrt((x.numerator*R*R)//x.denominator)+1,R)
def ln_unit(x):
 assert 1<=x<=2;z=(x-1)/(x+1);m=48
 a=2*sum(z**(2*j+1)/(2*j+1)for j in range(m))
 return a,a+2*z**(2*m+1)/((2*m+1)*(1-z*z))
def ln_hi(x):
 k=0
 while x>2:x/=2;k+=1
 assert x>=1
 return ln_unit(x)[1]+k*ln_unit(F(2))[1]
def star_A(b):
 z=F(C[0])
 for s,m in C.items():
  if s:
   l,u=exp_fixed(b*root_hi(s))
   # cosh monotone, exact upper at argument upper
   z+=m*(u+1/l)/2
 return F(ceil(ln_hi(z)*10**9/7),10**9)
# Product dimer improved energy -3/2-1/80 per site;
# free hopping min >= -sqrt(6) kappa per site (trace norm via Tr h^2), sqrt(6)/3 <817/1000
K=F(817,1000);assert K*K>F(2,3)
# m^2>=E1-I sqrt(k+E1/2)-delta; star entropy s<=A-(6b/7)*E1
# E1 >= (1/2+1/240-K*k-t*A/3)/(1-2tb/7).
rows=[("weak hopping",F(7,20),F(1,40),F(13,5),F(1,100)),("stronger hopping",F(1,4),F(1,20),F(14,5),F(1,100)),("pair-only",F(2,5),F(0),F(53,20),F(3,100)),("nonzero hopping near max",F(1,10),F(1,10),F(14,5),F(1,1000))]
for label,t,k,b,target in rows:
 A=star_A(b)
 # lower E decreases with t: derivative sign 2b/7*(1/2+1/240-K*k)-A/3<0 across k>=0.
 assert 2*b/7*(F(1,2)+F(1,240)) < A/3
 assert 1-2*t*b/7>0
 E=(F(1,2)+F(1,240)-K*k-t*A/3)/(1-2*t*b/7)
 assert E>i*i/8
 m=E-i*root_hi(k+E/2)-D*t
 assert m>target,(label,m,target)
 print(label,"T/g",t,"kappa/g",k,"b",b,"A upper",A,"m2 >",m,"pair/N >",m/2)
