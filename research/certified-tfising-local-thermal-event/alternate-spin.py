import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from fractions import Fraction as F
from decimal import Decimal as D,Context,ROUND_FLOOR,ROUND_CEILING,ROUND_HALF_EVEN
from math import isqrt
from functools import lru_cache
import json
L=Context(prec=70,rounding=ROUND_FLOOR);H=Context(prec=70,rounding=ROUND_CEILING);C=Context(prec=70,rounding=ROUND_HALF_EVEN)
def dec(f,c):f=F(f);return c.divide(D(f.numerator),D(f.denominator))
@lru_cache(None)
def exp(x):return F(C.next_minus(C.exp(dec(x,L)))),F(C.next_plus(C.exp(dec(x,H))))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def diff(a,b):return add(a,neg(b))
def mul(a,b):
 q=[x*y for x in a for y in b];return min(q),max(q)
def div(a,b):
 assert b[0]>0
 return mul(a,(1/b[1],1/b[0]))
def sumI(a):
 z=(F(0),F(0))
 for x in a:z=add(z,roundI(x))
 return roundI(z)
def scale(a,k):return mul(a,(F(k),F(k)))
def roundI(a,Q=10**34):
 x,y=[t*Q for t in a];return F(x.numerator//x.denominator,Q),F(-(-y.numerator//y.denominator),Q)
def arctan(q,n):
 a=sum(F((-1)**k,(2*k+1)*q**(2*k+1))for k in range(n));b=a+F((-1)**n,(2*n+1)*q**(2*n+1))
 return min(a,b),max(a,b)
PI=diff(scale(arctan(5,33),16),scale(arctan(239,19),4))
@lru_cache(None)
def cospi(r):
 r=F(r)%2
 if r>1:r=2-r
 sgn=1
 if r>F(1,2):r=1-r;sgn=-1
 if r==0:return (F(sgn),F(sgn))
 if r==F(1,2):return (F(0),F(0))
 # Midpoint rational cosine Taylor and Lipschitz angle reserve.
 a,b=scale(PI,r);x=(a+b)/2;rad=(b-a)/2;y=term=F(1)
 for k in range(1,24):term=-term*x*x/((2*k-1)*(2*k));y+=term
 tail=-term*x*x/(47*48)
 return roundI(scale((min(y,y+tail)-rad,max(y,y+tail)+rad),sgn))
def sqrtI(a):
 Q=10**20;lo,hi=a
 l=isqrt(max(F(0),lo).numerator*Q*Q//max(F(0),lo).denominator);u=isqrt(hi.numerator*Q*Q//hi.denominator)
 return F(l,Q),F(u+(F(u*u,Q*Q)<hi),Q)
@lru_cache(None)
def local(N,bond):
 s=[];w=[]
 for j in range(N):
  r=F(2*j+1,2*N+1);c=cospi(r)
  s.append(sqrtI(diff((F(2),F(2)),scale(c,2))))
  # Independent product-to-sum identity, no half-angle products.
  v=diff(add((F(1),F(1)),cospi((2*bond+1)*r)),add(cospi(2*bond*r),c))
  w.append(scale(v,F(2,2*N+1)))
 assert sumI(w)[0]<=1<=sumI(w)[1];assert min(v[0]for v in s)>0
 return s,w
@lru_cache(None)
def fg(s,T):
 a,b=exp(-2*s/T);t=((1-b)/(1+b),(1-a)/(1+a));g=(4*a/(1+a)**2,4*b/(1+b)**2)
 return roundI(t),roundI(g)
def D_range(N,bond,a,b,deriv=False):
 ss,ww=local(N,bond);z=[]
 for (s,t),w in zip(ss,ww):
  if deriv:
   _ta,ga=fg(t,a);_tb,gb=fg(s,b)
   lo_t=fg(s,b)[0][0];hi_t=fg(t,a)[0][1]
   v=(2*s/(b*b)*ga[0]*lo_t,2*t/(a*a)*gb[1]*hi_t)
  else:v=(fg(t,a)[1][0],fg(s,b)[1][1])
  z.append(mul(w,v))
 return sumI(z)
def conditional(N,bond,T):
 ss,ww=local(N,bond);corr=[];mean=[]
 for (s,t),w in zip(ss,ww):
  # tanh(s/T)/s decreasing, s*tanh(s/T) increasing.
  a,b=fg(t,T)[0],fg(s,T)[0]
  corr.append(mul(w,(a[0]/t,b[1]/s)))
  mean.append((-t*a[1],-s*b[0]))
 p=scale(add((F(1),F(1)),sumI(corr)),F(1,2));d=D_range(N,bond,T,T);E=sumI(mean)
 EA=diff(E,div(d,scale(p,2)));EB=add(E,div(d,scale(diff((F(1),F(1)),p),2)))
 return tuple(roundI(x)for x in (p,d,EA,EB))

import numpy as np
from math import factorial
N=4;n=1<<N;R=8;H0=np.zeros((n,n),dtype=object)
for w in range(n):
 z=[(-1)**((w>>i)&1)for i in range(N)]
 H0[w,w]=-sum(z[i]*z[i+1]for i in range(N-1))
 for i in range(N):H0[w,w^(1<<i)]=-1
G=R*np.eye(n,dtype=object)-H0
# |H|<=7 from sum of term norms so G PSD norm<=15.
K=256;P=np.eye(n,dtype=object);powers=[]
for k in range(K+2):powers.append([int(P[i,i])for i in range(n)]);P=P@G
for b in (1,2):
 A=[w for w in range(n)if (w>>(b-1))%2==(w>>b)%2];B=[w for w in range(n)if w not in A]
 for T in map(F,['.2','.5','.8']):
  beta=1/T;ratio=15*beta/F(K+2);assert ratio<1
  tail=(15*beta)**(K+1)/factorial(K+1)/(1-ratio)
  Z=[];Y=[]
  fac=F(1)
  for ids in(A,B):
   z=y=F(0)
   fac=F(1)
   for k in range(K+1):
    z+=fac*sum(powers[k][i]for i in ids);y+=fac*sum(powers[k+1][i]for i in ids);fac*=beta/(k+1)
   Z.append((z,z+len(ids)*tail));Y.append((y,y+15*len(ids)*tail))
  p=Z[0][0]/(Z[0][0]+Z[1][1]),Z[0][1]/(Z[0][1]+Z[1][0])
  EA=diff((F(R),F(R)),div(Y[0],Z[0]));EB=diff((F(R),F(R)),div(Y[1],Z[1]))
  pp,d,aa,bb=conditional(N,b,T)
  for u,v in[(p,pp),(EA,aa),(EB,bb)]:assert u[0]<=v[1] and v[0]<=u[1]
  print('alternate full spin trace PASS',N,b,T,'p',tuple(map(float,p)),'EA',tuple(map(float,EA)),'EB',tuple(map(float,EB)),flush=True)
