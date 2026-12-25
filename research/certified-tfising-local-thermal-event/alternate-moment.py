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

import math,numpy as np
def pa(a,b):return [(a[i]if i<len(a)else 0)+(b[i]if i<len(b)else 0)for i in range(max(len(a),len(b)))]
def pm(a,b):
 z=[F(0)]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):z[i+j]+=x*y
 return z
@lru_cache(None)
def coeff(T,kind,upper,k=14):
 beta=1/T
 angles=[2*math.pi*j/(2*k+1)for j in range(1,k+1)]if upper else [(2*j-1)*math.pi/(2*k)for j in range(1,k+1)]
 ss=[F(round(1e6*math.sqrt(2-2*math.cos(x))),10**6)for x in angles];xs=[x*x for x in ss]
 assert len(set(xs))==k and min(xs)>0
 z=[F(1)];bases=[];vals=[]
 for x in xs:z=pm(z,[x*x,-2*x,1])
 for s,x in zip(ss,xs):
  a,b=exp(-2*beta*s);t=((1-b)/(1+b),(1-a)/(1+a));g=(4*a/(1+a)**2,4*b/(1+b)**2)
  if kind=='f':vals.extend(((t[0]/s,t[1]/s),((beta*s*g[0]-t[1])/(2*s**3),(beta*s*g[1]-t[0])/(2*s**3))))
  else:vals.extend((g,(-beta*g[1]*t[1]/s,-beta*g[0]*t[0]/s)))
  P=[F(1)]
  for y in xs:
   if y!=x:P=pm(P,[-y/(x-y),1/(x-y)])
  d=sum(i*c*x**(i-1)for i,c in enumerate(P)if i);PP=pm(P,P)
  bases.extend((pm(PP,[1+2*x*d,-2*d]),pm(PP,[-x,1])))
 if upper:
  bases=[pa(p,pm(z,[-p[0]/z[0]]))for p in bases]+[[v/z[0]for v in z]]
  vals.append((beta,beta)if kind=='f'else(F(1),F(1)))
 n=len(bases)
 for j,p in enumerate(bases):
  for i,x in enumerate(xs):
   assert sum(c*x**u for u,c in enumerate(p))==int(j==2*i)
   assert sum(u*c*x**(u-1)for u,c in enumerate(p)if u)==int(j==2*i+1)
  if upper:assert p[0]==int(j==n-1)
 Q=10**65;out=[]
 for i in range(n):
  a=F(0)
  for p,v in zip(bases,vals):
   c=p[i]if i<len(p)else F(0);a+=c*v[int(c>=0 if upper else c<0)]
  a*=Q;out.append(F(-(-a.numerator//a.denominator)if upper else a.numerator//a.denominator,Q))
 return out
def qmom(N,b):
 B=np.eye(N,dtype=object)
 for i in range(1,N):B[i,i-1]=-1
 M=B@B.T;u=np.zeros(N,dtype=object);v=u.copy();u[b]=1;v[b-1]=1;v[b]=-1
 out=[]
 for q in (u+v,u-v):
  r=q.copy();z=[]
  for k in range(29):
   z.append(int(q@r));r=M@r
  out.append(z)
 return out
for N,b in [(10,1),(10,5),(200,1),(200,100)]:
 m,n=qmom(N,b)
 for T in map(F,['.1','.2','.3','.4','.5','.8','1']):
  iv=[]
  for kind in ('f','g'):
   lo,hi=coeff(T,kind,False),coeff(T,kind,True);r=sum(x*y for x,y in zip(lo,m)),sum(x*y for x,y in zip(hi,m));s=sum(x*y for x,y in zip(lo,n)),sum(x*y for x,y in zip(hi,n));assert r[0]<=r[1] and s[0]<=s[1]
   iv.append(scale(diff(s,r),F(1,4)))
  p,d,*_=conditional(N,b,T);directC=diff(scale(p,2),(F(1),F(1)))
  assert iv[0][0]<=directC[1] and directC[0]<=iv[0][1] and iv[1][0]<=d[1] and d[0]<=iv[1][1]
  if T>=F('.2'):assert iv[1][0]>0 or iv[1][1]<0
  print('alternate moment',N,b,T,'Cwidth',float(iv[0][1]-iv[0][0]),'Dwidth',float(iv[1][1]-iv[1][0]),'Dsign',1 if iv[1][0]>0 else -1 if iv[1][1]<0 else 0,flush=True)
