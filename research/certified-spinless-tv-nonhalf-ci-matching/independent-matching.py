import json,sys
from fractions import Fraction as F
from math import comb
from functools import lru_cache
data=json.load(sys.stdin);CI,P,rows,oldrows=data
rho=F(13,36);d=1-2*rho;G=10**45
def fl(x):return x.numerator//x.denominator
def ce(x):return -fl(-x)
def dn(x,s=10**12):return F(fl(x*s),s)
def up(x,s=10**12):return F(ce(x*s),s)
def mullo(a,b):return a*b//G
def mulhi(a,b):return -(-a*b//G)
@lru_cache(None)
def normlog(x):
 assert 1<=x<=2
 z=(x-1)/(x+1);l=fl(z*G);u=ce(z*G)
 l2=mullo(l,l);u2=mulhi(u,u);a,b=l,u;sl=su=0
 for k in range(50):
  sl+=2*a//(2*k+1);su+=-(-2*b//(2*k+1))
  a=mullo(a,l2);b=mulhi(b,u2)
 # tail < 2/(3^101*101*(1-1/9)) < 10^-45
 assert F(2,3**101*101)*F(9,8)<F(1,G)
 return F(sl,G),F(su+1,G)
@lru_cache(None)
def log(x):
 assert x>0
 if x<1:
  a,b=log(1/x);return -b,-a
 k=0
 while x>2:x/=2;k+=1
 a,b=normlog(x);l,h=normlog(F(2))
 return a+k*l,b+k*h
@lru_cache(None)
def cost(x):
 l,u=log(x)
 a,b=up(-u,10**16),up(-l,10**16)
 assert a==b
 return b
a,b=log(F(comb(36,13)));S=up(b/36,10**16);assert S==up(a/36,10**16)
old={F(0):F(-7,9),F('.01'):F(-125143,161280),F('.1'):F(-439,576),F(1):F(-10811,14400),F(10):F(-4151,7200)}
new={**old,F(1):F(-1898387,2700000),F(10):F(-9018767,21600000)}
U={F(r['V']):F(r['U'])for r in CI if F(r['V'])!=10};U[F(10)]=F(P['U'])
def Cinterval(V,E,L):
 # alternate equality-saturating direct domain for each anchor
 x=[F(0)];y=[2*rho]
 for j,l in L.items():
  if j>V:x.append((l-E)/(j-V))
  elif j<V:y.append((l-E)/(j-V))
 return max(x),min(y)
def check_bound(V,E,L,out):
 lo,hi=Cinterval(V,E,L);a,b,B,c,k=map(F,out)
 assert a==dn(lo) and b==up(hi) and c==dn(rho*rho-hi/2) and k==dn(4*rho-1-2*hi)
 if V*lo-E<0:assert B==0;return
 def Fmin(B):
  # direct quadratic min of squared sqrt test
  fun=lambda C:d*d+(V*C-E)**2/4-(d+C+2*B)**2
  arr=[lo,hi]
  A=V*V/4-1
  if A>0:
   x=(V*E/2+2*(d+2*B))/(2*A)
   if lo<x<hi:arr.append(x)
  return min(map(fun,arr))
 assert B==0 or Fmin(B)>=0
 assert B==F(1,2) or Fmin(B+F(1,10**12))<0
def refine(V,E,L):
 lo,hi=Cinterval(V,E,L)
 best=S
 for i in range(7):
  c0=max(F(1,10000),min(2*rho-F(1,10000),lo+(hi-lo)*F(i,6)))
  b=rho-c0/2
  for k in map(F,['0','.25','.5','.75','.9','.97']):
   log00,log11,logplus,logminus=map(cost,[d+c0/2,c0/2,b*(1+k),b*(1-k)])
   assert logplus<=logminus
   # affine pieces on domains C≤E/V and C≥E/V, max at endpoints.
   c=E/V
   A=(log00*d+(logplus+logminus)*rho)/2
   B=(log00+log11-logplus-logminus)/4
   aff=[]
   if lo<=min(c,hi):aff.append(max(A+B*lo,A+B*min(c,hi)))
   if max(lo,c)<=hi:
    A-=(logplus-logminus)*E/8;B+=(logplus-logminus)*V/8
    aff.append(max(A+B*max(c,lo),A+B*hi))
   best=min(best,max(aff))
 return best
for row in rows:
 V,T=F(row['V']),F(row['T']);E=U[V]+T*S
 check_bound(V,E,old,row['old']);check_bound(V,E,new,row['anchor'])
 if T:
  for i in range(5):E=min(E,U[V]+T*refine(V,E,new))
 check_bound(V,E,new,row['matching']);assert up(E)==F(row['Eupper'])
 # verify pre-checkpoint old rows all exact; historic dimension log slightly different by upward<1e-16
 o=next(r for r in oldrows if r['V']==row['V'] and r['T']==row['T'])
 assert o['old']==row['old'] and o['new']==row['anchor']
print("all36 independent directed log/affine/PPT endpoint & next-grid checks PASS")
for typ,a,b in [('anchor','old','anchor'),('matching','anchor','matching'),('combined','old','matching')]:
 counts=[sum(r[a][i]!=r[b][i]for r in rows) for i in range(5)]
 print(typ,counts,sum(any(r[a][i]!=r[b][i]for i in range(5))for r in rows))
