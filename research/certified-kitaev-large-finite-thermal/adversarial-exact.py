# Exact brute-force negative/positive multi-term, extra loop and odds test for scalable Gibbs envelope.
from fractions import Fraction as F
from itertools import product
from math import prod
import random
r=random.Random(55281)
def ev(c,z):return sum(v*(-1)**((m&z).bit_count()%2)for m,v in c.items())
def pow2(n):return F(2**n)if n>=0 else F(1,2**(-n))
def affine(c,N,lower):
 d=[2*c.get(1<<i,0)for i in range(N)]
 for m,v in c.items():
  if m.bit_count()>1 and (v>0 if lower else v<0):
   for i in range(N):
    if m>>i&1:d[i]+=2*v
 return sum(c.values()),d
def mass(C,d,Np):
 a=[F(1)]
 for x in d[:Np]:
  b=[F(0)]*(len(a)+1)
  for k,y in enumerate(a):b[k]+=y;b[k+1]+=y*pow2(-x)
  a=b
 return [pow2(C)*x*prod(1+pow2(-v)for v in d[Np:])for x in a]
def bino(p):
 a=[F(1)]
 for x in p:
  b=[F(0)]*(len(a)+1)
  for k,y in enumerate(a):b[k]+=y*(1-x);b[k+1]+=y*x
  a=b
 return a
for trial in range(200):
 N=r.randrange(2,7);Np=N-r.randrange(2);K=1<<N
 U={m:r.randrange(-3,4)for m in range(K)if r.randrange(4)==0};U[0]=r.randrange(-3,4)
 # L differs by signed polynomial with guaranteed nonnegative slack.
 de={m:r.randrange(-2,3)for m in range(1,K)if r.randrange(8)==0};de[0]=sum(abs(v)for v in de.values())+r.randrange(3)
 L={m:U.get(m,0)-de.get(m,0)for m in set(U)|set(de)}
 ell=[r.randrange(ev(L,z),ev(U,z)+1)for z in range(K)]
 Cu,du=affine(U,N,False);Cl,dl=affine(L,N,True)
 for z in range(K):
  assert Cl-sum(dl[i]for i in range(N)if z>>i&1)<=ell[z]<=Cu-sum(du[i]for i in range(N)if z>>i&1)
 A,H=mass(Cl,dl,Np),mass(Cu,du,Np);actual=[F(0)]*(Np+1)
 for z,l in enumerate(ell):actual[(z&((1<<Np)-1)).bit_count()]+=pow2(l)
 assert all(a<=b<=c for a,b,c in zip(A,actual,H))
 Dmax=de[0]+sum(abs(v)for m,v in de.items()if m);lows=[];highs=[]
 for i in range(Np):
  central=-2*U.get(1<<i,0);rest=2*sum(abs(c)for m,c in U.items()if m.bit_count()>1 and m>>i&1)
  a=pow2(central-rest-Dmax);b=pow2(central+rest+Dmax)
  lows.append(a/(1+a));highs.append(b/(1+b))
  for z in range(K):
   if not (z>>i&1):assert central-rest-Dmax<=ell[z|(1<<i)]-ell[z]<=central+rest+Dmax
 pmin,pmax=bino(lows),bino(highs);assert sum(pmin)==sum(pmax)==1
 for k in range(1,Np+1):
  p=sum(actual[k:])/sum(actual)
  lo=sum(A[k:])/(sum(A[k:])+sum(H[:k]));hi=sum(H[k:])/(sum(H[k:])+sum(A[:k]))
  assert max(lo,sum(pmin[k:]))<=p<=min(hi,sum(pmax[k:]))
print('PASS 200 exact rational fully enumerated adversarial signed-polynomial/loop envelope and conditional stochastic count cases')
