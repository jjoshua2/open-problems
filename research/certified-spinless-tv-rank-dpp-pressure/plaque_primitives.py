from fractions import Fraction as F
from math import ceil,floor,isqrt
from pathlib import Path
from functools import lru_cache
from itertools import combinations
import sympy as S
import json,subprocess
S0=10**35
def lo(x):return floor(F(x)*S0)
def hi(x):return ceil(F(x)*S0)
def exp_pos(x):
 assert x>=0;k=0
 while x>F(1,2):x/=2;k+=1
 a=F(1);term=F(1)
 for i in range(1,48):term*=x/i;a+=term
 tail=term*x/48/(1-x/49)
 l,u=lo(a),hi(a+tail)
 for _ in range(k):l=l*l//S0;u=-(-u*u//S0)
 return l,u
def exp_fixed(x):
 if x>=0:return exp_pos(x)
 l,u=exp_pos(-x);assert l>0
 return S0*S0//u,-(-S0*S0//l)
def ln_unit(x):
 assert 1<=x<=2;z=(x-1)/(x+1);m=48
 a=2*sum(z**(2*i+1)/F(2*i+1)for i in range(m))
 return a,a+2*z**(2*m+1)/((2*m+1)*(1-z*z))
L2=ln_unit(F(2))
def log_upper_lower(x):
 x=F(x);assert x>0;k=x.numerator.bit_length()-x.denominator.bit_length()
 if k>=0:y=x/(2**k)
 else:y=x*2**(-k)
 if y<1:y*=2;k-=1
 elif y>=2:y/=2;k+=1
 # Reduce large rational to directed 10^-26 mantissa before Taylor.
 q=10**26;yl=F(floor(y*q),q);yh=F(ceil(y*q),q)
 a=ln_unit(yl)[0];b=ln_unit(yh)[1]
 return a+k*L2[k<0],b+k*L2[k>=0]
def basis(N,nu,nd):
 return [sum(1<<(2*i) for i in a)+sum(1<<(2*j+1)for j in b)for a in combinations(range(N),nu)for b in combinations(range(N),nd)]
def hop(w,a,b):
 if not(w>>a&1) or w>>b&1:return None
 s=(-1)**((w&((1<<a)-1)).bit_count());w^=1<<a;s*=(-1)**((w&((1<<b)-1)).bit_count());return w^(1<<b),s
def H(N,nu,nd,U,t):
 W=basis(N,nu,nd);D={w:i for i,w in enumerate(W)};A=S.zeros(len(W))
 E=[(0,1)]if N==2 else [(0,1),(0,2),(1,3),(2,3)]
 for i,w in enumerate(W):
  A[i,i]=S.Rational(U)*sum((w>>(2*j))&3==3 for j in range(N))-S.Rational(U)*(nu+nd)/2
  for a,b in E:
   for x,y in ((a,b),(b,a)):
    for s in (0,1):
     z=hop(w,2*x+s,2*y+s)
     if z:A[D[z[0]],i]-=S.Rational(t)*z[1]
 assert A==A.T
 return A
@lru_cache(None)
def spectra(U,t):
 out={}
 for i in range(5):
  for j in range(5):
   A=H(4,i,j,U,t);p=A.charpoly().as_poly();ints=p.intervals(eps=S.Rational(1,10**12))
   # Exact rational Sturm root isolation, multiplicities sum full matrix dim.
   assert sum(m for z,m in ints)==A.rows
   out[i,j]=[(F(a),F(b),m)for(a,b),m in ints]
 return out
@lru_cache(None)
def logZ(U,t,T,p,V=64):
 Z={}
 for k,es in spectra(U,t).items():
  l=u=0
  for a,b,m in es:
   l+=m*exp_fixed(-b/T)[0];u+=m*exp_fixed(-a/T)[1]
  Z[k]=(l,u)
 A={(0,0):(1,1)}
 for _ in range(V//4):
  B={}
  for(i,j),(l,u)in A.items():
   for (a,b),(v,w)in Z.items():
    if i+a>p or j+b>p:continue
    x,y=B.get((i+a,j+b),(0,0));B[i+a,j+b]=(x+l*v,y+u*w)
  A=B
 l,u=A[p,p];assert l>0
 scale=S0**(V//4)
 return log_upper_lower(F(l,scale))[0],log_upper_lower(F(u,scale))[1]
def free_cap(p):
 # cos(pi*j/4) exact values 0,±1,±sqrt(2)/2; rational upper of each cos to lower each epsilon.
 q=10**30;r=F(isqrt(2*q*q),q)
 cv=[F(1),(r+F(1,q))/2,F(0),-r/2,F(-1),-r/2,F(0),(r+F(1,q))/2]
 e=sorted(-2*(a+b)for a in cv for b in cv)
 return -2*sum(e[:p])/F(512)
