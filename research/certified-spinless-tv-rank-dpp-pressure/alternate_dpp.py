from fractions import Fraction as F
from math import isqrt
from functools import lru_cache
from itertools import product
from pathlib import Path
import json
Q=10**42
def fl(x):x=F(x)*Q;return x.numerator//x.denominator
def ce(x):return -fl(-x)
class J:
 def __init__(self,a=0,b=None,raw=False):
  if isinstance(a,J):self.l,self.h=a.l,a.h
  elif raw:self.l,self.h=a,b
  else:
   self.l=fl(a);self.h=ce(a if b is None else b)
  assert self.l<=self.h
 def L(self):return F(self.l,Q)
 def H(self):return F(self.h,Q)
 def __add__(x,y):y=J(y);return J(x.l+y.l,x.h+y.h,True)
 __radd__=__add__
 def __neg__(x):return J(-x.h,-x.l,True)
 def __sub__(x,y):return x+-J(y)
 def __rsub__(x,y):return J(y)+-x
 def __mul__(x,y):
  y=J(y);z=[a*b for a in [x.L(),x.H()]for b in [y.L(),y.H()]];return J(min(z),max(z))
 __rmul__=__mul__
 def __truediv__(x,y):
  y=J(y);assert y.l*y.h>0
  z=[a/b for a in [x.L(),x.H()]for b in [y.L(),y.H()]];return J(min(z),max(z))
 def __rtruediv__(x,y):return J(y)/x
 def sqrt(x):
  assert x.l>=0;return J(isqrt(x.l*Q),isqrt(x.h*Q)+1,True)
@lru_cache(None)
def epoint(x):
 if x<0:return 1/epoint(-x)
 k=0
 while x>F(1,2):x/=2;k+=1
 t=F(1);a=t
 for j in range(1,52):t*=x/j;a+=t
 tail=t*x/52/(1-x/53);r=J(a,a+tail)
 for j in range(k):r=r*r
 return r
def ex(x):
 x=J(x);return J(epoint(x.L()).L(),epoint(x.H()).H())
def logunit(y):
 z=(y-1)/(y+1);a=2*sum(z**(2*j+1)/(2*j+1)for j in range(48));e=2*abs(z)**97/(97*(1-z*z));return a-e,a+e
L2,H2=logunit(F(2))
def lnpt(x):
 assert x>0
 n=x.numerator.bit_length()-x.denominator.bit_length()
 y=x/F(2)**n
 if y<1:y*=2;n-=1
 if y>2:y/=2;n+=1
 a,b=logunit(F(fl(y),Q))[0],logunit(F(ce(y),Q))[1]
 return a+min(n*L2,n*H2),b+max(n*L2,n*H2)
def lg(x):x=J(x);return J(lnpt(x.L())[0],lnpt(x.H())[1])
@lru_cache(None)
def trig(L):
 if L==1:return [J(1)]
 c=J(2).sqrt()/2
 z=L//8
 while z>1:c=((1+c)/2).sqrt();z//=2
 out=[J(1),c]
 for i in range(2,L//2+1):out.append(2*c*out[-1]-out[-2])
 return out+[out[L-i]for i in range(L//2+1,L)]
def cs(k,L):return trig(L)[k%L]
def cp(A,k):
 z=[J(1)]+[J(0)]*k
 for a in A:
  z=[z[0]]+[z[j]+a*z[j-1]for j in range(1,k+1)]
 return z
def patch(K,shape,V,T):
 a,b=shape;X=list(product(range(a),range(b)));m=len(X)
 E=[(i,j,F(a,a-1)if x!=u else F(b,b-1))for i,(x,y)in enumerate(X)for j,(u,v)in enumerate(X)if j>i and ((u-x,v-y)==(1,0)or (u-x,v-y)==(0,1))]
 A=[[K[abs(x-u),abs(y-v)]for u,v in X]for x,y in X]
 @lru_cache(None)
 def determinant(rows,columns):
  if not rows:return J(1)
  i=rows[0];return sum((-1)**a*A[i][j]*determinant(rows[1:],columns[:a]+columns[a+1:])for a,j in enumerate(columns))
 M=[determinant(tuple(i for i in range(m)if s>>i&1),tuple(i for i in range(m)if s>>i&1))for s in range(1<<m)]
 # exact Möbius inversion of occupation inclusion probabilities
 P=M[:]
 for i in range(m):
  for s in range(1<<m):
   if not s>>i&1:P[s]=P[s]-P[s|1<<i]
 Z=J(0)
 for s,p in enumerate(P):
  p=J(max(0,p.l),min(Q,p.h),True)
  v=sum(w for i,j,w in E if s>>i&1 and s>>j&1)
  Z+=p*epoint(-F(V,T)*v)
 assert Z.l>0
 return Z
rows=json.loads(Path('rows.json').read_text())
count=0;extreme=[]
for r in rows:
 d,V,T,mu=r['d'],r['V'],r['T'],F(r['mu'])
 a,b=(32,1)if d==1 else (8,8);N=a*b;k=N//2
 modes=list(product(range(a),range(b)))
 E=[2*cs(x,a)+(2*cs(y,b)if d==2 else J(0))for x,y in modes]
 A=[ex((e+mu)/T)for e in E];B=[ex(e/T)for e in E];p=[v/(1+v)for v in A]
 free=cp(B,k)[k]
 P=sum(lg(1+v)for v in A)/N
 coeff=cp(A,k);den=J(1)
 for v in A:den*=1+v
 cdflo=sum(coeff).L()/den.H();cdfhi=sum(coeff).H()/den.L()
 assert cdflo>=F(r['cdf_lower'])
 assert coeff[-1].H()/den.L()<=F(r['pk_upper'])
 # Important: do not quantize tiny probability before taking log!
 logcdf=J(lnpt(cdflo)[0],lnpt(cdfhi)[1])
 if d==2 and V==4 and T==2:
  assert cdfhi<F(1,2**90);extreme=[str(cdflo),str(cdfhi),str(logcdf.L()),str(logcdf.H())]
 K={(i,j):sum(q*cs(i*x,a)*cs(j*y,b)for q,(x,y)in zip(p,modes))/N for i,j in product(range(8),range(2))}
 for i,sh in enumerate(r['shapes']):
  Z=patch(K,sh,V,T);m=sh[0]*sh[1];A0=mu/2-T*(P+lg(Z)/m);B0=-T*lg(free)/N-T*lg(Z)/m+T*logcdf/N
  assert A0.L()>=F(r['GTcirc'][i])and A0.H()<=F(r['GC_upper_formula'][i]),(d,V,T,sh)
  assert B0.L()>=F(r['GTcorrected'][i]),(d,V,T,sh)
  assert B0.L()>A0.H()
  count+=1
 assert (-T*lg(free)/N).L()>=F(r['free_lower'])
print('ALT 18 rank CDF/free and 45 shape direct Möbius/DPP bounds PASS',count,'extreme log',extreme[2:])
