"""Independent Gaussian-Hermite quadrature + adaptive Laplace integration.
Diagnostic of analytic matrices, not used to certify a bound."""
import json, math, numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh
from numpy.polynomial.hermite import hermgauss
from functools import lru_cache
from fractions import Fraction as F
from extended_chain import basis
from numpy.polynomial import Legendre, Polynomial
X,W=hermgauss(12);W=W/math.sqrt(math.pi)
@lru_cache(None)
def pair(a,b,r,u,v,j,k,m,lam,offsets):
 a,b,r,lam=float(a),float(b),float(r),float(lam)
 p=a+b;P=b*r/p;sep=math.exp(-a*b/p*r*r);M=(u+v)//2
 def moments(t,z):
  pp=p+t*t; zz=(p*P+t*t*z)/pp; x=zz+X/np.sqrt(pp)
  f=x**j;g=(x-r)**k
  rad=math.factorial(M)/(2*pp**(M+1))
  return sep*np.exp(-p*t*t/pp*(P-z)**2)*rad*np.dot(W,f*g)/np.sqrt(pp)
 x=P+X/math.sqrt(p);f=x**j;g=(x-r)**k
 df=(j*x**(j-1) if j else 0)-2*a*x*f
 dg=(k*(x-r)**(k-1) if k else 0)-2*b*(x-r)*g
 rad=lambda n:math.factorial(n)/(2*p**(n+1))
 txy=(u*v+m*m)*rad(M-1) if u*v+m*m else 0
 txy+=-2*(u*b+v*a)*rad(M)+4*a*b*rad(M+1)
 S=sep*rad(M)*np.dot(W,f*g)/math.sqrt(p)
 T=sep*(txy*np.dot(W,f*g)+rad(M)*np.dot(W,df*dg))/(2*math.sqrt(p))
 V=sum(quad(lambda t:2/math.sqrt(math.pi)*moments(t,z),lam,np.inf,epsabs=2e-10,epsrel=2e-10)[0] for z in offsets)
 return S,T,V
def transform(name,m,block,N):
 source=next(x for x in json.load(open('basis_sources.json')) if x['name']==name)
 shells=[]
 for line in source['body'].splitlines():
  a=line.split()
  if not a or a[0][0]=='#':continue
  if a[0]=='H':shells.append(('SPDFGHI'.index(a[1]),[]));continue
  shells[-1][1].append(list(map(F,a)))
 cols=[]
 for l,rows in shells:
  if l<m:continue
  poly=Legendre.basis(l).deriv(m).convert(kind=Polynomial).coef
  for col in range(1,len(rows[0])):
   v=np.zeros(len(block))
   for a,*coeff in rows:
    for k in range((l-m)//2+1):
     h=l-m-2*k
     for u in range(k+1):
      rp=m+2*u;z=h+2*(k-u)
      v[block.index((a,rp,z))]+=float(coeff[col-1])*float(a)**((2*l+3)/4)*poly[h]*math.comb(k,u)
   cols.append(v)
 return np.kron(np.eye(N),np.column_stack(cols))
def evaluate(N,R,name,lam,q,mu):
 R=F(R);lam=F(lam);q=F(q);mu=F(mu)
 blocks,_=basis(name);levels=[]
 for m,block in blocks.items():
  bs=len(block);d=N*bs
  S=np.zeros((d,d));A=S.copy()
  for i in range(d):
   c,x=divmod(i,bs);a,u,j=block[x]
   for l in range(i,d):
    e,y=divmod(l,bs);b,v,k=block[y]
    r=(e-c)*R;offs=tuple(float((z-c)*R) for z in range(N))
    s,t,V=pair(a,b,r,u,v,j,k,m,lam,offs)
    if q!=1: V=float(q)*V+float(1-q)*pair(a,b,r,u,v,j,k,m,F(0),offs)[2]
    S[i,l]=S[l,i]=s;A[i,l]=A[l,i]=t-V
  C=transform(name,m,block,N);ev=eigh(C.T@A@C,C.T@S@C,eigvals_only=True);levels.extend(np.repeat(ev,1 if m==0 else 2));print(m,len(ev),ev[:5],flush=True)
 l2=1/math.sqrt(2/float(lam)**2-1/float(mu)**2)
 C=-(N*float(mu)+N*float(q)**2*l2)/math.sqrt(math.pi)
 for k in range(1,N):
  r=float(k*R);C+=(N-k)*(1-float(q)**2*math.erf(l2*r))/r
 print('numeric lower unconstrained rounding',(C+2*sum(sorted(levels)[:N//2]))/N,flush=True)
if __name__=='__main__':
 import sys
 evaluate(int(sys.argv[1]),*sys.argv[2:])
