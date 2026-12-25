import sympy as S,json
from fractions import Fraction as F
from itertools import product
from math import comb,prod,factorial
D=json.load(open('results.json'));U=F(-305319811,200000000);MU=4*(U+2)
def psd(A):
 assert A==A.T
 # real eigenvalues; det(tI+A) coefficients nonnegative preclude positive root.
 assert all(c>=0 for c in (-A).charpoly().all_coeffs())
for a in range(4):
 for b in range(a,4):
  j=(1,a,b);basis=[v for v in product(*(range(-x,x+1) for x in j)) if sum(v)==0]
  n=len(basis);idx={v:i for i,v in enumerate(basis)}
  G=S.diag(*(S.Rational(1,prod(comb(2*x,m+x) for x,m in zip(j,v))) for v in basis))
  def cas(p,q):
   H=S.zeros(n)
   for col,v in enumerate(basis):
    H[col,col]=j[p]*(j[p]+1)+j[q]*(j[q]+1)+2*v[p]*v[q]
    for k,l in [(p,q),(q,p)]:
     if v[k]<j[k] and v[l]>-j[l]:
      w=list(v);w[k]+=1;w[l]-=1
      H[idx[tuple(w)],col]=(j[k]-v[k])*(j[l]+v[l])
   assert G*H==H.T*G
   return H
  I=S.eye(n);A=cas(0,1);B=cas(0,2);C=A+B
  def proj(H,j):
   vals=list(range(abs(1-j),j+2))
   return [S.zeros(n) if s not in vals else S.prod([ (H-k*(k+1)*I)/S.Rational(s*(s+1)-k*(k+1)) for k in vals if k!=s],start=I) for s in range(5)]
  P=[x+y for x,y in zip(proj(A,a),proj(B,b))]
  for r in D['ground']+D['temperature']:
   w=r.get('w',[0,-1,0,0,0]);l=F(r.get('lam',r.get('lambda_')));c=F(r['c'])
   psd(G*(c*I+l*C-sum((v*p for v,p in zip(w,P)),S.zeros(n))))
  K=P[1].nullspace()
  if K:
   Q=S.Matrix.hstack(*K);psd(Q.T*G*(C-S.Rational(16,3)*I)*Q)
  print(a,b,n,len(K),'all PSD PASS')
# independently bound exponentials directly Taylor positive series through degree120;
# independently bound log by atanh without scaling (128 terms sufficient after z decomposition).
def exup(x):return 1/sum(x**k/F(factorial(k)) for k in range(121))
def lnup(x):
 k=0
 while x>2:x/=2;k+=1
 def f(x):
  z=(x-1)/(x+1);return sum(2*z**(2*i+1)/F(2*i+1) for i in range(100))+2*z**201/(201*(1-z*z))
 return f(x)+k*f(F(2))
for r in D['temperature']:
 b,t,l,c=map(F,[r['beta'],r['T'],r['lambda_'],r['c']])
 Z=sum(d*exup(b*s*(s+1)) for s,d in enumerate([3,18,30,21,9]))
 Z=F(-((-Z.numerator*10**25)//Z.denominator),10**25)
 mu=(MU+t*lnup(Z))/(1-t*b)
 assert mu<=F(r['mu_upper'])
 assert F(r['p1_lower'])<=-c/2-l*mu
 print('temperature',float(t),'p1',float(F(r['p1_lower'])))
for r in D['ground']:assert F(r['upper'])>=F(r['c'])/2+F(r['lam'])*MU
