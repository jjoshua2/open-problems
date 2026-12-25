# Independent direct determinant-series derivation, no moving-frame or integration by parts.
from fractions import Fraction as F
from math import factorial,comb
from itertools import product
from collections import defaultdict
# Words p=P h P, q=Q h Q, Y=Q h P, y=P h Q.
# Matrix word left-to-right multiplication: start row block, end column block.
step={0:[(0,'p'),(1,'y')],1:[(0,'Y'),(1,'q')]}
def words(k):
 def go(i,k,w):
  if k==0:
   if i==0:yield w
  else:
   for j,l in step[i]:yield from go(j,k-1,w+l)
 return list(go(0,k,''))
def canon(w):
 # traces in either rectangular space, cyclicity; real trace transposition.
 a=w[::-1].translate(str.maketrans('Yy','yY'))
 return min(v[i:]+v[:i]for v in (w,a)for i in range(len(w)))
def support_mul(A,B):
 C=defaultdict(F)
 for a,x in A.items():
  for b,y in B.items():C[a+b]+=x*y
 return {w:c for w,c in C.items()if c}
def acc(A,B,k=F(1),tr=False):
 for w,v in B.items():A[canon(w)if tr else w]+=k*v
# A(t) = P exp(t h) P − I; coefficients indexed degree.
M=[{}]+[{w:F(1,factorial(k)) for w in words(k)}for k in range(1,9)]
power=[{'':F(1)}]+[{}for _ in range(8)]
kappa=defaultdict(F)
for m in range(1,9):
 nextp=[]
 for k in range(9):
  R=defaultdict(F)
  for j in range(1,k+1):acc(R,support_mul(power[k-j],M[j]))
  nextp.append(dict(R))
 power=nextp
 acc(kappa,power[8],F((-1)**(m+1)*factorial(8),m),tr=True)
kappa={w:c for w,c in kappa.items()if c}
# Independent expand Y_n=L^nY=Σ(-1)^k C(n,k) q^{n−k} Y p^k, adjoint reversal.
def letter(x):
 n="YABD".index(x.upper())
 if x.isupper():return {'q'*(n-k)+'Y'+'p'*k:F((-1)**k*comb(n,k))for k in range(n+1)}
 return {'p'*k+'y'+'q'*(n-k):F((-1)**k*comb(n,k))for k in range(n+1)}
T=[("Dd",1),("AdYy",F(-121,8)),("AyYd",F(-121,8)),("AyDy",F(-15,8)),("AaAa",F(-23,4)),("AaBy",F(-23,2)),("AbYa",F(-23,2)),("AbAy",F(-51,2)),("BbYy",F(-87,8)),("ByYb",F(-87,8)),("ByBy",F(-47,8)),("AaYyYy",106),("AyYyYa",106),("AyAyYy",182),("AyYaYy",135),("ByYyYy",191),("YyYyYyYy",-272)]
expr=defaultdict(F)
for w,c in T:
 A={'':F(1)}
 for x in w:A=support_mul(A,letter(x))
 acc(expr,A,c,tr=True)
expr={w:c for w,c in expr.items()if c}
assert kappa==expr,[(w,kappa.get(w),expr.get(w))for w in set(kappa)|set(expr)if kappa.get(w,0)!=expr.get(w,0)]
print('Independent exact trace-log series kappa8 PASS',len(kappa),len(expr))
# Reproduce coefficients used in moment bound by exact fractions
a,b=F(233,16),F(145,16)
assert (2*a-b)**2 <= (2*a+b)**2/2 and a*a<=(2*a+b)**2/2
beta=F(529,20)+F(36481,1088)-F(127,16)+F(529,20)-F(127,16)+F(2601,52)
assert 2*beta<=242 and 8*beta<=965
K4=35+F(373321,4096)+F(529,16)
assert K4<=160
print('Exact real SVD coefficient and AMGM totals PASS',K4,float(K4),beta,float(beta))
