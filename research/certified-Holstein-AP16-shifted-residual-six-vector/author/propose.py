import json
from fractions import Fraction as F
import sympy as sp
p=json.load(open('shift-gram.json'));G=sp.Matrix([[int(x) for x in r] for r in p['G']]);R=sp.Matrix([[int(x) for x in r] for r in p['R']])
def f(r):return F(int(sp.numer(r)),int(sp.denom(r)))
def sr(r):return sp.Rational(r.numerator,r.denominator)
def nearest(v):return (1 if v>=0 else -1)*((2*abs(v.numerator)+v.denominator)//(2*v.denominator))
def prod(A,B):
 v=[x*y for x in A for y in B];return min(v),max(v)
def evalint(poly,iv):
 y=(F(0),F(0))
 for c in poly.all_coeffs():
  a,b=prod(y,iv);z=f(c);y=a+z,b+z
 return y
def ratioint(a,b):
 if b[0]<=0<=b[1]:return None
 v=[x/y for x in a for y in b];return min(v),max(v)
def root_here(g,lo,hi):
 if g.degree()<1:return False
 if lo==hi:return g.eval(sr(lo))==0
 return g.count_roots(sr(lo),sr(hi))==1
x=sp.Symbol('lambda');A=R-x*G
poly=sp.Poly(A.det(method='domain-ge'),x,domain=sp.QQ)
cof=[sp.Poly((-1)**j*A.minor_submatrix(0,j).det(method='domain-ge'),x,domain=sp.QQ) for j in range(6)]
roots=poly.intervals();assert sum(m for _,m in roots)==6 and roots
(lo,hi),multi=roots[0];lo,hi=f(lo),f(hi);start=[str(lo),str(hi)]
res=dict(polynomial=[str(z) for z in poly.all_coeffs()],cofactors=[[str(z) for z in c.all_coeffs()] for c in cof],rootStart=start,allRootIntervals=[([str(l),str(h)],m) for (l,h),m in roots])
if multi!=1:
 res.update(status='coefficient-guard-nonwin',reason='smallest root multiple')
else:
 coeff=None
 for it in range(257):
  iv=(lo,hi);assert root_here(poly,lo,hi)
  db=evalint(cof[0],iv);rb=[ratioint(evalint(c,iv),db) for c in cof[1:]];resolved=[];ties=[]
  for j,r in enumerate(rb,1):
   if r is None:resolved.append(None);continue
   if nearest(r[0])==nearest(r[1]):resolved.append(nearest(r[0]));continue
   # A half-tie is valid only when gcd identifies the particular isolated smallest root.
   l=2*r[0];h=2*r[1];L=-((-l.numerator)//l.denominator);H=h.numerator//h.denominator
   odd=L if L%2 else L+1
   if odd<=H and odd+2>H:
    g=poly.gcd(2*cof[j]-odd*cof[0])
    if root_here(g,lo,hi):
     resolved.append(nearest(F(odd,2)));ties.append(dict(index=j,half=str(F(odd,2)),gcd=[str(z) for z in g.all_coeffs()],rootCount=1));continue
   resolved.append(None)
  if all(v is not None for v in resolved):coeff=resolved;break
  if it==256 or lo==hi:break
  mid=(lo+hi)/2;sv=sr(mid)
  if poly.eval(sv)==0:lo=hi=mid
  elif poly.count_roots(sr(lo),sv):hi=mid
  else:lo=mid
 res.update(rootInterval=[str(lo),str(hi)],bisections=it,denInterval=[str(v) for v in db],ratioIntervals=[None if r is None else [str(z) for z in r] for r in rb],halfTies=ties)
 if coeff is None or any(not(-16384<=v<=16384) for v in coeff):
  res.update(status='coefficient-guard-nonwin',reason='unresolved rounding/normalization or out of fixed range')
 else:res.update(status='candidate-frozen',coeff=[1]+coeff)
json.dump(res,open('candidate.json','w'),indent=2)
print('Sole fixed shifted Ritz proposal',res.get('coeff'),res['status'],'no physical score evaluated')
