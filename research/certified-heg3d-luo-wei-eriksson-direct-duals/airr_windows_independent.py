from fractions import Fraction as F
from pathlib import Path
from math import factorial,isqrt
import sympy as sp,json,gzip,base64,ast
assert __debug__
I=json.loads(gzip.decompress(base64.b64decode(Path('luoout.txt').read_text().split()[1])))
fresh=json.loads(Path('fresh_airr.log').read_text().split('RESULT ')[1]);v=fresh[1];assert v['name']=='d3_M16'
# compare embedded witness exactly to fresh source-verified coefficients.
tree=ast.parse(Path('luofinite.py').read_text())
for s in tree.body:
 if isinstance(s,ast.Assign) and isinstance(s.targets[0],ast.Name) and s.targets[0].id=='AIRR':
  A=ast.literal_eval(s.value)
  for k in ('P','R','H','a','C'):assert A[k]==v[k]
a=F(v['a']);H=list(map(F,v['H']));P=list(map(F,v['P']));R=list(map(F,v['R']))
x=sp.Symbol('x');poly=lambda c:sp.Poly(sum(sp.Rational(t.numerator,t.denominator)*x**i for i,t in enumerate(c)),x,domain='QQ')
Rp=poly(R);assert Rp.eval(0)>0 and Rp.count_roots(0,sp.Rational(1/(4*a)))==0
# independent positive radial tail via exact rational continued fraction and exp/sqrt lower
def at(x,n):return sum((-1)**i*x**(2*i+1)/(2*i+1)for i in range(n))
pl=16*at(F(1,5),48)-4*at(F(1,239),49);ph=16*at(F(1,5),49)-4*at(F(1,239),48)
def sq(z,S=10**35):i=isqrt(z.numerator*S*S//z.denominator);return F(i,S),F(i+1,S)
def exp_lower(z):
 # Rational e^z upper by Taylor+geometric tail, invert.
 n=96;assert z<n+1;v=sum(z**i/factorial(i)for i in range(n));v+=z**n/factorial(n)/(1-z/(n+1));return 1/v
def evalp(c,z):return sum(v*z**i for i,v in enumerate(c))
def intervalp(c,l,r):
 m=(l+r)/2;t=(r-l)/2;v=[sum(c[i]*F(sp.binomial(i,j))*m**(i-j)for i in range(j,len(c)))for j in range(len(c))]
 return v[0]-sum(abs(v[j])*t**j for j in range(1,len(v)))
for b,t in I['real'].items():
 r=F(b);s=r*r/(4*a);l,h=F(0),F(80)/(2*s)
 for n in range(79,0,-1):l,h=F(n)/(2*s*(1+h)),F(n)/(2*s*(1+l))
 # Small s: exact alternating integral of exp(-s t^2), in original y variable (no sqrt substitution).
 ser=sum((-1)**k*s**k/(factorial(k)*(2*k+1))for k in range(51))
 assert s<50 and ser>0
 erfc=1-2*sq(s)[1]/sq(pl)[0]*ser
 hval=evalp(H,s)
 # exp upper via reciprocal finite positive series.
 evlow=exp_lower(s);evhi=1/sum(s**i/factorial(i)for i in range(96))
 tail=min(e*ss*p*hval for e in [evlow,evhi]for ss in sq(s)for p in [1/sq(ph)[1],1/sq(pl)[0]])
 v=(erfc+tail)/r
 assert F(t[1])<=v
 print('AIRR direct min',b,float(v),'saved',float(F(t[1])))
pp=poly(P);dp=pp.diff();roots=dp.intervals(inf=0,eps=sp.Rational(1,10**35));assert dp.count_roots(0,None)==len(roots)
for q,t in I['reciprocal'].items():
 k=F(q);u=a*k*k
 pmin=min([P[0],evalp(P,u)]+[intervalp(P,F(l),min(u,F(r)))for (l,r),m in roots if F(l)<=u])
 assert pmin>0
 v=3*exp_lower(u)*pmin/k**2
 assert F(t[1])<=v
 print('AIRR reciprocal min',q,float(v),'saved',float(F(t[1])))
print('all independent AIRR window bounds PASS')
