"""Independent exact symbolic identities and geometry mask-transfer check."""
import sympy as s
from fractions import Fraction as F
from math import ceil
import json
r,t,b=s.symbols('r t b',positive=True)
p_shell=r/2
p_ball=s.Rational(3,16)*r**2*(4+r)*(2-r)**2
for name,p,target in [('shell',p_shell,1-t/4),('ball',p_ball,s.Rational(6,5)-t**2/2+3*t**3/16-t**5/160)]:
 assert s.integrate(p,(r,0,2))==1
 v=s.integrate(p,(r,0,t))/t+s.integrate(p/r,(r,t,2))
 assert s.simplify(v-target)==0
 h=s.simplify(1-t*v)
 if name=='shell':assert s.simplify(h-(t-2)**2/4)==0
 else:
  assert s.simplify(h-(t-2)**4*(t*t+8*t+10)/160)==0
  assert s.simplify(s.diff(h,t,2)-3*t*(t-2)**2*(t+4)/16)==0
 perturb=t*(1-t/2)**2
 assert s.simplify(s.diff(perturb,t)+2*perturb/t-(1-t/2)*(3-5*t/2))==0
 print(name,'exact Newton convolution and radial identities pass')
def masks(n,K):
 a=ceil(2*K);js=list(range(-a,a+2));return {tuple(j for j in js if -k<=j<=n-1-k) for k in range(-a-1,n+a+1)}-{()}
for row in json.load(open('geometry_results.json')):
 n=row['N'];K=F(row['final']['K']);assert masks(n,K)==masks(min(n,2*ceil(2*K)+3),K)
print('46 exact mask-transfer comparisons passed')
