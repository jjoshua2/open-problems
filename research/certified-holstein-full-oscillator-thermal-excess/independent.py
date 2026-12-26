"""Alternate directed rational arithmetic and exact predecessor provenance; no dynamics truncation."""
from fractions import Fraction as F
from pathlib import Path
import json,ast
S=10**52
def fl(x,s=S):return F((x*s)//1,s)
def ce(x,s=S):return -fl(-x,s)
class B:
 def __init__(self,x,y=None):
  if isinstance(x,B):self.a,self.b=x.a,x.b
  else:self.a=fl(F(x));self.b=ce(F(x if y is None else y))
  assert self.a<=self.b
 def __add__(self,x):
  x=B(x);return B(self.a+x.a,self.b+x.b)
 __radd__=__add__
 def __neg__(self):return B(-self.b,-self.a)
 def __sub__(self,x):return self+-B(x)
 def __rsub__(self,x):return B(x)+-self
 def __mul__(self,x):
  x=B(x);v=[a*b for a in (self.a,self.b)for b in (x.a,x.b)];return B(min(v),max(v))
 __rmul__=__mul__
 def __truediv__(self,x):
  x=B(x);assert x.a>0;return self*B(1/x.b,1/x.a)
 def __rtruediv__(self,x):return B(x)/self
# Different range reduction and 60 term positive Taylor. For z>100 use e>2, exp(-z)<2^-100.
def exm(z):
 z=F(z);assert z>=0
 if z>100:return B(0,F(1,2**100))
 x=z/256
 term=sum((x**j/F(__import__('math').factorial(j))) for j in range(61));tail=x**61/F(__import__('math').factorial(61))/(1-x/62)
 v=B(term,term+tail)
 for _ in range(8):v=v*v
 return 1/v
# Machin exact directed π via n=24/25 and 10/11 rather than author.
def at(q,n):return sum(F((-1)**i,(2*i+1)*q**(2*i+1))for i in range(n))
pi=B(16*at(5,24)-4*at(239,11),16*at(5,25)-4*at(239,10))
assert pi.a>F('3.1415926535897') and pi.b<F('3.1415926535899')
assert F('1.27')<4/pi.b<4/pi.a<F('1.28')
slo=pi.a/32-(pi.b/32)**3/6;shi=pi.b/32
assert F('1.27')<F(1,8)/shi<F(1,8)/slo<F('1.28')
P=Path('verify.py').read_text();t=ast.parse(P)
R=ast.literal_eval(next(x.value for x in t.body if isinstance(x,ast.Assign)and any(isinstance(y,ast.Name)and y.id=='R'for y in x.targets)))
square=json.load(open('prior_square.json'));hh=json.load(open('prior_hh.json'));out=json.load(open('rows.json'))
assert len(R)==len(out)==27 and len(square)==12 and len(hh)==15
assert len({(x['id'],x['T'])for x in R})==27
counts={k:0 for k in ('strict_p','strict_x','rescued_C','strict_y','no_y')}
minp=maxp=None
for r,row in zip(R,out):
 n,w,g,T=map(F,[r['n'],r['w'],r['g'],r['T']]);b=1/T;z=r['z']
 if z==4:
  a=next(x for x in square if (x['n'],x['T'],x['g'])==(r['n'],r['T'],r['g']))
  assert (r['vL'],r['kU'],r['kL'],r['C_old'])==(a['combined_variance_lower'],a['kinetic_upper'],a['atomic_upper_gap_lower'],a['final_cov_upper'])
  vL,vU,kL,kU=map(F,[r['vL'],r['vU'],r['kL'],r['kU']]);assert vU==n*(2-n)
 else:
  a=next(x for x in hh if (x['U'],x['w'],x['g'],x['T'])==(r['U'],r['w'],r['g'],r['T']))
  assert a['L']==(32 if 'chain_32_A' in r['id'] else 'TDL')
  assert (r['D_L'],r['D_U'],r['base_ceil'],r['F_U'],r['C_old'])==(a['D_lower'],a['D_upper'],a['atomic_plus_band'],a['upper'],a['oscillator_EOM_covariance_upper'])
  kL=max(F(0),F(a['atomic_plus_band'])-F(1,10**6)+F(127,100)-F(a['upper']))
  kU=F(128,100);vL=max(2*F(a['D_lower']),kL*kL/8);vU=2*F(a['D_upper'])
 assert F(row['kL'])<=kL<=kU==F(row['kU']) and F(row['variance_lower'])<=vL<=vU==F(row['variance_upper'])
 assert (row['id'],row['T'],row['raw'])==(r['id'],r['T'],r['raw'])
 r0=kU/vL;assert r0>w
 q=exm(b*w)
 C=2*g*vL*((1-exm((r0+w)*b/2))/(r0+w)+q*(1-exm((r0-w)*b/2))/(r0-w))/(1-q)
 cL=max(C.a,-F(r['C_old'])if r['C_old']else F(0))
 chi_v=(2*vL*(1-exm(r0*b/2))/r0).a;chi_c=(B(cL)/g*(1-q)/(1+q)).a
 chi=max(chi_v,chi_c)
 # Stable alternative formula 1/(4 sinh²(bw/2))= exp(-bw)/(1-exp(-bw))².
 P=B(g*g*b*chi)*q/((1-q)*(1-q));exU=g*g*vU/(w*w)
 occupation=q/(1-q)
 X=4*g*g*chi/(b*w*w)
 nu=2*pi/b
 Y=B(0)
 if kL>0:
  G=2*kL/((B(4*z/kL)+nu)*(B(4*z/kL)+nu))
  # Using G lower interval endpoint independent; exact positive spectral fsum.
  Y=B(8*g*g/b)*nu*nu*G.a/((B(w*w)+nu*nu)*(B(w*w)+nu*nu))
 assert -F(row['C_upper'])<=cL and F(row['chi_lower'])<=chi
 assert F(row['excess_lower'])<=P.a and F(row['excess_upper'])>=exU
 assert F(row['nB_lower'])<=occupation.a and F(row['nB_upper'])>=occupation.b
 assert F(row['centered_occupation_lower'])<=occupation.a+P.a and F(row['centered_occupation_upper'])>=occupation.b+exU
 assert F(row['bare_occupation_lower'])<=occupation.a+P.a+(g*n/w)**2 and F(row['bare_occupation_upper'])>=occupation.b+exU+(g*n/w)**2
 assert F(row['X_variance_enhancement_lower'])<=X and F(row['Y_variance_suppression_lower'])<=Y.a
 counts['strict_p']+=F(row['excess_lower'])>0;counts['strict_x']+=F(row['X_variance_enhancement_lower'])>0;counts['rescued_C']+=row['C_rescued'];counts['strict_y']+=F(row['Y_variance_suppression_lower'])>0;counts['no_y']+=F(row['Y_variance_suppression_lower'])==0
 minp=F(row['excess_lower']) if minp is None else min(minp,F(row['excess_lower']));maxp=F(row['excess_lower']) if maxp is None else max(maxp,F(row['excess_lower']))
print('exact predecessor fields all27 and alternate directed exp+stable tanh/Bose/excess+Y inequalities all27 PASS',counts,'min',minp,'max',maxp)
assert counts=={'strict_p':27,'strict_x':27,'rescued_C':7,'strict_y':19,'no_y':8}
