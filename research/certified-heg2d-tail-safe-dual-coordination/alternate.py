"""Independent source exact Laguerre coefficients, Sturm variation, interval Bernstein/CF, cap and floor checks."""
from fractions import Fraction as F
from math import factorial,comb,isqrt
from itertools import product
from functools import cache
import json,gzip,csv,sympy as sp
# independent directed Machin 45/24 and 35 digit roots
def atan(x,n):
 a=sum(((-1)**k*x**(2*k+1)/F(2*k+1) for k in range(n)),F(0));b=a+(-1)**n*x**(2*n+1)/F(2*n+1)
 return min(a,b),max(a,b)
a,b=atan(F(1,5),45);c,d=atan(F(1,239),24);p0,p1=16*a-4*d,16*b-4*c
def sq(x):
 d=10**35;n=isqrt(x.numerator*d*d//x.denominator);return F(n,d),F(n+1,d)
k0,k1=1/sq(p1)[1],1/sq(p0)[0]
def low(x,d=10**35):return F(x.numerator*d//x.denominator,d)
def up(x,d=10**35):return -low(-x,d)
y=sp.Symbol('y')
def pol(c):return sp.Poly(sum(sp.Rational(v.numerator,v.denominator)*y**j for j,v in enumerate(c)),y)
def laguerre(u):
 # recurrence in 2y, not closed-binomial expression
 L0=sp.Poly(1,y,domain='QQ');L1=sp.Poly(1-2*y,y,domain='QQ');h=sp.Poly(0,y); seq=[L0,L1]
 for j in range(1,2*len(u)-1):seq.append(((2*j+1-2*y)*seq[-1] - j*seq[-2]).exquo_ground(j+1))
 for j,v in enumerate(u):h+=seq[2*j+1]*sp.Rational(v.numerator,v.denominator)
 return [F(h.nth(j)) for j in range(h.degree()+1)]
def var(s,t):
 vals=[(p.LC() if t is None else p.eval(sp.Rational(t.numerator,t.denominator))) for p in s]
 vals=[1 if v>0 else -1 for v in vals if v!=0]
 return sum(a!=b for a,b in zip(vals,vals[1:]))
def bern(h,l,r):
 # Bernstein convex hull on [l,r]
 n=len(h)-1;d=r-l
 c=[d**j*sum(h[i]*comb(i,j)*l**(i-j) for i in range(j,n+1)) for j in range(n+1)]
 B=[sum(c[i]*F(comb(j,i),comb(n,i)) for i in range(j+1)) for j in range(n+1)]
 return min(B),max(B)
@cache
def cf(z):
 # adjacent zero-tail convergents alternate about true value of F; exact rational, use two truncations
 vals=[]
 for m in (48,49):
  v=F(0)
  for n in range(m,0,-1):v=F(n)/(2*z*(1+v))
  vals.append(v)
 return k0/(z*(1+max(vals))),k1/(z*(1+min(vals)))
# Exact exp using reciprocal finite sum and geometric tail, directed grid rounding to cap complexity
@cache
def expneg(z):
 a,b=low(z),up(z);n=64
 lo=sum(a**j/factorial(j) for j in range(n));hi=sum(b**j/factorial(j) for j in range(n))
 hi+=b**n/factorial(n)/(1-b/F(n+1));return low(1/hi),up(1/lo)
@cache
def erfc(s):
 a,b=low(s),up(s)
 def integral(t):
  v=sum((-1)**j*t**(2*j+1)/(factorial(j)*(2*j+1)) for j in range(50))
  tail=t**101/(factorial(50)*101);return v,v+tail
 return low(1-2*k1*integral(b)[1]),up(1-2*k0*integral(a)[0])
def wlower(a,b):
 l,h=bern(H,a*a,b*b);el=expneg(b*b)[0];eh=expneg(a*a)[1]
 if b<=2:
  return erfc(b)[0]/b+min(el*l,eh*l)
 else:
  assert a>0;v=cf(b*b)[0]+l
  return min(el*v,eh*v)
X=json.load(open('frozen.json'));P=json.load(open('proposals.json'));neg=json.load(open('negative.json'))
# Negative control: F(y)<=1/(sqrt(pi)y) every y>0, so these actually fail, not tolerance failures.
for q in neg:
 u=list(map(F,q['u']));h=laguerre(u);z=F(q['negative_y']);v=sum(a*z**i for i,a in enumerate(h))+k1/z
 assert z>0 and v<0 and v<=F(q['scaled_Q_upper'])
print('all20 explicit failed rounded K10/K12 counterexamples exact')
def tail(h):return [sum(h[i]*comb(i,j)*35**(i-j) for i in range(j,len(h)))for j in range(len(h))]
for q in P:assert len(q['u'])==10 and min(tail(laguerre(list(map(F,q['u'])))))>0
print('all24 proposal shifted-tail positivity exact; no global proof for unselected20')
A0,A1=sq(2*p0/sq(F(3))[1])[0],sq(2*p1/sq(F(3))[0])[1]
cstar=F('1.106102586708')
globalC=[]
for iw,q in enumerate(X):
 assert q['row'] in P
 u=list(map(F,q['row']['u']));H=laguerre(u);assert H[-1]>0 and min(tail(H))==F(q['tailmin'])>0 and len(tail(H))==20
 hpol=pol(H);D=(sp.Poly(F(1,2)-y,y)*hpol+sp.Poly(y,y)*hpol.diff())
 brackets=[(F(r['lo']),F(r['hi'])) for r in q['roots']];assert len(brackets)==10
 ps=[]
 for k in (k0,k1):
  p=D-sp.Poly(sp.Rational(k.numerator,k.denominator),y);seq=p.sturm()
  assert var(seq,F(0))-var(seq,None)==10 and all(var(seq,a)-var(seq,b)==1 for a,b in brackets)
  ps.append(p)
 tests=[F(0)]+[(b+c)/2 for (_,b),(c,_) in zip(brackets,brackets[1:])]+[brackets[-1][1]+1]
 for t in tests:assert ps[0].eval(sp.Rational(t.numerator,t.denominator))*ps[1].eval(sp.Rational(t.numerator,t.denominator))>0
 margins=[]
 for (a,b),r in zip(brackets,q['roots']):
  l=cf(b)[0]+bern(H,a,b)[0];assert l>0;mar=l/cf(a)[1];assert mar>=F(r['min']);margins.append(mar)
 C=F(q['C']); c1=2*k1-sum(u);assert cstar<c1<=C
 globalC.append(c1)
 for w in q['bounds']:
  a,b=F(w['a']),F(w['b']);l=low(a*A0,10**10);r=up(b*A1,10**10);target=F(w['w']);assert target>0
  stack=[(l,r)];count=0
  while stack:
   s,t=stack.pop();count+=1
   if wlower(s,t)>=target:continue
   assert count<100000 and t-s>F(1,10**8)
   m=(s+t)/2;stack.extend(((s,m),(m,t)))
  assert F(w['cap'])>=2*(C-cstar)/target
  print('witness',iw,'window',a,b,'exact Bernstein bound cells',count)
 print('witness',iw,'all10 roots positive, tail positive, min relative',float(min(margins)),'C',C)
C=min(F(q['C']) for q in X);assert min(globalC)<=C==F('1.106103066708')
src=json.load(open('../qmbl_heg_radial_smear_independent/source_independent.json'));rows={s['id']:s for s in src};old={r[0]:F(r[1]) for r in csv.reader(open('../qmbl_heg_radial_smear_independent/current_comparators.csv'))};cur={r[0]:F(r[1])for r in csv.reader(open('current-comparators.csv'))};assert old.keys()==cur.keys()
for v in json.load(open('finite-frozen.json')):
 s=rows[v['id']];N=s['N'];nu=s['params']['N_up'];nd=s['params']['N_dn'];r=F(str(s['params']['rs']));tri=s['lattice']=='triangular'
 assert s['pin']==s['live']==v['sha'] and nu+nd==N and s['boundary']=='P' and s['params']['twist']=='Gamma' and s['model']=='HEG2D'
 k=sorted(F(4,3)*(i*i-i*j+j*j) if tri else F(i*i+j*j) for i,j in product(range(-30,31),repeat=2));assert k[max(nu,nd)-1]<31**2
 h=sum(k[:nu])+sum(k[:nd]);kin=p0*h*(sq(F(3))[0] if tri else 2)/(N*N)
 direct=kin/r**2-C/r; cand=[direct]
 for id,l in old.items():
  a=F(id.rsplit('_',1)[1])
  if id.rsplit('_',1)[0]==v['id'].rsplit('_',1)[0] and a<r:
   cand.append((a*a*l-(r-a)*C)/(r*r))
 assert F(v['L'])<=direct and F(v['chord'])<=max(cand) and F(v['prior'])==old[v['id']]<=cur[v['id']] and F(v['chord'])<cur[v['id']] and not v['beats']
print('all73 Pauli and same-geometry coupling lower floors valid, 0 active wins')
