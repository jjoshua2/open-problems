"""Independent source exact Laguerre coefficients, Sturm variation, interval Bernstein/CF, cap and floor checks."""
from fractions import Fraction as F
from math import factorial,comb,isqrt
from itertools import product
from functools import cache
import json,gzip,csv,sympy as sp
X=json.load(gzip.open('frozen.json.gz'));R=json.load(open('roots.json'))
W=json.load(open('witness_data_cycle10.json'))['self_dual']
P=json.load(gzip.open('../qmbl_heg_radial_smear_independent/frozen.json.gz'))
src=json.load(open('../qmbl_heg_radial_smear_independent/source_independent.json'))
co={r[0]:F(r[1]) for r in csv.reader(open('../qmbl_heg_radial_smear_independent/current_comparators.csv'))}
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
allH=[]
for q in R:
 w=W[q['name']];u=[F(n,d) for n,d in zip(w['u_num'],w['u_den'])]
 assert w['d']==2 and w['s_num']==w['s_den']==2 and w['u_num']==w['d_num'] and w['u_den']==w['d_den'] and u==list(map(F,q['u']))
 h=laguerre(u);assert h==list(map(F,q['H'])) and h[-1]>0
 allH.append(h);H=pol(h);D=(sp.Poly(F(1,2)-y,y)*H+sp.Poly(y,y)*H.diff())
 brackets=[(F(r['lo']),F(r['hi'])) for r in q['roots']]
 seq=[]
 for k in [k0,k1]:
  p=D-sp.Poly(sp.Rational(k.numerator,k.denominator),y)
  s=p.sturm();assert var(s,F(0))-var(s,None)==len(brackets)
  assert all(var(s,a)-var(s,b)==1 for a,b in brackets)
  seq.append(p)
 # Both same sign at complementary points, no roots outside brackets by exact variation.
 tests=[F(0)]+[(b+c)/2 for (_,b),(c,_) in zip(brackets,brackets[1:])]+[brackets[-1][1]+1]
 for t in tests:assert seq[0].eval(sp.Rational(t.numerator,t.denominator))*seq[1].eval(sp.Rational(t.numerator,t.denominator))>0
 margins=[]
 for (a,b),r in zip(brackets,q['roots']):
  l=cf(b)[0]+bern(h,a,b)[0];assert l>0
  margin=l/cf(a)[1];assert margin>=F(r['lower_metric'])
  margins.append(margin)
 c0,c1=2*k0-sum(u),2*k1-sum(u)
 assert F(q['Clo'])<=c0<c1<=F(q['Chi'])
 print(q['name'],'source exact Laguerre, Sturm all roots, alternate Bernstein+CF positive:',len(brackets),float(min(margins)))
H=allH[-1];assert c1<=F(X['C'])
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
a0,a1=sq(2*p0/sq(F(3))[1])[0],sq(2*p1/sq(F(3))[0])[1]
for z in X['bounds']:
 a,b,w=F(z['lo']),F(z['hi']),F(z['wlo']);assert w>0
 if 'frac' in z:
  i,j=map(F,z['frac']);assert a<=i*a0 and b>=j*a1
 # different adaptive interval hull (Bernstein); prove frozen target directly, no samples
 stack=[(a,b)];count=0
 while stack:
  l,r=stack.pop();count+=1
  if wlower(l,r)>=w:continue
  assert count<100000 and r-l>F(1,10**8),(z,l,r)
  m=(l+r)/2;stack.extend(((l,m),(m,r)))
 print('interval',z['lo'],z['hi'],'certified frozen threshold, cells',count)
def cap(q,p,c,z):
 assert q['b']==p['b']==z['hi'] and q['prior']==p['cap']; b=F(q['b'])
 assert q['qmax']==str(2*b) and q['dual']==q['reciprocal_sum']
 assert 2*(c1-c)/F(z['wlo'])<=F(q['dual'])
 assert F(q['cap'])==min(F(q['prior']),F(q['dual']))
 return F(q['cap'])<F(q['prior'])
for mode in ('finite','tdl'):
 n=g=0
 for q,p in zip(X[mode],P[mode],strict=True):
  assert q['rs']==p['rs'] and q['c']==p['c']
  if mode=='finite':assert q['id']==p['id'] and q['sha']==p['sha']
  else:assert q['pol']==p['pol']
  for z,v,u in zip(X['bounds'][:7],q['caps'],p['caps'],strict=True):g+=cap(v,u,F(q['c']),z);n+=1
 print(mode,n,'ordered and reciprocal sum cap endpoints, strict local gains',g)
cinf=F('1.106102586708')
for z,v,u in zip(X['bounds'][:7],X['asymptotic'],P['asymptotic'],strict=True):cap(v,u,cinf,z)
for z,q in zip(X['bounds'][7:],X['shells'],strict=True):
 assert all(q[k]==z[k] for k in z) and F(q['qlo'])==2*F(z['lo']) and F(q['qhi'])==2*F(z['hi'])
 assert 2*(c1-cinf)/F(z['wlo'])<=F(q['cap'])
print('all asymptotic close/core/intershell caps exact independently')
rows={s['id']:s for s in src}
for v in X['floors']:
 s=rows[v['id']];N=s['N'];nu=s['params']['N_up'];nd=s['params']['N_dn'];r=F(str(s['params']['rs']));tri=s['lattice']=='triangular'
 assert s['pin']==s['live']==v['sha'] and nu+nd==N and s['boundary']=='P' and s['params']['twist']=='Gamma' and s['model']=='HEG2D'
 k=sorted(F(4,3)*(i*i-i*j+j*j) if tri else F(i*i+j*j) for i,j in product(range(-30,31),repeat=2));assert k[max(nu,nd)-1]<31**2
 h=sum(k[:nu])+sum(k[:nd]);kin=p0*h*(sq(F(3))[0] if tri else 2)/(N*N)
 assert F(v['L'])<=kin/r**2-c1/r
 assert F(v['prior'])==co[v['id']] and F(v['L'])<co[v['id']] and F(v['chord'])<co[v['id']]
 if v['anchor']:
  t=v['anchor'];a=F(t.rsplit('_',1)[1]);assert t.rsplit('_',1)[0]==v['id'].rsplit('_',1)[0] and 0<a<r
  assert F(v['chord'])<=(a*a*co[t]-(r-a)*c1)/(r*r)
 else: assert F(v['chord'])==F(v['L'])
print('all73 actual finite source direct/coupling floors valid and nonwins on latest exact anchors')
