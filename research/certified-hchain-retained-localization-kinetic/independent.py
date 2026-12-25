from fractions import Fraction as F
from math import comb,factorial
import json,sympy as S
D=json.load(open('inputs.json')); O=json.load(open('rows.json'))
t=S.Symbol('t')
def U(r,a):
 if r>=2*a:return F(0)
 x=r/a
 return 1/r-(F(6,5)-x*x/2+3*x**3/16-x**5/160)/a
def bernstein_alt(p,b,e):
 n=S.degree(p,t); q=S.Poly(S.expand(p.subs(t,b+(e-b)*t)),t)
 # degree elevation recursion, sum each power monomial t^k represented by binomial ratio
 return [sum(F(q.nth(k))*F(comb(j,k),comb(n,k)) for k in range(j+1)) for j in range(n+1)]
for x in [d['certificate'] for d in D['parents'].values()]+D['auxiliary']:
 R,L,a,lam=map(F,[x['R'],x['L'],x['a'],x['lambda_lower']])
 w=sum(S.Rational(c)*t**k for k,c in enumerate(x['coeff']))
 h=lambda d: 1/d-(S.Rational(6,5)-(d/a)**2/2+3*(d/a)**3/16-(d/a)**5/160)/a
 z=S.diff(w,t)/(2*L)+w/(L*t)-h(L*t)-w*w/2-lam
 c=0
 for p in x['parts']:
  d=R-L*t; f=R+L*t
  P=S.cancel((z-h(d)-(h(f) if p['plus_active'] else 0))*d*(f if p['plus_active'] else 1))
  assert S.denom(P).is_constant()
  for b,e in p['cover']:
   assert min(bernstein_alt(P,F(b),F(e)))>=0;c+=1
 assert max(abs(a) for k in range(64) for a in bernstein_alt(w,F(k,64),F(k+1,64)))<=1
 print('Bernstein independent',R,c)
def expminus(x):
 y=sum(x**k/F(factorial(k)) for k in range(121))
 tail=x**121/F(factorial(121))/(1-x/122)
 return 1/(y+tail),1/y
def tail(k,r):
 a=sum(F(factorial(k),factorial(k-j)*2**(j+1))*r**(k-j) for j in range(k+1))
 return tuple(a*q for q in expminus(2*r))
def interval(k,l,r):
 a,b=tail(k,l),tail(k,r)
 return a[0]-b[1],a[1]-b[0]
for r in O['rows']:
 N=r['N'];R=F(r['R']);L=R/2;b=F(r['compact_b']);a=F(O['parent'][str(R)]['a'])
 A,B,C=[interval(k,b,L) for k in (2,3,4)]
 norm=F(1,4)-tail(2,b)[1]+(L*L*A[0]-2*L*B[1]+C[0])/(L-b)**2
 upper=N*(A[1]/(2*(L-b)**2*norm)-F(1,2))
 assert upper<=F(r['compact_product_U'])
 lam=F(O['parent'][str(R)]['lam']);ret=N*(lam-F(6,5)/a)+sum((N-d)*U(d*R,a) for d in range(1,N));assert ret==F(r['cusp_floor'])
 gap=F(r['upper'])-ret;out=gap/(N*(F(O['parent'][str(R)]['outside'])-lam))
 assert F(r['outside_fraction'])>=out and F(r['inside_fraction'])<=1-out
 G=S.Matrix(N,N,lambda i,j:S.Rational(F(6,5)/a if i==j else 1/(R*abs(i-j))-U(R*abs(i-j),a)))
 M=G-F(r['finite_gram_floor'])*S.eye(N)
 assert all(M[:i,:i].det()>0 for i in range(1,N+1))
 inv=G.inv();assert F(r['coarse_charge_variance_per_nucleus'])>=2*gap/(N*F(r['finite_gram_floor']))
 for key,v in [('uniform',[1]*N),('alternating',[(-1)**i for i in range(N)]),('left_minus_right',[1 if i<N//2 else -1 for i in range(N)])]:
  p=S.Matrix(v);assert F(r['charge_modes_squared'][key])>=2*gap*F((p.T*inv*p)[0])/N**2
 for p in r['pair']:
  cap=min(F(N-1,2),gap/(N*U(F(p['distance']),a)))
  assert F(p['per_electron'])>=cap and F(p['per_unordered_pair'])>=2*cap/(N-1)
  assert F(p['fraction_nuclear_balls_radius_half_with_ge2'])>=min(F(1),cap)
  assert F(p['prob_any_ball_ge2'])>=min(F(1),N*cap)
 for dr,z in r['joint_all_inside_and_no_close_pair'].items():
  assert F(z)<=max(F(0),1-gap/min(F(O['parent'][str(R)]['exterior_gap']),U(F(dr),a)))
 # all dilation candidates, use exact total geometry on auxiliaries
 lows=[(1-out)**2/(2*L**2)]; ups=[] # dilation upper candidates independently sufficient
 for i in D['sources']:
  if i['n']!=N or i['R']==int(R):continue
  s=F(i['R'])/R;k=1/s**2-1/s; val=(F(i['Lbest'])-F(r['upper'])/s)/k/N
  (lows if k>0 else ups).append(val)
 for c in O['auxiliary']:
  Rp,ap,lp=map(F,[c['R'],c['a'],c['lam']]);s=Rp/R;k=1/s**2-1/s
  retp=N*(lp-F(6,5)/ap)+sum((N-d)*U(d*Rp,ap) for d in range(1,N))
  (lows if k>0 else ups).append((retp-F(r['upper'])/s)/k/N)
 assert F(r['kinetic_per_electron'][0])<=max(lows) and F(r['kinetic_per_electron'][1])>=min(ups)
 print('all endpoints independent',r['id'],float(upper),r['kinetic_per_electron'])
