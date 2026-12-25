import json,sympy as S
from fractions import Fraction as F
from math import comb,factorial
D=json.load(open('inputs.json'));O=json.load(open('rows.json'))
r=S.Symbol('r')
def U(x,a):
 if x>=2*a:return F(0)
 z=x/a
 return 1/x-(F(6,5)-z*z/2+3*z**3/16-z**5/160)/a
def US(x,a):
 z=x/a
 return 1/x-(S.Rational(6,5)-z*z/2+3*z**3/16-z**5/160)/a
def bern(P,b,e):
 n=S.degree(P,r);q=S.Poly(S.expand(P.subs(r,b+(e-b)*r)),r)
 return [sum(F(q.nth(k))*F(comb(j,k),comb(n,k)) for k in range(j+1)) for j in range(n+1)]
total=pairct=0
for c,w in zip(D['witnesses'],O['witnesses']):
 R,a,rc,lam=map(F,[c['R'],c['a'],c['rc'],c['lambda']]);L=R/2
 left=sum(F(v)*(r/rc)**k for k,v in enumerate(c['left']))
 right=sum(F(v)*((r-rc)/(L-rc))**k for k,v in enumerate(c['right']))
 assert left.subs(r,0)==1 and left.subs(r,rc)==right.subs(r,rc) and right.subs(r,L)==0
 gam,mu=map(F,[w['gamma'],w['mu']]);r0=rc if c['kind']=='step' else F(c['r0'])
 pin=S.S.Zero if c['kind']=='step' else gam*((r-r0)/(rc-r0))**int(c['k'])
 if c['kind']=='step':assert gam==U(2*rc,a)/2
 prev=F(0)
 for b,e,m in w['pair_certificate']:
  b,e=F(b),F(e);assert b==prev and b<e;prev=e
  p=0 if e<=r0 else pin;assert e<=r0 or b>=r0
  P=S.cancel(2*r*(US(2*r,a)+2*p-2*gam))
  assert min(bern(P,b,e))>=0;pairct+=1
 if c['kind']!='step':assert prev==rc
 last=F(0)
 for block in w['blocks']:
  lo,hi=F(block['lo']),F(block['hi']);assert last==lo;last=hi
  mid=(lo+hi)/2; p=0 if mid<r0 else pin if mid<rc else mu
  q=left if mid<rc else right
  assert hi<=r0 or lo>=r0;assert hi<=rc or lo>=rc
  assert R-hi>0 and R-lo<=2*a and 2*R-hi>2*a and (R+hi<=2*a if block['plus'] else R+lo>=2*a)
  z=S.diff(q,r)/2+q/r-US(r,a)-q*q/2-US(R-r,a)-(US(R+r,a) if block['plus'] else 0)-p-lam
  P=S.cancel(z*r*(R-r)*(R+r if block['plus'] else 1))
  prev=lo
  for b,e,m in block['cover']:
   b,e=F(b),F(e);assert b==prev and b<e;prev=e
   assert min(bern(P,b,e))>=0;total+=1
  assert prev==hi
 assert last==L
 assert -2*(U(L,a)+U(R,a))-mu>=lam
 ell=min(a-rc,R-a-rc)
 if ell>0:
  assert 2*ell<R
  K=5*a**6/ell**5;assert K==F(w['dual_Dirichlet_norm'])
  # min piecewise affine, compare endpoints
  coeff=min(gam+1/(2*K),(3*gam+mu)/4,mu);event=min(mu,2*gam+1/K);co=min(1/(2*K),mu/4)
 else:coeff=gam;event=min(mu,2*gam);co=0
 assert coeff==F(w['defect_coeff_charge_joint']) and event==F(w['event_coeff_charge_joint']) and co==F(w['defect_coeff_charge_only'])
 print(c['name'],'witness PASS')
assert total==59 and pairct==26
print(total,pairct,'all exact covers')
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
def compact(L):
 # prior independently replayed selected optimum b=L*47/50? select all exact finite candidates afresh.
 vals=[]
 for i in range(1,50):
  b=L*F(i,50);A,B,C=[interval(k,b,L) for k in (2,3,4)]
  norm=F(1,4)-tail(2,b)[1]+(L*L*A[0]-2*L*B[1]+C[0])/(L-b)**2
  if norm>0:vals.append(A[1]/(2*(L-b)**2*norm)-F(1,2))
 return min(vals)
cmp={R:compact(F(R,2)) for R in [10,15]}
Ws={w['name']:w for w in O['witnesses']}
for row in O['rows']:
 n=row['N'];R=F(row['R'])
 upper=cmp[int(R)]*n
 if f'{n},{R}' in D['upper_total']:upper=min(upper,F(D['upper_total'][f'{n},{R}']))
 if n==2:upper=min(upper,-1-F(2997570,500003)/R**6)
 for q in row['results']:
  w=Ws[q['witness']];a=F(w['a']);floor=n*(F(w['lambda_lower'])-F(6,5)/a)+sum((n-d)*U(R*d,a) for d in range(1,n))
  assert floor==F(q['tilted_floor']);assert upper<=F(q['energy_upper'])
  gap=F(q['energy_upper'])-floor;assert gap==F(q['budget'])
  for k,v,fac in [('mean_single_lower','defect_coeff_charge_joint',n),('mean_single_pair_only_lower','defect_coeff_pair_only',n),('all_single_probability_lower','event_coeff_charge_joint',1),('all_single_pair_only_lower','event_coeff_pair_only',1),('mean_single_charge_only_lower','defect_coeff_charge_only',n)]:
   cost=F(w[v]);target=max(F(0),1-gap/(fac*cost)) if cost else F(0)
   assert F(q[k])<=target and target-F(q[k])<F(1,10**12)
  assert F(q['fraction_multi_upper'])>=(1-F(q['mean_single_lower']))/2
  assert F(q['mean_single_charge_only_lower'])==0
 assert row['best_mean']==max(row['results'],key=lambda q:F(q['mean_single_lower']))
 assert row['best_all']==max(row['results'],key=lambda q:F(q['all_single_probability_lower']))
 print(row['id'],'all endpoint PASS')
