from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from math import floor,ceil
import json,csv
P=Path('qmbl_tj_thermal_proximity')
if not P.exists():P=Path('.')
# Independent directed rational transcendental arithmetic, no thermal_cert imports.
G=10**36
def down(x):return F(floor(x*G),G)
def up(x):return F(ceil(x*G),G)
@lru_cache(None)
def expneg(x):
 x=F(x);assert x<=0
 if x<-120:return F(0),F(1,2**120)
 y=-x;k=0
 while y>F(1,3):y/=2;k+=1
 a=s=F(1)
 for j in range(1,70):a*=y/j;s+=a
 l=down(s);u=up(s+a*y/70/(1-y/71))
 for _ in range(k):l=down(l*l);u=up(u*u)
 return down(1/u),up(1/l)
def log_unit(x):
 assert 1<=x<=2
 z=(x-1)/(x+1);a=2*sum(z**(2*j+1)/(2*j+1)for j in range(60))
 return a,a+2*z**121/(121*(1-z*z))
@lru_cache(None)
def logI(x):
 x=F(x);assert x>0;k=0
 while x>2:x/=2;k+=1
 while x<1:x*=2;k-=1
 a,b=log_unit(x);c,d=log_unit(F(2))
 return (down(a+k*c),up(b+k*d)) if k>=0 else (down(a+k*d),up(b+k*c))
@lru_cache(None)
def lm(hist,T):
 # T log average exp(v/T), stable and exact
 hist=dict(hist);m=max(hist);D=sum(hist.values());l=u=F(0)
 for v,n in hist.items():
  a,b=expneg((v-m)/T);l+=F(n,D)*a;u+=F(n,D)*b
 assert l>0
 return m+T*logI(l)[0],m+T*logI(u)[1]
@lru_cache(None)
def KL(p,p0):
 v=F(0)
 if p:v+=p*logI(p/p0)[0]
 if p<1:v+=(1-p)*logI((1-p)/(1-p0))[0]
 return max(F(0),v)
def deriv(a,p,p0,T):
 lo=logI(p/p0)[0]-logI((1-p)/(1-p0))[1]
 hi=logI(p/p0)[1]-logI((1-p)/(1-p0))[0]
 return a+T*lo,a+T*hi
def verify_endpoint(p,upper,method,T,p0,cons):
 if upper and p==1 or not upper and p==0:return
 a,C=cons[method]
 assert a*p+T*KL(p,p0)>C,(p,upper,method,T,float(a*p+T*KL(p,p0)-C))
 if p not in (0,1):
  lo,hi=deriv(a,p,p0,T)
  assert lo>=0 if upper else hi<=0
H={r['instance']:r for r in json.load(open(P/'histograms.json'))['rows']}
R={r['instance']:r for r in csv.DictReader(open(P/'registry_comparators.csv'))}
old=json.load(open(P/'tilted_ground_certified.json'));extra=json.load(open(P/'extra_tilt_certified.json'))
base={(r['instance'],r['T']):r for r in json.load(open(P/'base_finiteT_results.json'))['rows']}
rows=json.load(open(P/'finiteT_results.json'))['rows']
strict_upper=strict_lower=gains=0
for row in rows:
 name=row['instance'];T=F(row['T']);r=H[name];p0=F(r['p0']);D=r['dim']
 obs='NN_hole_pairs'if r['h']==2 else 'indicator_at_least_3_NN_pairs'
 U=F(row['trial_U']);E=F(r['uniform_energy_total']);assert U<E
 Ec=(D*E-U)/(D-1);assert E<Ec
 Bp=U+T*logI(F(D))[1];Bu=E
 Bm=-lm(tuple(sorted({-U:1,-Ec:D-1}.items())),T)[0]
 Bd=-lm(tuple(sorted((-F(k),v)for k,v in r['diagonal_trial_hist'].items())),T)[0]
 B=min(Bp,Bu,Bm,Bd)
 cons={'registered_energy_lower':(F(0),B-F(R[name]['physical_lower_exact'])*r['N'])}
 for x in old+extra:
  if x['instance']!=name or x['observable']!=obs:continue
  lam=F(x['lambda_exact']);z=-F(x['tilted_total_lower'])
  assert F(x['trial_total_upper'])==U
  cons['positive_tilt_'+str(lam)if lam>0 else 'negative_tilt']=(lam,B+z)
  if x in old and lam>0:cons['positive_tilt']=(lam,B+z)
 Re=lm(tuple(sorted((F(k),v)for k,v in r['reference_event_hist'].items())),T)[1]
 Rc=lm(tuple(sorted((F(k),v)for k,v in r['reference_other_hist'].items())),T)[1]
 cons['pointwise_diagonal_entropy_reference']=(Rc-Re,B+Rc)
 # verify final endpoints and original base endpoint independently
 for rr in (row,base[name,row['T']]):
  l,u=F(rr['final_lower']),F(rr['final_upper']);assert 0<=l<=u<=1
  verify_endpoint(l,False,rr['final_lower_method'],T,p0,cons)
  verify_endpoint(u,True,rr['final_upper_method'],T,p0,cons)
 l,u=F(row['final_lower']),F(row['final_upper'])
 assert u<=F(base[name,row['T']]['final_upper'])
 assert F(row['additional_tilt_gain'])==F(base[name,row['T']]['final_upper'])-u
 strict_upper+=u<1;strict_lower+=l>0;gains+=F(row['additional_tilt_gain'])>0
 assert not(T<=1 and l>0)
assert len(rows)==147 and(strict_upper,strict_lower,gains)==(114,22,42)
print('independent directed all147 final and base endpoint checks PASS',strict_upper,strict_lower,gains)
