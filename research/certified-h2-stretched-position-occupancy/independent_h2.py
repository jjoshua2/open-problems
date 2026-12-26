# Independent H2 angular/occupancy auditor: prolate moments, closed-form Schur root, directed exp.
from fractions import Fraction as F
from math import factorial,isqrt
from pathlib import Path
from functools import lru_cache
import json,hashlib
D=1<<180
def down(x):return F(x*D//1,D)
def up(x):return -down(-x)
@lru_cache(None)
def eneg(x):
 assert x>=0
 k=0
 while x>F(1,8):x/=2;k+=1
 s=t=F(1)
 for j in range(1,65):t*=x/j;s+=t
 a,b=down(s),up(s+t*x/65/(1-x/66))
 for _ in range(k):a,b=down(a*a),up(b*b)
 return down(1/b),up(1/a)
def ceil(x,G):return F(-((-x*G)//1),G)
def fl(x,G):return F(x*G//1,G)
def root_hi(x,G=10**40):return F(isqrt((x*G*G)//1)+1,G)
def gtail(j,R):
 # integral mu^j exp(-R mu) dmu, mu≥1, with exp(-R) removed
 return sum(F(factorial(j),factorial(j-k))/R**(k+1) for k in range(j+1))
def prolate(R):
 a=R/2
 # Integrated azimuth volume /pi:2*a^3 (mu²-nu²).
 # direct nu polynomial integration: S, K=r_A^-1, M=midpoint radius².
 S=4*a**3*(gtail(2,R)-gtail(0,R)/3)
 K=4*a**2*gtail(1,R)
 Mom=4*a**5*(gtail(4,R)-gtail(2,R)+F(2,15)*gtail(0,R))
 assert S==1+R+R**2/3 and K==1+R and Mom==R**4/60+R**3/4+5*R**2/4+3*R+3
 return S,K,Mom
for R in map(F,[1,2,7,10,15,20]):prolate(R)
# Atomic density Newton potential at distance d is 1/d - (1+1/d)e^-2d.
# So two-density Coulomb direct Jdirect=J-[S(2R)/8+K(2R)/4] exp(-2R).
# W0 direct neutral shift = Jdirect-2J+1/R.
rows=json.loads(Path('rows.json').read_text());anc=json.loads(Path('anchors.json').read_text())
for row in rows:
 re=int(row['id'].split('_')[3][1:]);R=F(re);h=F(row['h0']);h1=F(row['h1']);G=h1-h;w=F(3,8)
 el,eh=eneg(R);el2,eh2=eneg(2*R)
 s,k,M=prolate(R);Slo,Shi=s*el,s*eh
 # exact prolate Newton direct bound algebra; no singular quadrature.
 s2,k2,_=prolate(2*R)
 w0=(1+1/R)-s2/8-k2/4
 assert w0==-(4*R**3+18*R*R-15*R-24)/(24*R)<0
 Jl=1/R-(1+1/R)*eh2
 Eplus=-F(1,2)-(Jl+k*el)/(1+Shi)
 Eminus=-F(1,2)-(Jl-k*eh)/(1-Slo)
 assert max(Eplus,Eminus)<h1
 eps=ceil((max(Eplus,Eminus)-h)/G,10**12);assert eps==F(row['eps'])
 D2=2*eps-eps*eps
 # Ionic product d² direct = 2*3, cross first moments cancel by inversion.
 assert F(6)+2*Shi*M*eh<7
 # smaller eigenvalue of shifted rank 2 block at worst defect e=D2:
 rho=(G-w)**2+4*G*w*D2
 lam=fl((G+w-root_hi(rho))/2,10**12)
 assert lam<=min(G,w*(1-D2))
 assert lam*lam-(G+w)*lam+G*w*(1-D2)>=0
 E1=2*h+1/R+lam
 assert E1==F(row['E1_both_even_lower'])
 # Adjacent root grid must fail PSD (unless diagonal limits bind).
 nn=lam+F(1,10**12)
 assert nn>min(G,w*(1-D2)) or nn*nn-(G+w)*nn+G*w*(1-D2)<0
 # Estimate exchange positive Coulomb term via near/far; direct negative and nuclear cross excluded.
 Ehi=-1+(1+1/R)*Shi**2+2*Shi*eh
 assert ceil(Ehi,10**18)==F(row['trial_E_upper'])
 L=F(next(s for s in anc['current']['rows'] if s.startswith(row['id']+',' )).split(',')[2]);assert L==F(row['E0_lower'])
 assert L<=Ehi<E1<=2*h+1/R+G
 delta=(Ehi-L)/(E1-L);q=root_hi(delta,10**12);assert q==F(row['trace_distance_upper'])
 assert (q-F(1,10**12))**2<=delta<q*q
 old=next(x for x in anc['prior'] if x['id']==row['id'])
 for a in row['radii']:
  r=F(a['radius']);assert 2*r<=R
  # tail 4 integral_r∞ t² e^-2t dt from shifted gamma sum.
  tailcoef=4*sum(F(factorial(2),factorial(2-j))*r**(2-j)/2**(j+1) for j in range(3))
  assert tailcoef==1+2*r+2*r*r
  pp=1-tailcoef*eneg(2*r)[1]
  out=fl(pp*pp/(1+Shi**2)-q,10**9)
  assert out==F(a['ground_all_single_lower'])>0
  ref=[x for x in old['results'] if F(x['radius'])==r]
  if ref:
   b=max(F(x['all_single_probability_lower']) for x in ref);c=max(F(x['mean_single_lower']) for x in ref)
   assert (b,c)==(F(a['old_same_radius_all']),F(a['old_same_radius_mean'])) and out>max(b,c)
  else:assert a['old_same_radius_all'] is None and a['old_same_radius_mean'] is None
 d=R/2
 # halfspace marginal 2∫_{|z|}∞t exp(-2t) dt = (|z|+1/2) e^-2|z|.
 # then integrate z>d: (d/2+1/2)e^-2d.
 t=(d/2+F(1,2))*eh
 opp=fl((1-t)**2/(1+Shi*Shi)-q,10**9)
 assert opp==F(row['ground_opposite_halfspace_lower']) and 1-opp==F(row['ground_same_halfspace_upper'])
 print(row['id'],'prolate/ionic/neutral formulas exact, Schur closed root and E1/trace exact, all',len(row['radii']),'radii and halfspaces match')
assert sum(len(x['radii']) for x in rows)==13
assert sum(a['old_same_radius_all'] is not None for x in rows for a in x['radii'])==7
print('all 13 radii/7 prior comparisons, two halfspace rows exact PASS')
