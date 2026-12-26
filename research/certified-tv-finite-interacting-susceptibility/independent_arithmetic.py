#!/usr/bin/env python3
"""Independent row-by-row exact algebraic bracket and source projection verification."""
from fractions import Fraction as F
from pathlib import Path
from math import factorial
from collections import Counter
import json
p=Path('qmbl_tv_response')
I=json.loads((p/'prior_intervals.json').read_text());P=json.loads((p/'prior_pressure.json').read_text());R=json.loads((p/'response_rows.json').read_text())
unit=F(1,10**12)
def check(x):
 if not x:raise ArithmeticError('failed exact alternate')
def floorq(x):return x//unit*unit
def ceilq(x):return -floorq(-x)
def interval_eq(lo,hi,actual_l,actual_u):
 check(F(lo)==floorq(actual_l) and F(hi)==ceilq(actual_u))
def key(x,mode=None):
 return (x['d'],x['V'],F(x['T']),x['mode'] if mode is None else mode)
K={(x['d'],x['V'],F(x['T'])):tuple(map(F,x['K']))for x in I if F(x['T'])>0}
B={key(x):(F(x['M2']['lo']),F(x['M2']['hi']))for x in P['high']}
L={F(x['T']):x for x in P['low'] if F(x['T'])>0}
for T,x in L.items():
 for m,l,u in (('Q',F(x['Q_L']),F(1)),('stripe',F(0),F(x['stripe_U']))):
  k=(2,4,T,m);a,b=B.get(k,(F(0),F(1)));B[k]=(max(l,a),min(u,b))
expected=set(B)|{(*k,m)for k in K for m in (('Q',)if k[0]==1 else ('Q','stripe'))}
rows={key(x):x for x in R['rows']}
check(set(rows)==expected and len(rows)==len(R['rows'])==205)
# Exact lower/upper pi validity independent Machin alternating arctans, rather than assume decimal.
def atan(n,k):return sum(F((-1)**j,(2*j+1)*n**(2*j+1))for j in range(k))
piL=16*atan(5,30)-4*atan(239,11);piU=16*atan(5,31)-4*atan(239,12)
check(3<piL<piU<F(22,7))
check(sum(F(7,10)**j/factorial(j)for j in range(4))>2)
counts=Counter()
for k,r in rows.items():
 d,V,T,mode=k;N=32 if d==1 else 64;z=2*d;active=z if mode=='Q' else 2;w4=36 if active==4 else 6
 check((N,z,active,w4)==(r['N'],r['z'],r['active_z'],r['w4']))
 a,b=(F(12),F(6))if active==4 else(F(7,2),F(5,2))
 check(a*a>=active*w4 and b*b>=w4)
 M=8*a+2*z*V*(3*active+b)
 check(F(r['M3_U'])==M)
 ku0=F(317286574613,500000000000)if d==1 else F(791053391,10**9)
 kL,kU=K.get(k[:3],(F(0),ku0))
 if k[:2]==(2,4) and T in L:
  kL=max(kL,F(4003314469,25000000000)-F(7,10)*T,F(0))
  kU=min(kU,4*F(L[T]['C_U'])+F(849311,4800000))
 check(kL>=0 and kU>=kL)
 check(tuple(map(F,r['K']))==(kL,kU))
 fL=4*F(active,z)*kL;fU=4*F(active,z)*kU
 check(tuple(map(F,r['F']))==(fL,fU))
 sl,su=B.get(k,(F(0),F(1)));s0=F(N,4)*sl;s1=F(N,4)*su
 # Alternate verify sqrt and quadratic root by exact grid neighbour inequalities (not bisection).
 s3=F(r['S3_L']);target=fL**3/(4*M)
 check(s3>=0 and s3*s3<=target<(s3+unit)**2)
 sL=max(s0,s3);check(sL<=s1)
 interval_eq(*r['S'],sL,s1)
 ce=F(r['chi_equal_time_L']);poly=lambda x:T*T*x*x+fU*x/4
 check(ce>=0 and poly(ce)<=sL*sL<poly(ce+unit))
 low=[];up=[]
 for j in range(9):
  y=fL*fL/(M+fL*(2*F(22,7)*j*T)**2)
  g=F(r['G_j_L'][j]);check(g==floorq(y))
  # independent certified pi interval gives at least as strong actual lower.
  check(g<=fL*fL/(M+fL*(2*piU*j*T)**2))
  low.append(g)
  if j:
   v=fU/(6*j*T)**2
   q=F(r['G_j_U'][j-1]);check(q==ceilq(v) and q>=fU/(2*piL*j*T)**2)
   up.append(q)
 chL=max(low[0],ce);chU=ceilq(s1/T-2*sum(low[1:]))
 check(tuple(map(F,r['chi']))==(chL,chU) and 0<=chL<=chU)
 if fL:
  check(F(r['spectral_cutoff_sq'])==2*M/fL and F(r['spectral_fsum_in_band_L'])==fL/2)
  check(all(g>0 for g in low));counts['positive_fsum']+=1
 else:
  check(r['spectral_cutoff_sq'] is None and F(r['spectral_fsum_in_band_L'])==0 and all(g==0 for g in low))
  counts['zero_fsum']+=1
 if chL>0:
  counts['positive_chi']+=1
  if fL==0:counts['positive_static_only']+=1
 else:counts['zero_chi']+=1
check(counts=={'positive_fsum':106,'zero_fsum':99,'positive_chi':155,'positive_static_only':49,'zero_chi':50})
C={F(x['T']):x for x in R['checker_vs_other_static']}
check(set(C)==set(L) and len(C)==36)
cw=Counter()
for T,x in L.items():
 q=F(rows[2,4,T,'Q']['chi'][0]);u=F(rows[2,4,T,'stripe']['chi'][1]);other=ceilq(16*F(x['nonstripe_orbit_U'])/T)
 r=C[T]
 check(F(r['Q_L'])==q and F(r['stripe_U'])==u and F(r['nonstripe_U'])==other and F(r['all_mode_gap'])==max(F(0),q-max(u,other)) and F(r['stripe_gap'])==max(F(0),q-u))
 cw['stripe_wins']+=q>u;cw['all_mode_wins']+=q>max(u,other)
check(cw=={'stripe_wins':5,'all_mode_wins':0})
print('all205 exact κ/F/M3/S/root/χ/17 Matsubara/cutoff and36 comparison rows independently PASS',counts,cw)
# Synthetic positive spectral measure including degenerate static mass (no nonzero G).
mu=[F(3),F(1),F(2)];w=[F(0),F(1),F(3)]
chi=sum(mu);f=sum(a*b*b for a,b in zip(mu,w));m=sum(a*b**4 for a,b in zip(mu,w))
check(chi>=f*f/m)
for n2 in (F(1),F(4),F(17)):
 G=sum(a*b*b/(b*b+n2) for a,b in zip(mu,w))
 check(f*f/(m+f*n2)<=G<=f/n2)
print('synthetic degenerate contact and spectral moment signs PASS')
