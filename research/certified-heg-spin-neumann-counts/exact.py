from fractions import Fraction as F
from itertools import product
from bisect import bisect_left
from math import isqrt
from functools import lru_cache
import json,sys
from pathlib import Path
D=json.loads(Path('anchors.json').read_text())
def ceil(x,m=10**12):x=F(x);return F(-((-x.numerator*m)//x.denominator),m)
def cs(x):x=F(x);return -((-x.numerator)//x.denominator)
def at(q,k):
 p=sum((-1)**i*q**(2*i+1)/(2*i+1)for i in range(k));v=p+(-1)**k*q**(2*k+1)/(2*k+1);return min(p,v),max(p,v)
a,b=at(F(1,5),32);c,d=at(F(1,239),16);PL,PH=16*a-4*d,16*b-4*c
def cb(x,S=10**18):
 lo,hi=0,1
 while F(hi,S)**3<=x:hi*=2
 while hi-lo>1:
  m=(lo+hi)//2
  if F(m,S)**3<=x:lo=m
  else:hi=m
 return F(lo,S),F(hi,S)
def sqrtlo(x,S=10**18):return F(isqrt(x.numerator*S*S//x.denominator),S)
klo,khi=cb(9*PL/4)[0],cb(9*PH/4)[1]
Tlo,Thi=3*klo*klo/10,3*khi*khi/10;Xlo=3*klo/(4*PH)
def eupper(d,r):
 if d==2:return r*(F(8749,7875)-4*sqrtlo(F(2))/(3*PH))
 U1=F(61619,100000);L1=F(10023,20000)
 hf=Thi-r*Xlo;tr=r*U1+(1-r)*Tlo if r>=1 else U1+F(9,10)*(1-r)
 U=min(hf,tr);e=U+F(9,10)*r-Tlo
 if r<1:e=min(e,(U-r*L1)/(1-r)-Tlo)
 assert e>=0
 return e
@lru_cache(None)
def qlist(d,k,periodic=False):
 n=1
 while True:
  z=range(-n,n+1)if periodic else range(n+1)
  q=sorted(sum(x*x for x in a)for a in product(z,repeat=d))
  if len(q)>=k and q[k-1]<=n*n:return tuple(q[:k])
  n*=2
def alpha_cell_lo(d,N):
 if d==2:return 2*PL/N
 Lhi=cb(4*PH*N/3)[1];return 2*PL*PL/(Lhi*Lhi)
def alpha_box_lo(d,mu):
 if d==2:return PL/(2*mu)
 Lhi=cb(4*PH*mu/3)[1];return PL*PL/(2*Lhi*Lhi)
@lru_cache(None)
def spec(d,k):
 q=qlist(d,k);S=[0]
 for x in q:S.append(S[-1]+x)
 return q,S
def solve(d,mu,budget,ns,m):
 # For TDL ns is a computational cutoff; prove below minimizer not at top.
 q,S=spec(d,ns);ix=min(ns-1,max(0,int(mu/2)))
 qmid=q[ix];hmax=2*q[min(ns-1,max(ix,min(ns-1,3*ix+3)))]
 if ns<300:hs=range(hmax+1)
 else:hs=sorted(set([0,hmax,2*qmid]+[hmax*j//96 for j in range(97)]+[2*q[i]for i in range(max(0,ix-8),min(ns,ix+9))]))
 if m>ns:return None
 best=F(1);bh=None;bc=None
 for h2 in hs:
  # h=h2/2. g2(k)=2 S(k)-h2*k.
  k0=bisect_left(q,F(h2,2));g0=2*S[k0]-h2*k0
  lo,hi=0,ns-m
  while lo<hi:
   k=(lo+hi)//2
   if q[k]+q[k+m]>=h2:hi=k
   else:lo=k+1
  k=lo
  g=2*(S[k]+S[k+m])-h2*(2*k+m)-2*g0
  if g<=0:continue
  slack=2*budget-h2*mu-2*g0;assert slack>=0
  v=slack/g
  if v<best:best=v;bh=h2;bc=g
 return best,bh,bc
rows=[];EPS=[F(1,4),F(1,2),F(3,4),F(1),F(3,2),F(2)]
for r in D:
 d,N,rs,e=r['dim'],r['N'],F(r['rs']),F(r['slack']);mu=F(N,2**d)
 q=qlist(d,N//2+1,True);assert q[N//2-1]<q[N//2]
 # p=2, alpha_Neumann of subbox = alpha_periodic of full cell. Tfill total is 2 alpha sum q.
 budget=F(2*sum(q[:-1]),2**d)+e*mu/alpha_cell_lo(d,N)
 for eps in EPS:
  m=cs(eps*mu)
  if m>N//2:
   rows.append(dict(id=r['id'],dim=d,rs=str(rs),scope='finite',mu=str(mu),eps=str(eps),m=m,status='impossible_count_not_claimed'));continue
  p,h,g=solve(d,mu,budget,N//2,m);mark=min(F(1),mu/m);cap=min(mark,ceil(p))
  rows.append(dict(id=r['id'],dim=d,rs=str(rs),scope='finite',mu=str(mu),eps=str(eps),m=m,markov=str(mark),cap=str(cap),h2=h,cost2=g,strict=cap<mark))
for d in [2,3]:
 for rs in map(F,['1/100','1/10','1','30','50']):
  e=eupper(d,rs);T=(F(1,2)if d==2 else Thi)+e
  for mu in ([32,128,512,2048]if d==2 else [128,512,2048,8192]):
   # enough cutoff to include chemical minima and all event minimizers, prove explicit in code.
   ns=8*mu;q,S=spec(d,ns);ix=mu//2;hmax=2*q[min(ns-1,3*ix+3)]
   k0=bisect_left(q,F(hmax,2));assert k0+2*mu<ns
   budget=T*mu/alpha_box_lo(d,mu)
   for eps in EPS:
    m=cs(eps*mu);p,h,g=solve(d,F(mu),budget,ns,m);mark=min(F(1),F(mu,m));cap=min(mark,ceil(p))
    rows.append(dict(id=f'TDL{d}:{rs}',dim=d,rs=str(rs),scope='TDL',mu=str(mu),eps=str(eps),m=m,markov=str(mark),cap=str(cap),h2=h,cost2=g,strict=cap<mark))
# Analytic large-box tail for eps<=1. Use lower a3=5*T0/(9 sqrt2) with safe sqrt2 upper.
a3=5*Tlo/(9*(sqrtlo(F(2))+F(1,10**18)))
asym=[]
for d in [2,3]:
 for rs in map(F,['1/1000','1/100','1/10','1','30','50']):
  e=eupper(d,rs);c=F(1,2)if d==2 else a3
  for eps in EPS[:4]:
   cap=min(F(1),ceil(e/(c*eps*eps)))
   asym.append(dict(dim=d,rs=str(rs),eps=str(eps),e_upper=str(ceil(e)),cost_lower=str(-ceil(-c)),cap=str(cap),strict=cap<1))
for kind in ('finite','TDL'):
 selected=[r for r in rows if r['scope']==kind]
 assert selected==json.loads(Path(kind+'_rows.json').read_text())
 print(kind,len(selected),sum(r.get('strict',False)for r in selected),'PASS')
assert asym==json.loads(Path('asymptotic_rows.json').read_text())
print('large-box limit',len(asym),sum(r['strict']for r in asym),'PASS')
