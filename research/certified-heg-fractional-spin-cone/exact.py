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

# Additional charge budget from pre-chord Uscaled−Tfill+Cold*r only.
COLD={2:F(8749,7875),3:F(9,10)}
CNEW={2:F('1106103066708001/1000000000000000'),3:F('898334428208/1000000000000')}
def delta_charge_tdl(d,r):
 if d==2:return CNEW[d]-4*sqrtlo(F(2))/(3*PH)
 U1=F(61619,100000);hf=Thi-r*Xlo;tr=r*U1+(1-r)*Tlo if r>=1 else U1+F(9,10)*(1-r)
 return (min(hf,tr)-Tlo)/r+CNEW[d]
def sqrtup(x,S=10**18):return sqrtlo(x,S)+F(1,S)
LN2=sum(2*F(1,3)**(2*j+1)/(2*j+1)for j in range(28))+2*F(1,3)**57/(57*(1-F(1,9)))
def elllo(d,mu):return sqrtlo(PL*mu)if d==2 else cb(4*PL*mu/3)[0]
def charge_bound(d,mu,delta):
 ell=elllo(d,mu);best=None
 assert delta>=0
 for j in range(3,16):
  b=F(j,48);q2=16*d*b*b
  A=2-CNEW[d]*sqrtup(q2)if d==2 else 3-2*CNEW[d]*q2
  if A<=0:continue
  kap=6*d*LN2/(PL*b);Dcube=2*sqrtup(F(d));v=2*delta*Dcube**(d-1)/(A*ell**(d-1))
  val=ceil(kap/ell+sqrtup(v))
  z=(val,b)
  if best is None or z<best:best=z
 assert best is not None
 return best
ETA=[F(1,2),F(3,4),F(9,10),F(1)]
def direct_fraction(d,mu,budget,ns,eta,finite):
 q,S=spec(d,ns);ix=min(ns-1,max(0,int(mu/2)));qmid=q[ix];hmax=2*q[min(ns-1,max(ix,min(ns-1,3*ix+3)))]
 hs=range(hmax+1)if ns<300 else sorted(set([0,hmax,2*qmid]+[hmax*j//96 for j in range(97)]+[2*q[i]for i in range(max(0,ix-8),min(ns,ix+9))]))
 best=F(1);bh=bc=None
 for h2 in hs:
  k0=bisect_left(q,F(h2,2));g0=2*S[k0]-h2*k0
  def g(k):return 2*S[k]-h2*k-g0
  if eta==1:
   cost=g(0)+g(max(1,k0))
  else:
   R=(1+eta)/(1-eta);assert R.denominator==1;R=int(R)
   lim=min(k0,ns//R);lo,hi=0,lim
   def f(k):return g(k)+g(max(1,k0,R*k))
   while lo<hi:
    k=(lo+hi)//2
    if f(k+1)>=f(k):hi=k
    else:lo=k+1
   cost=f(lo)
   if not finite and R*k0>ns:
    # Every excluded k has l>ns, g(l)>=g(ns), so cannot be less than retained minimum.
    if g(ns)<cost:continue
  if cost<=0:continue
  slack=2*budget-h2*mu-2*g0;assert slack>=0
  x=slack/cost
  if x<best:best=x;bh=h2;bc=cost
 return min(F(1),ceil(best)),bh,bc
rows=[]
def emit(r,d,mu,budget,ns,delta,scope):
 L1,b=charge_bound(d,mu,delta);finite=scope=='finite'
 cache={}
 for eta in ETA:
  direct,h,g=direct_fraction(d,mu,budget,ns,eta,finite)
  best=F(1);a0=None;oc=sc=None
  for j in range(1,16):
   a=F(j,16);k=cs(a*mu)-1;m=cs(eta*a*mu)
   # empties included in occupancy tail conservatively, even though event excludes empties.
   occ=min(F(1),ceil(L1/(2*(1-F(k,mu)))))
   if m>ns:spin=F(0)
   else:
    if m not in cache:
     p,_,_=solve(d,mu,budget,ns,m);cache[m]=min(F(1),F(mu,m),ceil(p))
    spin=cache[m]
   v=min(F(1),occ+spin)
   if v<best:best=v;a0=a;oc=occ;sc=spin
  final=min(direct,best)
  rows.append(dict(id=r['id'],dim=d,rs=str(r['rs']),scope=scope,mu=str(mu),eta=str(eta),chargeL1=str(L1),b=str(b),direct=str(direct),h2=h,cost2=g,union=str(best),alpha=None if a0 is None else str(a0),occ_cap=None if oc is None else str(oc),spin_cap=None if sc is None else str(sc),cap=str(final),strict=final<1,union_strict=best<direct))
for r in D:
 d,N,rs,e=r['dim'],r['N'],F(r['rs']),F(r['slack']);mu=F(N,2**d)
 q=qlist(d,N//2+1,True);assert q[N//2-1]<q[N//2]
 budget=F(2*sum(q[:-1]),2**d)+e*mu/alpha_cell_lo(d,N)
 delta=F(r['prior_slack'])/rs+CNEW[d]-COLD[d];assert delta>=0
 emit(r,d,mu,budget,N//2,delta,'finite')
for d in (2,3):
 for rs in map(F,['1/100','1/10','1','30','50']):
  e=eupper(d,rs);T=(F(1,2)if d==2 else Thi)+e;delta=delta_charge_tdl(d,rs)
  for mu in ([32,128,512,2048]if d==2 else [128,512,2048,8192]):
   ns=8*mu;q,S=spec(d,ns);ix=mu//2;hmax=2*q[min(ns-1,3*ix+3)];k0=bisect_left(q,F(hmax,2));assert k0+2*mu<ns
   emit(dict(id=f'TDL{d}:{rs}',rs=rs),d,F(mu),T*mu/alpha_box_lo(d,mu),ns,delta,'TDL')
asym=[]
a3=5*Tlo/(9*sqrtup(F(2)))
for d in (2,3):
 for rs in map(F,['1/1000','1/100','1/10','1','30','50']):
  e=eupper(d,rs)
  for eta in ETA:
   t=(1-eta)/(1+eta)
   if d==2:cost=F(1,2)*eta*eta/(1+eta*eta);spin_cost=F(1,2)*eta*eta
   else:
    tt=cb(t)[0]**5;z=(1+t)/(1+tt);xu=z*sqrtup(z)
    cost=Tlo/3*(2-(1+t)*xu);spin_cost=a3*eta*eta
   assert cost>0
   direct=min(F(1),ceil(e/cost));union=min(F(1),ceil(e/spin_cost))
   asym.append(dict(dim=d,rs=str(rs),eta=str(eta),direct_cost_lower=str(-ceil(-cost)),union_cost_lower=str(-ceil(-spin_cost)),direct=str(direct),union=str(union),cap=str(min(direct,union)),strict=min(direct,union)<1,union_strict=union<direct))
for kind in ('finite','TDL'):
 selected=[r for r in rows if r['scope']==kind]
 assert selected==json.loads(Path(kind+'_rows.json').read_text())
 print(kind,len(selected),sum(r['strict']for r in selected),sum(r['union_strict']for r in selected),'PASS')
assert asym==json.loads(Path('asym_rows.json').read_text())
print('asym',len(asym),sum(r['strict']for r in asym),sum(r['union_strict']for r in asym),'PASS')