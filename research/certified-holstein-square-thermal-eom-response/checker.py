#!/usr/bin/env python3
"""All certificate decisions use directed fixed-point integer arithmetic.
Analytic GT/Fischer and variational arguments in README. TDL midpoint error explicit."""
from fractions import Fraction as F
from math import isqrt
from itertools import combinations
D=1<<90
def check(c):
 if not c: raise RuntimeError("failed enclosure")
def ceildiv(x,d):return -((-x)//d)
class I:
 __slots__=('l','u')
 def __init__(self,x=0):
  if isinstance(x,I):self.l=x.l;self.u=x.u;return
  z=F(x)*D;self.l=z.numerator//z.denominator;self.u=ceildiv(z.numerator,z.denominator)
 @classmethod
 def raw(cls,l,u):
  a=object.__new__(cls);a.l=l;a.u=u;return a
 def __add__(a,b):
  b=I(b);return I.raw(a.l+b.l,a.u+b.u)
 __radd__=__add__
 def __neg__(a):return I.raw(-a.u,-a.l)
 def __sub__(a,b):return a+-I(b)
 def __rsub__(a,b):return I(b)+-a
 def __mul__(a,b):
  b=I(b);z=(a.l*b.l,a.l*b.u,a.u*b.l,a.u*b.u);return I.raw(min(z)//D,ceildiv(max(z),D))
 __rmul__=__mul__
 def __truediv__(a,b):
  b=I(b);check(b.l>0 or b.u<0)
  if b.u<0:return (-a)/(-b)
  z=(a.l*D//b.l,a.l*D//b.u,a.u*D//b.l,a.u*D//b.u)
  w=(ceildiv(a.l*D,b.l),ceildiv(a.l*D,b.u),ceildiv(a.u*D,b.l),ceildiv(a.u*D,b.u))
  return I.raw(min(z),max(w))
 def __rtruediv__(a,b):return I(b)/a
 def __pow__(a,n):
  check(isinstance(n,int) and n>=0);b=I(1)
  while n:
   if n&1:b=b*a
   a=a*a;n//=2
  return b
 def sqrt(a):
  check(a.l>=0);l=isqrt(a.l*D);u=isqrt(a.u*D)
  return I.raw(l,u+(u*u<a.u*D))
 def lower(a):return F(a.l,D)
 def upper(a):return F(a.u,D)
def expand(a,r):
 r=I(r);return I.raw(a.l-r.u,a.u+r.u)
def exp_pos(x):
 # point or nonnegative interval, norm down to <=1/4.
 check(x.l>=0)
 m=0
 while x.u>D//4:x=x/2;m+=1
 s=I(1);v=I(1)
 for k in range(1,27):v=v*x/k;s=s+v
 rem=v*x/27/(1-x/28)
 s=I.raw(s.l,s.u+rem.u)
 for _ in range(m):s=s*s
 return s
def exp(a):
 a=I(a)
 if a.l>=0:return exp_pos(a)
 if a.u<=0:return 1/exp_pos(-a)
 return I.raw((1/exp_pos(I.raw(-a.l,-a.l))).l,exp_pos(I.raw(a.u,a.u)).u)
def log1_2(a):
 # [1,2] (endpoints may have interval rounding +/-1 ulp)
 u=(a-1)/(a+1);u2=u*u
 s=u;v=u
 for k in range(1,35):v=v*u2;s+=v/(2*k+1)
 # |u|<=1/3 plus tiny rounding, remainder geometric
 rem=2*v*u2/71/(1-u2)
 return expand(2*s,max(abs(rem.l),abs(rem.u))/F(D))
LN2=log1_2(I(2))
def logpt(x):
 check(x>0);k=x.bit_length()-D.bit_length()
 a=I.raw(x,x)
 if k>=0:a=a/(1<<k)
 else:a=a*(1<<(-k))
 check(a.l>=D-2 and a.u<=2*D+2)
 return log1_2(a)+k*LN2
def log(a):
 a=I(a);check(a.l>0)
 return I.raw(logpt(a.l).l,logpt(a.u).u)
def atan(x,N=45):
 a=sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(N))
 b=a+(-1)**N*x**(2*N+1)/(2*N+1)
 return I.raw(I(min(a,b)).l,I(max(a,b)).u)
PI=16*atan(F(1,5))-4*atan(F(1,239))
def cos(a):
 v=I(1);s=v;z=a*a
 for j in range(1,33):v=-v*z/((2*j-1)*(2*j));s+=v
 # Lagrange/Taylor even degree 64; next nonzero term 66, bound by alternating
 rem=v*z/(65*66)
 return expand(s,F(max(abs(rem.l),abs(rem.u)),D))
def det(A):
 if not A:return F(1)
 A=[list(map(F,r)) for r in A];n=len(A);z=F(1)
 for i in range(n):
  if A[i][i]==0:
   j=next((j for j in range(i+1,n) if A[j][i]),None)
   if j is None:return F(0)
   A[i],A[j]=A[j],A[i];z=-z
  p=A[i][i];z*=p
  for j in range(i+1,n):
   r=A[j][i]/p
   for k in range(i+1,n):A[j][k]-=r*A[i][k]
 return z
def fph(T,w=F(1)):return T*log(1-exp(-w/T))
def floorgrid(x,m=10**6):z=x*m;return F(z.numerator//z.denominator,m)
def ceilgrid(x,m=10**6):return -floorgrid(-x,m)

# 2D transfer to two actual square Holstein benchmarks; positive shifted-U secants.
from functools import lru_cache
import json
MUS={"1/2|1/4|1":["-1027/500","-1027/500"],"1/2|1/4|2":["-14689/10000","-14689/10000"],"1/2|1/4|4":["-49513/10000","13801/10000"],"1/2|1/4|6":["-69591/10000","1381/1000"],"1/2|1/4|8":["-89591/10000","1381/1000"],"1/2|1/2|1":["-19573/10000","-9787/5000"],"1/2|1/2|2":["-3899/2500","-3899/2500"],"1/2|1/2|4":["-42397/10000","6769/5000"],"1/2|1/2|6":["-3227/500","13771/10000"],"1/2|1/2|8":["-5286/625","6887/5000"],"1/2|1|1":["-1077/500","-1077/500"],"1/2|1|2":["-4607/2500","-4607/2500"],"1/2|1|4":["-18717/5000","1877/1250"],"1/2|1|6":["-59791/10000","14621/10000"],"1/2|1|8":["-16069/2000","14623/10000"],"1/2|2|1":["-3659/1250","-29273/10000"],"1/2|2|2":["-26513/10000","-26513/10000"],"1/2|2|4":["-42891/10000","22387/10000"],"1/2|2|6":["-30793/5000","503/250"],"1/2|2|8":["-81349/10000","1917/1000"],"1/2|4|1":["-49/10","-49/10"],"1/2|4|2":["-46379/10000","-2319/500"],"1/2|4|4":["-30961/5000","41839/10000"],"1/2|4|6":["-78533/10000","38249/10000"],"1/2|4|8":["-48053/5000","17789/5000"],"1/2|8|1":["-91689/10000","-91689/10000"],"1/2|8|2":["-89131/10000","-89131/10000"],"1/2|8|4":["-104377/10000","21091/2500"],"1/2|8|6":["-120117/10000","40037/5000"],"1/2|8|8":["-68177/5000","76263/10000"],"1|1/4|1":["-101/10000","-101/10000"],"1|1/4|2":["-2857/5000","-2857/5000"],"1|1/4|4":["-10019/10000","-10019/10000"],"1|1/4|6":["-1003/1000","-1003/1000"],"1|1/4|8":["-46289/5000","-3223/10000"],"1|1/2|1":["-1/100","-1/100"],"1|1/2|2":["-569/1000","-569/1000"],"1|1/2|4":["-9233/5000","-9233/5000"],"1|1/2|6":["-30561/5000","-7437/10000"],"1|1/2|8":["-40613/5000","-739/1000"],"1|1|1":["-1/100","-1/100"],"1|1|2":["-5337/10000","-5337/10000"],"1|1|4":["-16771/10000","-16771/10000"],"1|1|6":["-14641/5000","-14641/5000"],"1|1|8":["-60799/10000","-21143/10000"],"1|2|1":["-1/100","-1/100"],"1|2|2":["-5157/10000","-5157/10000"],"1|2|4":["-7779/5000","-7779/5000"],"1|2|6":["-26241/10000","-328/125"],"1|2|8":["-9267/2500","-37069/10000"],"1|4|1":["-1/100","-1/100"],"1|4|2":["-5109/10000","-5109/10000"],"1|4|4":["-15179/10000","-15179/10000"],"1|4|6":["-25309/10000","-25309/10000"],"1|4|8":["-35487/10000","-35487/10000"],"1|8|1":["-1/100","-1/100"],"1|8|2":["-2551/5000","-5101/10000"],"1|8|4":["-15111/10000","-1511/1000"],"1|8|6":["-25129/10000","-25129/10000"],"1|8|8":["-8789/2500","-35157/10000"]}
NGRID=64
cs=[cos(PI*F(2*i+1,2*NGRID))for i in range(NGRID)]
@lru_cache(None)
def free_spin(T,mu):
 sl=I(0);sp=I(0);sc=I(0);sd=I(0)
 for i,x in enumerate(cs):
  for j in range(i,NGRID):
   y=cs[j];e=exp((2*(x+y)+mu)/T);l=log(1+e);p=e/(1+e)
   if i==j:sl+=l;sp+=p;sc+=p*x;sd+=p*x*y
   else:sl+=2*l;sp+=2*p;sc+=p*(x+y);sd+=2*p*x*y
 base=PI*PI/(12*NGRID*NGRID)
 L=expand(sl/(NGRID*NGRID),F((base*(2/T+1/T**2)).u,D))
 p=expand(sp/(NGRID*NGRID),F((base*(1/(2*T)+1/T**2)).u,D))
 R=base*(1+F(3,2)/T+1/T**2)
 c=expand(sc/(NGRID*NGRID),F(R.u,D));d=expand(sd/(NGRID*NGRID),F(R.u,D))
 mids=[F(z.l+z.u,2*D)for z in(p,c,d)];rad=[F(z.u-z.l,2*D)for z in(p,c,d)]
 P,C,B=mids;P+=rad[0]+2*rad[1]+rad[2]
 M=[[P,C,C,B],[C,P,B,C],[C,B,P,C],[B,C,C,P]]
 h=[]
 for k in range(5):
  for S in combinations(range(4),k):
   v=det([[M[i][j]for j in S]for i in S]);check(v>=0);h.append((k,v))
 return L,p.upper(),tuple(h)
def atomic_shift(n,g,T,U):
 ep=g*g;u=U-2*ep;b=exp(-u/T)
 x=2*n/(2*(1-n)+(4*(1-n)**2+4*(2-n)*n*b).sqrt())
 return fph(T)-ep*n+T*n*log(x)-T*log(1+2*x+b*x*x)
def qsquare(T):
 b=1/T**2;a=F(1);s=a
 for j in range(1,60):a*=b/j**2;s+=a
 check(1-b/61**2>0);return (s+a*b/60**2/(1-b/61**2))**2
KIN={F(1,2):F(65665911,50000000),F(1):F(81056947,50000000)}
def floor_shift(n,g,T,U):
 ep=g*g;u=U-2*ep;v=abs(u);p=n/2;q=1-p if u>0 else p
 ma,mb=map(F,MUS['|'.join(map(str,[n,T,U]))])
 if p==q:ma=mb=(ma+mb)/2
 La,pa,A=free_spin(T,ma);Lb,pb,B=free_spin(T,mb)
 vexp=(exp(v/T)-1).upper();z=F(0)
 for (ka,da),(kb,db) in zip(A,B):
  check(ka==kb);z+=vexp**ka*da*db
 c0=ep*n-max(u,F(0))*n/2
 fbase=fph(T)-c0+ma*p+mb*q-T*(La+Lb)
 fish=(fbase-T*log(z)/4).lower()
 had=(fbase-T*log(1+vexp*pa*pb)).lower()
 at=atomic_shift(n,g,T,U)
 band=(at-KIN[n]).lower()
 diag=(at-n*T*log(qsquare(T))).lower()
 return max(fish,had,band,diag),fish,had,band,diag,ma,mb
U={(F(1,2),F(1,4)):F(-1652738103,1000000000),(F(1,2),F(1,2)):F(-1652738103,1000000000),(F(1,2),F(1)):F('-2.287308'),(F(1,2),F(2)):F('-4.777324'),(F(1,2),F(4)):F('-11.176681'),(F(1,2),F(8)):F('-26.761649'),
   (F(1),F(1,4)):F(-2177463579,1000000000),(F(1),F(1,2)):F(-2177463579,1000000000),(F(1),F(1)):F('-2.638404'),(F(1),F(2)):F('-5.390325'),(F(1),F(4)):F('-12.322465'),(F(1),F(8)):F('-28.95943')}
OLD={(F(1,2),T):F(C)for T,C in zip(map(F,['.25','.5','1','2','4','8']),['-.056940','.090591','.140136','-.063903','-.208685','-.289857'])}
OLD.update({(F(1),T):F(C)for T,C in zip(map(F,['.25','.5','1','2','4','8']),['-.015985','.245563','.673690','.284249','-.010316','-.176602'])})
rows=[]
for n,g in [(F(1,2),F(1)),(F(1),F(7,10))]:
 for T in map(F,['.25','.5','1','2','4','8']):
  Dlo=F(0);delta=None;controls=[]
  for shift in map(F,[1,2,4,6,8]):
   lo,fish,had,band,diag,ma,mb=floor_shift(n,g,T,shift)
   d=(lo-U[n,T])/shift
   if d>Dlo:Dlo=d;delta=shift
   controls.append(dict(shift=str(shift),floor=str(floorgrid(lo,10**12)),fischer=str(floorgrid(fish,10**12)),hadamard=str(floorgrid(had,10**12)),atomic_band=str(floorgrid(band,10**12)),canonical_diagonal=str(floorgrid(diag,10**12)),mu_up=str(ma),mu_down=str(mb)))
  d=F(floorgrid(Dlo));y=n-n*n+2*d
  old=OLD[n,T]
  # independently old strict C gives lower on y from upper spectral G(t)<=G(0), integral D0=2/ω=2
  y=max(y,-old/(2*g) if old<0 else F(0))
  basey=n-n*n
  def eom(yy):
   if yy<=0:return None
   r=KIN[n]/yy;check(r>1)
   T2=1/(2*T);b=exp(-1/T)
   integ= yy*((1-exp(-(r+1)*T2))/(r+1)+b*(1-exp(-(r-1)*T2))/(r-1))/(1-b)
   neg=(2*g*integ).lower();check(neg>0)
   return -floorgrid(neg)
  new=eom(y);base=eom(basey)
  best=old if new is None else min(old,new)
  row=dict(n=str(n),g=str(g),T=str(T),D_lower=str(d),D_shift=None if delta is None else str(delta),variance_lower=str(y),density_only_variance=str(basey),old_cov_upper=str(old),density_only_EOM_upper=None if base is None else str(base),EOM_upper=None if new is None else str(new),best_upper=str(best),strict=best<0,rescued=old>=0 and best<0,improved=new is not None and new<old,control=controls)
  rows.append(row)
  print(n,T,'D',float(d),'var',float(y),'old',float(old),'new',None if new is None else float(new),'best',float(best),flush=True)
print("JSON",json.dumps(rows,sort_keys=True))

# Added exact Robertson local current norm + canonical diagonal hopping secant.
for z in rows:
 n=F(z['n']);g=F(z['g']);T=F(z['T']);old=F(z['old_cov_upper'])
 gap=max(F(0),atomic_shift(n,g,T,F(0)).lower()-U[n,T])
 # one-spin local current rank2 eigen ±sqrt(z_coord)*t=±2, two spin norm ≤4
 yr=gap*gap/16
 y=max(F(z['variance_lower']),yr)
 kappa=KIN[n];q_active='Pauli'
 for hop in map(F,['1.25','1.5','2','2.5','3']):
  cap=(n*T*log(qsquare(T/hop)).upper()-gap)/(hop-1)
  check(cap>=0)
  if cap<kappa:kappa=cap;q_active=str(hop)
 if y>0:
  r=kappa/y;check(r>1);T2=1/(2*T);b=exp(-1/T)
  integ=y*((1-exp(-(r+1)*T2))/(r+1)+b*(1-exp(-(r-1)*T2))/(r-1))/(1-b)
  neg=(2*g*integ).lower();check(neg>0)
  eom=-floorgrid(neg,10**12);check(eom<0)
 else:eom=None
 best=old if eom is None else min(old,eom)
 d=max(F(z['D_lower']),(yr-(n-n*n))/2,F(0))
 z.update(atomic_upper_gap_lower=str(floorgrid(gap,10**12)),robertson_variance_lower=str(floorgrid(yr,10**12)),combined_variance_lower=str(floorgrid(y,10**12)),combined_D_lower=str(floorgrid(d,10**12)),kinetic_upper=str(ceilgrid(kappa,10**12)),kinetic_upper_method=q_active,final_EOM_upper=None if eom is None else str(eom),final_cov_upper=str(best),final_strict=best<0,final_rescued=old>=0 and best<0,final_improved=eom is not None and eom<old)
 print('FINAL',n,T,'gap',float(gap),'y',float(y),'Kcap',float(kappa),'old',float(old),'new',None if eom is None else float(eom),'best',float(best))
print('FINAL_JSON',json.dumps(rows,sort_keys=True))
