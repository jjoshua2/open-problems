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

# New transfer to one-dimensional HH: repulsive down-spin PH before positive DPP.
# exact directed primitives above from prior author thermal packet (credited).
from math import comb
from functools import lru_cache
import json
MUS={"1/40|1/2|-2":"-82591/50000","1/40|1/2|-4":"-761/250","1/40|1/2|-6":"-204967/50000","1/40|1/2|-8":"-255329/50000","1/40|1/2|0":"-25367/100000","1/40|1/2|2":"-45549/50000","1/40|1/2|4":"-246177/100000","1/40|1/2|6":"-36109/10000","1/40|1/2|8":"-462979/100000","1/40|1/4|-2":"-239261/100000","1/40|1/4|-4":"-69819/20000","1/40|1/4|-6":"-11231/2500","1/40|1/4|-8":"-549243/100000","1/40|1/4|0":"-5469/20000","1/40|1/4|2":"-3784/3125","1/40|1/4|4":"-150367/50000","1/40|1/4|6":"-16069/4000","1/40|1/4|8":"-501743/100000","1/40|1|-2":"-33683/25000","1/40|1|-4":"-252069/100000","1/40|1|-6":"-18203/5000","1/40|1|-8":"-234719/50000","1/40|1|0":"-12103/50000","1/40|1|2":"-40339/50000","1/40|1|4":"-196387/100000","1/40|1|6":"-311873/100000","1/40|1|8":"-209989/50000","1/40|2|-2":"-125759/100000","1/40|2|-4":"-229661/100000","1/40|2|-6":"-41791/12500","1/40|2|-8":"-219319/50000","1/40|2|0":"-5957/25000","1/40|2|2":"-77037/100000","1/40|2|4":"-45033/25000","1/40|2|6":"-284597/100000","1/40|2|8":"-194593/50000","1/40|4|-2":"-24807/20000","1/40|4|-4":"-56163/25000","1/40|4|-6":"-65109/20000","1/40|4|-8":"-106657/25000","1/40|4|0":"-23761/100000","1/40|4|2":"-76359/100000","1/40|4|4":"-8841/5000","1/40|4|6":"-34699/12500","1/40|4|8":"-94649/25000","1/5|1/2|-2":"-14637/12500","1/5|1/2|-4":"-269209/100000","1/5|1/2|-6":"-379497/100000","1/5|1/2|-8":"-30051/6250","1/5|1/2|0":"-1223/20000","1/5|1/2|2":"-27189/20000","1/5|1/2|4":"-14191/5000","1/5|1/2|6":"-24489/6250","1/5|1/2|8":"-24643/5000","1/5|1/4|-2":"-176743/100000","1/5|1/4|-4":"-79751/25000","1/5|1/4|-6":"-104871/25000","1/5|1/4|-8":"-519493/100000","1/5|1/4|0":"-1573/25000","1/5|1/4|2":"-103721/50000","1/5|1/4|4":"-41399/12500","1/5|1/4|6":"-431487/100000","1/5|1/4|8":"-531493/100000","1/5|1|-2":"-100593/100000","1/5|1|-4":"-217303/100000","1/5|1|-6":"-331579/100000","1/5|1|-8":"-109641/25000","1/5|1|0":"-603/10000","1/5|1|2":"-114259/100000","1/5|1|4":"-28923/12500","1/5|1|6":"-8619/2500","1/5|1|8":"-90211/20000","1/5|2|-2":"-95183/100000","1/5|2|-4":"-198611/100000","1/5|2|-6":"-60637/20000","1/5|2|-8":"-50961/12500","1/5|2|0":"-1201/20000","1/5|2|2":"-107493/100000","1/5|2|4":"-1689/800","1/5|2|6":"-315749/100000","1/5|2|8":"-210091/50000","1/5|4|-2":"-47083/50000","1/5|4|-4":"-97343/50000","1/5|4|-6":"-147753/50000","1/5|4|-8":"-396541/100000","1/5|4|0":"-6001/100000","1/5|4|2":"-10621/10000","1/5|4|4":"-20677/10000","1/5|4|6":"-15381/5000","1/5|4|8":"-102169/25000","4|1/2|-2":"-120169/100000","4|1/2|-4":"-1013/25000","4|1/2|-6":"-66369/50000","4|1/2|-8":"-28143/10000","4|1/2|0":"-67923/25000","4|1/2|2":"-381557/100000","4|1/2|4":"-60353/12500","4|1/2|6":"-291497/50000","4|1/2|8":"-683017/100000","4|1/4|-2":"-36507/20000","4|1/4|-4":"-827/20000","4|1/4|-6":"-101477/50000","4|1/4|-8":"-164583/50000","4|1/4|0":"-160521/50000","4|1/4|2":"-84297/20000","4|1/4|4":"-521493/100000","4|1/4|6":"-621493/100000","4|1/4|8":"-721493/100000","4|1|-2":"-5143/5000","4|1|-4":"-4013/100000","4|1|-6":"-111971/100000","4|1|-8":"-114521/50000","4|1|0":"-109827/50000","4|1|2":"-41723/12500","4|1|4":"-440649/100000","4|1|6":"-543391/100000","4|1|8":"-644427/100000","4|2|-2":"-97233/100000","4|2|-4":"-2001/50000","4|2|-6":"-105439/100000","4|2|-8":"-209039/100000","4|2|0":"-25087/12500","4|2|2":"-305279/100000","4|2|4":"-102443/25000","4|2|6":"-102687/20000","4|2|8":"-123219/20000","4|4|-2":"-96173/100000","4|4|-4":"-1/25","4|4|-6":"-52101/50000","4|4|-8":"-51189/25000","4|4|0":"-1967/1000","4|4|2":"-11901/4000","4|4|4":"-99641/25000","4|4|6":"-124931/25000","4|4|8":"-300459/50000"}
NGRID=256
@lru_cache(None)
def grid(L):
 if not L:return [cos(PI*F(2*i+1,2*NGRID))for i in range(NGRID)]
 # AP phases k=(2i+1)π/L, reduce to [0,π].
 return [cos(PI*F(min(2*i+1,2*L-(2*i+1)),L))for i in range(L)]
@lru_cache(None)
def band(L):
 if not L:return (-4/PI).lower()
 e=sorted((-2*x).lower()for x in grid(L))
 return 2*sum(e[:L//2])/L
@lru_cache(None)
def atomic(U,w,g,T,L):
 ep=g*g/w;ue=U-2*ep
 if not L:
  lnZ=log(2+2*exp(ue/(2*T)))
 else:
  p=L//2
  z=sum(comb(L,p)*comb(p,m)*comb(L-p,m)*exp(ue*m/T)for m in range(p+1))
  lnZ=log(z)/L
 return fph(T,w)-ep+ue/2-T*lnZ
@lru_cache(None)
def gt(U,w,g,T,L,mu):
 ep=g*g/w;ue=U-2*ep;v=abs(ue);c0=ep-max(ue,F(0))/2
 cs=grid(L);sz=I(0);sp=I(0);sc=I(0)
 for x in cs:
  e=exp((2*x+mu)/T);p=e/(1+e);sz+=log(1+e);sp+=p;sc+=x*p
 P=sz/len(cs);p=sp/len(cs);c=sc/len(cs)
 if not L:
  b=PI*PI/(24*NGRID*NGRID)
  P=expand(P,F((b*(2/T+1/T**2)).u,D))
  p=expand(p,F((b*(1/(2*T)+1/T**2)).u,D))
  c=expand(c,F((b*(1+F(3,2)/T+1/T**2)).u,D))
 # Loewner upper for 2x2, delta=rad p+rad c
 pp=p.upper()+F(c.u-c.l,2*D);cc=F(c.u+c.l,2*D)
 h=pp*pp-cc*cc;check(h>=0)
 x=(exp(v/T)-1).upper();z=1+2*x*pp*pp+x*x*h*h
 fisher=(fph(T,w)-c0+mu-T*(2*P+log(z)/2)).lower()
 had=(fph(T,w)-c0+mu-T*(2*P+log(1+x*p.upper()**2))).lower()
 return max(fisher,had),fisher,had
@lru_cache(None)
def upper_dimer(U,w,g,T,L,alpha):
 # partial LF displacement alpha, residual linear term has expectation zero
 ep=2*g*alpha-w*alpha*alpha;ue=U-2*ep
 q=exp(-w/T);a=exp(-alpha*alpha*(1+q)/(1-q))
 r=(ue*ue+16*a*a).sqrt()
 a0=I(0)
 E={(0,0):[a0],(1,0):[-a,a],(0,1):[-a,a],(2,0):[a0],(0,2):[a0],
 (1,1):[a0,I(ue),(ue-r)/2,(ue+r)/2],(2,1):[ue-a,ue+a],(1,2):[ue-a,ue+a],(2,2):[I(2*ue)]}
 Z={k:sum(exp(-(e-ue*sum(k)/2)/T) for e in es)for k,es in E.items()}
 if not L:lnZ=log(sum(Z.values()))/2
 else:
  p=L//2;A={(0,0):I(1)}
  for i in range(L//2):
   B={}
   for(i,j),z in A.items():
    for(k,l),wz in Z.items():
     if i+k<=p and j+l<=p:
      key=(i+k,j+l);B[key]=B.get(key,I(0))+z*wz
   A=B
  lnZ=log(A[p,p])/L
 return (fph(T,w)-ep+ue/2-T*lnZ).upper()

@lru_cache(None)
def q_atom_lower(U,w,g,T,L):
 # positive full kinetic diagonal determinant <=q_L^N (fixed canonical)
 if L:q=sum(exp(2*x/T)for x in grid(L))/L
 else:
  b=1/T**2;z=s=F(1)
  for j in range(1,60):z*=b/j**2;s+=z
  check(1-b/61**2>0)
  q=I(s+z*b/60**2/(1-b/61**2))
 return (atomic(U,w,g,T,L)-T*log(q)).lower()
@lru_cache(None)
def upper_free_finite(U,w,g,T,L,alpha):
 check(L>0);ep=2*g*alpha-w*alpha*alpha;ue=U-2*ep
 q=exp(-w/T);a=exp(-alpha*alpha*(1+q)/(1-q))
 p=L//2;v=[I(1)]+[I(0)]*p
 for c in grid(L):
  z=exp(2*a*c/T)
  for k in range(p,0,-1):v[k]=v[k]+v[k-1]*z
 return (fph(T,w)-ep+ue/4-2*T*log(v[p])/L).upper()

# Actual TDL old rigorous zero-T upper, parent registry independently audited.
GROUND_UP={F(1,5):F(-253123813,200000000),F(4):F(-153530459,250000000)}
GROUND_LO={F(1,5):F(-641220001,500000000),F(4):F(-621736481,10**9)}
CASES=[(F(1,5),F(1,4),F(1,10),0),(F(4),F(1,4),F(1,10),0),(F(1,40),F(1,2),F('0.353553390593'),32)]
rows=[]
for U,w,g,L in CASES:
 for T in map(F,['.25','.5','1','2','4']):
  def floor_at(delta,TT=T):
   # original optimized mu fixed by screened rows at T only; for interpolation no extra proposal
   u=U+delta;ep=g*g/w;v=abs(u-2*ep)
   mu=F(MUS.get('|'.join(map(str,[U,TT,delta])),str(-v/2)))
   b=(atomic(u,w,g,TT,L)+band(L)).lower()
   q,f,h=gt(u,w,g,TT,L,mu)
   return max(b,q,q_atom_lower(u,w,g,TT,L)),b,f,h,mu
  lo,base,fish,had,mu=floor_at(F(0))
  # TDL actual .25 interpolation with ground floor and T=.5
  if T==F(1,4) and U in GROUND_LO:
   lo=max(lo,(GROUND_LO[U]+floor_at(F(0),F(1,2))[0])/2)
  alphas=[g/w*x for x in map(F,['0','.25','.5','.75','1'])]
  upper=(atomic(U,w,g,T,L).upper(),'atomic')
  for alpha in alphas:
   upper=min(upper,(upper_dimer(U,w,g,T,L,alpha),str(alpha)))
   if L:upper=min(upper,(upper_free_finite(U,w,g,T,L,alpha),'free '+str(alpha)))
  if U in GROUND_UP:upper=min(upper,(GROUND_UP[U],'ground'))
  up,trial=upper
  check(lo<=up)
  # alternate shifted U lower via existing atomic/GT, exact concavity D bounds
  dl=(F(0),'trivial');du=(F(1,2),'trivial')
  controls={}
  for s in [F(2),F(4),F(6),F(8)]:
   l,b,f,h,m=floor_at(s);l2,b2,f2,h2,m2=floor_at(-s)
   dl=max(dl,((l-up)/s,str(s)))
   du=min(du,((up-l2)/s,str(s)))
   controls[str(s)]={'plus_floor':str(floorgrid(l,10**12)),'minus_floor':str(floorgrid(l2,10**12)),'plus_mu':str(m),'minus_mu':str(m2)}
  check(dl[0]<=du[0])
  # Covariance from centered comparison to g=0 at same bare U, retain all nonwins.
  z0=max((atomic(U,w,F(0),T,L)+band(L)).lower(),q_atom_lower(U,w,F(0),T,L),gt(U,w,F(0),T,L,-abs(U)/2)[0])
  cov=(up+g*g/w-z0)/g
  # exact oscillator EOM/KMS + convex spectral Jensen, g0=2D_L
  # Use exact Pauli kinetic cap kappa=-band(L), where band is lower e of -K.
  eom=None
  if dl[0]>0:
   y=2*F(floorgrid(dl[0]));check(y>0)
   kappa=-band(L);r=kappa/y;check(r>w)
   T2=1/(2*T);b=exp(-w/T)
   integ= y*((1-exp(-(r+w)*T2))/(r+w)+b*(1-exp(-(r-w)*T2))/(r-w))/(1-b)
   neg=(2*g*integ).lower();check(neg>0);eom=-floorgrid(neg)
  row=dict(U=str(U),w=str(w),g=str(g),L=L or 'TDL',T=str(T),lower=str(floorgrid(lo)),upper=str(ceilgrid(up)),atomic_plus_band=str(ceilgrid(base)),raw_fischer=str(floorgrid(fish)),raw_hadamard=str(floorgrid(had)),mu=str(mu),trial_alpha=trial,D_lower=str(floorgrid(dl[0])),D_upper=str(ceilgrid(du[0])),D_lower_shift=dl[1],D_upper_shift=du[1],control=controls,canonical_diagonal_lower=str(floorgrid(q_atom_lower(U,w,g,T,L))),connected_phonon_upper=str(ceilgrid(cov)),cov_strict=cov<0,oscillator_EOM_covariance_upper=None if eom is None else str(eom))
  rows.append(row)
  print(U,T,L,'F',float(F(row['lower'])),float(F(row['upper'])),'gain',float(lo-base),'D',float(F(row['D_lower'])),float(F(row['D_upper'])),'trial',trial,'C',float(cov),'EOM',None if eom is None else float(eom),flush=True)
check(len(rows)==15)
print('JSON',json.dumps(rows,sort_keys=True))
