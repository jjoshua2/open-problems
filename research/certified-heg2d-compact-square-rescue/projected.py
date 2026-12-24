"""Exact moments and fixed-point outward planar Fourier kernel for 3D ball mixture."""
from collections import defaultdict
from fractions import Fraction as Q
from math import factorial,isqrt,lcm
import json,sys
from pathlib import Path
W=json.load(open(Path(__file__).parent/'ballmix_rational_candidate.json'))
ACTIVE=[(Q(r),Q(w,W['mass_den'])) for r,w in zip(W['radii'],W['mass_num']) if w]
assert all(r>0 and w>0 for r,w in ACTIVE) and sum(w for r,w in ACTIVE)==1
CSELF=sum(w*z*(Q(3,2)/max(r,t)-Q(3,10)*min(r,t)**2/max(r,t)**3) for r,w in ACTIVE for t,z in ACTIVE)/2
assert CSELF==Q(W['Cself_exact'])
# Distances calculated in integer units then rescaled. Aggregate polynomial density integral endpoints.
RD=lcm(*(r.denominator for r,w in ACTIVE))
def coeffs(active):
 D=lcm(*(r.denominator for r,w in active));out=defaultdict(Q)
 for r,w in active:
  for s,z in active:
   R=int(max(r,s)*D);S=int(min(r,s)*D);a=R+S;b=R-S
   wt=w*z
   # small d overlap is whole smaller ball, radial PDF 3d²/R³
   out[2,b]+=wt*Q(3,R**3)
   # intermediate overlap radial density: C*(d^5 -3(a²+b²)d³ +(2a³+6ab²)d² -3a²b² d)
   C=wt*Q(3,16*R**3*S**3)
   for power,c in [(5,1),(3,-3*(a*a+b*b)),(2,2*a**3+6*a*b*b),(1,-3*a*a*b*b)]:
    out[power,a]+=C*c;out[power,b]-=C*c
 return D,{(p,t):c for (p,t),c in out.items() if t and c}
def moment(p,params):
 D,c=params
 return sum(v*Q(t**(p+a+1),p+a+1) for (a,t),v in c.items())/(Q(D)**p)
# Independent known single uniform ball controls and direct two-ball shell angular formula for p=1,-1.
unit=coeffs([(Q(1),Q(1))]);assert moment(-1,unit)==Q(6,5) and moment(0,unit)==1 and moment(1,unit)==Q(36,35) and moment(2,unit)==Q(6,5)
# For p odd>=-1, conditional shell average and triangle integral; here independent exact 2-ball test.
from math import comb
def independent_pair(r,s,p):
 R=max(r,s);S=min(r,s);k=p+2;summ=Q(0)
 for j in range(1,k+1,2):
  summ+=comb(k,j)*(2*S**(k+4)/((j+2)*(k+4))+S**(j+2)*(R**(k-j+2)-S**(k-j+2))/((j+2)*(k-j+2)))
 return 9*summ/(R**3*S**3*(p+2))
def independent_moment(active,p):return sum(w*z*independent_pair(r,s,p) for r,w in active for s,z in active)
for pair in [[(Q(1),Q(1))],[(Q(2,3),Q(2,5)),(Q(7,5),Q(3,5))],[(Q(1,2),Q(1,7)),(Q(4,5),Q(6,7))]]:
 for p in [-1,1,3,5,11]:assert moment(p,coeffs(pair))==independent_moment(pair,p)
PARAM=coeffs(ACTIVE)
assert moment(0,PARAM)==1 and moment(-1,PARAM)==2*CSELF
assert moment(2,PARAM)==sum(w*Q(6,5)*r*r for r,w in ACTIVE)
B=moment(1,PARAM);assert B==independent_moment(ACTIVE,1)
CBACK=B/2
M=144
# Rational positive terms, exact moments, first omitted term for Hankel transform.
COEFF=[moment(2*m+1,PARAM)/((factorial(m)**2)*(2*m+1)*(2*m+2)) for m in range(M+2)]
assert all(x>0 for x in COEFF)
print('exact moment checks pass; radial support',str(2*max(r for r,w in ACTIVE)),'A/2',float(CSELF),'B/2',float(CBACK),flush=True)
# fixed-point integer interval, absolute precision 1e-120 (scaled polynomial variable). All operations rounded outward.
P=10**120
def fx(q):
 q=Q(q)*P;l=q.numerator//q.denominator;return (l,-((-q.numerator)//q.denominator))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[1],-a[0]
def mul(a,b):
 if b[0]>=0:
  l=a[0]*(b[1] if a[0]<0 else b[0]);h=a[1]*(b[1] if a[1]>=0 else b[0])
  return l//P,-((-h)//P)
 v=[x*y for x in a for y in b];return min(v)//P,-((-max(v))//P)
def fxi(lo,hi):return fx(lo)[0],fx(hi)[1]
XSCALE=4096
SCALED=[c*XSCALE**m for m,c in enumerate(COEFF)]
CX=[fx(x) if i%2==0 else neg(fx(x)) for i,x in enumerate(SCALED)]
def hankel_W(q2lo,q2hi,lam):
 # ∫_0^∞r W_λ(r) J0(qr)dr. x=q² λ²/4
 lo=q2lo*lam**2/4;hi=q2hi*lam**2/4
 assert hi*(2*max(r for r,w in ACTIVE))**2 < (M+2)**2
 assert hi<=XSCALE
 x=fxi(lo/XSCALE,hi/XSCALE);val=CX[M]
 for m in range(M-1,-1,-1):val=add(CX[m],mul(x,val))
 # first omitted term (odd M+1), positivity and eventual monotone ratio guaranteed.
 term=fx(SCALED[M+1])
 power=fx(Q(1));base=x;n=M+1
 while n:
  if n%2:power=mul(power,base)
  n//=2
  if n:base=mul(base,base)
 tail=mul(term,power)[1]
 return Q(val[0]-tail,P)*lam,Q(val[1],P)*lam
def root_bounds(lo,hi):
 den=10**75
 def down(q):return Q(isqrt(q.numerator*den*den//q.denominator),den)
 return down(lo),down(hi)+Q(1,den)
def v1(N,z,lam,pi_lo,pi_hi):
 assert z>0
 q2lo=4*pi_lo*z/N;q2hi=4*pi_hi*z/N
 qlo,qhi=root_bounds(q2lo,q2hi);assert qlo>0
 wl,wh=hankel_W(q2lo,q2hi,lam)
 low=max(Q(0),2*pi_lo*(1/qhi-wh));high=2*pi_hi*(1/qlo-wl)
 assert low<=high and high<=2*pi_hi/qlo+Q(1,10**40)
 return low,high
if __name__=='__main__':
 print('solid-ball mixture exact moment controls completed; kernel evaluation uses fixed point, no libm.')
