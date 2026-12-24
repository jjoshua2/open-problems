"""Independent exact rational direct power sums and direct 3D projection quadrature checks."""
from projected import *
from old_car import exactpi
from scipy.integrate import quad
import math
# Direct exact summation (not fixed-point Horner), first omitted term independently evaluated.
for q,lam in [(Q(1,2),Q(4,5)),(Q(2),Q(1)),(Q(7),Q(7,5)),(Q(13),Q(12,5)),(Q(19),Q(14,5))]:
 x=q*q*lam*lam/4
 direct=sum((-1)**m*COEFF[m]*x**m for m in range(M+1))*lam
 omitted=COEFF[M+1]*x**(M+1)*lam
 lo,hi=hankel_W(q*q,q*q,lam)
 assert lo<=direct-omitted<=direct<=hi,('exact rational direct comparison',q,lam)
print('5 exact direct rational sums enclosed by fixed-point Hankel',flush=True)
# Independent positive projection representation: 4/q ∫_0^{π/2} ηhat(λq/cosθ)^2 dθ.
# This floating quadrature is a diagnostic cross-check only, not a source of certificate errors.
ff=[(float(r),float(w)) for r,w in ACTIVE]
def eta(x):
 return sum(w*(1 if abs(x*r)<1e-6 else 3*(math.sin(x*r)-x*r*math.cos(x*r))/(x*r)**3) for r,w in ff)
for z,lam in [(1,Q(4,5)),(4,Q(1)),(25,Q(7,5)),(81,Q(2)),(225,Q(12,5))]:
 q=math.sqrt(8*math.pi*z/(math.sqrt(3)*16));lf=float(lam)
 ans,err=quad(lambda t:eta(lf*q/math.cos(t))**2,0,math.pi/2,epsabs=1e-10,epsrel=1e-9,limit=800)
 target=4/q*ans;lo,hi=v1(16,z,lam,exactpi.l,exactpi.h)
 assert float(lo)-1e-7<=target<=float(hi)+1e-7
 print('projection cross-check',z,str(lam),float(lo),float(hi),target,'quad err diagnostic',4/q*err,flush=True)
