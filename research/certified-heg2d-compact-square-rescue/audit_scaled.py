from projected import *
from projected_700 import hankel_W as old_W, v1 as old_v1
from old_car import exactpi
# Exact independent rational non-Horner summations over broad q and λ; strict interval check.
for q,lam in [(Q(1,2),Q(4,5)),(Q(2),Q(1)),(Q(7),Q(7,5)),(Q(13),Q(12,5)),(Q(19),Q(14,5)),(Q(34),Q(57,20)),(Q(38),Q(14,5))]:
 x=q*q*lam*lam/4
 direct=sum((-1)**m*COEFF[m]*x**m for m in range(M+1))*lam;omitted=COEFF[M+1]*x**(M+1)*lam
 lo,hi=hankel_W(q*q,q*q,lam);assert lo<=direct-omitted<=direct<=hi
print('7 exact direct rational controls passed including q*lambda >100',flush=True)
for N in (21,57,113):
 for lam in map(Q,['2.25','2.4','2.55','2.7','2.85']):
  for z in (1,9,49,225,625,1225,1800):
   # Some large z are not actual q support, restrict by series argument range.
   if 4*exactpi.h*z/N*lam*lam/4>XSCALE:continue
   a,b=v1(N,z,lam,exactpi.l,exactpi.h);c,d=old_v1(N,z,lam,exactpi.l,exactpi.h)
   assert a<=d and c<=b,('nonoverlap',N,z,lam)
   assert abs(float(a)-float(c))<=1e-10 and abs(float(b)-float(d))<=1e-10
print('scaled fixed-point intervals intersect 700-digit frozen controls and agree numerically',flush=True)
