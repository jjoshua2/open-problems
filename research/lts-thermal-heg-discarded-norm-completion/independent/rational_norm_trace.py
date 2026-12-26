from sympy import Matrix, eye, ones, Rational as Q, I, trace, simplify
from itertools import product
n=4
P0=ones(n)/n
a=Matrix([1,-1,1,-1]); P2=a*a.T/n
P13=eye(n)-P0-P2
H=P0/2+P2*Q(2,3)+P13*Q(3,4)
cuts=[P2*Q(2,3)+P13*Q(3,4), P13*Q(3,4)]
F=H**2*(eye(n)+H**2).inv()
S=H*(eye(n)+H**2).inv()
lam=Q(6,5); ds=[Q(1,8),Q(1,9)]
G=zeros=Matrix.zeros(n)
def exact(x): return simplify(x.expand(complex=True))
for dh,d in zip(cuts,ds): G+=d*dh**2*(eye(n)+H**2).inv()
assert trace(2*G*F-G**2/lam)>0
ph=[1,I,(3+4*I)/5,(-5+12*I)/13]
for order in [(0,1,2,3),(3,0,2,1),(0,0,0,0),(1,3,1,2)]:
 U=Matrix.diag(*[ph[j] for j in order]); V=Matrix.diag(*ph[::-1])
 R2=V*(eye(n)-F)*V.H; J2=U*(eye(n)-F)*U.H
 for h in cuts:
  Ah=V*h*U; Bh=Ah.conjugate()
  fh=h**2*(eye(n)+H**2).inv(); sh=h*(eye(n)+H**2).inv()
  norm1=exact(trace(Ah.H*R2*Ah*J2)); norm2=exact(trace(Bh*J2*Bh.H*R2))
  d1=exact(trace(fh*U**2*F*U.H**2));d2=exact(trace(fh*V**2*F*V.H**2))
  assert exact(trace(fh)-norm1-d1)==0 and exact(trace(fh)-norm2-d2)==0
  assert d1>=0 and d2>=0
  for T,d in [(U,d1),(V,d2)]:
   literal=sum(fh[i,j]*F[j,i]*exact(T[j,j]**2*T[i,i].conjugate()**2) for i,j in product(range(n),repeat=2))
   assert exact(literal-d)==0
  cross=exact(trace(R2*Ah*J2*Bh.H)); ref=exact(trace(V**2*sh*U**2*sh))
  assert exact(cross-ref)==0
 for T in [U,V]:
  for i,j in product(range(n),repeat=2):
   c=exact((T[i,i]**2*T[j,j].conjugate()**2).as_real_imag()[0]); assert -1<=c<=1
   k=F[i,j]; g=G[i,j]; assert exact(lam*k*k-g*k-lam*(k-g/(2*lam))**2+g*g/(4*lam))==0
print('PASS exact rational: 8 pairs of deficit and cross identities, kernel sums, nonnegative trace, square completion and positive global Parseval rebate')