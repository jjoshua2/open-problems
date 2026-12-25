from fractions import Fraction as F
from math import factorial,comb,isqrt
import sympy as sp,json,hashlib,ast,gzip,base64
from pathlib import Path
x=sp.Symbol('x');u=sp.Symbol('u');rat=lambda a:sp.Rational(a.numerator,a.denominator) if isinstance(a,F) else sp.Rational(a)
def poly(P,var=x):return sp.Poly(P,var,domain='QQ')
# Exact Chebyshev-basis decomposition by polynomial long subtraction, not Laurent expansion.
T=[poly(sp.chebyshevt(i,x))for i in range(21)]
A=list(map(F,('-0.987','-0.902','-0.753','-0.582','-0.191','0.101','0.62394')))
h=F(1,8);rhos=F(128959073,80000000);contact=[F(a)/h for a in ['1.1422','1.871','2.245']]
B=sp.prod((x-rat(a))**2 for a in A)
def coef(j):
 p=poly((1-x)**j*B);ts=[F(0)]*21
 for i in range(20,-1,-1):
  ts[i]=F(p.nth(i))/F(T[i].nth(i));p-=rat(ts[i])*T[i]
 assert p.is_zero
 return [ts[abs(j)]/(2 if j else 1)for j in range(-20,21)]
def tail(b,s,deriv=0):
 # Inclusion-exclusion exact shifted-unit-cubes upper-tail volume; H'=-section density.
 return sum(v*(-1)**k*comb(6,k)*max(F(0),F(j+3-k)-s)**(6-deriv)for j,v in zip(range(-20,21),b)for k in range(7))*F((-1)**deriv,factorial(6-deriv))
bs=[coef(i)for i in range(7)];M=sp.Matrix([[rat(sum(b))for b in bs]]+[[rat(tail(b,s,d))for b in bs]for s in contact for d in [0,1]])
q=list(map(F,M.inv()*sp.Matrix([1]+[0]*6)))
b=[sum(q[i]*bs[i][j]for i in range(7))for j in range(41)]
assert sum(b)==1 and b==b[::-1] and all(tail(b,s,d)==0 for s in contact for d in [0,1])
Q=poly(sum(rat(a)*x**i for i,a in enumerate(q)));assert Q.eval(0)>0 and Q.LC()>0 and Q.count_roots(0,None)==0
print('Luo–Wei independent Chebyshev solve and Q>0 PASS',flush=True)
# Local coordinate y=s-n; polynomial tail from exact truncated powers, independent interval factorization.
pieces=[]
def pos(p,left,right,contacts=()):
 if p.is_zero:return
 assert p.eval(rat(left))>=0 and p.eval(rat(right))>=0
 for t in [left,right]:
  f=poly(x-rat(t)if t==left else rat(t)-x)
  while p.eval(rat(t))==0:p=p.exquo(f)
 for t in contacts:
  if left<t<right:
   while p.eval(rat(t))==0:p=p.exquo(poly((x-rat(t))**2))
 assert p.count_roots(rat(left),rat(right))==0 and p.eval(rat((left+right)/2))>0
for n in range(23):
 p=poly(sum(rat(v)*(-1)**k*comb(6,k)*(j+3-k-n-x)**6/720 for j,v in zip(range(-20,21),b)for k in range(7)if j+3-k>n))
 assert p.eval(0)==rat(tail(b,F(n)))and p.eval(1)==rat(tail(b,F(n+1)))
 pos(p,F(0),F(1),[s-n for s in contact]);pieces.append(p)
 z=min(F(1),contact[0]-n)
 if z>0:pos(-p.diff(),F(0),z)
assert tail(b,F(0))==F(1,2) and tail(b,F(23))==0
# g0 from derivative of H at0; second moment translated six iid centered boxes variance6/12.
g0=-F(pieces[0].diff().eval(0))/h;m2=h*h*sum(v*(F(1,2)+j*j)for j,v in zip(range(-20,21),b))
C=g0/rhos+F(3,4)*rhos*rhos*m2;assert C<F('0.898334805074170')
print('23 independent shifted spline pieces nonnegative; g0,m2,C',float(g0),float(m2),float(C),flush=True)
# Actual radial transform normalization fhat(q)=4π/q² sinc(rho h q/2)^6 P(cos rho h q).
I=json.loads(gzip.decompress(base64.b64decode(Path('luoout.txt').read_text().split()[1])))
for v,vals in I['real'].items():
 r=F(v);s=r/(rhos*h);assert s<contact[0] and F(vals[0])<=2*tail(b,s)/r
for v,vals in I['reciprocal'].items():
 k=F(v);t=rhos*h*k;z=1-t*t/2+t**4/24-t**6/720
 assert t<1 and z>max(A);pos(Q.diff(),F(0),1-z)
 m=q[0]*3*(1-t*t/24)**6/k**2
 for a in A:m*=(z-a)**2
 assert F(vals[0])<=m
print('all seven direct and four reciprocal exact Luo–Wei lower kernel minima PASS')
# AIRR source coefficients and alternative SymPy normalized Laguerre polynomial reconstruction
source=json.load(open('AIRR-witness_data.json'))['dual']
fresh=json.loads(Path('fresh_airr.log').read_text().split('RESULT ')[-1])
for row in fresh:
 c=list(map(F,row['c']));data=source[row['name']]
 assert c==[F(a,b)for a,b in zip(data['c_num'],data['c_den'])]
 M=len(c)-1;P=poly(sum(rat(v)*sp.assoc_laguerre(j,sp.Rational(-1,2),x)/sp.assoc_laguerre(j,sp.Rational(-1,2),0)for j,v in enumerate(c)))
 assert list(map(F,reversed(P.all_coeffs())))==list(map(F,row['P']))
 assert P.eval(0)>0 and P.LC()>0 and P.count_roots(0,None)==0
 # Gamma recursion gives tail H_j and derivative polynomial R_j; exact identity.
 H=[sum(c[j+1:])/F(sp.rf(sp.Rational(1,2),j+1))for j in range(M)]
 R=[c[j]/F(sp.rf(sp.Rational(1,2),j))for j in range(M+1)]
 assert H==list(map(F,row['H']))and R==list(map(F,row['R']))
 Hp=poly(sum(rat(v)*x**j for j,v in enumerate(H)));Rp=poly(sum(rat(v)*x**j for j,v in enumerate(R)))
 assert poly(sp.Rational(1,2)*Hp.as_expr()+x*Hp.diff().as_expr()-x*Hp.as_expr()-1)==-Rp
 # Positive critical root bins through independent rational Sturm via SymPy exact intervals.
 bins=Rp.intervals(inf=0,eps=sp.Rational(1,10**32));assert len(bins)==Rp.count_roots(0,None)
 for (ll,hh),mult in bins:
  l,r=F(ll),F(hh);assert l>0 and mult==1
  # Monotone scaled erfc: Gaussian positive integral, 48-step exact ratio contraction.
  smin,smax=F(0),F(48)/(2*r)
  for n in range(47,0,-1):
   smin,smax=F(n)/(2*r*(1+smax)),F(n)/(2*r*(1+smin))
  f=1/(r*(1+smax))
  # exact centered polynomial interval on positive critical root
  center=(l+r)/2;rad=(r-l)/2;hh=[sum(H[i]*comb(i,j)*center**(i-j)for i in range(j,M))for j in range(M)]
  hmin=hh[0]-sum(abs(hh[j])*rad**j for j in range(1,M));assert f+hmin>0
 # π > 3.14159265358979323846264338327950288 from Machin
 def at(z,n):return sum((-1)**i*z**(2*i+1)/(2*i+1)for i in range(n))
 piL=16*at(F(1,5),32)-4*at(F(1,239),33)
 a=F(row['a']);D=10**35;root=isqrt((piL*a).numerator*D*D//(piL*a).denominator)
 cost=c[0]*F(D,2*root)+F(3,2)*a*sum((2*j+1)*v for j,v in enumerate(c))
 assert cost<F(row['C'])
 print(row['name'],'exact source Laguerre polynomial, all gamma critical',len(bins),'and cost',float(cost),'PASS')
