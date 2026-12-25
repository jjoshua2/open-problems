from fractions import Fraction as F
import sympy as s
r=s.symbols('r',nonnegative=True);a=s.symbols('a',positive=True);z=s.symbols('z',nonnegative=True)
# unit sphere overlap volume = pi(4+r)(2-r)^2/12; radial density after dividing by (4pi/3)^2 and multiplying 4pi r².
h=s.factor((s.pi*(4+z)*(2-z)**2/12)/(4*s.pi/3)**2*4*s.pi*z**2)
assert s.expand(h)==3*z**2-s.Rational(9,4)*z**3+s.Rational(3,16)*z**5
assert s.integrate(h,(z,0,2))==1
P=s.expand(s.integrate(h,(z,0,r))/r+s.integrate(h/z,(z,r,2)))
assert P==s.Rational(6,5)-r*r/2+3*r**3/16-r**5/160
D=s.factor(1-r*P);assert s.expand(D)==s.expand((r-2)**4*(r*r+8*r+10)/160)
I=s.integrate(D,(r,0,2));assert I==s.Rational(18,35)
a=F(27,25);C=F(3,5)/a+a*F(18,35);assert C==F(8749,7875)
print('independent 3D ball overlap/convolution radial density, pointwise defect factor and planar integral PASS',I,'constant',C)
