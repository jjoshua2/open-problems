from fractions import Fraction as F
# off-list cubic extended HH input, unordered bonds once
d=3;t=F(1);omega=F(1);Uq=F(1);g=F(2);W=F(16);T=F(2)
u=Uq-g*g/omega; A=d*W-u
assert u==-3 and A==51 and W>0 and Uq>0
# ln 2 < 7/10 by exp lower cubic series; geometric lattice integral bound
x=F(7,10)
assert 1+x+x*x/2+x*x*x/6>2
I=F(11,16); Isqrt=F(5,6)
assert F(22,7)*F(7,4)/8==I and F(7,4)**2>3
assert Isqrt**2>I
s=F(49,80);assert s*s>2*d*t/W
qlocal=1-(2*d*t+T*F(7,5))/A
IR=T/W*I+s*Isqrt
floor=qlocal-IR
assert floor>F(23,100)
print('post-LF u=',u,'A=',A,'q2 floor=',qlocal,'IR upper=',IR,'CDW floor=',floor,float(floor))
# conservative source-sign/norm cross-check if double-commutator upper doubled
ss=F(7,8);assert ss*ss>4*d*t/W
floor_lo=qlocal-T/W*I-ss*Isqrt
assert floor_lo>0
print('even doubled double-commutator gives positive weaker floor',floor_lo,float(floor_lo))
# W=0: Gaussian dominance derivative bounds divide by W, no inference.
assert W!=0
print('all exact checks pass')
