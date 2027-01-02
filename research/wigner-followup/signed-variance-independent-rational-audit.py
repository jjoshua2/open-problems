from fractions import Fraction as F
from math import factorial
# entirely generic fixed core/window and primary jet constants; no target data
# alternate exact exponential lower via Taylor Horner
def exp_lb(x,n):
 v=F(1)
 for k in range(n,0,-1):v=1+x*v/k
 return v
r=F(31,50)
assert F(20,23)*r*r<F(17,50)
# f/g<1/1000 at t24, polynomial factor decreasing thereafter
x=F(33,50)*24-F(11,10)
assert exp_lb(x,32)>1000*(1+F(7,3)*24)
# normalized derivative ratio <.02
x=F(33,50)*(24-F(11,10))
assert exp_lb(x,32)>50*50000
assert F(98,100)/F(1001,1000)>F(97,100) and F(102,100)/F(999,1000)<F(103,100)
# separation via elementary e^.25>=1+.25 and exp(-.36)>=1-.36
delta=F(3,5)*(F(97,100)*36**2*F(16,25)-F(103,100)*25**2*F(4,5))
assert delta>F(173734,1000)
L=F(5,2)+F(320,147)+F(160,147)*F(3,8)**4*F(38,3)
assert L<5
def mass(end,rootup):
 return F(999,1000)*F(20,39)/rootup*(1-F(17,50)*end/128)**128
m1,m2=mass(25,5),mass(37,7)
val=F(2,5)**3*m1*m2*delta**2/5
assert val>=F(778,10**12)
print('separation floor milli',delta.numerator*1000//delta.denominator,'L ceil milli',-(-L.numerator*1000//L.denominator))
print('mass floors',m1.numerator*10**12//m1.denominator,m2.numerator*10**12//m2.denominator)
print('strict variance r^3 floor 1e-12',val.numerator*10**12//val.denominator)
