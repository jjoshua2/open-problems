"""Pure endpoint arithmetic. No diagonalization or new target calculation."""
from fractions import Fraction as F
from math import isqrt
import json
L0=F('-1.057894059911091')
L1=F('-1.057893941051452')
Dlo=F('1.18859638e-7')
Dhi=F('1.18859640e-7')
pole=F(11)
muhi=F('1.2416201046482275')
h=F('0.000001')
margin7=F(217788049950281,1200000000000000)
p0,p1=(pole/(pole-L) for L in (L0,L1))
G=10**18
def sqrt_floor(x):
    y=F(isqrt(x.numerator*G*G//x.denominator),G)
    assert y*y<=x<(y+F(1,G))**2
    return y
def sqrt_ceil(x):
    y=sqrt_floor(x)
    return y if y*y==x else y+F(1,G)
m=sqrt_floor(p0*p1)-F(3,4)*sqrt_ceil((1-p0)*(1-p1))
assert m>0
chi_lower=2*m*m/Dhi
chi_upper=2/Dlo
# Stable exact use of h: sqrt((Delta/(2h))^2+m^2)-Delta/(2h)
z=Dhi/(2*h)
response=sqrt_floor(z*z+m*m)-z
# Verify positivity and comparison by exact squaring.
assert response>0 and (response+z)**2<=z*z+m*m
assert response>F('0.789118406716')
basic_margin=F(20)-muhi-h
improved_margin=basic_margin+margin7
assert 2*(F(20)-muhi)-h>improved_margin>0
vals={'p0_lower':p0,'p1_lower':p1,'M10_abs_lower':m,'M10_squared_lower':m*m,'chi_lower_per_t':chi_lower,'chi_upper_per_t':chi_upper,'h_t':h,'site_amplitude_t':h/8,'M_h_lower':response,'mu20_basic_margin_t':basic_margin,'mu20_improved_margin_t':improved_margin}
print(json.dumps({k:{'exact':str(v),'decimal':float(v)} for k,v in vals.items()},indent=2))
