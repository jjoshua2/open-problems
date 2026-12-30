from fractions import Fraction as F
from math import isqrt
Q=10**45
def rt(x):
 z=isqrt(x.numerator*Q*Q//x.denominator);return F(z,Q),F(z+1,Q)
def der(y):
 a,b=rt(y+1);c,d=rt(y+4)
 return F(2,3)-1/a-F(1,2)/c,F(2,3)-1/b-F(1,2)/d
lo,hi=F(0),F(8);assert der(lo)[1]<0<der(hi)[0]
while hi-lo>F(1,10**35):
 mid=(lo+hi)/2;l,h=der(mid)
 if h<0:lo=mid
 elif l>0:hi=mid
 else:raise RuntimeError('ambiguous')
assert der(lo)[1]<0<der(hi)[0]
el=-F(27,8)+F(2,3)*lo-2*rt(hi+1)[1]-rt(hi+4)[1]
eu=-F(27,8)+F(2,3)*hi-2*rt(lo+1)[0]-rt(lo+4)[0]
def dn(x):x*=10**12;return x.numerator//x.denominator
sl,sh=dn(el),-dn(-eu)
assert (sl,sh)==(-8024142418337,-8024142418336)
gl,gu=sl+8584423625423,sh+8584423625567
print('P6 Esep ticks',sl,sh,'class gap ticks',gl,gu,'width',gu-gl)
