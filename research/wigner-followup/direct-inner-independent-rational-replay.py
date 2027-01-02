from fractions import Fraction as Q
from math import isqrt
S=1000000
def ceilroot3(z):
    lo=0;hi=1
    while hi**3<=z:hi*=2
    while hi-lo>1:
        m=(lo+hi)//2
        if m**3<=z:lo=m
        else:hi=m
    return lo,hi
def invpow(v,n,d):
    z=v**(-n)*S**d
    if d==2:
        lo=isqrt(z.numerator//z.denominator);hi=lo+1
    else:lo,hi=ceilroot3(z)
    assert lo**d<=z<hi**d
    return Q(lo,S),Q(hi,S)
for mode in (1,2):
    total=invalid=valid=0;worst=None
    for i in range(78,160):
        a,b=Q(i,10),Q(i+1,10);s=Q(20,23)*invpow(a,2,3)[1];u=invpow(b+1,2,3)[0];m=min(b,9)
        for j in range(50):
            total+=1;x,y=Q(j,500),Q(j+1,500)
            gap=invpow(u+Q(23,20)*x,3,2)[1]-Q(4429,500)*invpow(1+y,3,2)[0]
            if gap<=0:invalid+=1;continue
            valid+=1;k=s+mode*y;assert 0<k<8
            e=(1-k/8)**64
            C=Q(3,4)*Q(729,64)*Q(6,7)/b*Q(14,5)*e
            if mode==1:C*=Q(5,6)/k*Q(48,77)/y
            else:C*=Q(25,36)*Q(21,20)*Q(7,4)*(8/k+1/k**2)
            R=Q(512)*a**3*C/(m**4*gap**2)
            assert R>Q(10000,49)
            if worst is None or R<worst[0]:worst=(R,i,j,gap,k)
    assert (total,invalid,valid)==(4100,1860,2240)
    R,i,j,g,k=worst
    print(mode,total,invalid,valid,R.numerator//R.denominator,i,j,str(g),str(k))
